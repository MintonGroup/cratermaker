//! The realistic lunar crater model: the basic lunar crater profile, warped by an irregular rim outline, plus a random field of
//! variation around the crater (terraces, slumps, wall and floor texture, and the texture of the ejecta), the H-field.
//!
//! A crater is described on a polar grid of bearing theta and warped radius rho = r / R_rim(theta), where R_rim(theta) is the
//! radius of its rim crest at each bearing. The elevation is
//!
//! ```text
//! h(r, theta) = basic profile(rho R) + D(theta, rho)
//! ```
//!
//! where the basic profile is that of `basicmoon_profile` evaluated at the warped radius (so its rim crest follows the outline),
//! and D is the field, given on a regular grid of `n_theta` bearings (theta_i = (i + 1/2) 360 / n_theta degrees) and `n_rho`
//! radii from 0 to `rho_max` (inclusive), in meters, drawn from the fresh lunar crater H-field model
//! (Lunar_Morphometry_Revisited). Beyond `rho_max` it is zero.
//!
//! The field is the variation of the whole topography about the mean profile, so where the basic profile stands above the
//! reference surface (the rim and the ejecta blanket) it is shared between the crater (structural uplift) and the ejecta in
//! proportion to their parts of the basic profile's height there: the ejecta thickness e becomes e + s D, where s = e / h is
//! the ejecta's share of the height h of the basic profile (at most 1: on the upper inner wall the basic ejecta can be thicker
//! than the profile is high, and an unbounded share would multiply the field there), or zero where that is negative, and the
//! crater takes the rest of the field. The ejecta is so never negative, and crater formation never clips it.
//! (Given to the ejecta alone, the variation of the rim, which is mostly uplift, would make the ejecta negative just outside the
//! rim, and clipped to zero there it would leave flat patches with a sharp edge at the rim.) Below the reference surface (the
//! crater's bowl) the field belongs to the crater.
//!
//! The walls of complex craters and basins are stacked levels (see `WallLevels`): the crest and the terrace scarps below it, each a
//! continuous, nearly round curve with lobes of its own, whose scarps merge where they collide. For these craters the field holds
//! only the fine texture, and the rim outline is the outermost level.

use crate::fft::{irfft_unnormalized, lowpass_periodic};
use crate::morphology::basicmoon::{
    BasicMoonCrater, basicmoon_parts, basicmoon_profile, combine_profile, scarp_function,
};
use crate::morphology::{smootherstep, smoothstep, standard_normal};
use crate::rng::SimRng;
use crate::{ArrayResult, CratermakerError, Result};
use ndarray::prelude::*;
use noise::{NoiseFn, SuperSimplex};
use rayon::prelude::*;
use rustfft::num_complex::Complex;
use std::sync::OnceLock;

/// The terrace between two levels of the wall (see `WallLevels`): going inward from a level, a scarp drops over the outer
/// `TERRACE_SCARP_FRACTION` of the annulus, then a bench slopes gently to the next level, keeping `TERRACE_BENCH_SHARE` of the
/// annulus's drop.
pub const TERRACE_SCARP_FRACTION: f64 = 0.35;
/// Fraction of each terrace annulus's elevation drop retained across the gently sloping bench.
pub const TERRACE_BENCH_SHARE: f64 = 0.3;
/// The elevation offset of the crest fades out over this distance (in rim radii) outside it.
pub const WALL_FADE: f64 = 0.2;
/// The irregularities of the crest and of the lowest wall level (their wavenumbers above the rim outline's) fade over this
/// distance (in rim radii) outside the crest and inside the lowest level, where the profile blends from following those levels
/// to following the smooth rim outline, so that they do not run across the ejecta and the floor as radial spikes.
pub const OUTLINE_FADE: f64 = 0.1;
/// The wall turbulence is tapered over this distance (in rim radii) at the crest and at the lowest level.
pub const WALL_TURBULENCE_TAPER: f64 = 0.05;
/// Octaves of the wall turbulence (from its largest wavelength down to an eighth of it; more put too much texture on the wall
/// at short wavelengths).
pub const WALL_TURBULENCE_OCTAVES: u32 = 3;
/// Amplitude ratio between successive octaves of the wall turbulence.
pub const WALL_TURBULENCE_PERSISTENCE: f64 = 0.5;
/// Nominal radial spacing between stacked complex-crater wall levels (in rim radii).
pub const WALL_SPACING: f64 = 0.08;
/// Log-normal scatter of radial spacing between adjacent wall levels.
pub const WALL_SPACING_SIGMA: f64 = 0.3;
/// Nominal fractional radial wobble RMS of complex-crater wall levels.
pub const WALL_WOBBLE: f64 = 0.035;
/// Azimuthal power-spectrum exponent of wall-level radial wobble.
pub const WALL_WOBBLE_SLOPE: f64 = 1.2;
/// Highest azimuthal wavenumber in wall-level radial wobble before low-passing.
pub const WALL_WOBBLE_KMAX: usize = 30;
/// Mean scarp strength `[0, 1]` along each terrace level.
pub const WALL_STRENGTH_MEAN: f64 = 0.65;
/// Azimuthal standard deviation of scarp strength along each terrace level.
pub const WALL_STRENGTH_SD: f64 = 0.45;
/// Highest azimuthal wavenumber of scarp-strength variation.
pub const WALL_STRENGTH_KMAX: usize = 18;
/// Standard deviation of terrace-level elevation offset as a fraction of mean level drop.
pub const WALL_OFFSET_SD: f64 = 0.6;
/// Base azimuthal wavenumber of periodic wall-offset turbulence.
pub const WALL_OFFSET_K0: usize = 2;
/// Number of octaves in periodic wall-offset turbulence.
pub const WALL_OFFSET_OCTAVES: usize = 4;
/// Wall simplex-turbulence RMS amplitude as a fraction of mean terrace drop.
pub const WALL_TURBULENCE_AMP: f64 = 0.05;
/// Largest octave wavelength (in rim radii) of planar wall turbulence.
pub const WALL_TURBULENCE_WAVELENGTH: f64 = 0.25;
/// Minimum azimuthal wavenumber retained in the polar H-field on terraced walls.
pub const WALL_FIELD_KMIN: usize = 30;
/// Radial fade width (in rim radii) inside the lowest wall level into full-spectrum floor H-field.
pub const FLOOR_FIELD_FADE: f64 = 0.1;
/// Highest azimuthal wavenumber retained in the smooth crater rim outline.
pub const KMAX_RIM: usize = 8;
/// Lunar-equivalent diameter (m) above which physical texture and lobe scales are capped.
pub const BASIN_SCALE_MAX_DIAMETER: f64 = 500e3;
/// Log-normal scatter of per-crater rim lobe amplitude.
pub const RIM_LOBE_SIGMA_LN: f64 = 0.32;

/// Owned stacked wall levels synthesized for a complex crater or multiring basin.
#[derive(Clone, Debug)]
pub struct DrawnWallLevels {
    /// Nominal radii of the levels (rim radii), from the crest (`1.0`) inward.
    pub nominal: Array1<f64>,
    /// Radius, scarp strength, and elevation offset `(3, n_levels, n_theta)`.
    pub levels: Array3<f64>,
    /// Standard deviation of the wall turbulence (m).
    pub turbulence: f64,
    /// Wavelength of the largest octave of the wall turbulence (rim radii).
    pub wavelength: f64,
    /// Seed of the wall turbulence.
    pub seed: u32,
}

/// Random periodic function at `n` bearings with power $\propto k^{-\text{slope}}$ for $1 \le k \le \text{kmax}$ and given `rms`.
pub fn periodic_noise(rng: &mut SimRng, n: usize, rms: f64, kmax: usize, slope: f64) -> Vec<f64> {
    if n <= 2 {
        return vec![0.0; n];
    }
    let n_half = n / 2 + 1;
    let k_hi = kmax.min(n / 2 - 1);
    if k_hi == 0 {
        return vec![0.0; n];
    }
    let mut spec = vec![Complex::new(0.0_f64, 0.0_f64); n_half];
    for (k, slot) in spec.iter_mut().enumerate().take(k_hi + 1).skip(1) {
        let amp = (k as f64).powf(-0.5 * slope);
        *slot = Complex::new(amp * standard_normal(rng), amp * standard_normal(rng));
    }
    let mut values = vec![0.0_f64; n];
    irfft_unnormalized(&mut spec, &mut values);
    let mean = values.iter().sum::<f64>() / n as f64;
    let var = values.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n as f64;
    let sd = var.sqrt();
    if sd > 0.0 {
        let scale = rms / sd;
        for v in &mut values {
            *v = (*v - mean) * scale;
        }
    }
    values
}

/// Periodic 1-D turbulence at `n` bearings with zero mean and given `rms` across `WALL_OFFSET_OCTAVES` octaves.
pub fn periodic_turbulence(rng: &mut SimRng, n: usize, rms: f64, k0: usize) -> Vec<f64> {
    if n <= 2 {
        return vec![0.0; n];
    }
    let n_half = n / 2 + 1;
    let k_limit = n / 2 - 1;
    let mut values = vec![0.0_f64; n];
    let mut spec = vec![Complex::new(0.0_f64, 0.0_f64); n_half];
    let mut oct_buf = vec![0.0_f64; n];
    for oct in 0..WALL_OFFSET_OCTAVES {
        let lo = (k0 << oct).max(1);
        let hi_excl = k0 << (oct + 1);
        if lo > k_limit || lo >= hi_excl {
            continue;
        }
        let hi = (hi_excl - 1).min(k_limit);
        spec.fill(Complex::new(0.0, 0.0));
        for slot in &mut spec[lo..=hi] {
            *slot = Complex::new(standard_normal(rng), standard_normal(rng));
        }
        irfft_unnormalized(&mut spec, &mut oct_buf);
        let oct_mean = oct_buf.iter().sum::<f64>() / n as f64;
        let oct_sd =
            (oct_buf.iter().map(|&v| (v - oct_mean).powi(2)).sum::<f64>() / n as f64).sqrt();
        if oct_sd > 0.0 {
            let w = WALL_TURBULENCE_PERSISTENCE.powi(oct as i32) / oct_sd;
            for (v, &o) in values.iter_mut().zip(oct_buf.iter()) {
                *v += w * o.abs();
            }
        }
    }
    let mean = values.iter().sum::<f64>() / n as f64;
    for v in &mut values {
        *v -= mean;
    }
    let sd = (values.iter().map(|&v| v * v).sum::<f64>() / n as f64).sqrt();
    if sd > 0.0 {
        let scale = rms / sd;
        for v in &mut values {
            *v *= scale;
        }
    }
    values
}

/// Draw the stacked wall levels of a complex crater or multiring basin, returning `Ok(None)` when fewer than two levels fit.
pub fn draw_wall_levels(
    rng: &mut SimRng,
    crater: &BasicMoonCrater,
    lunar_diameter_eq: f64,
    n_theta: usize,
) -> Result<Option<DrawnWallLevels>> {
    let r = crater.radius;
    let scale_cap = (BASIN_SCALE_MAX_DIAMETER / lunar_diameter_eq.max(1.0)).min(1.0);
    let spacing = WALL_SPACING * scale_cap;
    let mut base = crater.floor_radius / r;
    if crater.has_scarp() {
        base = base.max((crater.scarp_radius + crater.scarp_width) / r);
    }
    let mut levels = vec![1.0_f64];
    loop {
        let nxt =
            levels[levels.len() - 1] - spacing * (WALL_SPACING_SIGMA * standard_normal(rng)).exp();
        if nxt < base {
            break;
        }
        levels.push(nxt);
    }
    if levels.len() < 2 {
        return Ok(None);
    }
    let n_levels = levels.len();
    let nominal = Array1::from_vec(levels.clone());
    let knots_r = Array1::from_iter(levels.iter().map(|&rho| rho * r));
    let zeros = Array1::<f64>::zeros(n_levels);
    let knots = basicmoon_profile(knots_r.view(), zeros.view(), crater, true, false)?;
    let drop = ((knots[0] - knots[n_levels - 1]) / (n_levels - 1) as f64).max(0.0);
    let lobes = WALL_WOBBLE
        * scale_cap
        * (RIM_LOBE_SIGMA_LN * standard_normal(rng) - RIM_LOBE_SIGMA_LN * RIM_LOBE_SIGMA_LN).exp();

    let mut data = Array3::<f64>::zeros((3, n_levels, n_theta));
    for (j, &rho) in levels.iter().enumerate() {
        let mut r_row: Vec<f64> =
            periodic_noise(rng, n_theta, lobes, WALL_WOBBLE_KMAX, WALL_WOBBLE_SLOPE)
                .into_iter()
                .map(|v| rho * v.exp())
                .collect();
        let s_row: Vec<f64> =
            periodic_noise(rng, n_theta, WALL_STRENGTH_SD, WALL_STRENGTH_KMAX, 0.0)
                .into_iter()
                .map(|v| (WALL_STRENGTH_MEAN + v).clamp(0.0, 1.0))
                .collect();
        let mut off_row = periodic_turbulence(rng, n_theta, WALL_OFFSET_SD * drop, WALL_OFFSET_K0);
        lowpass_periodic(&mut r_row, WALL_FIELD_KMIN);
        lowpass_periodic(&mut off_row, WALL_FIELD_KMIN);
        for t in 0..n_theta {
            data[[0, j, t]] = r_row[t];
            data[[1, j, t]] = s_row[t];
            data[[2, j, t]] = off_row[t];
        }
    }
    let wall_seed = crate::rng::integer(rng, 0, 1i128 << 31)? as u32;
    Ok(Some(DrawnWallLevels {
        nominal,
        levels: data,
        turbulence: WALL_TURBULENCE_AMP * drop,
        wavelength: WALL_TURBULENCE_WAVELENGTH * scale_cap,
        seed: wall_seed,
    }))
}

/// The stacked levels of the wall of a complex crater: the rim crest and the terrace scarps below it, each a continuous,
/// nearly round closed curve with lobes of its own, with a scarp whose strength and an elevation offset vary along it. The
/// levels wobble into each other: at each bearing they are taken in order of radius, and where two collide their scarps merge.
/// Between consecutive levels the crater part of the profile is a terrace (see `TERRACE_SCARP_FRACTION`) whose heights are those
/// of the basic profile at the levels' nominal radii plus their offsets, blended (by the scarp strength) with the basic profile
/// between them; inside the lowest level the basic profile follows that level's outline. Over the wall (from the lowest level to
/// the crest) a turbulence field is added: octaves of the absolute value of simplex noise, normalized to zero mean and unit
/// standard deviation, times `turbulence`.
#[derive(Clone, Copy)]
pub struct WallLevels<'a> {
    /// The nominal radii of the levels (rim radii), from the crest (1) inward.
    pub nominal: ArrayView1<'a, f64>,
    /// For each level (n_levels x n_bearings, at the bearings of the field): its radius (rim radii), the strength of its scarp
    /// (0 to 1) and its elevation offset (m), stacked along the first axis (3 x n_levels x n_bearings).
    pub levels: ArrayView3<'a, f64>,
    /// The standard deviation of the wall turbulence (m).
    pub turbulence: f64,
    /// The wavelength of the largest octave of the wall turbulence (rim radii).
    pub wavelength: f64,
    /// The seed of the wall turbulence.
    pub seed: u32,
}

/// The mean and standard deviation of the sum of octaves of |simplex noise| (see `WallLevels`), sampled once.
pub(crate) fn turbulence_moments() -> (f64, f64) {
    static MOMENTS: OnceLock<(f64, f64)> = OnceLock::new();
    *MOMENTS.get_or_init(|| {
        let gens: Vec<SuperSimplex> = (0..WALL_TURBULENCE_OCTAVES)
            .map(SuperSimplex::new)
            .collect();
        let n = 256;
        let values: Vec<f64> = (0..n * n)
            .map(|i| raw_turbulence(&gens, (i % n) as f64 * 0.137, (i / n) as f64 * 0.137))
            .collect();
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        let sd =
            (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / values.len() as f64).sqrt();
        (mean, sd)
    })
}

#[inline]
pub(crate) fn raw_turbulence(gens: &[SuperSimplex], x: f64, y: f64) -> f64 {
    let mut value = 0.0;
    let mut amplitude = 1.0;
    let mut scale = 1.0;
    for g in gens {
        value += amplitude * g.get([x * scale, y * scale]).abs();
        amplitude *= WALL_TURBULENCE_PERSISTENCE;
        scale *= 2.0;
    }
    value
}

#[inline]
fn terrace(t: f64) -> f64 {
    let edge = 1.0 - TERRACE_SCARP_FRACTION;
    if t < edge {
        TERRACE_BENCH_SHARE * t / edge
    } else {
        TERRACE_BENCH_SHARE
            + (1.0 - TERRACE_BENCH_SHARE) * smoothstep((t - edge) / TERRACE_SCARP_FRACTION)
    }
}

/// The rim outline and field of variation of a crater.
#[derive(Clone, Copy)]
pub struct RealMoonField<'a> {
    /// R_rim(theta) / R at the `n_theta` bearings of the field.
    pub rim: ArrayView1<'a, f64>,
    /// The field D (m), `n_theta` x `n_rho`.
    pub field: ArrayView2<'a, f64>,
    /// The largest warped radius of the field.
    pub rho_max: f64,
    /// The radius and height of the ring scarp of a multiring basin around the basin, as factors of `scarp_radius` and
    /// `scarp_height`, at bearings (i + 1/2) 360 / n degrees; empty for a crater without a scarp (or a uniform scarp).
    pub scarp_radius: ArrayView1<'a, f64>,
    /// Azimuthal height factors of the multiring basin scarp at bearings `(i + 1/2) 360 / n` degrees; empty if absent.
    pub scarp_height: ArrayView1<'a, f64>,
    /// The stacked levels of the wall of a complex crater (see `WallLevels`), or None.
    pub wall: Option<WallLevels<'a>>,
    /// Shortest resolvable wavelength on the target mesh in rim radii (`~2.5 * pix / R`).
    /// When positive and finer than the polar H-field / wall-wobble grid Nyquist, procedural
    /// short-wavelength fBm octaves extrapolate the calibrated roughness spectra down to the local mesh.
    pub min_wavelength_rho: f64,
}

/// Compute the shortest H-field / wall-turbulence wavelength (in rim radii) resolved by `face_area`.
#[inline]
pub fn compute_min_wavelength_rho(face_area: ArrayView1<'_, f64>, crater_radius: f64) -> f64 {
    let min_area = face_area.iter().copied().fold(f64::INFINITY, f64::min);
    if min_area.is_finite() && min_area > 0.0 && crater_radius > 0.0 {
        2.5 * min_area.sqrt() / crater_radius
    } else {
        0.0
    }
}

/// The periodic Catmull-Rom stencil at a bearing (radians) for a function given at `n` bearings (i + 1/2) 360 / n degrees: the
/// indices of the four bearings around it and their weights.
#[inline]
fn bearing_stencil(n: usize, bearing: f64) -> ([usize; 4], [f64; 4]) {
    let n = n as i64;
    let x = (bearing.to_degrees().rem_euclid(360.0)) * n as f64 / 360.0 - 0.5;
    let i = x.floor();
    let w = cubic_weights(x - i);
    let i = i as i64;
    ([-1, 0, 1, 2].map(|d| (i + d).rem_euclid(n) as usize), w)
}

/// A periodic function given at its bearings (see `bearing_stencil`), interpolated with a stencil.
#[inline]
fn apply_stencil(values: ArrayView1<'_, f64>, stencil: &([usize; 4], [f64; 4])) -> f64 {
    (0..4).map(|a| stencil.1[a] * values[stencil.0[a]]).sum()
}

/// A periodic function given at `n` bearings (i + 1/2) 360 / n degrees, interpolated at a bearing (radians) with a periodic
/// Catmull-Rom cubic.
#[inline]
fn periodic_at(values: ArrayView1<'_, f64>, bearing: f64) -> f64 {
    apply_stencil(values, &bearing_stencil(values.len(), bearing))
}

/// The warped radius inside the ring scarp of a multiring basin: the peak-ring basin inside the scarp (its floor, inner wall and
/// the scarp itself) follows the outline of the scarp, so inside the scarp's crest the warped radius is divided by the scarp's
/// radius factor too, a factor that fades out (a smootherstep in the warped radius) between the crest and the main rim.
#[inline]
fn scarp_warp_to(
    rho: f64,
    bearing: f64,
    scarp_rho: f64,
    fade_end: f64,
    scarp_radius: ArrayView1<'_, f64>,
) -> f64 {
    let span = (fade_end - scarp_rho).max(1e-6);
    let weight = 1.0 - smootherstep((rho - scarp_rho) / span);
    rho / periodic_at(scarp_radius, bearing).powf(weight)
}

#[inline]
fn scarp_warp(rho: f64, bearing: f64, scarp_rho: f64, scarp_radius: ArrayView1<'_, f64>) -> f64 {
    scarp_warp_to(rho, bearing, scarp_rho, 1.0, scarp_radius)
}

/// Stack-allocated collection of `SuperSimplex` octave generators, avoiding per-crater heap `Vec` allocations.
struct SimplexOctaves<const MAX: usize> {
    gens: [Option<SuperSimplex>; MAX],
    len: usize,
}

impl<const MAX: usize> SimplexOctaves<MAX> {
    #[inline]
    const fn empty() -> Self {
        Self {
            gens: [const { None }; MAX],
            len: 0,
        }
    }

    #[inline]
    fn build(count: usize, seed_base: u32) -> Self {
        debug_assert!(count <= MAX);
        let len = count.min(MAX);
        let mut gens = [const { None }; MAX];
        for (o, slot) in gens.iter_mut().enumerate().take(len) {
            *slot = Some(SuperSimplex::new(seed_base.wrapping_add(o as u32)));
        }
        Self { gens, len }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Band-limited signed `SuperSimplex` fBm over the active octaves.
    #[inline]
    fn eval_signed(&self, x: f64, y: f64, persistence: f64) -> f64 {
        let mut value = 0.0;
        let mut amplitude = 1.0;
        let mut scale = 1.0;
        for g in self.gens[..self.len].iter().flatten() {
            value += amplitude * g.get([x * scale, y * scale]);
            amplitude *= persistence;
            scale *= 2.0;
        }
        value
    }

    /// Turbulence (`|simplex noise|`) over the active octaves.
    #[inline]
    fn eval_abs(&self, x: f64, y: f64, persistence: f64) -> f64 {
        let mut value = 0.0;
        let mut amplitude = 1.0;
        let mut scale = 1.0;
        for g in self.gens[..self.len].iter().flatten() {
            value += amplitude * g.get([x * scale, y * scale]).abs();
            amplitude *= persistence;
            scale *= 2.0;
        }
        value
    }
}

/// Prebuilt per-crater subgrid noise configuration for polar H-field domain warping and fine rocky detail.
struct SubgridFieldSampler {
    do_subgrid: bool,
    hfield_wl: f64,
    warp_wl0: f64,
    detail_wl0: f64,
    warp_amp: f64,
    detail_amp: f64,
    relief: f64,
    warp_gens_x: SimplexOctaves<5>,
    warp_gens_y: SimplexOctaves<5>,
    detail_gens: SimplexOctaves<6>,
}

impl SubgridFieldSampler {
    fn new(crater: &BasicMoonCrater, data: &RealMoonField<'_>) -> Self {
        let drho_grid = data.rho_max / (data.field.ncols().saturating_sub(1).max(1) as f64);
        let dtheta_grid = std::f64::consts::TAU / (data.n_theta().max(1) as f64);
        let hfield_wl = 2.0 * drho_grid.max(dtheta_grid);
        let min_wl = data.min_wavelength_rho;
        let do_subgrid = min_wl > 0.0 && min_wl < 0.8 * hfield_wl;
        let relief = (crater.rim_height - crater.floor_elevation).max(0.0);
        let (warp_gens_x, warp_gens_y, detail_gens) = if do_subgrid {
            let base_seed: u32 = data
                .wall
                .as_ref()
                .map_or((crater.peak_seed as u32).wrapping_add(1337), |w| {
                    w.seed.wrapping_add(1337)
                });
            let n_warp_oct =
                (((0.8 * hfield_wl) / min_wl.max(1e-4)).log2().ceil() as usize).clamp(1, 5);
            let n_detail_oct =
                (((0.6 * hfield_wl) / min_wl.max(1e-4)).log2().ceil() as usize).clamp(1, 6);
            (
                SimplexOctaves::build(n_warp_oct, base_seed.wrapping_add(101)),
                SimplexOctaves::build(n_warp_oct, base_seed.wrapping_add(211)),
                SimplexOctaves::build(n_detail_oct, base_seed.wrapping_add(313)),
            )
        } else {
            (
                SimplexOctaves::empty(),
                SimplexOctaves::empty(),
                SimplexOctaves::empty(),
            )
        };
        Self {
            do_subgrid,
            hfield_wl,
            warp_wl0: 0.8 * hfield_wl,
            detail_wl0: 0.6 * hfield_wl,
            warp_amp: 0.45 * hfield_wl,
            detail_amp: 0.0025 * relief,
            relief,
            warp_gens_x,
            warp_gens_y,
            detail_gens,
        }
    }

    #[inline]
    fn sample(&self, data: &RealMoonField<'_>, b_i: f64, r_i: f64) -> f64 {
        let mut field = if self.do_subgrid && r_i > 0.0 && r_i < data.rho_max {
            let (sb, cb) = b_i.sin_cos();
            let cx = r_i * sb;
            let cy = r_i * cb;
            // Smooth taper at center (r_i -> 0) and outer edge (r_i -> rho_max)
            let edge_fade = smootherstep(r_i / (2.0 * self.hfield_wl))
                * (1.0
                    - smootherstep(
                        (r_i - (data.rho_max - 2.0 * self.hfield_wl)) / (2.0 * self.hfield_wl),
                    ));
            let dx = self.warp_amp
                * edge_fade
                * self
                    .warp_gens_x
                    .eval_signed(cx / self.warp_wl0, cy / self.warp_wl0, 0.55);
            let dy = self.warp_amp
                * edge_fade
                * self
                    .warp_gens_y
                    .eval_signed(cx / self.warp_wl0, cy / self.warp_wl0, 0.55);
            let wx = cx + dx;
            let wy = cy + dy;
            let wrho = wx.hypot(wy).clamp(0.0, data.rho_max);
            let wb = wx.atan2(wy).rem_euclid(std::f64::consts::TAU);
            let f_base = data.field_at(wb, wrho);
            // Modulate fine rocky height detail by local H-field activity so rough floor islands,
            // walls, and ejecta get crisp rocky texture while smooth melt sheets stay calm.
            let activity = if self.relief > 0.0 {
                0.20 + 0.80 * (f_base.abs() / (0.012 * self.relief)).min(1.0)
            } else {
                0.0
            };
            let fine = self.detail_amp
                * activity
                * edge_fade
                * self
                    .detail_gens
                    .eval_signed(cx / self.detail_wl0, cy / self.detail_wl0, 0.5);
            f_base + fine
        } else {
            data.field_at(b_i, r_i)
        };
        if !field.is_finite() {
            field = 0.0;
        }
        field
    }
}

impl RealMoonField<'_> {
    fn n_theta(&self) -> usize {
        self.field.nrows()
    }

    /// The rim outline R_rim / R at a bearing (radians), interpolated with a periodic cubic.
    #[inline]
    pub fn rim_at(&self, bearing: f64) -> f64 {
        periodic_at(self.rim, bearing)
    }

    /// The field (m) at a bearing (radians) and warped radius, interpolated bicubically (Catmull-Rom; periodic in bearing,
    /// with the edge values held in radius), so that it is smooth between the points of the field; zero beyond `rho_max`.
    #[inline]
    pub fn field_at(&self, bearing: f64, rho: f64) -> f64 {
        if rho.is_nan() || rho < 0.0 || rho > self.rho_max {
            return 0.0;
        }
        let n_rho = self.field.ncols() as i64;
        let y = rho / self.rho_max * (n_rho - 1) as f64;
        let j = (y.floor() as i64).min(n_rho - 2);
        let v = y - j as f64;
        let jdx = [-1, 0, 1, 2].map(|d| (j + d).clamp(0, n_rho - 1) as usize);
        let (idx, wt) = bearing_stencil(self.n_theta(), bearing);
        let wr = cubic_weights(v);
        let f = &self.field;
        let mut value = 0.0;
        for a in 0..4 {
            let row: f64 = (0..4).map(|b| wr[b] * f[[idx[a], jdx[b]]]).sum();
            value += wt[a] * row;
        }
        value
    }
}

/// The weights of the four points of a Catmull-Rom cubic for a position `t` (0 to 1) between the middle two. They sum to one,
/// and give the middle points exactly at `t` = 0 and 1.
#[inline]
fn cubic_weights(t: f64) -> [f64; 4] {
    let t2 = t * t;
    let t3 = t2 * t;
    [
        0.5 * (-t3 + 2.0 * t2 - t),
        0.5 * (3.0 * t3 - 5.0 * t2 + 2.0),
        0.5 * (-3.0 * t3 + 4.0 * t2 + t),
        0.5 * (t3 - t2),
    ]
}

/// Elevations of a realistic lunar crater relative to `reference_elevations` (see the module documentation).
///
/// # Arguments
///
/// * `radial_distances` - Distances from the crater center (m).
/// * `bearings` - Bearings from the crater center (radians, clockwise from north).
/// * `reference_elevations` - The surface the profile is drawn relative to (m).
/// * `crater` - The basic crater.
/// * `data` - The rim outline and field.
/// * `include_crater`, `include_ejecta` - Which parts of the profile to include. The field is shared between them in proportion
///   to their parts of the height of the basic profile (see the module documentation).
pub fn realmoon_profile(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    reference_elevations: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    data: &RealMoonField,
    include_crater: bool,
    include_ejecta: bool,
) -> ArrayResult {
    if bearings.len() != radial_distances.len()
        || reference_elevations.len() != radial_distances.len()
    {
        return Err(CratermakerError::DimensionMismatch(
            "radial_distances, bearings and reference_elevations must have the same length".into(),
        ));
    }
    if data.rim.len() != data.n_theta() || data.field.ncols() < 2 || data.n_theta() < 2 {
        return Err(CratermakerError::DimensionMismatch(
            "the rim outline must have one value per bearing of the field, and the field at least 2 x 2 values".into(),
        ));
    }
    let radius = crater.radius;
    // The warped radius of each point, and the distance at which the basic profile is evaluated (for a multiring basin, with
    // the warp of its ring scarp, see `scarp_warp`)
    let varying_scarp = crater.has_scarp()
        && !data.scarp_radius.is_empty()
        && data.scarp_radius.len() == data.scarp_height.len();
    let scarp_rho = crater.scarp_radius / radius;
    let rho: Vec<f64> = radial_distances
        .iter()
        .zip(bearings.iter())
        .map(|(&r, &b)| {
            let rho0 = r / (radius * data.rim_at(b));
            if varying_scarp {
                scarp_warp(rho0, b, scarp_rho, data.scarp_radius)
            } else {
                rho0
            }
        })
        .collect();
    let warped = Array1::from_iter(rho.iter().map(|&x| x * radius));
    // The central peak is built on the surface by the central peak model (see `central_peak`), not by the basic profile's
    // Gaussian peak. A ring scarp that varies around the basin is added below, so it is left out of the basic profile.
    let mut basic = *crater;
    basic.peak_height = 0.0;
    if varying_scarp {
        basic.scarp_height = 0.0;
    }
    // The parts of the basic profile at the warped radii, evaluated once and combined as needed
    let parts = basicmoon_parts(warped.view(), &basic);
    let zeros = Array1::<f64>::zeros(warped.len());
    let mut h = combine_profile(
        warped.view(),
        reference_elevations,
        &parts,
        include_crater,
        include_ejecta,
    )?;
    // The basic profile's height and its ejecta part, which set the ejecta's share of the field
    let (total, ejecta) = if include_crater && include_ejecta {
        (Array1::<f64>::zeros(0), Array1::<f64>::zeros(0)) // the whole field is included, so its split does not matter
    } else {
        (
            combine_profile(warped.view(), zeros.view(), &parts, true, true)?,
            combine_profile(warped.view(), zeros.view(), &parts, false, true)?,
        )
    };
    // Procedural short-wavelength extrapolation when the local mesh is finer than the polar H-field grid
    // (e.g., an 800 km basin viewed at 500 m resolution): domain-warp the polar H-field lookup below its
    // Nyquist wavelength so smooth bicubic floor-island outlines break into natural hummocky margins, and
    // add band-limited rocky fBm octaves down to `min_wavelength_rho`.
    let sampler = SubgridFieldSampler::new(crater, data);

    let eval_add = |i: usize| -> f64 {
        if !include_crater && !include_ejecta {
            return 0.0;
        }
        let field = sampler.sample(data, bearings[i], rho[i]);
        if include_crater && include_ejecta {
            return field;
        }
        // The change of the ejecta: its thickness becomes e (1 + D / h), or zero where that is negative
        let (t, e) = (total[i], ejecta[i]);
        let ejecta_change = if t > 0.0 && e > 0.0 {
            let share = (e / t).min(1.0);
            (e + share * field).max(0.0) - e
        } else {
            0.0
        };
        if include_ejecta {
            ejecta_change
        } else {
            field - ejecta_change
        }
    };
    if rho.len() < 4096 {
        for (i, v) in h.iter_mut().enumerate() {
            *v += eval_add(i);
        }
    } else {
        let add: Vec<f64> = (0..rho.len())
            .into_par_iter()
            .with_min_len(4096)
            .map(eval_add)
            .collect();
        h.iter_mut().zip(add.iter()).for_each(|(v, a)| *v += a);
    }
    // The ring scarp, as the rim of the peak-ring basin inside the multiring basin: its height varies with bearing, and its
    // radius through the warped radius (above). It is part of the crater.
    if varying_scarp && include_crater {
        h.iter_mut().enumerate().for_each(|(i, v)| {
            let mut local = *crater;
            local.scarp_height =
                crater.scarp_height * periodic_at(data.scarp_height, bearings[i]).max(0.0);
            *v += scarp_function(warped[i], &local);
        });
    }
    if include_crater && let Some(wall) = &data.wall {
        let scarp = if varying_scarp {
            Some(data.scarp_radius)
        } else {
            None
        };
        let base = combine_profile(warped.view(), zeros.view(), &parts, true, false)?;
        let delta = wall_delta(
            radial_distances,
            bearings,
            &basic,
            wall,
            &base,
            scarp,
            data.rim,
            data.n_theta(),
            data.min_wavelength_rho,
        )?;
        h.iter_mut().zip(delta.iter()).for_each(|(v, d)| *v += d);
    }
    Ok(h)
}

/// Evaluate both the crater elevation delta (`include_crater = true, include_ejecta = false`) and the
/// ejecta thickness delta (`include_crater = false, include_ejecta = true`) relative to zero reference
/// elevation in a single pass over `(radial_distances, bearings)`.
pub fn realmoon_crater_and_ejecta_deltas(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    data: &RealMoonField<'_>,
) -> Result<(Array1<f64>, Array1<f64>)> {
    if bearings.len() != radial_distances.len() {
        return Err(CratermakerError::DimensionMismatch(
            "radial_distances and bearings must have the same length".into(),
        ));
    }
    if data.rim.len() != data.n_theta() || data.field.ncols() < 2 || data.n_theta() < 2 {
        return Err(CratermakerError::DimensionMismatch(
            "the rim outline must have one value per bearing of the field, and the field at least 2 x 2 values".into(),
        ));
    }
    let n = radial_distances.len();
    if n == 0 {
        return Ok((Array1::zeros(0), Array1::zeros(0)));
    }
    let radius = crater.radius;
    let varying_scarp = crater.has_scarp()
        && !data.scarp_radius.is_empty()
        && data.scarp_radius.len() == data.scarp_height.len();
    let scarp_rho = crater.scarp_radius / radius;
    let rho: Vec<f64> = radial_distances
        .iter()
        .zip(bearings.iter())
        .map(|(&r, &b)| {
            let rho0 = r / (radius * data.rim_at(b));
            if varying_scarp {
                scarp_warp(rho0, b, scarp_rho, data.scarp_radius)
            } else {
                rho0
            }
        })
        .collect();
    let warped = Array1::from_iter(rho.iter().map(|&x| x * radius));
    let mut basic = *crater;
    basic.peak_height = 0.0;
    if varying_scarp {
        basic.scarp_height = 0.0;
    }
    let (parts_c, parts_e) = basicmoon_parts(warped.view(), &basic);
    let base_c = parts_c.mapv(|v| if v.is_nan() { 0.0 } else { v });
    let sampler = SubgridFieldSampler::new(crater, data);

    let mut crater_out = vec![0.0_f64; n];
    let mut ejecta_out = vec![0.0_f64; n];
    let eval_pair = |i: usize| -> (f64, f64) {
        let field = sampler.sample(data, bearings[i], rho[i]);
        let raw_t = parts_c[i] + parts_e[i];
        let t = if raw_t.is_nan() { 0.0 } else { raw_t };
        let e = if parts_e[i].is_nan() { 0.0 } else { parts_e[i] };
        let ejecta_change = if t > 0.0 && e > 0.0 {
            let share = (e / t).min(1.0);
            (e + share * field).max(0.0) - e
        } else {
            0.0
        };
        (base_c[i] + (field - ejecta_change), e + ejecta_change)
    };
    if n < 4096 {
        for i in 0..n {
            let (c, e) = eval_pair(i);
            crater_out[i] = c;
            ejecta_out[i] = e;
        }
    } else {
        crater_out
            .par_iter_mut()
            .zip(ejecta_out.par_iter_mut())
            .enumerate()
            .with_min_len(4096)
            .for_each(|(i, (c_dst, e_dst))| {
                let (c, e) = eval_pair(i);
                *c_dst = c;
                *e_dst = e;
            });
    }

    if varying_scarp {
        crater_out.iter_mut().enumerate().for_each(|(i, v)| {
            let mut local = *crater;
            local.scarp_height =
                crater.scarp_height * periodic_at(data.scarp_height, bearings[i]).max(0.0);
            *v += scarp_function(warped[i], &local);
        });
    }
    if let Some(wall) = &data.wall {
        let scarp = if varying_scarp {
            Some(data.scarp_radius)
        } else {
            None
        };
        let delta = wall_delta(
            radial_distances,
            bearings,
            &basic,
            wall,
            &base_c,
            scarp,
            data.rim,
            data.n_theta(),
            data.min_wavelength_rho,
        )?;
        crater_out
            .iter_mut()
            .zip(delta.iter())
            .for_each(|(v, d)| *v += d);
    }
    Ok((Array1::from_vec(crater_out), Array1::from_vec(ejecta_out)))
}

/// The change of the crater part of the profile made by the wall levels (see `WallLevels`): at each point, the terraced wall
/// (or, inside the lowest level, the basic profile following that level's outline, and outside the crest, the crest's fading
/// elevation offset) less the basic profile at the warped radius, plus the wall turbulence.
#[allow(clippy::too_many_arguments)]
fn wall_delta(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    basic: &BasicMoonCrater,
    wall: &WallLevels<'_>,
    base: &Array1<f64>,
    scarp_radius: Option<ArrayView1<'_, f64>>,
    rim: ArrayView1<'_, f64>,
    n_theta: usize,
    min_wavelength_rho: f64,
) -> ArrayResult {
    let n_levels = wall.nominal.len();
    let radius = basic.radius;
    if n_levels < 2 || wall.levels.shape() != [3, n_levels, n_theta] {
        return Err(CratermakerError::DimensionMismatch(
            "the wall levels must be 3 x n_levels x n_theta, with at least two levels".into(),
        ));
    }
    let n = radial_distances.len();
    let zeros = Array1::<f64>::zeros(n);
    // The basic crater part at the nominal radii of the levels (at the warped radius it is `base`)
    let knots_r = Array1::from_iter(wall.nominal.iter().map(|&x| x * radius));
    let knots = basicmoon_profile(
        knots_r.view(),
        Array1::<f64>::zeros(n_levels).view(),
        basic,
        true,
        false,
    )?;
    // At each point: the zone, the terrace parameters and the radius at which the basic profile is needed
    let scarp_rho = basic.scarp_radius / radius;
    let gens = if wall.turbulence > 0.0 {
        SimplexOctaves::<3>::build(WALL_TURBULENCE_OCTAVES as usize, wall.seed)
    } else {
        SimplexOctaves::<3>::empty()
    };
    let (t_mean, t_sd) = turbulence_moments();
    // Extend wall turbulence and terrace-outline wobble down to `min_wavelength_rho` when the mesh is much finer
    // than the fixed 4-octave turbulence (wavelength/8) and k <= 30 Fourier wobble (2*pi/30 ~ 0.21 R).
    let turb_min_base = wall.wavelength / (1u32 << (WALL_TURBULENCE_OCTAVES - 1)) as f64;
    let n_extra_turb = if wall.turbulence > 0.0
        && min_wavelength_rho > 0.0
        && min_wavelength_rho < turb_min_base
    {
        ((turb_min_base / min_wavelength_rho).log2().ceil() as usize).clamp(1, 6)
    } else {
        0
    };
    let extra_turb_gens = SimplexOctaves::<6>::build(n_extra_turb, wall.seed.wrapping_add(500));
    let extra_turb_wl0 = 0.5 * turb_min_base;
    let extra_turb_amp = WALL_TURBULENCE_PERSISTENCE.powi(WALL_TURBULENCE_OCTAVES as i32) / t_sd;

    let wobble_wl0 = 0.09_f64; // overlaps smoothly below k <= 30 Fourier wall wobble (~0.21 R)
    let n_wobble_oct = if min_wavelength_rho > 0.0 && min_wavelength_rho < 0.5 * wobble_wl0 {
        ((wobble_wl0 / (3.0 * min_wavelength_rho).max(0.003))
            .log2()
            .ceil() as usize)
            .clamp(1, 5)
    } else {
        0
    };
    let wobble_gens = SimplexOctaves::<5>::build(n_wobble_oct, wall.seed.wrapping_add(700));
    let wobble_amp = 0.008_f64;
    struct Point {
        query: f64,
        value: f64,
        kind: u8, // 0: no change, 1: terrace (lo, hi, ...; query: the smooth profile), 2: inside (query), 3: outside (query, value: offset)
        hi: f64,
        lo: f64,
        k_hi: f64,
        k_lo: f64,
        f_terrace: f64,
        strength: f64,
        turb: f64,
    }
    let eval_point = |i: usize| -> Point {
        let b = bearings[i];
        let x_raw = radial_distances[i] / radius;
        let (sb, cb) = b.sin_cos();
        // Short-wavelength radial domain warp of the wall/terrace arcs when the mesh is much finer
        // than the k <= 30 Fourier wobble, breaking up long smooth arcs into natural crenulations
        // without inverting level ordering.
        let x = if !wobble_gens.is_empty() && x_raw > 0.2 && x_raw < 1.35 {
            let fade =
                smootherstep((x_raw - 0.2) / 0.15) * (1.0 - smootherstep((x_raw - 1.15) / 0.20));
            let dr = wobble_amp
                * fade
                * wobble_gens.eval_signed(x_raw * sb / wobble_wl0, x_raw * cb / wobble_wl0, 0.5);
            (x_raw + dr).max(0.0)
        } else {
            x_raw
        };
        let stencil = bearing_stencil(n_theta, b);
        let mut lv_stack = [(0.0_f64, 0.0_f64, 0.0_f64); 16];
        let mut lv_heap: Vec<(f64, f64, f64)> = Vec::new();
        let lv: &mut [(f64, f64, f64)] = if n_levels <= lv_stack.len() {
            for (j, slot) in lv_stack.iter_mut().enumerate().take(n_levels) {
                *slot = (
                    apply_stencil(wall.levels.slice(s![0, j, ..]), &stencil),
                    apply_stencil(wall.levels.slice(s![1, j, ..]), &stencil).clamp(0.0, 1.0),
                    apply_stencil(wall.levels.slice(s![2, j, ..]), &stencil),
                );
            }
            &mut lv_stack[..n_levels]
        } else {
            lv_heap.reserve(n_levels);
            for j in 0..n_levels {
                lv_heap.push((
                    apply_stencil(wall.levels.slice(s![0, j, ..]), &stencil),
                    apply_stencil(wall.levels.slice(s![1, j, ..]), &stencil).clamp(0.0, 1.0),
                    apply_stencil(wall.levels.slice(s![2, j, ..]), &stencil),
                ));
            }
            &mut lv_heap[..]
        };
        lv.sort_unstable_by(|a, c| c.0.total_cmp(&a.0));
        let crest = lv[0].0;
        let lowest = lv[n_levels - 1].0;
        // The smooth rim outline (the basic profile `base` follows it)
        let smooth = apply_stencil(rim, &stencil);
        let mut p = Point {
            query: 0.0,
            value: 0.0,
            kind: 0,
            hi: 0.0,
            lo: 0.0,
            k_hi: 0.0,
            k_lo: 0.0,
            f_terrace: 0.0,
            strength: 0.0,
            turb: 0.0,
        };
        if x >= crest {
            // Outside the crest the profile follows the crest at the crest and blends to the smooth outline (see
            // OUTLINE_FADE), with the crest's elevation offset fading out (see WALL_FADE)
            if x < crest + (4.0 * OUTLINE_FADE).max(WALL_FADE) {
                let outline = smooth + (crest - smooth) * (-(x - crest) / OUTLINE_FADE).exp();
                p.kind = 3;
                p.query = x / outline * radius;
                if x < crest + WALL_FADE {
                    p.value = lv[0].2 * smoothstep(1.0 - (x - crest) / WALL_FADE);
                }
            }
            return p;
        }
        if wall.turbulence > 0.0 {
            let w = ((crest - x).min(x - lowest) / WALL_TURBULENCE_TAPER + 0.5).clamp(0.0, 1.0);
            if w > 0.0 {
                let raw = gens.eval_abs(
                    x * sb / wall.wavelength,
                    x * cb / wall.wavelength,
                    WALL_TURBULENCE_PERSISTENCE,
                );
                let mut turb = (raw - t_mean) / t_sd;
                if !extra_turb_gens.is_empty() {
                    turb += extra_turb_amp
                        * extra_turb_gens.eval_signed(
                            x * sb / extra_turb_wl0,
                            x * cb / extra_turb_wl0,
                            WALL_TURBULENCE_PERSISTENCE,
                        );
                }
                p.turb = wall.turbulence * w * turb;
            }
        }
        if x < lowest {
            // The basic profile follows the lowest level's outline at that level, blending inwards to the smooth outline
            // (see OUTLINE_FADE), and, in a multiring basin, the scarp's (fading smoothly to 1.0 at `nominal_lowest`
            // so there is no step seam across `x = lowest`).
            let nominal_lowest = wall.nominal[n_levels - 1];
            let outline = nominal_lowest * smooth
                + (lowest - nominal_lowest * smooth) * (-(lowest - x) / OUTLINE_FADE).exp();
            let mut rho_in = x * nominal_lowest / outline;
            if let Some(scarp) = scarp_radius {
                let fade_end = nominal_lowest.max(scarp_rho + 1e-4);
                rho_in = scarp_warp_to(rho_in, b, scarp_rho, fade_end, scarp);
            }
            p.kind = 2;
            p.query = rho_in * radius;
            return p;
        }
        let j = (0..n_levels - 1)
            .find(|&j| x < lv[j].0 && x >= lv[j + 1].0)
            .unwrap_or(n_levels - 2);
        let t = (x - lv[j + 1].0) / (lv[j].0 - lv[j + 1].0).max(1e-12);
        p.kind = 1;
        p.k_hi = knots[j];
        p.k_lo = knots[j + 1];
        p.hi = knots[j] + lv[j].2;
        p.lo = knots[j + 1]
            + if j + 1 == n_levels - 1 {
                0.0
            } else {
                lv[j + 1].2
            };
        p.f_terrace = terrace(t);
        p.strength = lv[j].1;
        p.query = (wall.nominal[j + 1] + t * (wall.nominal[j] - wall.nominal[j + 1])) * radius;
        p
    };
    let points: Vec<Point> = if n < 2048 {
        (0..n).map(eval_point).collect()
    } else {
        (0..n)
            .into_par_iter()
            .with_min_len(2048)
            .map(eval_point)
            .collect()
    };
    let queries = Array1::from_iter(points.iter().map(|p| p.query));
    let at_query = basicmoon_profile(queries.view(), zeros.view(), basic, true, false)?;
    Ok(Array1::from_iter(points.iter().enumerate().map(
        |(i, p)| match p.kind {
            1 => {
                let span = p.k_hi - p.k_lo;
                let smooth = if span.abs() > 0.0 {
                    (at_query[i] - p.k_lo) / span
                } else {
                    p.f_terrace
                };
                let f = p.strength * p.f_terrace + (1.0 - p.strength) * smooth;
                p.lo + (p.hi - p.lo) * f - base[i] + p.turb
            }
            2 => at_query[i] - base[i] + p.turb,
            3 => at_query[i] - base[i] + p.value,
            _ => 0.0,
        },
    )))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A crater without peak or scarp, with the given radius, floor elevation, floor radius, rim width and rim height.
    fn test_crater(
        radius: f64,
        floor_elevation: f64,
        floor_radius: f64,
        rim_width: f64,
        rim_height: f64,
    ) -> BasicMoonCrater {
        BasicMoonCrater {
            diameter: 2.0 * radius,
            radius,
            transient_radius: Some(radius / 1.19),
            floor_elevation,
            floor_radius,
            wall_curvature: 0.2,
            floor_blend: 0.5,
            rim_width,
            rim_height,
            frac_ejrim: 0.3,
            ejprofile: -3.0,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: false,
            peak_seed: 0,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        }
    }

    fn data(n_theta: usize, n_rho: usize, value: f64) -> (Array1<f64>, Array2<f64>) {
        (
            Array1::from_elem(n_theta, 1.0),
            Array2::from_elem((n_theta, n_rho), value),
        )
    }

    #[test]
    fn round_levels_without_scarps_or_offsets_give_the_basic_profile() {
        // With round levels at their nominal radii, no scarps, no offsets and no turbulence, the terraced wall is the basic profile
        let crater = test_crater(50e3, -3000.0, 30e3, 8e3, 1000.0);
        let n_theta = 16;
        let (rim, field) = data(n_theta, 11, 0.0);
        let nominal = Array1::from(vec![1.0, 0.9, 0.78, 0.65]);
        let mut levels = Array3::<f64>::zeros((3, 4, n_theta));
        for j in 0..4 {
            levels.slice_mut(s![0, j, ..]).fill(nominal[j]);
        }
        let empty: [f64; 0] = [];
        let with_wall = RealMoonField {
            rim: rim.view(),
            field: field.view(),
            rho_max: 2.0,
            scarp_radius: ArrayView1::from(&empty[..]),
            scarp_height: ArrayView1::from(&empty[..]),
            wall: Some(WallLevels {
                nominal: nominal.view(),
                levels: levels.view(),
                turbulence: 0.0,
                wavelength: 0.25,
                seed: 1,
            }),
            min_wavelength_rho: 0.0,
        };
        let r = Array1::linspace(0.0, 80e3, 161);
        let b = Array1::linspace(0.0, 6.0, 161);
        let z = Array1::zeros(161);
        let a = realmoon_profile(
            r.view(),
            b.view(),
            z.view(),
            &crater,
            &with_wall,
            true,
            true,
        )
        .unwrap();
        let e = basicmoon_profile(r.view(), z.view(), &crater, true, true).unwrap();
        for (x, y) in a.iter().zip(e.iter()) {
            assert!((x - y).abs() < 1e-6, "{x} != {y}");
        }
    }

    #[test]
    fn field_interpolation_is_periodic_and_zero_outside() {
        let (rim, mut field) = data(8, 5, 0.0);
        for i in 0..8 {
            field.row_mut(i).fill(i as f64);
        }
        let d = RealMoonField {
            rim: rim.view(),
            field: field.view(),
            rho_max: 2.0,
            scarp_radius: ArrayView1::from(&[] as &[f64]),
            scarp_height: ArrayView1::from(&[] as &[f64]),
            wall: None,
            min_wavelength_rho: 0.0,
        };
        // Bearing of grid point 0 is 22.5 degrees; halfway between the last (337.5) and first (22.5) bearings is 0 degrees
        assert!((d.field_at(22.5_f64.to_radians(), 1.0) - 0.0).abs() < 1e-12);
        assert!((d.field_at(0.0, 1.0) - 3.5).abs() < 1e-12);
        assert_eq!(d.field_at(0.3, 2.5), 0.0);
    }

    #[test]
    fn zero_field_and_round_rim_give_the_basic_profile() {
        let crater = test_crater(5e3, -1500.0, 1000.0, 1200.0, 400.0);
        let (rim, field) = data(16, 11, 0.0);
        let d = RealMoonField {
            rim: rim.view(),
            field: field.view(),
            rho_max: 2.0,
            scarp_radius: ArrayView1::from(&[] as &[f64]),
            scarp_height: ArrayView1::from(&[] as &[f64]),
            wall: None,
            min_wavelength_rho: 0.0,
        };
        let r = Array1::linspace(0.0, 20e3, 101);
        let b = Array1::linspace(0.0, 6.0, 101);
        let z = Array1::zeros(101);
        let a = realmoon_profile(r.view(), b.view(), z.view(), &crater, &d, true, true).unwrap();
        let e = basicmoon_profile(r.view(), z.view(), &crater, true, true).unwrap();
        for (x, y) in a.iter().zip(e.iter()) {
            assert!((x - y).abs() < 1e-9);
        }
    }

    #[test]
    fn realmoon_crater_and_ejecta_deltas_match_separate_profile_calls() {
        let mut crater = test_crater(350e3, -4500.0, 140e3, 25e3, 2200.0);
        crater.peak_height = 1200.0;
        crater.peak_width = 30e3;
        crater.peak_ring_radius = 150e3;
        crater.scarp_radius = 235e3;
        crater.scarp_height = 1100.0;
        crater.scarp_width = 25e3;

        let n_theta = 32;
        let n_rho = 41;
        let rim = Array1::from_shape_fn(n_theta, |i| 1.0 + 0.04 * (i as f64 * 0.4).sin());
        let field = Array2::from_shape_fn((n_theta, n_rho), |(i, j)| {
            180.0 * ((i as f64 * 0.35).cos() * (j as f64 * 0.25).sin())
        });
        let scarp_r = Array1::from_shape_fn(16, |i| 1.0 + 0.03 * (i as f64 * 0.5).cos());
        let scarp_h = Array1::from_shape_fn(16, |i| 0.8 + 0.3 * (i as f64 * 0.7).sin());
        let nominal = Array1::from(vec![1.0, 0.91, 0.82, 0.74]);
        let mut levels = Array3::<f64>::zeros((3, 4, n_theta));
        for j in 0..4 {
            for t in 0..n_theta {
                levels[[0, j, t]] = nominal[j] * (1.0 + 0.02 * ((t + j) as f64 * 0.3).sin());
                levels[[1, j, t]] = 0.6;
                levels[[2, j, t]] = 90.0 * ((t as f64 * 0.2) - j as f64).cos();
            }
        }

        let n_pts = 500;
        let r = Array1::linspace(0.0, 900e3, n_pts);
        let b = Array1::from_shape_fn(n_pts, |i| {
            (i as f64 * 0.173).rem_euclid(std::f64::consts::TAU)
        });
        let ref_elev = Array1::from_shape_fn(n_pts, |i| 350.0 * (i as f64 * 0.07).sin() - 120.0);
        let zeros = Array1::zeros(n_pts);

        for min_wl in [0.0, 0.008] {
            let d = RealMoonField {
                rim: rim.view(),
                field: field.view(),
                rho_max: 2.5,
                scarp_radius: scarp_r.view(),
                scarp_height: scarp_h.view(),
                wall: Some(WallLevels {
                    nominal: nominal.view(),
                    levels: levels.view(),
                    turbulence: 120.0,
                    wavelength: 0.25,
                    seed: 42,
                }),
                min_wavelength_rho: min_wl,
            };
            let (c_delta, e_delta) =
                realmoon_crater_and_ejecta_deltas(r.view(), b.view(), &crater, &d).unwrap();
            let expected_c = realmoon_profile(
                r.view(),
                b.view(),
                ref_elev.view(),
                &crater,
                &d,
                true,
                false,
            )
            .unwrap();
            let expected_e =
                realmoon_profile(r.view(), b.view(), zeros.view(), &crater, &d, false, true)
                    .unwrap();

            for i in 0..n_pts {
                let got_c = ref_elev[i] + c_delta[i];
                let tol_c = 1e-12 * (1.0 + expected_c[i].abs());
                let tol_e = 1e-12 * (1.0 + expected_e[i].abs());
                assert!(
                    (got_c - expected_c[i]).abs() < tol_c,
                    "crater mismatch at i={i}, min_wl={min_wl}: {got_c} vs {}",
                    expected_c[i]
                );
                assert!(
                    (e_delta[i] - expected_e[i]).abs() < tol_e,
                    "ejecta mismatch at i={i}, min_wl={min_wl}: {} vs {}",
                    e_delta[i],
                    expected_e[i]
                );
            }
        }
    }
}
