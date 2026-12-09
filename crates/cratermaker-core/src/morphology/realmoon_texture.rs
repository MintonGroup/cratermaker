//! The texture of a realmoon crater's field: the steps that finish the field drawn from the H-field model.
//!
//! The field is given on a polar grid: `n_theta` bearings (i + 1/2) 360 / n_theta degrees clockwise from north, by the warped
//! radii `rho` (in rim radii, evenly spaced from 0), in units of the crater's relief. In order:
//!
//! 1. Its texture (azimuthal wavenumbers k >= `kmin`) is replaced by an isotropic Gaussian random field in the plane of the
//!    crater with the same rms at each rho, so that its features do not narrow towards the center and line up as spokes
//!    ([`isotropic_texture`]). Where `floor_blend` is given (craters with wall levels), the floor's texture is drawn as that of
//!    a crater without wall levels (from `texture_kmin`, with the floor's spectral slope) and blended in with that weight.
//! 2. Beyond the rim it blends (weight `ejecta_blend` at each rho) into the texture of the proximal ejecta: an isotropic field
//!    with rms `ejecta_rms` at each rho. Where the weight is 1, the field is the ejecta texture alone (step 1 is skipped there).
//! 3. Its texture is made patchy by a turbulence envelope, exp(`envelope_sigma` g), g the turbulence of the wall levels in the
//!    plane of the crater, normalized at each rho to a mean square of 1 ([`texture_envelope`]).
//! 4. Its floor (rho < `floor_rho`) is made flat (its texture removed, fading out over the outer `noise_fade` of the floor) with
//!    islands of roughness standing up from it: the magnitude of fine isotropic noise, where a smoother isotropic noise exceeds
//!    a threshold, with rms `floor_amplitude` over the floor ([`floor_roughness`]).
//!
//! The isotropic fields are drawn on a square grid in the plane (in rim radii, at the field's azimuthal spacing at the rim) with
//! a 2-D power spectrum ~ kappa^-(slope + 1) above kappa_min (cycles per rim radius), and sampled bilinearly at the polar grid
//! points. All random draws come from one generator seeded by `seed`.

use crate::fft::{irfft_unnormalized, lowpass_periodic, plan, plan_c2r, plan_r2c};
use crate::morphology::basicmoon::{BasicMoonCrater, basicmoon_profile};
use crate::morphology::realmoon::{
    DrawnWallLevels, FLOOR_FIELD_FADE, KMAX_RIM, WALL_FIELD_KMIN, WALL_TURBULENCE_OCTAVES,
    draw_wall_levels, raw_turbulence, turbulence_moments,
};
use crate::morphology::{cosine_step, standard_normal};
use crate::rng::{SimRng, integer as rng_integer, new_rng, standard_normal as rng_standard_normal};
use crate::{CratermakerError, Result};
use ndarray::prelude::*;
use noise::SuperSimplex;
use rand::prelude::*;
use rand_chacha::ChaCha8Rng;
use rustfft::num_complex::Complex;
use std::collections::HashMap;
use std::f64::consts::{PI, TAU};

/// Polar azimuthal resolution of the fresh lunar crater H-field model.
pub const HFIELD_N_THETA: usize = 720;
/// Maximum warped radius (`r / R_rim`) covered directly by the H-field EOF model.
pub const HFIELD_RHO_MAX: f64 = 2.0;
/// Warped radial grid spacing (`r / R_rim`) of the H-field EOF model.
pub const HFIELD_DRHO: f64 = 0.005;
/// Maximum azimuthal wavenumber drawn from the H-field EOF model.
pub const HFIELD_KMAX: usize = HFIELD_N_THETA / 2 - 1;
/// Maximum azimuthal wavenumber retained in the smooth crater rim outline.
pub const HFIELD_KMAX_RIM: usize = KMAX_RIM;
/// Number of azimuthal bearings used for multiring basin ring-scarp outlines.
pub const HFIELD_N_SCARP: usize = 72;
pub use crate::morphology::realmoon::{BASIN_SCALE_MAX_DIAMETER, RIM_LOBE_SIGMA_LN};
/// 1-D spectral slope of isotropic floor texture on complex/basin floors.
pub const FLOOR_SPECTRAL_SLOPE: f64 = 2.0;
/// Reference diameter (m) for complex-crater floor roughness scaling.
pub const FLOOR_NOISE_REFERENCE_DIAMETER: f64 = 50e3;
/// Diameter cap (m) for complex-crater floor roughness scaling.
pub const FLOOR_NOISE_MAX_DIAMETER: f64 = 140e3;
/// Per-crater log-normal scatter of floor island roughness amplitude.
pub const FLOOR_NOISE_SCATTER: f64 = 0.3;
/// Largest wavelength (rim radii) of fine floor-island roughness.
pub const FLOOR_NOISE_WAVELENGTH: f64 = 0.3;
/// 1-D spectral slope of fine floor-island roughness.
pub const FLOOR_NOISE_SLOPE: f64 = 3.0;
/// Outer fraction of floor radius over which floor flattening and islands fade out.
pub const FLOOR_NOISE_FADE: f64 = 0.3;
/// 1-D spectral slope of wall and rim isotropic texture.
pub const TEXTURE_SPECTRAL_SLOPE: f64 = 3.0;
/// Minimum azimuthal wavenumber treated as isotropic texture on non-wall craters.
pub const TEXTURE_KMIN: usize = 8;
/// Cosine blend interval in warped radius `(rho_start, rho_end)` into proximal ejecta texture.
pub const EJECTA_BLEND: (f64, f64) = (1.0, 1.3);
/// 1-D spectral slope of proximal ejecta texture.
pub const EJECTA_SPECTRAL_SLOPE: f64 = 2.5;
/// Largest wavelength (rim radii) of proximal ejecta texture.
pub const EJECTA_TEXTURE_MAX_WAVELENGTH: f64 = 2.0;
/// Fractional ejecta thickness threshold (relative to `rho = 1.8`) where ejecta texture reaches zero.
pub const EJECTA_TEXTURE_FADE: f64 = 0.02;
/// Hard outer cap (rim radii) on extended ejecta texture grids.
pub const EJECTA_TEXTURE_MAX_RHO: f64 = 10.0;
/// Warped radial nodes for turbulence-envelope strength `sigma(rho)`.
pub const TEXTURE_ENVELOPE_NODES: [f64; 7] = [0.0, 0.5, 0.55, 0.9, 1.1, 1.5, 2.0];
/// Turbulence-envelope log-standard-deviation `sigma(rho)` at [`TEXTURE_ENVELOPE_NODES`].
pub const TEXTURE_ENVELOPE_SIGMA: [f64; 7] = [0.36, 0.36, 0.30, 0.30, 0.27, 0.50, 0.50];
/// Largest wavelength (rim radii) of the planar turbulence envelope.
pub const TEXTURE_ENVELOPE_WAVELENGTH: f64 = 2.1;
/// ChaCha8 stream index used for per-crater main H-field/wall/texture draws when `hfield_seed` is provided.
pub const HFIELD_MAIN_STREAM: u64 = 0;
/// ChaCha8 stream index used for per-crater multiring scarp outline draws when `hfield_seed` is provided.
pub const HFIELD_SCARP_STREAM: u64 = 1;

/// The radius (rim radii) out to which the ejecta texture is drawn at the field's azimuthal spacing at the rim, and the range
/// over which it blends into the coarser texture beyond (see `ejecta_plane`).
const EJECTA_NEAR_RHO: f64 = 2.2;
const EJECTA_FAR_BLEND: (f64, f64) = (1.9, 2.2);
/// The points per wavelength of the grid the envelope's turbulence is evaluated on (see `texture_envelope`).
const ENVELOPE_POINTS_PER_WAVELENGTH: f64 = 20.0;

/// Scalar texture parameters shared across [`TextureSpec`], [`TextureFinishJob`], and [`HfieldDrawJob`].
#[derive(Clone, Copy, Debug)]
pub struct TextureParams {
    /// The lowest azimuthal wavenumber of the field's texture.
    pub kmin: usize,
    /// The lowest azimuthal wavenumber of the texture of a crater without wall levels (and of the floor's).
    pub texture_kmin: usize,
    /// The spectral slope of the isotropic texture.
    pub texture_slope: f64,
    /// The spectral slope of the floor's texture.
    pub floor_slope: f64,
    /// The lowest wavenumber (cycles per rim radius) and the spectral slope of the ejecta texture.
    pub ejecta_kappa_min: f64,
    pub ejecta_slope: f64,
    /// The largest wavelength of the envelope's turbulence (rim radii).
    pub envelope_wavelength: f64,
    /// The radius of the floor (rim radii) and the rms of its islands of roughness (units of the relief).
    pub floor_rho: f64,
    pub floor_amplitude: f64,
    /// The lowest wavenumber (cycles per rim radius) and the spectral slope of the island noise, its threshold and the rise
    /// above it to full strength (standard deviations).
    pub island_kappa_min: f64,
    pub island_slope: f64,
    pub island_threshold: f64,
    pub island_edge: f64,
    /// The lowest wavenumber (cycles per rim radius) and the spectral slope of the islands' fine noise.
    pub noise_kappa_min: f64,
    pub noise_slope: f64,
    /// The fraction of the floor radius over which the floor's flattening and islands fade out at its edge.
    pub noise_fade: f64,
}

/// The parameters of the texture (see the module documentation).
pub struct TextureSpec<'a> {
    /// Scalar spectral, envelope, and floor-island parameters.
    pub params: TextureParams,
    /// The weight of the floor's own texture at each rho (craters with wall levels), or None.
    pub floor_blend: Option<ArrayView1<'a, f64>>,
    /// The weight of the ejecta texture at each rho.
    pub ejecta_blend: ArrayView1<'a, f64>,
    /// The rms of the ejecta texture at each rho.
    pub ejecta_rms: ArrayView1<'a, f64>,
    /// The strength of the turbulence envelope at each rho.
    pub envelope_sigma: ArrayView1<'a, f64>,
}

/// Finish the texture of a drawn field (n_theta x n_rho; see the module documentation).
pub fn finish_texture(
    x: ArrayView2<'_, f64>,
    rho: ArrayView1<'_, f64>,
    spec: &TextureSpec<'_>,
    seed: u64,
) -> Array2<f64> {
    let (n_theta, n_rho) = x.dim();
    if n_theta == 0 || n_rho == 0 {
        return x.to_owned();
    }
    let p = &spec.params;
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    // 1. The isotropic texture (and the floor's own, for craters with wall levels), out to where the ejecta texture replaces it
    let inner = spec
        .ejecta_blend
        .iter()
        .position(|&w| w >= 1.0)
        .map_or(n_rho, |j| j + 1);
    let (x_in, rho_in) = (x.slice(s![.., ..inner]), rho.slice(s![..inner]));
    let mut field = Array2::<f64>::zeros((n_theta, n_rho));
    field.slice_mut(s![.., ..inner]).assign(&isotropic_texture(
        &mut rng,
        x_in,
        rho_in,
        p.kmin,
        p.texture_slope,
    ));
    let mut envelope_kmin = p.kmin;
    if let Some(blend) = spec.floor_blend
        && blend.iter().any(|&w| w > 0.0)
    {
        let floor = isotropic_texture(&mut rng, x_in, rho_in, p.texture_kmin, p.floor_slope);
        for j in 0..inner {
            let w = blend[j];
            for i in 0..n_theta {
                field[[i, j]] = w * floor[[i, j]] + (1.0 - w) * field[[i, j]];
            }
        }
        envelope_kmin = p.texture_kmin;
    }
    // 2. The ejecta texture
    let has_ejecta = (0..n_rho).any(|j| spec.ejecta_blend[j] > 0.0 && spec.ejecta_rms[j] > 0.0);
    if has_ejecta {
        let ejecta = ejecta_plane(&mut rng, n_theta, rho, p.ejecta_kappa_min, p.ejecta_slope);
        for j in 0..n_rho {
            let (w, rms) = (spec.ejecta_blend[j], spec.ejecta_rms[j]);
            for i in 0..n_theta {
                field[[i, j]] = (1.0 - w) * field[[i, j]] + w * rms * ejecta[[i, j]];
            }
        }
    } else if spec.ejecta_blend.iter().any(|&w| w > 0.0) {
        for j in 0..n_rho {
            let w = spec.ejecta_blend[j];
            if w > 0.0 {
                let keep = 1.0 - w;
                for i in 0..n_theta {
                    field[[i, j]] *= keep;
                }
            }
        }
    }
    // 3. The turbulence envelope
    texture_envelope(
        &mut rng,
        &mut field,
        rho,
        envelope_kmin,
        spec.envelope_sigma,
        p.envelope_wavelength,
    );
    // 4. The floor
    floor_roughness(&mut rng, &mut field, rho, p);
    field
}

#[derive(Default)]
struct TextureWorkspace {
    col_t: Vec<f64>,
    spec: Vec<Complex<f64>>,
    by_iy: Vec<Complex<f64>>,
    scratch: Vec<Complex<f64>>,
    grid_values: Vec<f64>,
}

thread_local! {
    static TEXTURE_WORK: std::cell::RefCell<TextureWorkspace> =
        std::cell::RefCell::new(TextureWorkspace::default());
}

/// Sample an `n x n` planar grid of spacing `h` bilinearly onto `(n_theta, rho.len())` polar coordinates.
fn sample_plane_slice(
    values: &[f64],
    n: usize,
    h: f64,
    n_theta: usize,
    rho: ArrayView1<'_, f64>,
) -> Array2<f64> {
    let centre = (n as f64 - 1.0) / 2.0;
    let wrap = |v: f64| -> usize { (v as i64).rem_euclid(n as i64) as usize };
    let v = |ix: usize, iy: usize| values[iy * n + ix];
    let mut out = Array2::<f64>::zeros((n_theta, rho.len()));
    for i in 0..n_theta {
        let (s, c) = ((i as f64 + 0.5) * TAU / n_theta as f64).sin_cos();
        for (j, &r) in rho.iter().enumerate() {
            let (px, py) = (r * s / h + centre, r * c / h + centre);
            let (x0, y0) = (px.floor(), py.floor());
            let (fx, fy) = (px - x0, py - y0);
            let (a0, a1, b0, b1) = (wrap(x0), wrap(x0 + 1.0), wrap(y0), wrap(y0 + 1.0));
            out[[i, j]] = (1.0 - fx) * ((1.0 - fy) * v(a0, b0) + fy * v(a0, b1))
                + fx * ((1.0 - fy) * v(a1, b0) + fy * v(a1, b1));
        }
    }
    out
}

/// The part of the field at azimuthal wavenumbers |k| < kmin (its broad structure), column by column.
///
/// Transposes `(n_theta, n_rho)` into thread-local contiguous `(n_rho, n_theta)` buffers and reuses cached
/// `RealFftPlanner` plans and `Complex<f64>` scratch slices across all columns without per-row allocations.
pub(crate) fn broad_part(x: ArrayView2<'_, f64>, kmin: usize) -> Array2<f64> {
    let (n_theta, n_rho) = x.dim();
    if kmin == 0 || n_theta == 0 || n_rho == 0 {
        return Array2::<f64>::zeros((n_theta, n_rho));
    }
    if n_theta / 2 < kmin {
        return x.to_owned();
    }
    let r2c = plan_r2c(n_theta);
    let c2r = plan_c2r(n_theta);
    let n_spec = n_theta / 2 + 1;
    let r2c_scratch = r2c.get_scratch_len();
    let c2r_scratch = c2r.get_scratch_len();
    let need_scratch = r2c_scratch.max(c2r_scratch);
    let scale = 1.0 / n_theta as f64;
    let total = n_rho * n_theta;
    let mut out = Array2::<f64>::zeros((n_theta, n_rho));

    TEXTURE_WORK.with(|cell| {
        let mut w = cell.borrow_mut();
        let TextureWorkspace {
            col_t,
            spec,
            scratch,
            ..
        } = &mut *w;
        if col_t.len() < total {
            col_t.resize(total, 0.0);
        }
        if spec.len() < n_spec {
            spec.resize(n_spec, Complex::new(0.0, 0.0));
        }
        if scratch.len() < need_scratch {
            scratch.resize(need_scratch, Complex::new(0.0, 0.0));
        }

        if let Some(x_slice) = x.as_slice() {
            transpose_2d(x_slice, &mut col_t[..total], n_theta, n_rho);
        } else {
            const BLOCK: usize = 32;
            let mut r0 = 0;
            while r0 < n_theta {
                let r_end = (r0 + BLOCK).min(n_theta);
                let mut c0 = 0;
                while c0 < n_rho {
                    let c_end = (c0 + BLOCK).min(n_rho);
                    for r in r0..r_end {
                        for c in c0..c_end {
                            col_t[c * n_theta + r] = x[[r, c]];
                        }
                    }
                    c0 += BLOCK;
                }
                r0 += BLOCK;
            }
        }

        for j in 0..n_rho {
            let row = &mut col_t[j * n_theta..(j + 1) * n_theta];
            if row.iter().all(|&v| v == 0.0) {
                continue;
            }
            r2c.process_with_scratch(row, &mut spec[..n_spec], &mut scratch[..r2c_scratch])
                .expect("r2c buffer lengths validated");
            spec[kmin..n_spec].fill(Complex::new(0.0, 0.0));
            spec[0].im = 0.0;
            c2r.process_with_scratch(&mut spec[..n_spec], row, &mut scratch[..c2r_scratch])
                .expect("c2r buffer lengths validated");
            for v in row.iter_mut() {
                *v *= scale;
            }
        }

        transpose_2d(
            &col_t[..total],
            out.as_slice_mut().expect("fresh Array2 is contiguous"),
            n_rho,
            n_theta,
        );
    });
    out
}

/// Signed discrete frequency index (`0, 1, ..., n/2 - 1, -n/2, ..., -1`).
#[inline]
fn freq(i: usize, n: usize) -> f64 {
    if i < n.div_ceil(2) {
        i as f64
    } else {
        i as f64 - n as f64
    }
}

/// Cache-blocked out-of-place 2-D row-major transpose of an `nrows x ncols` slice into a `ncols x nrows` slice.
fn transpose_2d<T: Copy>(src: &[T], dst: &mut [T], nrows: usize, ncols: usize) {
    assert_eq!(src.len(), nrows * ncols);
    assert_eq!(dst.len(), nrows * ncols);
    const BLOCK: usize = 32;
    let mut r0 = 0;
    while r0 < nrows {
        let r_end = (r0 + BLOCK).min(nrows);
        let mut c0 = 0;
        while c0 < ncols {
            let c_end = (c0 + BLOCK).min(ncols);
            for r in r0..r_end {
                let src_row = &src[r * ncols..r * ncols + c_end];
                for (c, &val) in src_row.iter().enumerate().skip(c0) {
                    dst[c * nrows + r] = val;
                }
            }
            c0 += BLOCK;
        }
        r0 += BLOCK;
    }
}

/// A square grid of values in the plane of the crater: n x n points with spacing h (rim radii), centered on the crater, the
/// value at the point (ix, iy) (x east, y north) at `values[iy * n + ix]`.
struct PlaneGrid {
    values: Vec<f64>,
    n: usize,
    h: f64,
}

impl PlaneGrid {
    /// The power-of-two size of a grid of spacing h that holds the disk of radius rho_max with a point to spare.
    fn size_for(rho_max: f64, h: f64) -> usize {
        ((2.0 * rho_max / h + 2.0).log2().ceil().exp2() as usize).max(2)
    }

    /// Synthesize an isotropic Gaussian random field on an `n x n` planar grid of spacing `h` with 2-D power
    /// spectrum `~ kappa^-(slope + 1)` for `kappa >= kappa_min` and sample it bilinearly onto `(n_theta, rho.len())`,
    /// reusing thread-local FFT and grid buffers to avoid multi-MB per-call heap allocations.
    fn gaussian_sample(
        rng: &mut ChaCha8Rng,
        n: usize,
        h: f64,
        kappa_min: f64,
        slope: f64,
        n_theta: usize,
        rho: ArrayView1<'_, f64>,
    ) -> Array2<f64> {
        let n_half = n / 2 + 1;
        let exponent = -(slope + 1.0) / 2.0;
        let inv_nh = 1.0 / (n as f64 * h);
        let sqrt2 = std::f64::consts::SQRT_2;

        let col_plan = plan(n, true);
        let c2r = plan_c2r(n);
        let col_scratch = col_plan.get_inplace_scratch_len();
        let c2r_scratch = c2r.get_scratch_len();
        let need_scratch = col_scratch.max(c2r_scratch);
        let spec_len = n_half * n;
        let val_len = n * n;

        TEXTURE_WORK.with(|cell| {
            let mut w = cell.borrow_mut();
            let TextureWorkspace {
                spec,
                by_iy,
                scratch,
                grid_values,
                ..
            } = &mut *w;
            if spec.len() < spec_len {
                spec.resize(spec_len, Complex::new(0.0, 0.0));
            }
            spec[..spec_len].fill(Complex::new(0.0, 0.0));
            if by_iy.len() < spec_len {
                by_iy.resize(spec_len, Complex::new(0.0, 0.0));
            }
            if scratch.len() < need_scratch {
                scratch.resize(need_scratch, Complex::new(0.0, 0.0));
            }
            if grid_values.len() < val_len {
                grid_values.resize(val_len, 0.0);
            }

            // Build half-spectrum `spec[kx * n + ky]` of shape `(n_half, n)` with Hermitian symmetry on `kx = 0` and `kx = n/2`
            for a in 0..n_half {
                let kx = a as f64 * inv_nh;
                let row = &mut spec[a * n..(a + 1) * n];
                let self_conj_row = a == 0 || (n.is_multiple_of(2) && a == n / 2);
                if self_conj_row {
                    for b in 0..=n / 2 {
                        let ky = freq(b, n) * inv_nh;
                        let kappa = kx.hypot(ky);
                        if kappa >= kappa_min && kappa > 0.0 {
                            let amp = kappa.powf(exponent);
                            let self_conj_mode = b == 0 || (n.is_multiple_of(2) && b == n / 2);
                            if self_conj_mode {
                                row[b] = Complex::new(amp * sqrt2 * standard_normal(rng), 0.0);
                            } else {
                                let c = Complex::new(
                                    amp * standard_normal(rng),
                                    amp * standard_normal(rng),
                                );
                                row[b] = c;
                                row[n - b] = c.conj();
                            }
                        }
                    }
                } else {
                    for (b, slot) in row.iter_mut().enumerate() {
                        let ky = freq(b, n) * inv_nh;
                        let kappa = kx.hypot(ky);
                        if kappa >= kappa_min && kappa > 0.0 {
                            let amp = kappa.powf(exponent);
                            *slot = Complex::new(
                                amp * standard_normal(rng),
                                amp * standard_normal(rng),
                            );
                        }
                    }
                }
            }

            // 1. Complex inverse FFT along `ky -> iy` on each of the `n_half` rows of length `n`
            for row in spec[..spec_len].chunks_exact_mut(n) {
                col_plan.process_with_scratch(row, &mut scratch[..col_scratch]);
            }

            // 2. Cache-blocked transpose `(n_half, n)` -> `(n, n_half)` (`by_iy[iy * n_half + kx]`)
            transpose_2d(&spec[..spec_len], &mut by_iy[..spec_len], n_half, n);

            // 3. Real inverse FFT (`c2r`) along `kx -> ix` on each of the `n` rows into `grid_values[iy * n + ix]`
            for (in_row, out_row) in by_iy[..spec_len]
                .chunks_exact_mut(n_half)
                .zip(grid_values[..val_len].chunks_exact_mut(n))
            {
                in_row[0].im = 0.0;
                if n.is_multiple_of(2) {
                    in_row[n / 2].im = 0.0;
                }
                c2r.process_with_scratch(in_row, out_row, &mut scratch[..c2r_scratch])
                    .expect("c2r buffer lengths and Hermitian endpoints validated");
            }

            sample_plane_slice(&grid_values[..val_len], n, h, n_theta, rho)
        })
    }

    /// The grid's values sampled bilinearly at the polar grid points (n_theta bearings (i + 1/2) 360 / n_theta degrees
    /// clockwise from north, x the radii rho).
    fn sample(&self, n_theta: usize, rho: ArrayView1<'_, f64>) -> Array2<f64> {
        sample_plane_slice(&self.values, self.n, self.h, n_theta, rho)
    }
}

/// An isotropic Gaussian random field in the plane of the crater, drawn at the field's azimuthal spacing at the rim and
/// sampled at the polar grid points (n_theta bearings x the radii rho), with its arbitrary scale (see the module
/// documentation).
fn plane_field(
    rng: &mut ChaCha8Rng,
    n_theta: usize,
    rho: ArrayView1<'_, f64>,
    kappa_min: f64,
    slope: f64,
) -> Array2<f64> {
    let h = TAU / n_theta as f64;
    let rho_max = rho.iter().cloned().fold(0.0, f64::max);
    PlaneGrid::gaussian_sample(
        rng,
        PlaneGrid::size_for(rho_max, h),
        h,
        kappa_min,
        slope,
        n_theta,
        rho,
    )
}

/// Remove the mean of each column (circle) and scale it to unit rms (0 where it does not vary).
fn normalize_rings(x: &mut Array2<f64>) {
    let moments = column_moments(x);
    for (j, mut col) in x.columns_mut().into_iter().enumerate() {
        let (mean, sd) = moments[j];
        col.mapv_inplace(|v| if sd > 0.0 { (v - mean) / sd } else { 0.0 });
    }
}

/// The mean and standard deviation of each column.
fn column_moments(x: &Array2<f64>) -> Vec<(f64, f64)> {
    let n = x.nrows() as f64;
    x.columns()
        .into_iter()
        .map(|c| {
            let mean = c.sum() / n;
            let var = c.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
            (mean, var.sqrt())
        })
        .collect()
}

/// The isotropic field of `plane_field` with its mean around each circle removed and scaled to unit rms on each circle (0
/// where it does not vary).
fn isotropic_plane(
    rng: &mut ChaCha8Rng,
    n_theta: usize,
    rho: ArrayView1<'_, f64>,
    kappa_min: f64,
    slope: f64,
) -> Array2<f64> {
    let mut sampled = plane_field(rng, n_theta, rho, kappa_min, slope);
    normalize_rings(&mut sampled);
    sampled
}

/// The isotropic field of the ejecta texture (as `isotropic_plane`). Out to EJECTA_NEAR_RHO it is drawn at the field's
/// azimuthal spacing at the rim; beyond, where the polar grid is coarser, on a plane of the same size spanning the whole field
/// (coarser in proportion), blended in over EJECTA_FAR_BLEND and normalized on each circle again.
fn ejecta_plane(
    rng: &mut ChaCha8Rng,
    n_theta: usize,
    rho: ArrayView1<'_, f64>,
    kappa_min: f64,
    slope: f64,
) -> Array2<f64> {
    let rho_max = rho.iter().cloned().fold(0.0, f64::max);
    if rho_max <= EJECTA_NEAR_RHO {
        return isotropic_plane(rng, n_theta, rho, kappa_min, slope);
    }
    let n_near = rho.iter().take_while(|&&r| r <= EJECTA_NEAR_RHO).count();
    let near = plane_field(rng, n_theta, rho.slice(s![..n_near]), kappa_min, slope);
    let h = TAU / n_theta as f64;
    let h_far = h * rho_max / EJECTA_NEAR_RHO;
    let mut out = PlaneGrid::gaussian_sample(
        rng,
        PlaneGrid::size_for(rho_max, h_far),
        h_far,
        kappa_min,
        slope,
        n_theta,
        rho,
    );
    let mut near = near;
    normalize_rings(&mut near);
    normalize_rings(&mut out);
    for j in 0..n_near {
        let w = cosine_step(rho[j], EJECTA_FAR_BLEND.0, EJECTA_FAR_BLEND.1);
        for i in 0..n_theta {
            out[[i, j]] = (1.0 - w) * near[[i, j]] + w * out[[i, j]];
        }
    }
    normalize_rings(&mut out);
    out
}

/// The field with its texture (k >= kmin) replaced by an isotropic one with the same rms at each rho; its broad structure is
/// kept.
pub fn isotropic_texture(
    rng: &mut ChaCha8Rng,
    x: ArrayView2<'_, f64>,
    rho: ArrayView1<'_, f64>,
    kmin: usize,
    slope: f64,
) -> Array2<f64> {
    let (n_theta, _) = x.dim();
    if kmin > n_theta / 2 {
        return x.to_owned();
    }
    let low = broad_part(x, kmin);
    let texture = &x - &low;
    let target = column_moments(&texture);
    if target.iter().all(|&(_, sd)| sd <= 0.0) {
        return low;
    }
    let sampled = isotropic_plane(rng, n_theta, rho, kmin as f64 / TAU, slope);
    let mut out = low;
    for (j, mut col) in out.columns_mut().into_iter().enumerate() {
        let sd = target[j].1;
        col.zip_mut_with(&sampled.column(j), |o, s| *o += s * sd);
    }
    out
}

/// Modulate the texture (k >= kmin) of the field by exp(sigma(rho) g), normalized at each rho to a mean square of 1; the broad
/// structure is kept. g is the turbulence of the wall levels (realmoon.rs: `raw_turbulence`, `WALL_TURBULENCE_OCTAVES` octaves
/// of |simplex noise|, standardized by `turbulence_moments`) in the plane of the crater, with largest wavelength `wavelength`
/// rim radii.
fn texture_envelope(
    rng: &mut ChaCha8Rng,
    field: &mut Array2<f64>,
    rho: ArrayView1<'_, f64>,
    kmin: usize,
    sigma: ArrayView1<'_, f64>,
    wavelength: f64,
) {
    let (n_theta, n_rho) = field.dim();
    if kmin > n_theta / 2 || sigma.iter().all(|&s| s == 0.0) {
        return;
    }
    let low = broad_part(field.view(), kmin);
    let seed: u32 = rng.random();
    let gens: [SuperSimplex; WALL_TURBULENCE_OCTAVES as usize] =
        std::array::from_fn(|o| SuperSimplex::new(seed.wrapping_add(o as u32)));
    let (t_mean, t_sd) = turbulence_moments();
    let turbulence =
        |x: f64, y: f64| (raw_turbulence(&gens, x / wavelength, y / wavelength) - t_mean) / t_sd;
    // The turbulence varies on scales of no less than a quarter of its wavelength (its finest octave): it is evaluated on a
    // square grid ENVELOPE_POINTS_PER_WAVELENGTH points per wavelength, and sampled bilinearly, where that grid is smaller than
    // the polar grid (as it is far out, where the polar grid is fine radially but its turbulence varies slowly)
    let rho_max = rho.iter().cloned().fold(0.0, f64::max);
    let spacing = wavelength / ENVELOPE_POINTS_PER_WAVELENGTH;
    let n_grid = (2.0 * rho_max / spacing).ceil() as usize + 3;
    let g = if n_grid * n_grid < n_theta * n_rho {
        let centre = (n_grid as f64 - 1.0) / 2.0;
        let values = (0..n_grid * n_grid)
            .map(|k| {
                turbulence(
                    (((k % n_grid) as f64) - centre) * spacing,
                    (((k / n_grid) as f64) - centre) * spacing,
                )
            })
            .collect();
        PlaneGrid {
            values,
            n: n_grid,
            h: spacing,
        }
        .sample(n_theta, rho)
    } else {
        Array2::from_shape_fn((n_theta, n_rho), |(i, j)| {
            let (s, c) = ((i as f64 + 0.5) * TAU / n_theta as f64).sin_cos();
            turbulence(rho[j] * s, rho[j] * c)
        })
    };
    let mut env = vec![0.0_f64; n_theta];
    for j in 0..n_rho {
        if sigma[j] == 0.0 {
            continue;
        }
        for i in 0..n_theta {
            env[i] = (sigma[j] * g[[i, j]]).exp();
        }
        let norm = (env.iter().map(|e| e * e).sum::<f64>() / n_theta as f64).sqrt();
        for i in 0..n_theta {
            let texture = field[[i, j]] - low[[i, j]];
            field[[i, j]] = low[[i, j]] + texture * env[i] / norm;
        }
    }
}

/// The floor (rho < floor_rho) made flat, with islands of roughness standing up from it (see the module documentation).
fn floor_roughness(
    rng: &mut ChaCha8Rng,
    field: &mut Array2<f64>,
    rho: ArrayView1<'_, f64>,
    p: &TextureParams,
) {
    let n_theta = field.nrows();
    let inside: Vec<usize> = (0..rho.len()).filter(|&j| rho[j] < p.floor_rho).collect();
    if p.floor_rho <= 0.0 || inside.len() < 2 || rho.len() < 2 {
        return;
    }
    let r = Array1::from_iter(inside.iter().map(|&j| rho[j]));
    let half_step = 0.5 * (rho[1] - rho[0]);
    let area: Vec<f64> = r.iter().map(|&v| v.max(half_step)).collect();
    let total_area = area.iter().sum::<f64>() * n_theta as f64;
    let fade: Vec<f64> = r
        .iter()
        .map(|&v| cosine_step(v, p.floor_rho, (1.0 - p.noise_fade) * p.floor_rho))
        .collect();
    // The floor is flat: it keeps only the broad structure of the field (k < texture_kmin)
    let sub = field.select(Axis(1), &inside);
    let low = broad_part(sub.view(), p.texture_kmin);
    for (c, &j) in inside.iter().enumerate() {
        for i in 0..n_theta {
            field[[i, j]] = low[[i, c]] + (sub[[i, c]] - low[[i, c]]) * (1.0 - fade[c]);
        }
    }
    if p.floor_amplitude.is_nan() || p.floor_amplitude <= 0.0 {
        return;
    }
    // The islands
    let z = plane_field(rng, n_theta, r.view(), p.island_kappa_min, p.island_slope);
    let weighted = |f: &dyn Fn(usize, usize) -> f64| -> f64 {
        let mut s = 0.0;
        for (c, &area_c) in area.iter().enumerate().take(r.len()) {
            for i in 0..n_theta {
                s += area_c * f(i, c);
            }
        }
        s / total_area
    };
    let mean = weighted(&|i, c| z[[i, c]]);
    let sd = weighted(&|i, c| (z[[i, c]] - mean).powi(2)).sqrt();
    let sd = if sd > 0.0 { sd } else { 1.0 };
    // Their roughness stands up from the flat floor and never dips below it: the magnitude of the fine noise
    let fine = plane_field(rng, n_theta, r.view(), p.noise_kappa_min, p.noise_slope);
    let mut noise = Array2::<f64>::zeros((n_theta, r.len()));
    for c in 0..r.len() {
        for i in 0..n_theta {
            let mask =
                (((z[[i, c]] - mean) / sd - p.island_threshold) / p.island_edge).clamp(0.0, 1.0);
            noise[[i, c]] = fade[c] * mask * fine[[i, c]].abs();
        }
    }
    let rms = weighted(&|i, c| noise[[i, c]].powi(2)).sqrt();
    if rms > 0.0 {
        for (c, &j) in inside.iter().enumerate() {
            for i in 0..n_theta {
                field[[i, j]] += p.floor_amplitude * noise[[i, c]] / rms;
            }
        }
    }
}

/// `(rim, x_field, wall, floor_blend, lowest_rho)` returned by [`HfieldModel::draw_wall_hfield`].
pub type WallHfieldDraw = (
    Array1<f64>,
    Array2<f64>,
    Option<DrawnWallLevels>,
    Option<Array1<f64>>,
    f64,
);

/// `(rim, field)` pair drawn and finished by [`HfieldModel`].
pub type HfieldDrawPair = (Array1<f64>, Array2<f64>);

/// Preloaded H-field empirical orthogonal function model for fast Rust-side drawing of rim outlines and fields.
pub struct HfieldModel {
    /// `(n_nodes, n_k_nodes, n_elem_total, n_modes)`
    pub eigenvector: Array4<f32>,
    /// `(n_nodes, kmax_model + 1, n_modes)`
    pub scale: Array3<f64>,
    /// Nearest wavenumber-node index for each `k = 1..=kmax_model` (`nearest[k - 1]`).
    pub nearest: Vec<usize>,
    /// Per morphology type: sorted `(node_indices, log_diameters)`.
    pub nodes_by_type: HashMap<String, (Vec<usize>, Vec<f64>)>,
    /// Maximum azimuthal wavenumber retained in the smooth crater rim outline.
    pub kmax_rim: usize,
    /// Lunar-equivalent diameter (m) above which basin physical texture scales are capped.
    pub basin_scale_max_diameter: f64,
    /// Log-normal scatter of per-crater rim lobe amplitude.
    pub rim_lobe_sigma_ln: f64,
}

/// Owned job specification for finishing a single RealMoon texture field in a parallel batch.
pub struct TextureFinishJob {
    /// Raw polar H-field `(n_theta, n_rho)` in dimensionless relief units.
    pub x: Array2<f64>,
    /// Warped radial coordinates `rho = r / R_rim`.
    pub rho: Array1<f64>,
    /// Deterministic PRNG seed for isotropic texture synthesis.
    pub seed: u64,
    /// Scalar spectral, envelope, and floor-island parameters.
    pub params: TextureParams,
    /// Optional radial floor-texture blend weights `(n_rho,)`.
    pub floor_blend: Option<Array1<f64>>,
    /// Radial blend weights into proximal ejecta texture `(n_rho,)`.
    pub ejecta_blend: Array1<f64>,
    /// Radial RMS amplitude of proximal ejecta texture `(n_rho,)`.
    pub ejecta_rms: Array1<f64>,
    /// Radial log-standard-deviation of the turbulence envelope `(n_rho,)`.
    pub envelope_sigma: Array1<f64>,
    /// Rim-to-floor topographic relief (m) used to scale the finished field.
    pub relief: f64,
}

/// Owned job specification for drawing and finishing a single RealMoon H-field in a parallel batch.
pub struct HfieldDrawJob {
    /// Morphological regime identifier (`"simple"`, `"transitional"`, etc.).
    pub morphology_type: String,
    /// Lunar-equivalent crater diameter (m).
    pub diameter: f64,
    /// Maximum azimuthal wavenumber drawn from the EOF model.
    pub kmax: usize,
    /// Number of azimuthal grid bearings.
    pub n_theta: usize,
    /// Selected model radial element indices (`elements[0] == 0` for the rim outline).
    pub elements: Vec<usize>,
    /// Deterministic PRNG seed for the EOF draw.
    pub draw_seed: u64,
    /// Warped radial grid `(n_rho,)`.
    pub rho: Array1<f64>,
    /// Deterministic PRNG seed for isotropic texture finishing.
    pub tex_seed: u64,
    /// Scalar texture synthesis parameters.
    pub params: TextureParams,
    /// Radial blend weights into proximal ejecta texture `(n_rho,)`.
    pub ejecta_blend: Array1<f64>,
    /// Radial RMS amplitude of proximal ejecta texture `(n_rho,)`.
    pub ejecta_rms: Array1<f64>,
    /// Radial log-standard-deviation of the turbulence envelope `(n_rho,)`.
    pub envelope_sigma: Array1<f64>,
    /// Rim-to-floor topographic relief (m).
    pub relief: f64,
}

/// Finish a batch of RealMoon texture fields in parallel via Rayon and scale each by its relief.
pub fn finish_textures_batch(jobs: &[TextureFinishJob]) -> Result<Vec<Array2<f64>>> {
    use rayon::prelude::*;
    for (idx, job) in jobs.iter().enumerate() {
        let n_rho = job.x.ncols();
        if job.rho.len() != n_rho
            || job.ejecta_blend.len() != n_rho
            || job.ejecta_rms.len() != n_rho
            || job.envelope_sigma.len() != n_rho
        {
            return Err(CratermakerError::DimensionMismatch(format!(
                "finish_textures_batch job {idx}: rho/ejecta_blend/ejecta_rms/envelope_sigma must match x columns ({n_rho})"
            )));
        }
        if let Some(ref fb) = job.floor_blend
            && fb.len() != n_rho
        {
            return Err(CratermakerError::DimensionMismatch(format!(
                "finish_textures_batch job {idx}: floor_blend length ({}) must match x columns ({n_rho})",
                fb.len()
            )));
        }
    }
    Ok(jobs
        .par_iter()
        .map(|job| {
            let spec = TextureSpec {
                params: job.params,
                floor_blend: job.floor_blend.as_ref().map(|a| a.view()),
                ejecta_blend: job.ejecta_blend.view(),
                ejecta_rms: job.ejecta_rms.view(),
                envelope_sigma: job.envelope_sigma.view(),
            };
            let mut out = finish_texture(job.x.view(), job.rho.view(), &spec, job.seed);
            if job.relief != 1.0 {
                out.mapv_inplace(|v| v * job.relief);
            }
            out
        })
        .collect())
}

/// Whether `morphology_type` builds stacked wall levels (`"complex"` and `"multiring"`).
#[inline]
pub fn is_wall_morphology_type(morphology_type: &str) -> bool {
    matches!(morphology_type, "complex" | "multiring")
}

/// Floor roughness calibration `(floor_noise, size_slope, island_wavelength, island_threshold, island_edge)`
/// for `morphology_type` (basins and unknown types use `"complex"`).
#[inline]
pub fn floor_texture_calibration(morphology_type: &str) -> (f64, f64, f64, f64, f64) {
    match morphology_type {
        "simple" => (0.0029, 0.0, 0.25, -1.0, 2.0),
        "transitional" => (0.0015, 0.0, 0.25, 0.0, 1.0),
        _ => (0.0086, 1.25, 0.5, 0.5, 0.3),
    }
}

/// Proximal ejecta texture calibration `(rho_nodes, rms_values)` in units of crater relief.
#[inline]
pub fn ejecta_texture_calibration(morphology_type: &str) -> ([f64; 3], [f64; 3]) {
    let nodes = [1.175, 1.45, 1.8];
    let rms = match morphology_type {
        "simple" => [0.0100, 0.0101, 0.0100],
        "transitional" => [0.0210, 0.0180, 0.0177],
        _ => [0.0378, 0.0323, 0.0287],
    };
    (nodes, rms)
}

/// Piecewise-linear interpolation clamped at the endpoints.
fn interp_clamped(x: &[f64], xp: &[f64], fp: &[f64]) -> Array1<f64> {
    Array1::from_iter(x.iter().map(|&xi| crate::math::interp_clamped(xi, xp, fp)))
}

/// Fading factor `[0, 1]` of proximal ejecta texture with ejecta thickness beyond the outermost calibration node.
pub fn ejecta_thickness_fade(
    crater: &BasicMoonCrater,
    morphology_type: &str,
    rho: &[f64],
) -> Result<Array1<f64>> {
    let (nodes, _) = ejecta_texture_calibration(morphology_type);
    let rho_last = nodes[nodes.len() - 1];
    let mut fade = Array1::ones(rho.len());
    let outer: Vec<usize> = rho
        .iter()
        .enumerate()
        .filter_map(|(i, &r)| (r > rho_last).then_some(i))
        .collect();
    if outer.is_empty() {
        return Ok(fade);
    }
    if crater.rim_height > 0.0
        && crater.frac_ejrim > 0.0
        && crater.ejprofile < 0.0
        && rho_last * crater.radius >= crater.radius + crater.rim_width
    {
        for &idx in &outer {
            let ratio = (rho[idx] / rho_last).powf(crater.ejprofile);
            fade[idx] =
                ((ratio - EJECTA_TEXTURE_FADE) / (1.0 - EJECTA_TEXTURE_FADE)).clamp(0.0, 1.0);
        }
        return Ok(fade);
    }

    let mut r_eval = Vec::with_capacity(1 + outer.len());
    r_eval.push(rho_last * crater.radius);
    for &idx in &outer {
        r_eval.push(rho[idx] * crater.radius);
    }
    let r_arr = Array1::from_vec(r_eval);
    let zeros = Array1::zeros(r_arr.len());
    let t = basicmoon_profile(r_arr.view(), zeros.view(), crater, false, true)?;
    let t_last = t[0];
    if t_last <= 0.0 || t_last.is_nan() {
        for &idx in &outer {
            fade[idx] = 0.0;
        }
        return Ok(fade);
    }
    let t_end = EJECTA_TEXTURE_FADE * t_last;
    for (k, &idx) in outer.iter().enumerate() {
        fade[idx] = ((t[1 + k] - t_end) / (t_last - t_end)).clamp(0.0, 1.0);
    }
    Ok(fade)
}

/// Outer warped radius (in rim radii) at which the proximal ejecta texture fades to zero.
pub fn ejecta_texture_extent(crater: &BasicMoonCrater, morphology_type: &str) -> Result<f64> {
    let (nodes, _) = ejecta_texture_calibration(morphology_type);
    let rho_last = nodes[nodes.len() - 1];
    if crater.rim_height > 0.0
        && crater.frac_ejrim > 0.0
        && crater.ejprofile < 0.0
        && rho_last * crater.radius >= crater.radius + crater.rim_width
    {
        let rho_zero = rho_last * EJECTA_TEXTURE_FADE.powf(1.0 / crater.ejprofile);
        if rho_zero <= HFIELD_RHO_MAX {
            return Ok(HFIELD_RHO_MAX);
        }
        if rho_zero >= EJECTA_TEXTURE_MAX_RHO {
            return Ok(EJECTA_TEXTURE_MAX_RHO);
        }
        return Ok(
            (HFIELD_RHO_MAX + 0.05 * ((rho_zero - HFIELD_RHO_MAX) / 0.05).ceil())
                .min(EJECTA_TEXTURE_MAX_RHO),
        );
    }
    let n_steps = ((EJECTA_TEXTURE_MAX_RHO - HFIELD_RHO_MAX) / 0.05).round() as usize + 1;
    let rho_grid: Vec<f64> = (0..=n_steps)
        .map(|i| HFIELD_RHO_MAX + 0.05 * i as f64)
        .collect();
    let fade = ejecta_thickness_fade(crater, morphology_type, &rho_grid)?;
    for (r, &f) in rho_grid.iter().zip(fade.iter()) {
        if f <= 0.0 {
            return Ok(*r);
        }
    }
    Ok(EJECTA_TEXTURE_MAX_RHO)
}

/// Prepared crater H-field work item ready for parallel batch execution.
pub enum PreparedHfieldJob {
    /// Non-wall crater: defer both H-field EOF draw and texture finishing to Rayon.
    Draw {
        /// Outer warped radius `rho_max` of the polar field.
        rho_max: f64,
        /// Deferred H-field EOF draw + texture finishing specification.
        job: Box<HfieldDrawJob>,
    },
    /// Complex/basin crater: wall levels and base H-field already drawn sequentially on the RNG stream;
    /// texture finishing deferred to Rayon.
    Finish {
        /// Smooth rim-crest outline `R_rim(theta) / R`.
        rim: Array1<f64>,
        /// Outer warped radius `rho_max` of the polar field.
        rho_max: f64,
        /// Optional synthesized stacked wall levels.
        wall: Option<Box<DrawnWallLevels>>,
        /// Deferred texture finishing specification.
        job: Box<TextureFinishJob>,
    },
}

/// `(rim, field, rho_max)` triple produced by [`HfieldModel::execute_prepared_batch`].
pub type FinishedCraterHfield = (Array1<f64>, Array2<f64>, f64);

impl HfieldModel {
    /// Build an [`HfieldModel`] directly from the raw arrays stored in `hfield_model.nc`,
    /// precomputing sorted log-diameter node tables, nearest-wavenumber indices, and mode variance scales.
    pub fn from_dataset(
        morphology_types: &[String],
        diameters_m: ArrayView1<'_, f64>,
        k_nodes: ArrayView1<'_, i64>,
        eigenvalue: ArrayView3<'_, f64>,
        eigenvector: Array4<f32>,
        variance: ArrayView2<'_, f64>,
    ) -> Result<Self> {
        let n_nodes = morphology_types.len();
        if diameters_m.len() != n_nodes
            || eigenvalue.dim().0 != n_nodes
            || eigenvector.dim().0 != n_nodes
            || variance.dim().0 != n_nodes
        {
            return Err(CratermakerError::DimensionMismatch(format!(
                "hfield_model node count mismatch across arrays (types={n_nodes})"
            )));
        }
        if k_nodes.is_empty()
            || eigenvalue.dim().1 != k_nodes.len()
            || eigenvector.dim().1 != k_nodes.len()
        {
            return Err(CratermakerError::DimensionMismatch(
                "hfield_model k_node dimension mismatch".to_string(),
            ));
        }
        if variance.dim().1 <= HFIELD_KMAX {
            return Err(CratermakerError::DimensionMismatch(format!(
                "hfield_model variance wavenumbers ({}) must exceed HFIELD_KMAX ({HFIELD_KMAX})",
                variance.dim().1
            )));
        }
        let mut grouped: HashMap<String, Vec<usize>> = HashMap::new();
        for (idx, mtype) in morphology_types.iter().enumerate() {
            grouped.entry(mtype.clone()).or_default().push(idx);
        }
        let mut nodes_by_type = HashMap::with_capacity(grouped.len());
        for (mtype, mut idxs) in grouped {
            idxs.sort_by(|&a, &b| diameters_m[a].total_cmp(&diameters_m[b]));
            let log_d: Vec<f64> = idxs
                .iter()
                .map(|&i| diameters_m[i].max(1e-12).ln())
                .collect();
            nodes_by_type.insert(mtype, (idxs, log_d));
        }

        let log_k_nodes: Vec<f64> = k_nodes.iter().map(|&kn| (kn.max(1) as f64).ln()).collect();
        let mut nearest = Vec::with_capacity(HFIELD_KMAX);
        for k in 1..=HFIELD_KMAX {
            let lk = (k as f64).ln();
            let mut best_idx = 0usize;
            let mut best_diff = f64::INFINITY;
            for (j, &lkn) in log_k_nodes.iter().enumerate() {
                let d = (lkn - lk).abs();
                if d < best_diff {
                    best_diff = d;
                    best_idx = j;
                }
            }
            nearest.push(best_idx);
        }

        let n_modes = eigenvalue.dim().2;
        let mut scale = Array3::<f64>::zeros((n_nodes, HFIELD_KMAX + 1, n_modes));
        for node in 0..n_nodes {
            for k in 1..=HFIELD_KMAX {
                let kn = nearest[k - 1];
                let mut total = 0.0_f64;
                for m in 0..n_modes {
                    total += eigenvalue[[node, kn, m]].max(0.0);
                }
                if total > 0.0 {
                    let var_sqrt = variance[[node, k]].max(0.0).sqrt();
                    for m in 0..n_modes {
                        let lam = eigenvalue[[node, kn, m]].max(0.0);
                        scale[[node, k, m]] = (lam / total).sqrt() * var_sqrt;
                    }
                }
            }
        }

        let model = Self {
            eigenvector,
            scale,
            nearest,
            nodes_by_type,
            kmax_rim: HFIELD_KMAX_RIM,
            basin_scale_max_diameter: BASIN_SCALE_MAX_DIAMETER,
            rim_lobe_sigma_ln: RIM_LOBE_SIGMA_LN,
        };
        model.validate()?;
        Ok(model)
    }

    /// Prepare a crater's H-field/wall/texture job on `rng`, matching the exact stream draw order.
    pub fn prepare_crater_job(
        &self,
        rng: &mut SimRng,
        crater: &BasicMoonCrater,
        morphology_type: &str,
        diameter: f64,
        lunar_diameter_scale: f64,
        pix: f64,
    ) -> Result<PreparedHfieldJob> {
        let r_rim = crater.radius;
        let mut kmax = if pix <= 0.0 {
            HFIELD_KMAX
        } else {
            let k_est = (PI * HFIELD_RHO_MAX * r_rim / pix).ceil() as usize;
            k_est.max(self.kmax_rim).min(HFIELD_KMAX)
        };
        let n_theta = (2 * (kmax + 1)).clamp(16, HFIELD_N_THETA);
        kmax = kmax.min(n_theta / 2 - 1);

        let n_intervals = (HFIELD_RHO_MAX / HFIELD_DRHO).round() as usize;
        let wanted = if pix <= 0.0 {
            1usize
        } else {
            ((pix / (2.0 * r_rim) / HFIELD_DRHO).floor() as isize).max(1) as usize
        };
        let mut step = 1usize;
        for d in 1..=n_intervals {
            if n_intervals.is_multiple_of(d) {
                if d <= wanted {
                    step = d;
                } else {
                    break;
                }
            }
        }

        let n_model_rows = n_intervals / step + 1;
        let mut elements = Vec::with_capacity(n_model_rows + 1);
        elements.push(0usize);
        for i in 0..n_model_rows {
            elements.push(1 + i * step);
        }

        let extent = ejecta_texture_extent(crater, morphology_type)?;
        let n_extended =
            n_intervals.max(((extent / HFIELD_DRHO / step as f64).ceil() as usize) * step);
        let n_rho = n_extended / step + 1;
        let rho_vec: Vec<f64> = (0..n_rho)
            .map(|i| (i * step) as f64 * HFIELD_DRHO)
            .collect();
        let rho_max = *rho_vec.last().unwrap_or(&HFIELD_RHO_MAX);

        let draw_seed = rng_integer(rng, 0, 1i128 << 63)? as u64;
        let relief = (crater.rim_height - crater.floor_elevation).max(0.0);
        let (ej_nodes, ej_rms) = ejecta_texture_calibration(morphology_type);
        let base_rms = interp_clamped(&rho_vec, &ej_nodes, &ej_rms);
        let fade = ejecta_thickness_fade(crater, morphology_type, &rho_vec)?;
        let ejecta_rms = &base_rms * &fade;
        let ejecta_blend = Array1::from_iter(
            rho_vec
                .iter()
                .map(|&r| cosine_step(r, EJECTA_BLEND.0, EJECTA_BLEND.1)),
        );
        let (floor_noise, floor_size_slope, island_wavelength, island_threshold, island_edge) =
            floor_texture_calibration(morphology_type);
        let d_eq = diameter * lunar_diameter_scale;
        let size = d_eq.min(FLOOR_NOISE_MAX_DIAMETER) / FLOOR_NOISE_REFERENCE_DIAMETER;
        let scale_cap = (self.basin_scale_max_diameter / d_eq.max(1.0)).min(1.0);
        let envelope_sigma =
            interp_clamped(&rho_vec, &TEXTURE_ENVELOPE_NODES, &TEXTURE_ENVELOPE_SIGMA);
        let rho = Array1::from_vec(rho_vec);

        let make_params = |kmin_val: usize, floor_rho_val: f64, floor_amp: f64| TextureParams {
            kmin: kmin_val,
            texture_kmin: TEXTURE_KMIN,
            texture_slope: TEXTURE_SPECTRAL_SLOPE,
            floor_slope: FLOOR_SPECTRAL_SLOPE,
            ejecta_kappa_min: 1.0 / (EJECTA_TEXTURE_MAX_WAVELENGTH * scale_cap),
            ejecta_slope: EJECTA_SPECTRAL_SLOPE,
            envelope_wavelength: TEXTURE_ENVELOPE_WAVELENGTH * scale_cap,
            floor_rho: floor_rho_val,
            floor_amplitude: floor_amp,
            island_kappa_min: 1.0 / (island_wavelength * scale_cap),
            island_slope: TEXTURE_SPECTRAL_SLOPE,
            island_threshold,
            island_edge,
            noise_kappa_min: 1.0 / (FLOOR_NOISE_WAVELENGTH * scale_cap),
            noise_slope: FLOOR_NOISE_SLOPE,
            noise_fade: FLOOR_NOISE_FADE,
        };

        if !is_wall_morphology_type(morphology_type) {
            let mut amplitude = floor_noise * size.powf(floor_size_slope);
            amplitude *= (FLOOR_NOISE_SCATTER * rng_standard_normal(rng)).exp();
            let tex_seed = rng_integer(rng, 0, 1i128 << 63)? as u64;
            return Ok(PreparedHfieldJob::Draw {
                rho_max,
                job: Box::new(HfieldDrawJob {
                    morphology_type: morphology_type.to_string(),
                    diameter: d_eq,
                    kmax,
                    n_theta,
                    elements,
                    draw_seed,
                    rho,
                    tex_seed,
                    params: make_params(TEXTURE_KMIN, crater.floor_radius / r_rim, amplitude),
                    ejecta_blend,
                    ejecta_rms,
                    envelope_sigma,
                    relief,
                }),
            });
        }

        let (rim, x_field, wall, floor_blend, lowest) = self.draw_wall_hfield(
            rng,
            morphology_type,
            d_eq,
            crater,
            kmax,
            n_theta,
            &elements,
            draw_seed,
            rho.view(),
        )?;
        let mut amplitude = floor_noise * size.powf(floor_size_slope);
        amplitude *= (FLOOR_NOISE_SCATTER * rng_standard_normal(rng)).exp();
        let tex_seed = rng_integer(rng, 0, 1i128 << 63)? as u64;

        Ok(PreparedHfieldJob::Finish {
            rim,
            rho_max,
            wall: wall.map(Box::new),
            job: Box::new(TextureFinishJob {
                x: x_field,
                rho,
                seed: tex_seed,
                params: make_params(WALL_FIELD_KMIN + 1, lowest, amplitude),
                floor_blend,
                ejecta_blend,
                ejecta_rms,
                envelope_sigma,
                relief,
            }),
        })
    }

    /// Execute a single prepared crater H-field job (`Draw` or `Finish`), returning `(rim, field, rho_max)`.
    pub fn execute_prepared_one(&self, item: &PreparedHfieldJob) -> Result<FinishedCraterHfield> {
        match item {
            PreparedHfieldJob::Draw { rho_max, job } => {
                let spec = TextureSpec {
                    params: job.params,
                    floor_blend: None,
                    ejecta_blend: job.ejecta_blend.view(),
                    ejecta_rms: job.ejecta_rms.view(),
                    envelope_sigma: job.envelope_sigma.view(),
                };
                let (rim, field) = self.draw_and_finish_one(
                    &job.morphology_type,
                    job.diameter,
                    job.kmax,
                    job.n_theta,
                    &job.elements,
                    job.draw_seed,
                    job.rho.view(),
                    &spec,
                    job.tex_seed,
                    job.relief,
                )?;
                Ok((rim, field, *rho_max))
            }
            PreparedHfieldJob::Finish {
                rim, rho_max, job, ..
            } => {
                let spec = TextureSpec {
                    params: job.params,
                    floor_blend: job.floor_blend.as_ref().map(|a| a.view()),
                    ejecta_blend: job.ejecta_blend.view(),
                    ejecta_rms: job.ejecta_rms.view(),
                    envelope_sigma: job.envelope_sigma.view(),
                };
                let mut field = finish_texture(job.x.view(), job.rho.view(), &spec, job.seed);
                if job.relief != 1.0 {
                    field.mapv_inplace(|v| v * job.relief);
                }
                Ok((rim.clone(), field, *rho_max))
            }
        }
    }

    /// Execute a mixed batch of prepared crater H-field jobs in parallel via Rayon.
    pub fn execute_prepared_batch(
        &self,
        jobs: &[&PreparedHfieldJob],
    ) -> Result<Vec<FinishedCraterHfield>> {
        use rayon::prelude::*;
        if jobs.len() <= 1 {
            jobs.iter()
                .map(|item| self.execute_prepared_one(item))
                .collect()
        } else {
            jobs.par_iter()
                .map(|item| self.execute_prepared_one(item))
                .collect()
        }
    }

    /// Execute an optional slice of prepared crater H-field jobs in parallel via Rayon.
    pub fn execute_prepared_optional_batch(
        &self,
        jobs: &[Option<&PreparedHfieldJob>],
    ) -> Result<Vec<Option<FinishedCraterHfield>>> {
        use rayon::prelude::*;
        if jobs.len() <= 1 {
            jobs.iter()
                .map(|opt| opt.map(|j| self.execute_prepared_one(j)).transpose())
                .collect()
        } else {
            jobs.par_iter()
                .map(|opt| opt.map(|j| self.execute_prepared_one(j)).transpose())
                .collect()
        }
    }

    /// Draw the azimuthal `(radius_factor, height_factor)` variation of a multiring basin's ring scarp.
    pub fn draw_scarp_outline(
        &self,
        rng: &mut SimRng,
        crater: &BasicMoonCrater,
        has_scarp: bool,
        lunar_diameter_scale: f64,
    ) -> Result<(Array1<f64>, Array1<f64>)> {
        if !has_scarp {
            return Ok((Array1::zeros(0), Array1::zeros(0)));
        }
        let i_crest = (1.0 / HFIELD_DRHO).round() as usize;
        let draw_seed = rng_integer(rng, 0, 1i128 << 63)? as u64;
        let (rim, x_field) = self.draw_hfield(
            "complex",
            2.0 * crater.scarp_radius * lunar_diameter_scale,
            self.kmax_rim,
            HFIELD_N_SCARP,
            &[0, 1 + i_crest],
            draw_seed,
        )?;
        let relief = crater.rim_height - crater.floor_elevation;
        let rim_fraction = if relief > 0.0 {
            crater.rim_height / relief
        } else {
            1.0
        };
        let denom = rim_fraction.max(0.30);
        let height = Array1::from_iter(
            (0..HFIELD_N_SCARP).map(|i| (1.0 + x_field[[i, 0]] / denom).clamp(0.0, 1.6)),
        );
        Ok((rim, height))
    }

    /// Prepare a crater's H-field/wall/texture job using `hfield_seed` on [`HFIELD_MAIN_STREAM`] if provided,
    /// or `fallback_rng` otherwise.
    #[allow(clippy::too_many_arguments)]
    pub fn prepare_crater_job_seeded(
        &self,
        crater: &BasicMoonCrater,
        morphology_type: &str,
        diameter: f64,
        lunar_diameter_scale: f64,
        pix: f64,
        hfield_seed: Option<u64>,
        fallback_rng: &mut SimRng,
    ) -> Result<PreparedHfieldJob> {
        match hfield_seed {
            Some(seed) => {
                let mut local_rng = new_rng(Some(seed), HFIELD_MAIN_STREAM);
                self.prepare_crater_job(
                    &mut local_rng,
                    crater,
                    morphology_type,
                    diameter,
                    lunar_diameter_scale,
                    pix,
                )
            }
            None => self.prepare_crater_job(
                fallback_rng,
                crater,
                morphology_type,
                diameter,
                lunar_diameter_scale,
                pix,
            ),
        }
    }

    /// Draw a multiring basin's ring-scarp outline using `hfield_seed` on [`HFIELD_SCARP_STREAM`] if provided,
    /// or `fallback_rng` otherwise.
    pub fn draw_scarp_outline_seeded(
        &self,
        crater: &BasicMoonCrater,
        has_scarp: bool,
        lunar_diameter_scale: f64,
        hfield_seed: Option<u64>,
        fallback_rng: &mut SimRng,
    ) -> Result<(Array1<f64>, Array1<f64>)> {
        match hfield_seed {
            Some(seed) => {
                let mut local_rng = new_rng(Some(seed), HFIELD_SCARP_STREAM);
                self.draw_scarp_outline(&mut local_rng, crater, has_scarp, lunar_diameter_scale)
            }
            None => self.draw_scarp_outline(fallback_rng, crater, has_scarp, lunar_diameter_scale),
        }
    }
}

impl HfieldModel {
    /// Validate that the model contains the required `"complex"` fallback morphology type.
    pub fn validate(&self) -> Result<()> {
        if !self.nodes_by_type.contains_key("complex") {
            return Err(CratermakerError::InvalidInput(
                "HfieldModel nodes_by_type must contain 'complex' morphology type".to_string(),
            ));
        }
        Ok(())
    }

    /// Bracketing model nodes and linear-in-ln(D) interpolation weights for `(morphology_type, diameter)`.
    pub fn bracketing_nodes(
        &self,
        morphology_type: &str,
        diameter: f64,
    ) -> Result<[(usize, f64); 2]> {
        let key = match morphology_type {
            "basin" | "peakring" | "ring" | "multiring" => "complex",
            other => other,
        };
        let (nodes, log_d) = self
            .nodes_by_type
            .get(key)
            .or_else(|| self.nodes_by_type.get("complex"))
            .ok_or_else(|| {
                CratermakerError::InvalidInput(
                    "HfieldModel must contain 'complex' morphology type".to_string(),
                )
            })?;
        if nodes.is_empty() || nodes.len() != log_d.len() {
            return Err(CratermakerError::InvalidInput(
                "HfieldModel nodes_by_type entry is empty or mismatched".to_string(),
            ));
        }
        let x = diameter.max(1e-12).ln();
        if nodes.len() == 1 || x <= log_d[0] {
            return Ok([(nodes[0], 1.0), (nodes[0], 0.0)]);
        }
        let last = nodes.len() - 1;
        if x >= log_d[last] {
            return Ok([(nodes[last], 1.0), (nodes[last], 0.0)]);
        }
        let j = log_d.partition_point(|&v| v < x).saturating_sub(1);
        let a = (x - log_d[j]) / (log_d[j + 1] - log_d[j]);
        Ok([(nodes[j], 1.0 - a), (nodes[j + 1], a)])
    }

    /// Draw a rim outline `(n_theta,)` and model field `(n_theta, elements.len() - 1)` in Rust.
    ///
    /// Uses thread-local cached `rustfft` inverse FFTs.
    pub fn draw_hfield(
        &self,
        morphology_type: &str,
        diameter: f64,
        kmax: usize,
        n_theta: usize,
        elements: &[usize],
        seed: u64,
    ) -> Result<(Array1<f64>, Array2<f64>)> {
        let n_elem = elements.len();
        if n_theta == 0 || n_elem == 0 {
            return Ok((
                Array1::zeros(n_theta),
                Array2::zeros((n_theta, n_elem.saturating_sub(1))),
            ));
        }
        let n_elem_total = self.eigenvector.dim().2;
        if let Some(&bad) = elements.iter().find(|&&e| e >= n_elem_total) {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "H-field element index {bad} out of range [0, {n_elem_total})"
            )));
        }
        let n_modes = self.scale.dim().2;
        let n_half = n_theta / 2 + 1;
        let kmax = kmax.min(self.nearest.len()).min(n_half.saturating_sub(1));
        let mut f_mat = vec![Complex::new(0.0_f64, 0.0_f64); n_half * n_elem];

        let mut rng = ChaCha8Rng::seed_from_u64(seed);
        let inv_sqrt2 = std::f64::consts::FRAC_1_SQRT_2;

        let bracket = self.bracketing_nodes(morphology_type, diameter)?;
        let eig = self.eigenvector.view();
        let sc = self.scale.view();
        let mut w_row = vec![Complex::new(0.0_f64, 0.0_f64); n_modes];

        for &(node, weight) in &bracket {
            if weight.is_nan() || weight <= 0.0 {
                continue;
            }
            let sqrt_w = weight.sqrt() * inv_sqrt2;
            for k in 1..=kmax {
                let kn = self.nearest[k - 1];
                for m in 0..n_modes {
                    let s = sc[[node, k, m]] * sqrt_w;
                    let zr = standard_normal(&mut rng);
                    let zi = standard_normal(&mut rng);
                    w_row[m] = Complex::new(s * zr, s * zi);
                }
                let row_off = k * n_elem;
                for (ei, &elem) in elements.iter().enumerate() {
                    let mut sum_re = 0.0_f64;
                    let mut sum_im = 0.0_f64;
                    for m in 0..n_modes {
                        let v = eig[[node, kn, elem, m]] as f64;
                        sum_re += w_row[m].re * v;
                        sum_im += w_row[m].im * v;
                    }
                    f_mat[row_off + ei].re += sum_re;
                    f_mat[row_off + ei].im += sum_im;
                }
            }
        }

        let mut spec = vec![Complex::new(0.0_f64, 0.0_f64); n_half];
        let mut out_col = vec![0.0_f64; n_theta];

        // Rim outline: exp(irfft_unnormalized(F[1..=k_rim, 0] * lobe_scale))
        let k_rim = self.kmax_rim.min(kmax);
        let lobe_cap = (self.basin_scale_max_diameter / diameter.max(1.0)).min(1.0);
        let lobe_scale = lobe_cap
            * (self.rim_lobe_sigma_ln * standard_normal(&mut rng)
                - self.rim_lobe_sigma_ln * self.rim_lobe_sigma_ln)
                .exp();
        spec.fill(Complex::new(0.0, 0.0));
        for k in 1..=k_rim {
            spec[k] = f_mat[k * n_elem] * lobe_scale;
        }
        irfft_unnormalized(&mut spec, &mut out_col);
        let rim = Array1::from_iter(out_col.iter().map(|&v| v.exp()));

        // Field columns: elements[1..]
        let n_cols = n_elem - 1;
        let mut x_field = Array2::<f64>::zeros((n_theta, n_cols));
        for col in 0..n_cols {
            let ei = col + 1;
            spec.fill(Complex::new(0.0, 0.0));
            spec[0] = Complex::new(f_mat[ei].re, 0.0);
            for k in 1..=kmax {
                spec[k] = f_mat[k * n_elem + ei];
            }
            irfft_unnormalized(&mut spec, &mut out_col);
            for (t, &v) in out_col.iter().enumerate() {
                x_field[[t, col]] = v;
            }
        }
        Ok((rim, x_field))
    }

    /// Draw the H-field, stacked wall levels, floor blend, and smooth crest rim outline for a complex crater or basin.
    #[allow(clippy::too_many_arguments)]
    pub fn draw_wall_hfield(
        &self,
        rng: &mut SimRng,
        morphology_type: &str,
        lunar_diameter_eq: f64,
        crater: &BasicMoonCrater,
        kmax: usize,
        n_theta: usize,
        elements: &[usize],
        draw_seed: u64,
        rho: ArrayView1<'_, f64>,
    ) -> Result<WallHfieldDraw> {
        let n_rho = rho.len();
        let (mut rim, x_model) = self.draw_hfield(
            morphology_type,
            lunar_diameter_eq,
            kmax,
            n_theta,
            elements,
            draw_seed,
        )?;
        let n_model_cols = x_model.ncols();
        if n_rho < n_model_cols {
            return Err(CratermakerError::DimensionMismatch(format!(
                "rho length ({n_rho}) cannot be smaller than model field columns ({n_model_cols})"
            )));
        }
        let low_model = broad_part(x_model.view(), WALL_FIELD_KMIN + 1);
        let mut x_field = Array2::<f64>::zeros((n_theta, n_rho));
        for i in 0..n_theta {
            for j in 0..n_model_cols {
                x_field[[i, j]] = x_model[[i, j]] - low_model[[i, j]];
            }
        }

        let drawn = draw_wall_levels(rng, crater, lunar_diameter_eq, n_theta)?;
        let lowest = drawn
            .as_ref()
            .and_then(|w| w.nominal.last().copied())
            .unwrap_or(crater.floor_radius / crater.radius);
        let floor = Array1::from_iter(
            rho.iter()
                .map(|&r| cosine_step(r, lowest, lowest - FLOOR_FIELD_FADE)),
        );
        for j in 0..n_model_cols {
            let fw = floor[j];
            if fw != 0.0 {
                let keep = 1.0 - fw;
                for i in 0..n_theta {
                    x_field[[i, j]] = fw * x_model[[i, j]] + keep * x_field[[i, j]];
                }
            }
        }
        let floor_blend = if floor.iter().any(|&v| v != 0.0) {
            Some(floor)
        } else {
            None
        };
        if let Some(ref w) = drawn {
            let n_levels = w.nominal.len();
            let mut ln_crest: Vec<f64> = (0..n_theta)
                .map(|t| {
                    let max_r = (0..n_levels)
                        .map(|j| w.levels[[0, j, t]])
                        .fold(f64::NEG_INFINITY, f64::max);
                    max_r.max(1e-12).ln()
                })
                .collect();
            lowpass_periodic(&mut ln_crest, self.kmax_rim);
            rim = Array1::from_iter(ln_crest.into_iter().map(f64::exp));
        }
        Ok((rim, x_field, drawn, floor_blend, lowest))
    }

    /// Draw and finish a single non-wall crater's `(rim, finished_field)` end-to-end in Rust.
    #[allow(clippy::too_many_arguments)]
    pub fn draw_and_finish_one(
        &self,
        morphology_type: &str,
        diameter: f64,
        kmax: usize,
        n_theta: usize,
        elements: &[usize],
        draw_seed: u64,
        rho: ArrayView1<'_, f64>,
        spec: &TextureSpec<'_>,
        tex_seed: u64,
        relief: f64,
    ) -> Result<(Array1<f64>, Array2<f64>)> {
        let n_rho = rho.len();
        if spec.ejecta_blend.len() != n_rho
            || spec.ejecta_rms.len() != n_rho
            || spec.envelope_sigma.len() != n_rho
        {
            return Err(CratermakerError::DimensionMismatch(format!(
                "ejecta_blend, ejecta_rms, and envelope_sigma must match rho length ({n_rho})"
            )));
        }
        let (rim, x_model) = self.draw_hfield(
            morphology_type,
            diameter,
            kmax,
            n_theta,
            elements,
            draw_seed,
        )?;
        let n_model_cols = x_model.ncols();
        if n_rho < n_model_cols {
            return Err(CratermakerError::DimensionMismatch(format!(
                "rho length ({n_rho}) cannot be smaller than model field columns ({n_model_cols})"
            )));
        }
        let x_full = if n_rho > n_model_cols {
            let mut pad = Array2::<f64>::zeros((n_theta, n_rho));
            pad.slice_mut(s![.., ..n_model_cols]).assign(&x_model);
            pad
        } else {
            x_model
        };
        let mut out = finish_texture(x_full.view(), rho, spec, tex_seed);
        if relief != 1.0 {
            out.mapv_inplace(|v| v * relief);
        }
        Ok((rim, out))
    }

    /// Draw and finish a batch of non-wall craters in parallel via Rayon.
    pub fn draw_and_finish_batch(&self, jobs: &[HfieldDrawJob]) -> Result<Vec<HfieldDrawPair>> {
        use rayon::prelude::*;
        jobs.par_iter()
            .map(|job| {
                let spec = TextureSpec {
                    params: job.params,
                    floor_blend: None,
                    ejecta_blend: job.ejecta_blend.view(),
                    ejecta_rms: job.ejecta_rms.view(),
                    envelope_sigma: job.envelope_sigma.view(),
                };
                self.draw_and_finish_one(
                    &job.morphology_type,
                    job.diameter,
                    job.kmax,
                    job.n_theta,
                    &job.elements,
                    job.draw_seed,
                    job.rho.view(),
                    &spec,
                    job.tex_seed,
                    job.relief,
                )
            })
            .collect()
    }

    #[cfg(feature = "gdal")]
    /// Locate `hfield_model.nc` via `CRATERMAKER_DATA_DIR`, executable-relative data directories
    /// (`share/cratermaker/hfield_model.nc` or `hfield_model.nc`), or workspace paths.
    pub fn default_model_path() -> Option<std::path::PathBuf> {
        if let Some(env_val) = std::env::var_os("CRATERMAKER_DATA_DIR") {
            let env_path = std::path::PathBuf::from(env_val);
            if env_path.is_file() {
                return Some(env_path);
            }
            for sub in [
                env_path.join("hfield_model.nc"),
                env_path.join("morphology").join("hfield_model.nc"),
                env_path
                    .join("share")
                    .join("cratermaker")
                    .join("hfield_model.nc"),
            ] {
                if sub.is_file() {
                    return Some(sub);
                }
            }
        }

        let share_rel = std::path::Path::new("share")
            .join("cratermaker")
            .join("hfield_model.nc");
        let data_rel = std::path::Path::new("data").join("hfield_model.nc");
        let pkg_rel = std::path::Path::new("cratermaker")
            .join("components")
            .join("morphology")
            .join("hfield_model.nc");

        let mut roots = Vec::new();
        if let Ok(exe) = std::env::current_exe()
            && let Some(dir) = exe.parent()
        {
            for cand in [
                dir.join(&share_rel),
                dir.join("hfield_model.nc"),
                dir.parent().map(|p| p.join(&share_rel)).unwrap_or_default(),
            ] {
                if !cand.as_os_str().is_empty() && cand.is_file() {
                    return Some(cand);
                }
            }
            roots.push(dir.to_path_buf());
        }
        if let Ok(cwd) = std::env::current_dir() {
            roots.push(cwd);
        }
        roots.push(std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")));

        for start in roots {
            let mut cur: Option<&std::path::Path> = Some(start.as_path());
            while let Some(dir) = cur {
                for rel in [
                    share_rel.as_path(),
                    data_rel.as_path(),
                    std::path::Path::new("hfield_model.nc"),
                    pkg_rel.as_path(),
                ] {
                    let cand = dir.join(rel);
                    if cand.is_file() {
                        return Some(cand);
                    }
                }
                cur = dir.parent();
            }
        }
        None
    }

    #[cfg(feature = "gdal")]
    /// Load the default `hfield_model.nc` directly in Rust via GDAL's NetCDF multidimensional driver.
    pub fn load_default() -> Result<Self> {
        let path = Self::default_model_path().ok_or_else(|| {
            CratermakerError::NotFound(
                "Could not locate hfield_model.nc (checked CRATERMAKER_DATA_DIR, share/cratermaker/hfield_model.nc, and workspace paths)"
                    .to_string(),
            )
        })?;
        Self::from_nc_file(&path)
    }

    #[cfg(feature = "gdal")]
    /// Load an [`HfieldModel`] directly from a NetCDF4 (`hfield_model.nc`) file via GDAL's
    /// multidimensional raster API, handling both packed `Int16` (`scale_factor` + `_FillValue`)
    /// and unpacked `Float32`/`Float64` eigenvector arrays.
    pub fn from_nc_file(path: &std::path::Path) -> Result<Self> {
        use gdal::cpl::CslStringList;
        use gdal::raster::GdalType;
        use gdal::{Dataset, DatasetOptions, GdalOpenFlags};

        if !path.exists() {
            return Err(CratermakerError::NotFound(format!(
                "H-field model file not found: {}",
                path.display()
            )));
        }

        let opts = DatasetOptions {
            open_flags: GdalOpenFlags::GDAL_OF_READONLY | GdalOpenFlags::GDAL_OF_MULTIDIM_RASTER,
            allowed_drivers: None,
            open_options: None,
            sibling_files: None,
        };
        let ds = Dataset::open_ex(path, opts)?;
        let root = ds.root_group()?;

        let morph_arr = root.open_md_array("morphology_type", CslStringList::new())?;
        let morphology_types = morph_arr.read_as_string_array()?;

        let diam_arr = root.open_md_array("diameter_km", CslStringList::new())?;
        let diam_dims: Vec<usize> = diam_arr
            .dimensions()?
            .into_iter()
            .map(|d| d.size())
            .collect();
        if diam_dims.len() != 1 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "diameter_km must be 1-D, got {diam_dims:?}"
            )));
        }
        let diameters_km: Vec<f64> = diam_arr.read_as(vec![0], diam_dims)?;
        let diameters_m = Array1::from_iter(diameters_km.into_iter().map(|d| d * 1.0e3));

        let knode_arr = root.open_md_array("k_node", CslStringList::new())?;
        let knode_dims: Vec<usize> = knode_arr
            .dimensions()?
            .into_iter()
            .map(|d| d.size())
            .collect();
        if knode_dims.len() != 1 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "k_node must be 1-D, got {knode_dims:?}"
            )));
        }
        let k_nodes_vec: Vec<i64> = knode_arr.read_as(vec![0], knode_dims)?;
        let k_nodes = Array1::from_vec(k_nodes_vec);

        let eval_arr = root.open_md_array("eigenvalue", CslStringList::new())?;
        let eval_dims: Vec<usize> = eval_arr
            .dimensions()?
            .into_iter()
            .map(|d| d.size())
            .collect();
        if eval_dims.len() != 3 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "eigenvalue must be 3-D, got {eval_dims:?}"
            )));
        }
        let eval_vec: Vec<f64> = eval_arr.read_as(vec![0, 0, 0], eval_dims.clone())?;
        let eigenvalue =
            Array3::from_shape_vec((eval_dims[0], eval_dims[1], eval_dims[2]), eval_vec)
                .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;

        let var_arr = root.open_md_array("variance", CslStringList::new())?;
        let var_dims: Vec<usize> = var_arr
            .dimensions()?
            .into_iter()
            .map(|d| d.size())
            .collect();
        if var_dims.len() != 2 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "variance must be 2-D, got {var_dims:?}"
            )));
        }
        let var_vec: Vec<f64> = var_arr.read_as(vec![0, 0], var_dims.clone())?;
        let variance = Array2::from_shape_vec((var_dims[0], var_dims[1]), var_vec)
            .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;

        let evec_raw_arr = root.open_md_array("eigenvector", CslStringList::new())?;
        let evec_dims: Vec<usize> = evec_raw_arr
            .dimensions()?
            .into_iter()
            .map(|d| d.size())
            .collect();
        if evec_dims.len() != 4 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "eigenvector must be 4-D, got {evec_dims:?}"
            )));
        }

        // Prefer GDAL's native unscaled view when available; fall back to explicit Int16/Float32 unpacking.
        let evec_vec: Vec<f32> = if let Ok(unscaled) =
            root.open_md_array("ARRAY:IF(UNSCALED=TRUE):/eigenvector", CslStringList::new())
        {
            let nodata = unscaled.no_data_value_as_double().map(|v| v as f32);
            let mut vals: Vec<f32> = unscaled.read_as(vec![0, 0, 0, 0], evec_dims.clone())?;
            if let Some(nd) = nodata
                && !nd.is_nan()
            {
                for v in &mut vals {
                    if *v == nd {
                        *v = f32::NAN;
                    }
                }
            }
            vals
        } else if evec_raw_arr.datatype().numeric_datatype() == i16::gdal_ordinal() {
            let nodata_i16 = evec_raw_arr
                .no_data_value_as_double()
                .map(|v| v.round() as i16)
                .unwrap_or(i16::MIN);
            let scale = evec_raw_arr
                .attribute("scale_factor")
                .map(|a| a.read_as_f64())
                .unwrap_or(3.125e-5);
            let offset = evec_raw_arr
                .attribute("add_offset")
                .map(|a| a.read_as_f64())
                .unwrap_or(0.0);
            let raw: Vec<i16> = evec_raw_arr.read_as(vec![0, 0, 0, 0], evec_dims.clone())?;
            raw.into_iter()
                .map(|v| {
                    if v == nodata_i16 {
                        f32::NAN
                    } else {
                        ((v as f64) * scale + offset) as f32
                    }
                })
                .collect()
        } else {
            let nodata = evec_raw_arr.no_data_value_as_double().map(|v| v as f32);
            let mut vals: Vec<f32> = evec_raw_arr.read_as(vec![0, 0, 0, 0], evec_dims.clone())?;
            if let Some(nd) = nodata
                && !nd.is_nan()
            {
                for v in &mut vals {
                    if *v == nd {
                        *v = f32::NAN;
                    }
                }
            }
            vals
        };

        let eigenvector = Array4::from_shape_vec(
            (evec_dims[0], evec_dims[1], evec_dims[2], evec_dims[3]),
            evec_vec,
        )
        .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;

        Self::from_dataset(
            &morphology_types,
            diameters_m.view(),
            k_nodes.view(),
            eigenvalue.view(),
            eigenvector,
            variance.view(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn spec<'a>(zeros: &'a Array1<f64>, ones: &'a Array1<f64>) -> TextureSpec<'a> {
        TextureSpec {
            params: TextureParams {
                kmin: 8,
                texture_kmin: 8,
                texture_slope: 3.0,
                floor_slope: 2.0,
                ejecta_kappa_min: 0.5,
                ejecta_slope: 2.5,
                envelope_wavelength: 2.1,
                floor_rho: 0.3,
                floor_amplitude: 0.01,
                island_kappa_min: 4.0,
                island_slope: 3.0,
                island_threshold: 0.0,
                island_edge: 1.0,
                noise_kappa_min: 1.0 / 0.3,
                noise_slope: 3.0,
                noise_fade: 0.3,
            },
            floor_blend: None,
            ejecta_blend: zeros.view(),
            ejecta_rms: zeros.view(),
            envelope_sigma: ones.view(),
        }
    }

    #[test]
    fn texture_keeps_broad_structure_and_rms() {
        let (n_theta, n_rho) = (64, 41);
        let rho = Array1::linspace(0.0, 2.0, n_rho);
        let zeros = Array1::<f64>::zeros(n_rho);
        let mut s = spec(&zeros, &zeros);
        s.params.floor_rho = 0.0;
        // A field with broad structure (k = 2) and texture (k = 12)
        let x = Array2::from_shape_fn((n_theta, n_rho), |(i, j)| {
            let t = (i as f64 + 0.5) * TAU / n_theta as f64;
            0.1 * (2.0 * t).cos() + 0.01 * rho[j] * (12.0 * t).sin()
        });
        let y = finish_texture(x.view(), rho.view(), &s, 7);
        // The new texture (all of the field less its old broad structure) has the rms of the old texture on each ring
        let low_x = broad_part(x.view(), 8);
        let old = column_moments(&(&x - &low_x));
        let new = column_moments(&(&y - &low_x));
        for j in 1..n_rho {
            assert!(
                (new[j].1 - old[j].1).abs() < 1e-9 * (1.0 + old[j].1),
                "rho {}: {} vs {}",
                rho[j],
                new[j].1,
                old[j].1
            );
            assert!(new[j].0.abs() < 1e-12);
        }
    }

    #[test]
    fn floor_islands_stand_up_from_the_floor() {
        let (n_theta, n_rho) = (128, 81);
        let rho = Array1::linspace(0.0, 2.0, n_rho);
        let zeros = Array1::<f64>::zeros(n_rho);
        let s = spec(&zeros, &zeros);
        let x = Array2::<f64>::zeros((n_theta, n_rho));
        let y = finish_texture(x.view(), rho.view(), &s, 3);
        // On a flat field, the floor is flat with islands above it, and nothing changes outside it
        assert!(y.iter().all(|&v| v >= -1e-12));
        assert!(y.iter().any(|&v| v > 0.0));
        for j in 0..n_rho {
            if rho[j] >= s.params.floor_rho {
                assert!(y.column(j).iter().all(|&v| v == 0.0));
            }
        }
    }

    #[test]
    fn deterministic_for_a_seed() {
        let (n_theta, n_rho) = (32, 21);
        let rho = Array1::linspace(0.0, 2.0, n_rho);
        let zeros = Array1::<f64>::zeros(n_rho);
        let ones = Array1::<f64>::ones(n_rho) * 0.3;
        let s = spec(&zeros, &ones);
        let x = Array2::from_shape_fn((n_theta, n_rho), |(i, j)| {
            ((i * 7 + j * 3) % 11) as f64 * 1e-3
        });
        assert_eq!(
            finish_texture(x.view(), rho.view(), &s, 5),
            finish_texture(x.view(), rho.view(), &s, 5)
        );
    }

    #[test]
    fn transpose_2d_handles_non_square_blocked_shapes() {
        let (nrows, ncols) = (37, 70);
        let src: Vec<usize> = (0..nrows * ncols).collect();
        let mut dst = vec![0usize; nrows * ncols];
        transpose_2d(&src, &mut dst, nrows, ncols);
        for r in 0..nrows {
            for c in 0..ncols {
                assert_eq!(dst[c * nrows + r], src[r * ncols + c]);
            }
        }
    }

    #[cfg(feature = "gdal")]
    #[test]
    fn loads_packaged_hfield_model_via_gdal() {
        let model = HfieldModel::load_default().expect("load packaged hfield_model.nc");
        assert!(model.nodes_by_type.contains_key("simple"));
        assert!(model.nodes_by_type.contains_key("transitional"));
        assert!(model.nodes_by_type.contains_key("complex"));

        // Verify Int16 scale_factor was applied (~[-1, 1], never raw int16 magnitudes > 100)
        let max_abs = model
            .eigenvector
            .iter()
            .copied()
            .filter(|v| v.is_finite())
            .map(f32::abs)
            .fold(0.0_f32, f32::max);
        assert!(
            max_abs > 1e-3 && max_abs <= 2.0,
            "unexpected eigenvector magnitude: {max_abs}"
        );

        // Draw a rim outline + field for a 40 km complex crater
        let (rim, field) = model
            .draw_hfield("complex", 40.0e3, 16, 64, &[0, 1, 100, 200], 42)
            .expect("draw_hfield");
        assert_eq!(rim.len(), 64);
        assert_eq!(field.dim(), (64, 3));
        assert!(rim.iter().all(|v| v.is_finite() && *v > 0.5 && *v < 1.8));
    }
}
