//! Lunar crater morphometry sampling and ejecta volume-balance solver.

use crate::Result;
use crate::impact::{Given, Impact, ImpactModel, SizeKind};
use crate::morphology::basicmoon::{
    BasicMoonCrater, REBOUND_ONSET, ejecta_rim_function, scarp_function, upliftfunc,
    volume_integrand,
};
use crate::morphology::{smootherstep, smoothstep, standard_normal};
use crate::scaling::LUNAR_TRANSITION_DIAMETER;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use std::f64::consts::TAU;

/// 8-point Gauss-Legendre quadrature nodes and weights on `[-1, 1]`.
pub(crate) const GL8_NODES: [f64; 8] = [
    -0.9602898564975363,
    -0.7966664774136267,
    -0.525532409916329,
    -0.1834346424956498,
    0.1834346424956498,
    0.525532409916329,
    0.7966664774136267,
    0.9602898564975363,
];
pub(crate) const GL8_WEIGHTS: [f64; 8] = [
    0.10122853629037626,
    0.22238103445337447,
    0.3137066458778873,
    0.362683783378362,
    0.362683783378362,
    0.3137066458778873,
    0.22238103445337447,
    0.10122853629037626,
];

const EJPROFILE_MAX: f64 = -2.05;
const EJPROFILE_LIMIT: f64 = -6.0;
const FRAC_EJRIM_LOGIT_SIGMA: f64 = 0.35;
const EJPROFILE_LOG_SIGMA: f64 = 0.50;
const VOLUME_SOLVE_TOLERANCE: f64 = 1e-6;
const VOLUME_SOLVE_ITERATIONS: usize = 10;
const MULTIRING_FRAC_EJRIM: f64 = 0.39742395162500277;
const MULTIRING_EJPROFILE: f64 = -2.8973886576960663;

/// Fixed-capacity stack buffer of sorted quadrature interval edges (`<= 43` edges in all regimes).
struct QuadratureEdges {
    buf: [f64; 48],
    len: usize,
}

impl QuadratureEdges {
    #[inline]
    fn as_slice(&self) -> &[f64] {
        &self.buf[..self.len]
    }
}

/// Sort `slice` in ascending order and deduplicate adjacent equal values in place, returning the unique length.
#[inline]
fn sort_dedup_slice(slice: &mut [f64]) -> usize {
    if slice.is_empty() {
        return 0;
    }
    slice.sort_unstable_by(f64::total_cmp);
    let mut write = 1usize;
    for read in 1..slice.len() {
        if slice[read] != slice[write - 1] {
            slice[write] = slice[read];
            write += 1;
        }
    }
    write
}

/// The subinterval edges of the composite Gauss-Legendre integral of the volume of a crater's profile out to `rmax` (see
/// [`estimate_volume`]), or None if the crater's parameters do not give a valid set.
///
/// The edges are placed where the profile switches between pieces or blends between them (the floor-to-wall blend, the
/// wall-to-rim blend and the start of the ejecta, the central peak), so that the integrand is smooth within each subinterval.
/// Beyond `radius + rim_width` the integrand of the crater alone is its Gaussian rim, so it is truncated at 12 rim widths (or 2
/// radii); with the ejecta, the power-law tail is covered by logarithmically spaced subintervals out to `rmax`. Each
/// subinterval is then split in two.
fn volume_quadrature_edges(
    crater: &BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
    rmax: f64,
) -> Option<QuadratureEdges> {
    let radius = crater.radius;
    let floor_radius = crater.floor_radius;
    let rim_width = crater.rim_width;
    let floor_blend_width = (if floor_radius < 0.5 * radius {
        floor_radius
    } else {
        radius - floor_radius
    }) * crater.floor_blend;
    let rim_outer = radius + rim_width;

    let mut pts = [0.0_f64; 24];
    let mut n_pts = 0usize;
    let mut push_pt = |v: f64| {
        pts[n_pts] = v;
        n_pts += 1;
    };
    push_pt(0.0);
    push_pt(floor_radius - floor_blend_width);
    push_pt(floor_radius);
    push_pt(floor_radius + floor_blend_width);
    push_pt(radius - rim_width);
    push_pt(radius);
    if crater.peak_width > 0.0 {
        for k in [-3.0, 0.0, 3.0] {
            push_pt(crater.peak_ring_radius + k * crater.peak_width);
        }
    }
    let top = if include_crater && !include_ejecta {
        let top = rmax.min(radius + (12.0 * rim_width).max(2.0 * radius));
        if rim_outer < top {
            for i in 0..4 {
                push_pt(rim_outer + (top - rim_outer) * (i as f64 / 3.0));
            }
        }
        top
    } else {
        if 0.0 < rim_outer && rim_outer < rmax {
            let ratio = (rmax / rim_outer).ln();
            for i in 0..12 {
                push_pt(rim_outer * (ratio * i as f64 / 11.0).exp());
            }
        }
        rmax
    };
    push_pt(top);
    if !(top.is_finite() && top > 0.0) || pts[..n_pts].iter().any(|x| !x.is_finite()) {
        return None;
    }
    for x in &mut pts[..n_pts] {
        *x = x.clamp(0.0, top);
    }
    n_pts = sort_dedup_slice(&mut pts[..n_pts]);
    if n_pts < 2 {
        return None;
    }
    let mut buf = [0.0_f64; 48];
    let mut len = 0usize;
    for w in pts[..n_pts].windows(2) {
        buf[len] = w[0];
        buf[len + 1] = 0.5 * (w[0] + w[1]);
        len += 2;
    }
    buf[len] = top;
    len += 1;
    Some(QuadratureEdges { buf, len })
}

/// The volume change (m³) made by a crater, the integral of its axisymmetric profile over the plane out to
/// `ejecta_truncation` radii: of the crater part (`include_crater`), of the ejecta (`include_ejecta`) or of both. The integral
/// is a composite 8-point Gauss-Legendre rule over the subintervals of [`volume_quadrature_edges`]; it is 0 if the crater's
/// parameters do not give a valid set of them.
pub fn estimate_volume(
    crater: &BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
    ejecta_truncation: f64,
) -> f64 {
    if !(include_crater || include_ejecta) {
        return 0.0;
    }
    let Some(edges) = volume_quadrature_edges(
        crater,
        include_crater,
        include_ejecta,
        ejecta_truncation * crater.radius,
    ) else {
        return 0.0;
    };
    let edge_slice = edges.as_slice();
    let n = (edge_slice.len() - 1) * GL8_NODES.len();
    let mut r_stack = [0.0_f64; 48 * 8];
    let mut w_stack = [0.0_f64; 48 * 8];
    let mut idx = 0usize;
    for seg in edge_slice.windows(2) {
        let half = 0.5 * (seg[1] - seg[0]);
        let mid = 0.5 * (seg[0] + seg[1]);
        for (x, wt) in GL8_NODES.iter().zip(GL8_WEIGHTS) {
            r_stack[idx] = mid + half * x;
            w_stack[idx] = half * wt;
            idx += 1;
        }
    }
    let integrand = volume_integrand(
        ndarray::ArrayView1::from(&r_stack[..n]),
        crater,
        include_crater,
        include_ejecta,
    );
    TAU * integrand
        .iter()
        .zip(&w_stack[..n])
        .map(|(f, wt)| f * wt)
        .sum::<f64>()
}

// The morphometry of fresh lunar craters (Minton et al. 2026 in prep). The floor elevation, rim height, rim width, floor radius,
// wall curvature and floor blend relations are the fits of the ringless baseline profiles of the fresh craters
// (Lunar_Morphometry_Revisited: scripts/hfield_baseline.py and heteroskedastic_fit.py, data/morphometry_params.json), with the
// scatter between craters separated from their measurement uncertainty and modeled as normal or lognormal, whichever fits better.
// Outside the range of diameters of the data (x_min, x_max) they are extrapolated by geometric similarity. Wall curvature and
// floor blend only smooth the profile. Multiring basins are not part of these fits.
//
// The scatter of the rim height and that of the floor depth are correlated: the intrinsic correlation of the fresh craters, with
// their measurement errors (including the reference plane, which moves the rim and floor together, and the local terrain
// roughness under the rim) removed (Lunar_Morphometry_Revisited, rim_floor_correlation.py, data/rim_floor_correlation.json).
// Simple craters are restricted to smooth surroundings (terrain rms < 0.018 D), giving -0.501 (16-84% range -0.82 to -0.05);
// in transitional and complex craters, downweighting rough highland rims reduces the intrinsic rim scatter to ~6-7% and gives
// +0.734 (-0.09 to +1.00, poorly constrained because rim scatter is small).
//
// Post-relaxation vertical scaling of large basins (> 138.2 km, above Langrenus, the largest fresh complex crater in the size
// relations). Lunar peak-ring and multiring basins emerge from impact collapse in a subisostatic state and undergo viscoelastic
// mantle inflow and isostatic adjustment over ~30-150 Myr (Freed et al. 2014; Johnson et al. 2016; Trowbridge et al. 2020),
// while the two observed lunar basins with ring measurements (Schrodinger, 340 km, and Orientale, 989 km) are heavily degraded
// (class D) and partially filled by mare volcanism. Until time-dependent viscoelastic relaxation is modeled explicitly, the
// baseline "fresh" basin morphology represents the post-relaxation, pre-mare equilibrium state: horizontal dimensionless shape
// ratios (floor_radius / R, rim_width / R, wall_curvature, floor_blend) stay anchored at the upper end of the fresh
// complex-crater relations (x_max = 138.2 km), while both floor depth and rim height continue smoothly with the C^1 tangent
// power-law slope of the non-simple floor depth relation at x_max (D^0.258, preserving rim / relief = 0.343). Without
// hand-tuned anchors, this reproduces the modeled mare-free post-relaxation depths and rims of Freundlich-Sharonov (~582 km:
// floor -4.4 km, rim +2.3 km; Freed et al. 2014), Orientale (~989 km: floor -5.0 km, rim +2.6 km; Johnson et al. 2016) and
// South Pole-Aitken (~2400 km: floor -6.3 km, rim +3.3 km before 4.2 Gyr of superposed cratering, relaxing to ~-5.5 km / +2 km;
// Trowbridge et al. 2020).
//
// The floor of a non-simple crater is level (at the level of the crater's reference plane at its center), tilted by a random
// amount in a random direction: a two-dimensional normal deviate with a standard deviation in each horizontal direction of
// 0.366 (D / 50 km)^-0.380 degrees. The flat floors of fresh lunar complex craters (25-137 km) differ from the tilt of their
// surroundings by 0.43 degrees in the median at 50 km, less in larger craters, a Rayleigh-distributed magnitude (28 craters).
// Their surroundings do not predict the tilt (Lunar_Morphometry_Revisited, floor_tilt.py). Nominal craters have a level floor,
// and simple craters, whose floor follows the local topography, have no tilt.
//
// Peak rings. Central peaks open into peak rings as craters grow from 200 to 300 km (a smooth step in ln D,
// `peak_ring_fraction`). The ring radius, as a fraction of the rim radius, is 0.460 (D / 340 km)^0.107 with lognormal scatter
// 0.086: the slope and scatter are those of the inner rings of the peak-ring and multiring basins of Neumann et al. (2015),
// whose ratio is nearly constant (the innermost ring of a multiring basin is its peak ring), and the normalization is the
// geometric mean of those implied by the peak rings of Schrodinger (0.476 at 340 km) and Orientale (its Inner Rook ring, 0.498
// at 989 km) in the wedge fits (Lunar_Morphometry_Revisited, hfield_wedge_fit.py). In basicmoon's axisymmetric Gaussian ring
// profile, the azimuthal-mean ring height is 0.22 of the crater's relief (matching Schrodinger's sector median, 0.20, with
// lognormal scatter 0.18; realmoon's 3-D massif summits reach 0.40), and its width is 0.084 of the rim radius.
//
// The ring scarp of multiring basins: the nested lithosphere-cutting normal fault (Orientale's Outer Rook ring), an asymmetric
// ridge with an inward-facing face (see basicmoon.rs, scarp_function). Its radius (0.682 R, lognormal scatter 0.04) and face
// width (0.074 R) come from the wedge fits of Orientale and the middle-ring catalog of Neumann et al. (2015). Because
// normal-fault offset scales with lithospheric / basin relief rather than linearly with D (Johnson et al. 2016, 2018; Trowbridge
// et al. 2020), scarp height is 0.30 of the crater's relief (~2.3 km at Orientale and ~2.9 km at South Pole-Aitken, keeping the
// Outer Rook crest below the main rim at all basin sizes), rising smoothly from 0 to full strength across 500-650 km
// (Hertzsprung, 571 km, is the smallest lunar multiring basin; Neumann et al. 2015; Johnson et al. 2018). Beyond the largest
// crater whose rings are measured (Orientale, RING_DATA_MAX_D), the ring ratios are held at their values for Orientale and the
// scatter of the ring radii is held at its size for Orientale in m, so that megabasins do not get ring positions that vary by
// tens of km.
//
// The ejecta of multiring basins is that of the profile fit of Orientale out to 2 rim radii (giving ~2.0e6 km^3 total ejecta and
// ~0.86e6 km^3 within 1-2 R on the post-relaxation Orientale profile, consistent with Johnson et al. 2016). Across peak-ring
// basins (250-500 km), GRAIL Bouguer gravity anomalies show crustal thinning and mantle uplift turning on and growing
// continuously into multiring basins (Neumann et al. 2015; Freed et al. 2014), decoupling the post-relaxation cavity volume from
// the excavated ejecta blanket; volume conservation therefore transitions smoothly over 250-500 km into the multiring ejecta.
// Other craters start from an ejecta thickness at the rim of 0.3 of the rim height with a -3 power-law fall-off (the volume
// budget of fresh craters), which volume conservation then adjusts.
/// Lower lunar-equivalent diameter bound (m) of the simple-crater baseline morphometry fits; extrapolated by geometric similarity below.
pub const SIMPLE_X_MIN: f64 = 114.29399665688304;
/// Upper lunar-equivalent diameter bound (m) of the simple-crater baseline morphometry fits at the onset of complex craters.
pub const COMPLEX_X_MAX: f64 = 16022.720293941828;
const SIMPLE_RIM_X_MAX: f64 = 12975.633678293045;
const SIMPLE_FLOOR_COEFFS: [f64; 3] = [-4.115784500237577, 1.574138959675555, -0.03504264052700198];
const SIMPLE_RIM_COEFFS: [f64; 3] = [
    -3.6739930990795138,
    1.0253812009777203,
    0.004408136234207021,
];
const NON_SIMPLE_X_MIN: f64 = 12066.088790632175;
const NON_SIMPLE_X_MAX: f64 = 138223.21058184473;
const NON_SIMPLE_FLOOR_COEFFS: [f64; 3] = [
    6.3487768408049705,
    0.02171375483277475,
    0.009979028115964062,
];
const NON_SIMPLE_RIM_COEFFS: [f64; 3] = [
    2.112857776214976,
    0.4775540510757312,
    -0.0025583244353674824,
];
const RING_DATA_MAX_D: f64 = 988.6e3;

/// The power-law slope of the non-simple floor depth relation at its largest diameter, with which the floor depth and rim height
/// of basins continue beyond it.
fn non_simple_vertical_slope() -> f64 {
    NON_SIMPLE_FLOOR_COEFFS[1] + 2.0 * NON_SIMPLE_FLOOR_COEFFS[2] * NON_SIMPLE_X_MAX.ln()
}

/// exp of the quadratic in ln x with coefficients `c`, at x clamped to [x_min, x_max] and scaled linearly beyond.
fn loglog_quadratic(c: &[f64; 3], x: f64, x_min: f64, x_max: f64) -> f64 {
    let xc = x.clamp(x_min, x_max);
    let lx = xc.ln();
    (c[0] + c[1] * lx + c[2] * lx * lx).exp() * (x / xc)
}

/// Nominal `(floor_depth, rim_height)` in meters for a fresh simple (`simple == true`) or post-relaxation
/// non-simple (`simple == false`) crater of the given lunar-equivalent `diameter` (m).
pub fn nominal_relief(simple: bool, diameter: f64) -> (f64, f64) {
    if simple {
        (
            loglog_quadratic(&SIMPLE_FLOOR_COEFFS, diameter, SIMPLE_X_MIN, COMPLEX_X_MAX),
            loglog_quadratic(&SIMPLE_RIM_COEFFS, diameter, SIMPLE_X_MIN, SIMPLE_RIM_X_MAX),
        )
    } else {
        let dc = diameter.clamp(NON_SIMPLE_X_MIN, NON_SIMPLE_X_MAX);
        let scale = if diameter < NON_SIMPLE_X_MIN {
            diameter / NON_SIMPLE_X_MIN
        } else if diameter > NON_SIMPLE_X_MAX {
            (diameter / NON_SIMPLE_X_MAX).powf(non_simple_vertical_slope())
        } else {
            1.0
        };
        (
            loglog_quadratic(&NON_SIMPLE_FLOOR_COEFFS, dc, dc, dc) * scale,
            loglog_quadratic(&NON_SIMPLE_RIM_COEFFS, dc, dc, dc) * scale,
        )
    }
}

/// The nominal rim-to-floor relief (m) of a fresh simple crater of the given diameter (m), from the fits of its floor depth and
/// rim height (scaled by geometric similarity beyond the diameters of the data).
pub fn nominal_simple_relief(diameter: f64) -> f64 {
    let (floor_depth, rim_height) = nominal_relief(true, diameter);
    floor_depth + rim_height
}

/// The nominal post-relaxation rim-to-floor relief (m) of a non-simple lunar crater or basin of the given diameter (m): the fits
/// of its floor depth and rim height, scaled by geometric similarity below their diameters and by the post-relaxation vertical
/// slope above them.
pub fn nominal_nonsimple_relief(diameter: f64) -> f64 {
    let (floor_depth, rim_height) = nominal_relief(false, diameter);
    floor_depth + rim_height
}

/// Solve for the volume-conserving `(frac_ejrim, ejprofile)` pair for a `BasicMoonCrater`.
///
/// Exploits the exact algebraic linearity of `volume_integrand(r, include_crater=true, include_ejecta=false)` in
/// `frac_ejrim`:
///   `V(f, pej) = V_base + (1 - f) * V_uplift + f * V_ej_diff(pej)`
/// where `V_base` and `V_uplift` are integrated once per crater, and `V_ej_diff(pej)` is only nonzero on the rim blend
/// zone `[radius - rim_width, radius + rim_width]`.
pub fn solve_ejecta_volume_balance(
    crater: &BasicMoonCrater,
    ejecta_truncation: f64,
    rebound: f64,
) -> (f64, f64) {
    let mut frac_out = crater.frac_ejrim;
    let mut ejp_out = crater.ejprofile;
    if crater.rim_height <= 0.0 || !crater.radius.is_finite() || crater.radius <= 0.0 {
        return (frac_out, ejp_out);
    }

    let radius = crater.radius;
    let floor_radius = crater.floor_radius;
    let rim_width = crater.rim_width;
    let Some(edges) = volume_quadrature_edges(crater, true, false, ejecta_truncation * radius)
    else {
        return (frac_out, ejp_out);
    };

    // Precompute V_base, V_uplift, and the rim-zone quadrature points for V_ej_diff(pej)
    let inv_2rw = 1.0 / (2.0 * rim_width);
    let rim_inner = radius - rim_width;

    let mut v_base_acc = 0.0f64;
    let mut v_uplift_acc = 0.0f64;
    // Only points strictly inside (rim_inner, rim_outer) contribute to V_ej_diff(pej).
    // Stored on the stack (at most 48 subintervals * 8 = 384 total GL nodes, typically <= 48 in rim zone).
    let mut ej_zone_stack = [(0.0_f64, 0.0_f64, 0.0_f64); 96];
    let mut ej_zone_heap: Vec<(f64, f64, f64)> = Vec::new();
    let mut ej_len = 0usize;

    for seg in edges.as_slice().windows(2) {
        let a = seg[0];
        let b = seg[1];
        let half = 0.5 * (b - a);
        let mid = 0.5 * (a + b);
        for k in 0..8 {
            let r = mid + half * GL8_NODES[k];
            let wr = half * GL8_WEIGHTS[k] * r;
            let phi_rim = smootherstep((r - rim_inner) * inv_2rw);
            let scarp = scarp_function(r, crater);

            if phi_rim < 1.0 {
                let hwall = super::basicmoon::interior_wall_elevation(
                    r,
                    radius,
                    crater.floor_elevation,
                    floor_radius,
                    crater.wall_curvature,
                    crater.floor_blend,
                    rim_width,
                    crater.rim_height,
                    crater.peak_height,
                    crater.peak_width,
                    crater.peak_ring_radius,
                );
                v_base_acc += wr * ((1.0 - phi_rim) * hwall + scarp);
            } else if scarp != 0.0 {
                v_base_acc += wr * scarp;
            }

            if phi_rim > 0.0 {
                v_uplift_acc += wr * phi_rim * upliftfunc(r, radius, crater.rim_height, rim_width);
                if phi_rim < 1.0 {
                    if ej_zone_heap.is_empty() && ej_len < ej_zone_stack.len() {
                        ej_zone_stack[ej_len] = (r, wr, phi_rim);
                        ej_len += 1;
                    } else {
                        if ej_zone_heap.is_empty() {
                            ej_zone_heap.extend_from_slice(&ej_zone_stack[..ej_len]);
                        }
                        ej_zone_heap.push((r, wr, phi_rim));
                    }
                }
            }
        }
    }

    let ej_zone: &[(f64, f64, f64)] = if ej_zone_heap.is_empty() {
        &ej_zone_stack[..ej_len]
    } else {
        &ej_zone_heap
    };

    let v_base = TAU * v_base_acc;
    let v_uplift = TAU * v_uplift_acc;

    let v_ej_diff = |pej: f64| -> f64 {
        let mut acc = 0.0f64;
        for &(r, wr, phi_rim) in ej_zone {
            let ej_rim = ejecta_rim_function(r, radius, 1.0, crater.rim_height, pej, rim_width);
            let ej_prof = if r > radius { ej_rim } else { 0.0 };
            acc += wr * (phi_rim * ej_rim - ej_prof);
        }
        TAU * acc
    };

    let rim_area = TAU * crater.rim_height * radius * radius;
    let frac0 = crater.frac_ejrim;
    let frac_ref = frac0.clamp(1e-3, 1.0 - 1e-3);
    let logit0 = (frac_ref / (1.0 - frac_ref)).ln();
    let ej_ref = crater.ejprofile.clamp(EJPROFILE_LIMIT, EJPROFILE_MAX);
    let ln_p0 = (-ej_ref - 2.0).ln();

    let candidate = |f: f64, excavated: f64| -> (f64, f64, bool) {
        if excavated >= 0.0 {
            return (f64::NAN, f64::INFINITY, false);
        }
        let ejp = if f > 0.0 {
            (-2.0 - f * rim_area / (-excavated)).clamp(EJPROFILE_LIMIT, EJPROFILE_MAX)
        } else {
            EJPROFILE_LIMIT
        };
        let deposit = f * rim_area / (-ejp - 2.0);
        (ejp, (deposit + excavated).abs() / (-excavated), true)
    };

    let balanced = |imb: f64| if imb < 1e-9 { 0.0 } else { imb };

    let penalty = |f: f64, ejp: f64| -> f64 {
        if !(f > 0.0 && f < 1.0) {
            return f64::INFINITY;
        }
        let df = ((f / (1.0 - f)).ln() - logit0) / FRAC_EJRIM_LOGIT_SIGMA;
        let dp = ((-ejp - 2.0).ln() - ln_p0) / EJPROFILE_LOG_SIGMA;
        df * df + dp * dp
    };

    let evaluate_grid = |grid: &[f64], cur_ejp: f64| -> Option<(f64, f64, f64, usize)> {
        let ved = v_ej_diff(cur_ejp);
        let mut best: Option<(f64, f64, f64, f64, f64, usize)> = None;
        for (idx, &f) in grid.iter().enumerate() {
            let v = v_base + (1.0 - f) * v_uplift + f * ved;
            let (ejp, imb_raw, ok) = candidate(f, v);
            if ok {
                let key = (balanced(imb_raw), penalty(f, ejp), (f - frac0).abs());
                let replace = match best {
                    None => true,
                    Some((b0, b1, b2, _, _, _)) => {
                        key.0 < b0 || (key.0 == b0 && (key.1 < b1 || (key.1 == b1 && key.2 < b2)))
                    }
                };
                if replace {
                    best = Some((key.0, key.1, key.2, f, ejp, idx));
                }
            }
        }
        best.map(|(imb, _, _, f, ejp, idx)| (f, ejp, imb, idx))
    };

    // Coarse scan across (0, 1] on the stack
    let mut coarse_buf = [0.0_f64; 52];
    coarse_buf[0] = frac_ref;
    for i in 0..50 {
        coarse_buf[1 + i] = 0.01 + (0.99 - 0.01) * (i as f64 / 49.0);
    }
    coarse_buf[51] = 1.0;
    let coarse_len = sort_dedup_slice(&mut coarse_buf);
    let coarse = &coarse_buf[..coarse_len];

    if let Some((mut f_best, mut ejp_best, _, idx_best)) = evaluate_grid(coarse, ejp_out) {
        let lo_f = coarse[idx_best.saturating_sub(1)];
        let hi_f = coarse[(idx_best + 1).min(coarse.len() - 1)];
        let mut fine_buf = [0.0_f64; 26];
        for _ in 0..2 {
            fine_buf[0] = f_best;
            for i in 0..25 {
                fine_buf[1 + i] = lo_f + (hi_f - lo_f) * (i as f64 / 24.0);
            }
            let fine_len = sort_dedup_slice(&mut fine_buf);
            let Some((f_ref, ejp_ref, _, _)) = evaluate_grid(&fine_buf[..fine_len], ejp_best)
            else {
                break;
            };
            let prev_ejp = ejp_best;
            f_best = f_ref;
            ejp_best = ejp_ref;
            if (ejp_best - prev_ejp).abs() <= 1e-3 {
                break;
            }
        }

        // Fixed-point convergence of ejprofile at f_best
        let mut ejp = ejp_best;
        let mut imb = f64::INFINITY;
        for _ in 0..VOLUME_SOLVE_ITERATIONS {
            let v = v_base + (1.0 - f_best) * v_uplift + f_best * v_ej_diff(ejp);
            let (updated, imb_raw, excavates) = candidate(f_best, v);
            if !excavates {
                imb = f64::INFINITY;
                break;
            }
            let step = (updated - ejp).abs();
            ejp = updated;
            imb = balanced(imb_raw);
            if step <= VOLUME_SOLVE_TOLERANCE {
                break;
            }
        }
        if imb.is_finite() {
            frac_out = f_best;
            ejp_out = ejp;
        }
    }

    if rebound > 0.0 {
        let f_bal = frac_out.clamp(1e-4, 1.0 - 1e-4);
        let logit_blend = (1.0 - rebound) * (f_bal / (1.0 - f_bal)).ln()
            + rebound * (MULTIRING_FRAC_EJRIM / (1.0 - MULTIRING_FRAC_EJRIM)).ln();
        frac_out = 1.0 / (1.0 + (-logit_blend).exp());
        let ejp_bal = ejp_out.clamp(EJPROFILE_LIMIT, EJPROFILE_MAX);
        let ln_p_blend =
            (1.0 - rebound) * (-ejp_bal - 2.0).ln() + rebound * (-MULTIRING_EJPROFILE - 2.0).ln();
        ejp_out = -2.0 - ln_p_blend.exp();
    }

    (frac_out, ejp_out)
}

/// Solve for the volume-conserving `(frac_ejrim, ejprofile)` pair directly from scalar axisymmetric
/// crater profile parameters without requiring the caller to assemble a [`BasicMoonCrater`] struct.
#[allow(clippy::too_many_arguments)]
pub fn solve_ejecta_volume_balance_for_radius(
    radius: f64,
    floor_elevation: f64,
    floor_radius: f64,
    wall_curvature: f64,
    floor_blend: f64,
    rim_width: f64,
    rim_height: f64,
    frac_ejrim: f64,
    ejprofile: f64,
    peak_height: f64,
    peak_width: f64,
    peak_ring_radius: f64,
    scarp_radius: f64,
    scarp_height: f64,
    scarp_width: f64,
    ejecta_truncation: f64,
    rebound: f64,
) -> (f64, f64) {
    let crater = BasicMoonCrater {
        diameter: 2.0 * radius,
        radius,
        transient_radius: None,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        rim_width,
        rim_height,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
        peak_center_distance: 0.0,
        peak_center_bearing: 0.0,
        peak_elongation: 1.0,
        peak_elongation_bearing: 0.0,
        peak_seed: 0,
        floor_tilt: 0.0,
        floor_tilt_bearing: 0.0,
        level_floor: false,
        scarp_radius,
        scarp_height,
        scarp_width,
    };
    solve_ejecta_volume_balance(&crater, ejecta_truncation, rebound)
}

/// Sampled morphometric parameters for a [`BasicMoonCrater`].
#[derive(Clone, Copy, Debug)]
pub struct SampledBasicMoonMorphometry {
    /// Rim-crest height above the reference plane (m).
    pub rim_height: f64,
    /// Radial width parameter of the rim flank (m).
    pub rim_width: f64,
    /// Crater floor elevation relative to the reference plane (m, non-positive).
    pub floor_elevation: f64,
    /// Flat floor radius (m).
    pub floor_radius: f64,
    /// Dimensionless wall curvature parameter in `[0, 1]`.
    pub wall_curvature: f64,
    /// Dimensionless floor-to-wall fillet blend parameter in `[0, 1]`.
    pub floor_blend: f64,
    /// Fraction of rim height composed of ejecta in `[0, 1]`.
    pub frac_ejrim: f64,
    /// Exterior ejecta thickness power-law exponent (negative).
    pub ejprofile: f64,
    /// Axisymmetric central-peak or peak-ring height above the floor (m).
    pub peak_height: f64,
    /// Gaussian radial width of the central peak or peak ring (m).
    pub peak_width: f64,
    /// Radial offset of the peak ring crest from the crater center (m; `0` for central peaks).
    pub peak_ring_radius: f64,
    /// Floor tilt angle from horizontal (degrees).
    pub floor_tilt: f64,
    /// Down-dip azimuth of the floor tilt (degrees clockwise from north).
    pub floor_tilt_bearing: f64,
    /// Multiring basin fault-scarp crest radius (m; `0` if absent).
    pub scarp_radius: f64,
    /// Multiring basin fault-scarp height (m).
    pub scarp_height: f64,
    /// Multiring basin inward-facing fault-scarp width (m).
    pub scarp_width: f64,
}

#[derive(Clone, Copy)]
enum FitScale {
    LogLog,
    LogX,
}

#[derive(Clone, Copy)]
enum ScatterModel {
    Normal,
    LogNormal,
}

#[derive(Clone, Copy)]
struct MorphFit {
    coeffs: [f64; 3],
    c: f64,
    alpha: f64,
    fit_scale: FitScale,
    scatter: ScatterModel,
    x_min: f64,
    x_max: f64,
    x_ref: f64,
    upper_slope: f64,
}

#[inline]
fn eval_morph_fit(
    fit: &MorphFit,
    x: f64,
    compute_nominal: bool,
    deviate: Option<f64>,
    rng: &mut ChaCha8Rng,
) -> f64 {
    let xc = x.clamp(fit.x_min, fit.x_max);
    let xval = xc.ln();
    let poly = fit.coeffs[0] + fit.coeffs[1] * xval + fit.coeffs[2] * xval * xval;
    let y = match fit.fit_scale {
        FitScale::LogLog => poly.exp(),
        FitScale::LogX => poly,
    };
    let scale = match fit.fit_scale {
        FitScale::LogLog => {
            if x > fit.x_max {
                (x / xc).powf(fit.upper_slope)
            } else {
                x / xc
            }
        }
        FitScale::LogX => 1.0,
    };
    if compute_nominal {
        return y * scale;
    }
    let dev = deviate.unwrap_or_else(|| standard_normal(rng));
    match fit.scatter {
        ScatterModel::LogNormal => {
            let sigma_ln = (fit.c + fit.alpha * (xc.ln() - fit.x_ref)).exp().sqrt();
            y * (sigma_ln * dev).exp() * scale
        }
        ScatterModel::Normal => {
            let sigma = match fit.fit_scale {
                FitScale::LogLog => (0.5 * fit.c).exp() * y.powf(0.5 * fit.alpha),
                FitScale::LogX => (fit.c + fit.alpha * y).max(0.0).sqrt(),
            };
            (y + sigma * dev) * scale
        }
    }
}

#[inline]
fn log_step(diameter: f64, lo: f64, hi: f64) -> f64 {
    smoothstep((diameter / lo).ln() / (hi / lo).ln())
}

/// How far the central peak of a crater of the given diameter (m) has opened into a peak ring: 0 for a central peak below
/// 200 km, rising smoothly (in ln D) to 1 for a peak ring at 300 km.
pub fn peak_ring_fraction(diameter: f64) -> f64 {
    log_step(diameter, 200e3, 300e3)
}

/// Morphometric parameters of a [`BasicMoonCrater`] that are given rather than sampled (see
/// [`sample_basicmoon_morphometry`]).
#[derive(Clone, Copy, Debug, Default)]
pub struct MorphometryOverrides {
    /// Explicit rim height override (m).
    pub rim_height: Option<f64>,
    /// Explicit rim width override (m).
    pub rim_width: Option<f64>,
    /// Explicit floor elevation override (m).
    pub floor_elevation: Option<f64>,
    /// Explicit floor radius override (m).
    pub floor_radius: Option<f64>,
    /// Explicit wall curvature override (`[0, 1]`).
    pub wall_curvature: Option<f64>,
    /// Explicit floor-to-wall blend override (`[0, 1]`).
    pub floor_blend: Option<f64>,
    /// Explicit ejecta rim fraction override (`[0, 1]`).
    pub frac_ejrim: Option<f64>,
    /// Explicit ejecta power-law exponent override.
    pub ejprofile: Option<f64>,
    /// Explicit central-peak / peak-ring height override (m).
    pub peak_height: Option<f64>,
    /// Explicit central-peak / peak-ring width override (m).
    pub peak_width: Option<f64>,
    /// Explicit peak-ring radius override (m).
    pub peak_ring_radius: Option<f64>,
    /// Explicit floor tilt override (degrees).
    pub floor_tilt: Option<f64>,
    /// Explicit floor tilt azimuth override (degrees).
    pub floor_tilt_bearing: Option<f64>,
    /// Explicit multiring scarp radius override (m).
    pub scarp_radius: Option<f64>,
    /// Explicit multiring scarp height override (m).
    pub scarp_height: Option<f64>,
    /// Explicit multiring scarp width override (m).
    pub scarp_width: Option<f64>,
}

/// The settings of [`sample_basicmoon_morphometry`] that are the same for every crater of a morphology.
#[derive(Clone, Copy, Debug)]
pub struct MorphometrySettings {
    /// The range of diameters of the fits (m); craters outside it are scaled from its ends by geometric similarity.
    pub valid_d_min: f64,
    /// Upper valid diameter bound (m).
    pub valid_d_max: f64,
    /// Use the nominal values instead of drawing the scatter between craters.
    pub compute_nominal: bool,
    /// Adjust the ejecta (`frac_ejrim` and `ejprofile`) so that its volume balances the volume excavated by the crater.
    pub conserve_volume: bool,
    /// The central peak is part of the profile, and so of its volume.
    pub peak_in_profile: bool,
    /// The ejecta is truncated at this many crater radii.
    pub ejecta_truncation: f64,
    /// Nominal simple-to-complex transition diameter (m) of the target body (defaults to [`LUNAR_TRANSITION_DIAMETER`]).
    pub transition_diameter: f64,
}

impl Default for MorphometrySettings {
    fn default() -> Self {
        Self {
            valid_d_min: 0.0,
            valid_d_max: f64::INFINITY,
            compute_nominal: false,
            conserve_volume: true,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter: LUNAR_TRANSITION_DIAMETER,
        }
    }
}

/// Sample the morphometric parameters of a `BasicMoonCrater` that are not given in `given`, and solve the volume balance of
/// its ejecta (when `settings.conserve_volume` is set), from the fits of the fresh lunar craters.
///
/// A given floor radius is limited to 0.8 of the crater radius and a given `frac_ejrim` to [0, 1]; other given values are
/// used as they are. The scatter is drawn from a generator seeded by `seed`, so a crater's parameters do not depend on the
/// order craters are made in.
pub fn sample_basicmoon_morphometry(
    diameter: f64,
    morphology_type: &str,
    settings: &MorphometrySettings,
    given: &MorphometryOverrides,
    seed: u64,
) -> SampledBasicMoonMorphometry {
    let MorphometrySettings {
        valid_d_min,
        valid_d_max,
        compute_nominal,
        conserve_volume,
        peak_in_profile,
        ejecta_truncation,
        transition_diameter,
    } = *settings;
    let dtr_scale = if transition_diameter.is_finite() && transition_diameter > 0.0 {
        transition_diameter / LUNAR_TRANSITION_DIAMETER
    } else {
        1.0
    };
    let non_simple_vslope = non_simple_vertical_slope();

    let non_simple = matches!(
        morphology_type,
        "complex" | "transitional" | "basin" | "multiring" | "peakring" | "ring"
    );

    let floor_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_FLOOR_COEFFS,
            c: -3.903011957102923,
            alpha: -0.6348887683921897,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 10.307779387257977,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: SIMPLE_FLOOR_COEFFS,
            c: -4.003551710543034,
            alpha: -0.24092565829051385,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: SIMPLE_X_MIN,
            x_max: COMPLEX_X_MAX,
            x_ref: 8.335113280327867,
            upper_slope: 1.0,
        }
    };
    let rim_h_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_RIM_COEFFS,
            c: -9.007638038608743,
            alpha: 2.550484535104239,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: SIMPLE_RIM_COEFFS,
            c: -5.709420265801277,
            alpha: -0.18159490492927,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: SIMPLE_X_MIN,
            x_max: SIMPLE_RIM_X_MAX,
            x_ref: 7.852668632491859,
            upper_slope: 1.0,
        }
    };
    let rim_w_fit = if non_simple {
        MorphFit {
            coeffs: [9.044883395521492, -1.1108949472398315, 0.0936912582497234],
            c: -2.545416982743333,
            alpha: 1.9388175297901658,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [-3.289495432318836, 1.5383435600298945, -0.0438595965781261],
            c: -3.155826360848702,
            alpha: 1.9751685362100662,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: SIMPLE_X_MIN,
            x_max: COMPLEX_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_r_fit = if non_simple {
        MorphFit {
            coeffs: [
                -16.882799641356897,
                3.7690919447264286,
                -0.12242576069963146,
            ],
            c: 3.7250189109947103,
            alpha: 1.1260927639415834,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [
                -2.4631738717426557,
                0.8951676297297934,
                0.016548688629494743,
            ],
            c: -2.819582800594232,
            alpha: -0.4840456236602716,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: SIMPLE_X_MIN,
            x_max: COMPLEX_X_MAX,
            x_ref: 8.335113280327867,
            upper_slope: 1.0,
        }
    };
    let wall_c_fit = if non_simple {
        MorphFit {
            coeffs: [8.031197445263338, -1.5810202913854494, 0.07853711337384718],
            c: -5.233560848805641,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [
                -0.055205712724975625,
                0.11362728833214836,
                -0.010411912613283177,
            ],
            c: -4.965340640933487,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: SIMPLE_X_MIN,
            x_max: COMPLEX_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_b_fit = if non_simple {
        MorphFit {
            coeffs: [-8.478517898186873, 1.7810165797883137, -0.0851558979964427],
            c: -3.8139671425551325,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [
                0.9162582900425503,
                -0.07001413686340441,
                0.0037633544718585358,
            ],
            c: -3.287714221673526,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: SIMPLE_X_MIN,
            x_max: COMPLEX_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let peak_h_fit = MorphFit {
        coeffs: [3446.114633388009, -888.9879125470408, 58.43540553673689],
        c: 49177.29323139237,
        alpha: 108.72351648253827,
        fit_scale: FitScale::LogX,
        scatter: ScatterModel::Normal,
        x_min: 0.0,
        x_max: NON_SIMPLE_X_MAX,
        x_ref: 0.0,
        upper_slope: 1.0,
    };
    let peak_w_fit = MorphFit {
        coeffs: [370074.37674616196, -73224.92406382009, 3630.2460325568773],
        c: 3843578.4915611,
        alpha: 252.2461102371035,
        fit_scale: FitScale::LogX,
        scatter: ScatterModel::Normal,
        x_min: 0.0,
        x_max: NON_SIMPLE_X_MAX,
        x_ref: 0.0,
        upper_slope: 1.0,
    };

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let radius = 0.5 * diameter;
    let diameter_m = diameter.clamp(valid_d_min, valid_d_max);
    let fcorrection = diameter / diameter_m;
    let d_eq = diameter / dtr_scale;
    let d_eq_m = diameter_m / dtr_scale;

    let (rim_dev, floor_dev) = if !compute_nominal {
        let rho = if non_simple { 0.734 } else { -0.501 };
        let z0 = standard_normal(&mut rng);
        let z1 = standard_normal(&mut rng);
        (Some(z0), Some(rho * z0 + (1.0 - rho * rho).sqrt() * z1))
    } else {
        (None, None)
    };

    let min_rim_frac = if non_simple { 0.0041 } else { 0.0291 };
    let (min_rim, rim_fcorr) = if non_simple && d_eq > NON_SIMPLE_X_MAX {
        (
            dtr_scale
                * min_rim_frac
                * 0.5
                * NON_SIMPLE_X_MAX
                * (d_eq / NON_SIMPLE_X_MAX).powf(non_simple_vslope),
            fcorrection.powf(non_simple_vslope),
        )
    } else {
        (min_rim_frac * radius, fcorrection)
    };
    let rim_height = given.rim_height.unwrap_or_else(|| {
        (eval_morph_fit(&rim_h_fit, d_eq_m, compute_nominal, rim_dev, &mut rng)
            * dtr_scale
            * rim_fcorr)
            .max(min_rim)
    });

    let min_rw_frac = if non_simple { 0.0520 } else { 0.1489 };
    let rim_width = given.rim_width.unwrap_or_else(|| {
        (eval_morph_fit(&rim_w_fit, d_eq_m, compute_nominal, None, &mut rng)
            * dtr_scale
            * fcorrection)
            .max(min_rw_frac * radius)
    });

    let (default_frac_ejrim, default_ejprofile) = if morphology_type == "multiring" {
        (MULTIRING_FRAC_EJRIM, MULTIRING_EJPROFILE)
    } else {
        (if rim_height > 0.0 { 0.3 } else { 0.0 }, -3.0)
    };
    let frac_ejrim = given
        .frac_ejrim
        .unwrap_or(default_frac_ejrim)
        .clamp(0.0, 1.0);
    let ejprofile = given.ejprofile.unwrap_or(default_ejprofile);

    let floor_fcorr = if non_simple && d_eq > NON_SIMPLE_X_MAX {
        fcorrection.powf(non_simple_vslope)
    } else {
        fcorrection
    };
    let floor_elevation = given.floor_elevation.unwrap_or_else(|| {
        (-eval_morph_fit(&floor_fit, d_eq_m, compute_nominal, floor_dev, &mut rng)
            * dtr_scale
            * floor_fcorr)
            .min(0.0)
    });

    let min_fr_frac = if non_simple { 0.2850 } else { 0.0119 };
    let floor_radius = given
        .floor_radius
        .unwrap_or_else(|| {
            (eval_morph_fit(&floor_r_fit, d_eq_m, compute_nominal, None, &mut rng)
                * dtr_scale
                * fcorrection)
                .max(min_fr_frac * radius)
        })
        .min(0.8 * radius);

    let peaked = matches!(morphology_type, "complex" | "multiring");
    let ring_fraction = peak_ring_fraction(d_eq);
    let peak_height = if let Some(h) = given.peak_height {
        h
    } else if peaked {
        let central_h = (eval_morph_fit(&peak_h_fit, d_eq_m, compute_nominal, None, &mut rng)
            * dtr_scale)
            .max(0.0);
        if ring_fraction > 0.0 {
            let mut ring_h = 0.22 * (rim_height - floor_elevation).max(0.0);
            if !compute_nominal {
                ring_h *= (0.18 * standard_normal(&mut rng)).exp();
            }
            (1.0 - ring_fraction) * central_h + ring_fraction * ring_h
        } else {
            central_h
        }
    } else {
        0.0
    };
    let peak_width = if let Some(w) = given.peak_width {
        w
    } else if peaked {
        let central_w = (eval_morph_fit(&peak_w_fit, d_eq_m, compute_nominal, None, &mut rng)
            * dtr_scale)
            .max(0.0);
        (1.0 - ring_fraction) * central_w + ring_fraction * 0.084 * radius
    } else {
        0.0
    };
    let peak_ring_radius = if let Some(r) = given.peak_ring_radius {
        r
    } else if peak_height > 0.0 && ring_fraction > 0.0 {
        let mut ratio = 0.460 * (d_eq.min(RING_DATA_MAX_D) / 340.2e3).powf(0.107);
        if !compute_nominal {
            ratio *= (0.086 * (RING_DATA_MAX_D / d_eq).min(1.0) * standard_normal(&mut rng)).exp();
        }
        ring_fraction * ratio * radius
    } else {
        0.0
    };

    let (floor_tilt, floor_tilt_bearing) = match (given.floor_tilt, given.floor_tilt_bearing) {
        (Some(t), Some(b)) => (t, b),
        (t, b) => {
            let (east, north) = if compute_nominal || morphology_type == "simple" {
                (0.0, 0.0)
            } else {
                let sigma = 0.366 * (d_eq / 50e3).powf(-0.380);
                (
                    sigma * standard_normal(&mut rng),
                    sigma * standard_normal(&mut rng),
                )
            };
            (
                t.unwrap_or_else(|| east.hypot(north)),
                b.unwrap_or_else(|| east.atan2(north).to_degrees().rem_euclid(360.0)),
            )
        }
    };

    let wall_curvature = given.wall_curvature.unwrap_or_else(|| {
        eval_morph_fit(&wall_c_fit, d_eq_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0)
    });
    let floor_blend = given.floor_blend.unwrap_or_else(|| {
        eval_morph_fit(&floor_b_fit, d_eq_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0)
    });

    let (scarp_radius, scarp_height, scarp_width) =
        match (given.scarp_radius, given.scarp_height, given.scarp_width) {
            (Some(r), Some(h), Some(w)) => (r, h, w),
            (r, h, w) => {
                let layout = if morphology_type == "multiring" {
                    let mut ratio = 0.682;
                    if !compute_nominal {
                        ratio *=
                            (0.04 * (RING_DATA_MAX_D / d_eq).min(1.0) * standard_normal(&mut rng))
                                .exp();
                    }
                    let h = 0.30
                        * (rim_height - floor_elevation).max(0.0)
                        * log_step(d_eq, 500e3, 650e3);
                    (ratio * radius, h, 0.074 * radius)
                } else {
                    (0.0, 0.0, 0.0)
                };
                (
                    r.unwrap_or(layout.0),
                    h.unwrap_or(layout.1),
                    w.unwrap_or(layout.2),
                )
            }
        };

    let mut sampled = SampledBasicMoonMorphometry {
        rim_height,
        rim_width,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
        floor_tilt,
        floor_tilt_bearing,
        scarp_radius,
        scarp_height,
        scarp_width,
    };
    let rebound = if scarp_radius > 0.0 {
        1.0
    } else {
        log_step(d_eq, REBOUND_ONSET.0, REBOUND_ONSET.1)
    };
    if conserve_volume && rebound < 1.0 {
        let mut crater = sampled.crater(diameter, morphology_type);
        if !peak_in_profile {
            crater.peak_height = 0.0;
        }
        (sampled.frac_ejrim, sampled.ejprofile) =
            solve_ejecta_volume_balance(&crater, ejecta_truncation, rebound);
    }
    sampled
}

impl SampledBasicMoonMorphometry {
    /// Canonical parameter names in the exact order returned by [`Self::to_array`].
    pub const PARAMETER_NAMES: [&'static str; 16] = [
        "rim_height",
        "rim_width",
        "floor_elevation",
        "floor_radius",
        "wall_curvature",
        "floor_blend",
        "frac_ejrim",
        "ejprofile",
        "peak_height",
        "peak_width",
        "peak_ring_radius",
        "floor_tilt",
        "floor_tilt_bearing",
        "scarp_radius",
        "scarp_height",
        "scarp_width",
    ];

    /// Pack the 16 morphometric parameters into a fixed-size array ordered by [`Self::PARAMETER_NAMES`].
    #[inline]
    pub fn to_array(&self) -> [f64; 16] {
        [
            self.rim_height,
            self.rim_width,
            self.floor_elevation,
            self.floor_radius,
            self.wall_curvature,
            self.floor_blend,
            self.frac_ejrim,
            self.ejprofile,
            self.peak_height,
            self.peak_width,
            self.peak_ring_radius,
            self.floor_tilt,
            self.floor_tilt_bearing,
            self.scarp_radius,
            self.scarp_height,
            self.scarp_width,
        ]
    }
    /// The basic crater of these parameters with the given diameter (m) and morphology type, its peak round and centered.
    pub fn crater(&self, diameter: f64, morphology_type: &str) -> BasicMoonCrater {
        BasicMoonCrater {
            diameter,
            radius: 0.5 * diameter,
            transient_radius: None,
            floor_elevation: self.floor_elevation,
            floor_radius: self.floor_radius,
            wall_curvature: self.wall_curvature,
            floor_blend: self.floor_blend,
            rim_width: self.rim_width,
            rim_height: self.rim_height,
            frac_ejrim: self.frac_ejrim,
            ejprofile: self.ejprofile,
            peak_height: self.peak_height,
            peak_width: self.peak_width,
            peak_ring_radius: self.peak_ring_radius,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt: self.floor_tilt,
            floor_tilt_bearing: self.floor_tilt_bearing,
            level_floor: morphology_type != "simple",
            scarp_radius: self.scarp_radius,
            scarp_height: self.scarp_height,
            scarp_width: self.scarp_width,
        }
    }
}

// The central peaks and peak rings of realmoon craters (built on the surface by the central peak model, see central_peak.rs).
// The height of an isolated central peak above the floor, as a fraction of the crater's relief (rim height + floor depth),
// follows the peaks of the fresh craters of 36-139 km measured at the native SLDEM2015 spacing: 0.259 (D / 60 km)^0.89 with
// lognormal scatter 0.44, held at its 139 km value above and extrapolated below. As central peaks open into peak rings across
// 200-300 km (see `peak_ring_fraction`), summit heights transition smoothly to REALMOON_PEAK_RING_HEIGHT_RELIEF = 0.40 of the
// post-relaxation relief with tighter scatter 0.18 (a 360-degree ring of dozens of massifs averages out single-peak variance,
// and the 3-D massif summits stand ~1.75x above the azimuthal-mean Gaussian ring height, giving ~2.3 km massifs in
// Schrodinger and ~3.1 km Inner Rook massifs in Orientale; peak_model_calibrate.py), with extreme Monte Carlo draws capped
// below the rim.
const REALMOON_PEAK_HEIGHT_RELIEF: f64 = 0.259;
const REALMOON_PEAK_HEIGHT_D_REF: f64 = 60e3;
const REALMOON_PEAK_HEIGHT_EXPONENT: f64 = 0.89;
const REALMOON_PEAK_HEIGHT_SIGMA_LN: f64 = 0.44;
const REALMOON_PEAK_HEIGHT_D_MAX: f64 = 139e3;
const REALMOON_PEAK_RING_HEIGHT_RELIEF: f64 = 0.40;
const REALMOON_PEAK_RING_HEIGHT_SIGMA_LN: f64 = 0.18;
const REALMOON_PEAK_MAX_RELIEF: f64 = 0.85;
const REALMOON_PEAK_RING_MAX_RELIEF: f64 = 0.65;
/// The width (standard deviation) of a central peak and of a peak ring, in crater radii.
const REALMOON_PEAK_WIDTH: f64 = 0.108;
const REALMOON_PEAK_RING_WIDTH: f64 = 0.134;
/// The offset of a peak's center from the crater center: a two-dimensional Gaussian of this many envelope widths in each
/// direction (that of the peak model's calibration, central_peak.rs, PeakModel::offset_sigma), unrelated to the impact
/// direction.
const REALMOON_PEAK_OFFSET_SIGMA: f64 = 0.65;
/// The logarithm of the elongation of a central peak (the ratio of its long to its short axis) is this many times a half-normal
/// deviate, truncated at REALMOON_PEAK_MAX_ELONGATION (those of the peak model, central_peak.rs, fitted to the axis ratios of the
/// isolated central peaks of fresh lunar craters; beyond the truncation the model's peaks become long ridges, more elongated
/// than any observed).
const REALMOON_PEAK_ELONGATION_SIGMA: f64 = 0.55;
const REALMOON_PEAK_MAX_ELONGATION: f64 = 3.0;

/// The summit height (m) of the central peak or peak ring of a crater of the given diameter (m) and relief (rim height + floor
/// depth, m) above its floor, with the lognormal scatter of `deviate` (a standard normal deviate; None for the nominal height).
pub fn realmoon_peak_height(diameter: f64, relief: f64, deviate: Option<f64>) -> f64 {
    let d = diameter.min(REALMOON_PEAK_HEIGHT_D_MAX);
    let central = REALMOON_PEAK_HEIGHT_RELIEF
        * (d / REALMOON_PEAK_HEIGHT_D_REF).powf(REALMOON_PEAK_HEIGHT_EXPONENT);
    let f = peak_ring_fraction(diameter);
    let ratio = (1.0 - f) * central + f * REALMOON_PEAK_RING_HEIGHT_RELIEF;
    let sigma_ln =
        (1.0 - f) * REALMOON_PEAK_HEIGHT_SIGMA_LN + f * REALMOON_PEAK_RING_HEIGHT_SIGMA_LN;
    let height = ratio * relief * deviate.map_or(1.0, |z| (sigma_ln * z).exp());
    let max_ratio = (1.0 - f) * REALMOON_PEAK_MAX_RELIEF + f * REALMOON_PEAK_RING_MAX_RELIEF;
    height.max(0.0).min(max_ratio * relief.max(0.0))
}

/// The parameters of the central peak or peak ring of a realmoon crater, and the seeds of its shape.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RealMoonPeak {
    /// Summit height of the central peak or peak-ring massifs above the floor (m).
    pub peak_height: f64,
    /// Gaussian radial envelope width of the peak or peak ring (m).
    pub peak_width: f64,
    /// Radius of the peak-ring crest from the crater center (m; `0` for isolated central peaks).
    pub peak_ring_radius: f64,
    /// Horizontal offset distance of the peak center from the crater center (m).
    pub peak_center_distance: f64,
    /// Azimuth of the peak-center offset (degrees clockwise from north).
    pub peak_center_bearing: f64,
    /// Major-to-minor axis ratio of the central peak (`>= 1.0`).
    pub peak_elongation: f64,
    /// Azimuth of the central-peak major axis (degrees clockwise from north).
    pub peak_elongation_bearing: f64,
    /// Deterministic PRNG seed for 3-D central-peak column synthesis.
    pub peak_seed: u64,
    /// Deterministic PRNG seed for H-field rim/wall/texture synthesis.
    pub hfield_seed: u64,
}

/// Values of [`RealMoonPeak`] that are given rather than drawn.
#[derive(Clone, Copy, Debug, Default)]
pub struct RealMoonPeakGiven {
    /// Optional explicit summit height override (m).
    pub peak_height: Option<f64>,
    /// Optional explicit peak-center offset distance override (m).
    pub peak_center_distance: Option<f64>,
    /// Optional explicit peak-center offset bearing override (degrees).
    pub peak_center_bearing: Option<f64>,
    /// Optional explicit central-peak elongation ratio override.
    pub peak_elongation: Option<f64>,
    /// Optional explicit central-peak elongation bearing override (degrees).
    pub peak_elongation_bearing: Option<f64>,
    /// Optional explicit 3-D peak noise seed override.
    pub peak_seed: Option<u64>,
    /// Optional explicit H-field seed override.
    pub hfield_seed: Option<u64>,
}

/// The central peak or peak ring and the seeds of a new realmoon crater, from its basic morphometry `m`.
///
/// Transitional and complex craters and multiring basins get a peak (unless a height is given, in which case the basic width
/// and ring radius are kept): its height from [`realmoon_peak_height`], its width blending from that of a central peak to that
/// of a peak ring as it opens. Craters without a peak get none. Without `monte_carlo`, the peak is centered and round and the
/// seeds are 0; otherwise the seed of the crater's shape is drawn, and a peak gets a random offset, elongation (central peaks;
/// rings stay circular through the peak model) and bearing, and the seed of its noise. Given values are kept.
pub fn sample_realmoon_peak<R: rand::Rng + ?Sized>(
    rng: &mut R,
    diameter: f64,
    morphology_type: &str,
    m: &SampledBasicMoonMorphometry,
    monte_carlo: bool,
    given: &RealMoonPeakGiven,
) -> Result<RealMoonPeak> {
    sample_realmoon_peak_scaled(
        rng,
        diameter,
        LUNAR_TRANSITION_DIAMETER,
        morphology_type,
        m,
        monte_carlo,
        given,
    )
}

/// Same as [`sample_realmoon_peak`], scaling diameter regime transitions by `transition_diameter / LUNAR_TRANSITION_DIAMETER`.
pub fn sample_realmoon_peak_scaled<R: rand::Rng + ?Sized>(
    rng: &mut R,
    diameter: f64,
    transition_diameter: f64,
    morphology_type: &str,
    m: &SampledBasicMoonMorphometry,
    monte_carlo: bool,
    given: &RealMoonPeakGiven,
) -> Result<RealMoonPeak> {
    sample_realmoon_peak_from_scalars(
        rng,
        diameter,
        transition_diameter,
        morphology_type,
        m.rim_height,
        m.floor_elevation,
        m.peak_width,
        m.peak_ring_radius,
        monte_carlo,
        given,
    )
}

/// Sample a [`RealMoonPeak`] directly from scalar `(rim_height, floor_elevation, peak_width, peak_ring_radius)`
/// values without constructing a full [`SampledBasicMoonMorphometry`] struct.
#[allow(clippy::too_many_arguments)]
pub fn sample_realmoon_peak_from_scalars<R: rand::Rng + ?Sized>(
    rng: &mut R,
    diameter: f64,
    transition_diameter: f64,
    morphology_type: &str,
    rim_height: f64,
    floor_elevation: f64,
    peak_width: f64,
    peak_ring_radius: f64,
    monte_carlo: bool,
    given: &RealMoonPeakGiven,
) -> Result<RealMoonPeak> {
    let radius = 0.5 * diameter;
    let dtr_scale = if transition_diameter.is_finite() && transition_diameter > 0.0 {
        transition_diameter / LUNAR_TRANSITION_DIAMETER
    } else {
        1.0
    };
    let d_eq = diameter / dtr_scale;
    let (peak_height, peak_width, peak_ring_radius) = match given.peak_height {
        Some(h) => (h, peak_width, peak_ring_radius),
        None if matches!(morphology_type, "transitional" | "complex" | "multiring") => {
            let deviate = monte_carlo.then(|| crate::rng::standard_normal(rng));
            let f = peak_ring_fraction(d_eq);
            (
                realmoon_peak_height(d_eq, rim_height - floor_elevation, deviate),
                ((1.0 - f) * REALMOON_PEAK_WIDTH + f * REALMOON_PEAK_RING_WIDTH) * radius,
                peak_ring_radius,
            )
        }
        None => (0.0, 0.0, 0.0),
    };
    let mut peak = RealMoonPeak {
        peak_height,
        peak_width,
        peak_ring_radius,
        peak_center_distance: given.peak_center_distance.unwrap_or(0.0),
        peak_center_bearing: given.peak_center_bearing.unwrap_or(0.0),
        peak_elongation: given.peak_elongation.unwrap_or(1.0),
        peak_elongation_bearing: given.peak_elongation_bearing.unwrap_or(0.0),
        peak_seed: given.peak_seed.unwrap_or(0),
        hfield_seed: given.hfield_seed.unwrap_or(0),
    };
    if !monte_carlo {
        return Ok(peak);
    }
    let seed = |rng: &mut R| crate::rng::integer(rng, 0, 1 << 63).map(|v| v as u64);
    if given.hfield_seed.is_none() {
        peak.hfield_seed = seed(rng)?;
    }
    if peak_height > 0.0 {
        if given.peak_center_distance.is_none() || given.peak_center_bearing.is_none() {
            let sigma = REALMOON_PEAK_OFFSET_SIGMA * peak_width;
            let (dx, dy) = (
                sigma * crate::rng::standard_normal(rng),
                sigma * crate::rng::standard_normal(rng),
            );
            peak.peak_center_distance = given.peak_center_distance.unwrap_or(dx.hypot(dy));
            peak.peak_center_bearing = given
                .peak_center_bearing
                .unwrap_or(dx.atan2(dy).to_degrees().rem_euclid(360.0));
        }
        if given.peak_elongation.is_none() {
            let max_log = REALMOON_PEAK_MAX_ELONGATION.ln();
            let log_ratio = loop {
                let v = REALMOON_PEAK_ELONGATION_SIGMA * crate::rng::standard_normal(rng).abs();
                if v <= max_log {
                    break v;
                }
            };
            peak.peak_elongation = log_ratio.exp();
        }
        if given.peak_elongation_bearing.is_none() {
            peak.peak_elongation_bearing = crate::rng::uniform(rng, 0.0, 180.0);
        }
        if given.peak_seed.is_none() {
            peak.peak_seed = seed(rng)?;
        }
    }
    Ok(peak)
}

/// A new crater of the basic (or realistic) lunar morphology: its impact, its morphometry and, for the realistic morphology,
/// its central peak or peak ring and seeds.
#[derive(Clone, Copy, Debug)]
pub struct NewCrater {
    /// Sampled impact kinematics, cavity scaling, and morphological regime.
    pub impact: Impact,
    /// Sampled axisymmetric baseline morphometry.
    pub morphometry: SampledBasicMoonMorphometry,
    /// Sampled 3-D central peak / peak ring and H-field seeds when `realmoon` is enabled.
    pub peak: Option<RealMoonPeak>,
}

/// New craters of the given sizes (m), one after the other from the same generator, with nothing given.
///
/// For each crater the draws are those of making it alone: its impact ([`ImpactModel::sample`]), then the seed of its
/// morphometry (Monte Carlo only), then, with `realmoon`, its peak ([`sample_realmoon_peak`]). The morphometry is nominal
/// unless the impact model is Monte Carlo (`settings.compute_nominal` is ignored).
pub fn sample_new_craters<R: rand::Rng + ?Sized>(
    rng: &mut R,
    model: &ImpactModel,
    kind: SizeKind,
    sizes: &[f64],
    settings: &MorphometrySettings,
    realmoon: bool,
) -> Result<Vec<NewCrater>> {
    let mc = model.monte_carlo;
    let dtr = if settings.transition_diameter.is_finite() && settings.transition_diameter > 0.0 {
        settings.transition_diameter
    } else {
        model.final_scaling.transition_nominal
    };
    let settings = MorphometrySettings {
        compute_nominal: !mc,
        transition_diameter: dtr,
        ..*settings
    };
    let no_impact = Given::default();
    let no_morphometry = MorphometryOverrides::default();
    let no_peak = RealMoonPeakGiven::default();
    sizes
        .iter()
        .map(|&size| {
            let impact = model.sample(rng, kind, size, &no_impact)?;
            let seed = if mc {
                crate::rng::integer(rng, 0, 1 << 63)? as u64
            } else {
                0
            };
            let morphology_type = impact.morphology_type.as_str();
            let morphometry = sample_basicmoon_morphometry(
                impact.diameter,
                morphology_type,
                &settings,
                &no_morphometry,
                seed,
            );
            let peak = if realmoon {
                Some(sample_realmoon_peak_scaled(
                    rng,
                    impact.diameter,
                    dtr,
                    morphology_type,
                    &morphometry,
                    mc,
                    &no_peak,
                )?)
            } else {
                None
            };
            Ok(NewCrater {
                impact,
                morphometry,
                peak,
            })
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::morphology::basicmoon::{VALID_DIAMETER_MAX, VALID_DIAMETER_MIN};
    use crate::scaling::LUNAR_TRANSITION_DIAMETER;

    fn default_settings(compute_nominal: bool) -> MorphometrySettings {
        MorphometrySettings {
            valid_d_min: VALID_DIAMETER_MIN,
            valid_d_max: VALID_DIAMETER_MAX,
            compute_nominal,
            conserve_volume: true,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter: LUNAR_TRANSITION_DIAMETER,
        }
    }

    #[test]
    fn sample_morphometry_regimes_and_overrides() {
        let nominal = default_settings(true);
        let no_given = MorphometryOverrides::default();

        let simple = sample_basicmoon_morphometry(1_000.0, "simple", &nominal, &no_given, 42);
        assert!(simple.rim_height > 0.0);
        assert!(simple.floor_elevation < 0.0);
        assert!(simple.floor_radius > 0.0 && simple.floor_radius < 500.0);
        assert_eq!(simple.peak_height, 0.0);
        assert_eq!(simple.scarp_radius, 0.0);

        let complex = sample_basicmoon_morphometry(50_000.0, "complex", &nominal, &no_given, 42);
        assert!(complex.rim_height > 0.0);
        assert!(complex.floor_elevation < 0.0);
        assert!(complex.peak_height > 0.0);
        assert!(complex.peak_width > 0.0);

        let multiring =
            sample_basicmoon_morphometry(700_000.0, "multiring", &nominal, &no_given, 42);
        assert!(
            multiring.scarp_radius > multiring.peak_ring_radius
                && multiring.scarp_radius < 350_000.0
        );
        assert!(multiring.scarp_height > 0.0);
        assert!(multiring.peak_ring_radius > 0.0);

        // Monte Carlo draw with same seed is deterministic and produces finite positive dimensions
        let mc = default_settings(false);
        let mc_a = sample_basicmoon_morphometry(10_000.0, "simple", &mc, &no_given, 12345);
        let mc_b = sample_basicmoon_morphometry(10_000.0, "simple", &mc, &no_given, 12345);
        assert_eq!(mc_a.rim_height, mc_b.rim_height);
        assert_eq!(mc_a.floor_elevation, mc_b.floor_elevation);

        // Explicit overrides take precedence
        let overrides = MorphometryOverrides {
            rim_height: Some(123.0),
            floor_elevation: Some(-456.0),
            ..Default::default()
        };
        let custom = sample_basicmoon_morphometry(2_000.0, "simple", &nominal, &overrides, 0);
        assert_eq!(custom.rim_height, 123.0);
        assert_eq!(custom.floor_elevation, -456.0);
    }

    #[test]
    fn nominal_relief_increases_with_diameter() {
        let r_1km = nominal_simple_relief(1_000.0);
        let r_5km = nominal_simple_relief(5_000.0);
        let r_50km = nominal_nonsimple_relief(50_000.0);
        assert!(r_1km > 100.0 && r_5km > r_1km && r_50km > r_5km);
    }
}
