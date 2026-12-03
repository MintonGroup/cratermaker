//! Lunar crater morphometry sampling and ejecta volume-balance solver.

use crate::morphology::basicmoon::{
    BasicMoonCrater, RIM_CAP_WIDTH, ejecta_rim_function, floorfunc, quintic_hermite,
    scarp_function, upliftfunc, wallfunc, wallfunc_derivatives,
};
use crate::morphology::{smooth_positive_part, smootherstep, standard_normal};
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use std::f64::consts::TAU;

/// 8-point Gauss-Legendre nodes and weights on [-1, 1] (matching `np.polynomial.legendre.leggauss(8)`).
pub(crate) const GL8_NODES: [f64; 8] = [
    -0.9602898564975363,
    -0.7966664774136267,
    -0.5255324099163290,
    -0.1834346424956498,
    0.1834346424956498,
    0.5255324099163290,
    0.7966664774136267,
    0.9602898564975363,
];
pub(crate) const GL8_WEIGHTS: [f64; 8] = [
    0.10122853629037626,
    0.22238103445337447,
    0.3137066458778873,
    0.3626837833783620,
    0.3626837833783620,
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
const MULTIRING_FRAC_EJRIM: f64 = 0.4047612450358902;
const MULTIRING_EJPROFILE: f64 = -2.8211551267661767;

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
    let floor_blend_width =
        (if floor_radius < 0.5 * radius { floor_radius } else { radius - floor_radius })
            * crater.floor_blend;
    let rim_outer = radius + rim_width;
    let rmax = ejecta_truncation * radius;
    let top = rmax.min(radius + (12.0 * rim_width).max(2.0 * radius));
    if !top.is_finite() || top <= 0.0 {
        return (frac_out, ejp_out);
    }

    // Build sorted unique subinterval edges matching BasicMoonMorphology._volume_quadrature_edges
    let mut pts = Vec::with_capacity(20);
    pts.push(0.0);
    pts.push(floor_radius - floor_blend_width);
    pts.push(floor_radius);
    pts.push(floor_radius + floor_blend_width);
    pts.push(radius - rim_width);
    pts.push(radius);
    if crater.peak_width > 0.0 {
        pts.push(crater.peak_ring_radius - 3.0 * crater.peak_width);
        pts.push(crater.peak_ring_radius);
        pts.push(crater.peak_ring_radius + 3.0 * crater.peak_width);
    }
    if rim_outer < top {
        for i in 0..4 {
            pts.push(rim_outer + (top - rim_outer) * (i as f64 / 3.0));
        }
    }
    pts.push(top);

    if pts.iter().any(|x| !x.is_finite()) {
        return (frac_out, ejp_out);
    }
    for x in &mut pts {
        *x = x.clamp(0.0, top);
    }
    pts.sort_by(|a, b| a.total_cmp(b));
    pts.dedup();
    if pts.len() < 2 {
        return (frac_out, ejp_out);
    }

    // Split each subinterval in two, matching `np.sort(np.concatenate((edges, 0.5*(edges[1:]+edges[:-1]))))`
    let mut edges = Vec::with_capacity(pts.len() * 2 - 1);
    for i in 0..pts.len() - 1 {
        edges.push(pts[i]);
        edges.push(0.5 * (pts[i] + pts[i + 1]));
    }
    edges.push(*pts.last().unwrap());

    // Precompute V_base, V_uplift, and the rim-zone quadrature points for V_ej_diff(pej)
    let beta = (1.0 + crater.wall_curvature * 9.0).clamp(1.0, 10.0);
    let rfw = (if floor_radius < 0.5 * radius {
        floor_radius
    } else {
        radius - floor_radius
    } * crater.floor_blend)
        .max(1e-8 * radius);
    let (fillet_start, fillet_end) = (floor_radius - rfw, floor_radius + rfw);
    let (w_end, slope_end, curv_end) = wallfunc_derivatives(
        fillet_end,
        radius,
        floor_radius,
        crater.rim_height,
        crater.floor_elevation,
        beta,
    );
    let (_, wall_slope_at_rim, _) = wallfunc_derivatives(
        radius,
        radius,
        floor_radius,
        crater.rim_height,
        crater.floor_elevation,
        beta,
    );
    let cap_width = RIM_CAP_WIDTH * rim_width * wall_slope_at_rim.abs();
    let cap_level = crater.rim_height + 0.15625 * cap_width;
    let inv_2rw = 1.0 / (2.0 * rim_width);
    let rim_inner = radius - rim_width;

    let mut v_base_acc = 0.0f64;
    let mut v_uplift_acc = 0.0f64;
    // Only points strictly inside (rim_inner, rim_outer) contribute to V_ej_diff(pej)
    let mut ej_zone: Vec<(f64, f64, f64)> = Vec::with_capacity(32); // (r, wr, phi_rim)

    for seg in edges.windows(2) {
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
                let base = if r <= fillet_start {
                    crater.floor_elevation
                } else if r < fillet_end {
                    quintic_hermite(
                        (r - fillet_start) / (fillet_end - fillet_start),
                        fillet_end - fillet_start,
                        (crater.floor_elevation, 0.0, 0.0),
                        (w_end, slope_end, curv_end),
                    )
                } else {
                    wallfunc(
                        r,
                        radius,
                        floor_radius,
                        crater.rim_height,
                        crater.floor_elevation,
                        beta,
                    )
                };
                let interior = base
                    + floorfunc(
                        r,
                        crater.peak_width,
                        crater.peak_height,
                        crater.peak_ring_radius,
                        0.0,
                    );
                let hwall = interior - smooth_positive_part(interior - cap_level, cap_width);
                v_base_acc += wr * ((1.0 - phi_rim) * hwall + scarp);
            } else if scarp != 0.0 {
                v_base_acc += wr * scarp;
            }

            if phi_rim > 0.0 {
                v_uplift_acc += wr * phi_rim * upliftfunc(r, radius, crater.rim_height, rim_width);
                if phi_rim < 1.0 {
                    ej_zone.push((r, wr, phi_rim));
                }
            }
        }
    }

    let v_base = TAU * v_base_acc;
    let v_uplift = TAU * v_uplift_acc;

    let v_ej_diff = |pej: f64| -> f64 {
        let mut acc = 0.0f64;
        for &(r, wr, phi_rim) in &ej_zone {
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
                        key.0 < b0
                            || (key.0 == b0 && (key.1 < b1 || (key.1 == b1 && key.2 < b2)))
                    }
                };
                if replace {
                    best = Some((key.0, key.1, key.2, f, ejp, idx));
                }
            }
        }
        best.map(|(imb, _, _, f, ejp, idx)| (f, ejp, imb, idx))
    };

    // Coarse scan across (0, 1]
    let mut coarse = Vec::with_capacity(52);
    coarse.push(frac_ref);
    for i in 0..50 {
        coarse.push(0.01 + (0.99 - 0.01) * (i as f64 / 49.0));
    }
    coarse.push(1.0);
    coarse.sort_by(|a, b| a.total_cmp(b));
    coarse.dedup();

    if let Some((mut f_best, mut ejp_best, _, idx_best)) = evaluate_grid(&coarse, ejp_out) {
        let lo_f = coarse[idx_best.saturating_sub(1)];
        let hi_f = coarse[(idx_best + 1).min(coarse.len() - 1)];
        let mut fine = Vec::with_capacity(26);
        for _ in 0..2 {
            fine.clear();
            fine.push(f_best);
            for i in 0..25 {
                fine.push(lo_f + (hi_f - lo_f) * (i as f64 / 24.0));
            }
            fine.sort_by(|a, b| a.total_cmp(b));
            fine.dedup();
            let Some((f_ref, ejp_ref, _, _)) = evaluate_grid(&fine, ejp_best) else {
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
        let ln_p_blend = (1.0 - rebound) * (-ejp_bal - 2.0).ln()
            + rebound * (-MULTIRING_EJPROFILE - 2.0).ln();
        ejp_out = -2.0 - ln_p_blend.exp();
    }

    (frac_out, ejp_out)
}

/// Sampled morphometric parameters for a `BasicMoonCrater`.
#[derive(Clone, Copy, Debug)]
pub struct SampledBasicMoonMorphometry {
    pub rim_height: f64,
    pub rim_width: f64,
    pub floor_elevation: f64,
    pub floor_radius: f64,
    pub wall_curvature: f64,
    pub floor_blend: f64,
    pub frac_ejrim: f64,
    pub ejprofile: f64,
    pub peak_height: f64,
    pub peak_width: f64,
    pub peak_ring_radius: f64,
    pub floor_tilt: f64,
    pub floor_tilt_bearing: f64,
    pub scarp_radius: f64,
    pub scarp_height: f64,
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
fn eval_morph_fit(fit: &MorphFit, x: f64, compute_nominal: bool, deviate: Option<f64>, rng: &mut ChaCha8Rng) -> f64 {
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
fn smoothstep_unit(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[inline]
fn log_step(diameter: f64, lo: f64, hi: f64) -> f64 {
    smoothstep_unit((diameter / lo).ln() / (hi / lo).ln())
}

/// Sample all baseline morphometric parameters (and solve ejecta volume balance when requested)
/// for a `BasicMoonCrater` in a single Rust call, matching `BasicMoonCrater.maker` in `basicmoon.py`.
#[allow(clippy::too_many_arguments)]
pub fn sample_basicmoon_morphometry(
    diameter: f64,
    morphology_type: &str,
    valid_d_min: f64,
    valid_d_max: f64,
    compute_nominal: bool,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: f64,
    seed: u64,
) -> SampledBasicMoonMorphometry {
    const NON_SIMPLE_X_MIN: f64 = 12060.776126394443;
    const NON_SIMPLE_X_MAX: f64 = 136569.08247240804;
    const NON_SIMPLE_FLOOR_COEFFS: [f64; 3] = [6.228704419081566, 0.043398512731655174, 0.009068374449593998];
    const NON_SIMPLE_RIM_COEFFS: [f64; 3] = [5.20361715198334, -0.11453436847617142, 0.025105808138771373];
    const RING_DATA_MAX_D: f64 = 988.6e3;
    let non_simple_vslope = NON_SIMPLE_FLOOR_COEFFS[1] + 2.0 * NON_SIMPLE_FLOOR_COEFFS[2] * NON_SIMPLE_X_MAX.ln();

    let non_simple = matches!(
        morphology_type,
        "complex" | "transitional" | "basin" | "multiring" | "peakring" | "ring"
    );

    let floor_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_FLOOR_COEFFS,
            c: -3.896394812514182,
            alpha: -0.5546987550121527,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 10.30162133305592,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: [-3.979752385199293, 1.54381759221194, -0.03334186751664677],
            c: -3.9931109902489275,
            alpha: -0.26071155480588115,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 8.389456184881865,
            upper_slope: 1.0,
        }
    };
    let rim_h_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_RIM_COEFFS,
            c: -3.0876568483154343,
            alpha: 1.6511977607612571,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: [-3.5542617608388096, 1.0093247782469095, 0.00444650891791272],
            c: -5.699394633460731,
            alpha: -0.19890505427968827,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 12863.21277570362,
            x_ref: 7.950114248785894,
            upper_slope: 1.0,
        }
    };
    let rim_w_fit = if non_simple {
        MorphFit {
            coeffs: [19.09819682376756, -3.0444968967088917, 0.18658559498130467],
            c: -4.019524610605341,
            alpha: 2.1406629022085246,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [-3.1580381994811417, 1.4800170697740265, -0.03936837662995788],
            c: -3.1229375645622865,
            alpha: 1.9553060602140493,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_r_fit = if non_simple {
        MorphFit {
            coeffs: [-15.93569252908765, 3.5759345794649127, -0.11275862232298753],
            c: -4.112698583745451,
            alpha: -1.1089376740320276,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 10.30162133305592,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [-1.977448632884101, 0.7739798351891516, 0.023992241532671363],
            c: -2.917365314699089,
            alpha: -0.46252594459213675,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 8.389456184881865,
            upper_slope: 1.0,
        }
    };
    let wall_c_fit = if non_simple {
        MorphFit {
            coeffs: [8.487150118544074, -1.6751371267568027, 0.08324044638098378],
            c: -5.749831239704206,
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
            coeffs: [0.04276154426076039, 0.08274120819561653, -0.008220292162235484],
            c: -4.9704008369860535,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_b_fit = if non_simple {
        MorphFit {
            coeffs: [-8.446081548018446, 1.791107986657214, -0.08645564637214528],
            c: -3.7768924080345405,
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
            coeffs: [1.0970431931049336, -0.12376285402087304, 0.007579980711761793],
            c: -3.3198599210894835,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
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

    let (rim_dev, floor_dev) = if !compute_nominal {
        let rho = if non_simple { 0.821 } else { -0.496 };
        let z0 = standard_normal(&mut rng);
        let z1 = standard_normal(&mut rng);
        (Some(z0), Some(rho * z0 + (1.0 - rho * rho).sqrt() * z1))
    } else {
        (None, None)
    };

    let min_rim_frac = if non_simple { 0.0041 } else { 0.0291 };
    let (min_rim, rim_fcorr) = if non_simple && diameter > NON_SIMPLE_X_MAX {
        (
            min_rim_frac * 0.5 * NON_SIMPLE_X_MAX * (diameter / NON_SIMPLE_X_MAX).powf(non_simple_vslope),
            fcorrection.powf(non_simple_vslope),
        )
    } else {
        (min_rim_frac * radius, fcorrection)
    };
    let rim_height = (eval_morph_fit(&rim_h_fit, diameter_m, compute_nominal, rim_dev, &mut rng) * rim_fcorr).max(min_rim);

    let min_rw_frac = if non_simple { 0.0520 } else { 0.1489 };
    let rim_width = (eval_morph_fit(&rim_w_fit, diameter_m, compute_nominal, None, &mut rng) * fcorrection).max(min_rw_frac * radius);

    let (mut frac_ejrim, mut ejprofile) = if morphology_type == "multiring" {
        (MULTIRING_FRAC_EJRIM, MULTIRING_EJPROFILE)
    } else {
        (if rim_height > 0.0 { 0.3 } else { 0.0 }, -3.0)
    };
    frac_ejrim = frac_ejrim.clamp(0.0, 1.0);

    let floor_fcorr = if non_simple && diameter > NON_SIMPLE_X_MAX {
        fcorrection.powf(non_simple_vslope)
    } else {
        fcorrection
    };
    let floor_elevation = (-eval_morph_fit(&floor_fit, diameter_m, compute_nominal, floor_dev, &mut rng) * floor_fcorr).min(0.0);

    let min_fr_frac = if non_simple { 0.2850 } else { 0.0119 };
    let floor_radius = (eval_morph_fit(&floor_r_fit, diameter_m, compute_nominal, None, &mut rng) * fcorrection)
        .max(min_fr_frac * radius)
        .min(0.8 * radius);

    let peaked = matches!(morphology_type, "complex" | "multiring");
    let ring_fraction = log_step(diameter, 200e3, 300e3);
    let peak_height = if peaked {
        let central_h = eval_morph_fit(&peak_h_fit, diameter_m, compute_nominal, None, &mut rng).max(0.0);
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
    let peak_width = if peaked {
        let central_w = eval_morph_fit(&peak_w_fit, diameter_m, compute_nominal, None, &mut rng).max(0.0);
        (1.0 - ring_fraction) * central_w + ring_fraction * 0.084 * radius
    } else {
        0.0
    };
    let peak_ring_radius = if peak_height > 0.0 && ring_fraction > 0.0 {
        let mut ratio = 0.460 * (diameter.min(RING_DATA_MAX_D) / 340.2e3).powf(0.107);
        if !compute_nominal {
            ratio *= (0.086 * (RING_DATA_MAX_D / diameter).min(1.0) * standard_normal(&mut rng)).exp();
        }
        ring_fraction * ratio * radius
    } else {
        0.0
    };

    let (floor_tilt, floor_tilt_bearing) = if compute_nominal || morphology_type == "simple" {
        (0.0, 0.0)
    } else {
        let sigma = 0.366 * (diameter / 50e3).powf(-0.380);
        let east = sigma * standard_normal(&mut rng);
        let north = sigma * standard_normal(&mut rng);
        (east.hypot(north), east.atan2(north).to_degrees().rem_euclid(360.0))
    };

    let wall_curvature = eval_morph_fit(&wall_c_fit, diameter_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0);
    let floor_blend = eval_morph_fit(&floor_b_fit, diameter_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0);

    let (scarp_radius, scarp_height, scarp_width) = if morphology_type == "multiring" {
        let mut ratio = 0.682;
        if !compute_nominal {
            ratio *= (0.04 * (RING_DATA_MAX_D / diameter).min(1.0) * standard_normal(&mut rng)).exp();
        }
        let h = 0.30 * (rim_height - floor_elevation).max(0.0) * log_step(diameter, 500e3, 650e3);
        (ratio * radius, h, 0.074 * radius)
    } else {
        (0.0, 0.0, 0.0)
    };

    let has_scarp = scarp_radius > 0.0;
    let rebound = if has_scarp { 1.0 } else { log_step(diameter, 250e3, 500e3) };
    if conserve_volume && rebound < 1.0 {
        let crater_for_solve = BasicMoonCrater {
            diameter,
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
            peak_height: if peak_in_profile { peak_height } else { 0.0 },
            peak_width,
            peak_ring_radius,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt,
            floor_tilt_bearing,
            level_floor: morphology_type != "simple",
            scarp_radius,
            scarp_height,
            scarp_width,
        };
        let (sf, se) = solve_ejecta_volume_balance(&crater_for_solve, ejecta_truncation, rebound);
        frac_ejrim = sf;
        ejprofile = se;
    }

    SampledBasicMoonMorphometry {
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
    }
}

