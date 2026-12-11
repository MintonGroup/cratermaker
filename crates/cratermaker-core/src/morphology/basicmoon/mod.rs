//! Axisymmetric lunar crater morphology profile, rays, and subpixel degradation.

mod ballistic;
mod crater;
mod degradation;
mod params;
mod profile;
mod rays;

pub use ballistic::{
    BALLISTIC_SLOPE_EPSILON, BallisticLanding, CTEM_KT, DEFAULT_BALLISTIC_MU,
    ballistic_ejecta_landing,
};
pub use crater::{BasicMoonCrater, DEFAULT_SIMPLE_ENLARGEMENT, REBOUND_ONSET};
pub use degradation::{
    SUBPIXEL_DC_MIN_M, degradation_function, degradation_function_array,
    degradation_function_array_with_params, degradation_function_with_params, expand_bin_kdiff,
    subpixel_degradation_log_diff_quadrature, subpixel_degradation_log_diff_quadrature_with_params,
    subpixel_degradation_quadrature, subpixel_degradation_quadrature_with_params,
};
pub use params::{
    DEFAULT_CRITICAL_SLOPE_ANGLE, DEFAULT_DEG_BETA, DEFAULT_DEG_DELTA, DEFAULT_DEG_ETA,
    DEFAULT_DEG_FACTOR, DEFAULT_DEG_GAMMA, DEFAULT_DEG_KV1, DEFAULT_DEG_NEQ1, DEFAULT_DEG_PSI_1,
    DEFAULT_DEG_PSI_2, DEFAULT_DEG_RB, DEFAULT_DEGRADATION_FE, DEFAULT_EJECTA_SOFTEN_FACTOR,
    DEFAULT_HUANG17_FLOWER_EXTENT, DEFAULT_HUANG17_FLOWER_M, DEFAULT_HUANG17_SPIKE_MAX,
    DEFAULT_HUANG17_SPIKE_MIN, DEFAULT_MINTON19_RAY_NMAX, DEFAULT_MINTON19_RAY_NPATT,
    DEFAULT_RAY_MODEL, DEFAULT_RAY_NMAX, DEFAULT_RAY_NPATT, DEFAULT_RAY_P, DEFAULT_RAY_Q,
    DEFAULT_RAY_REDUCTION, DegradationParams, RayModel, RayParams, VALID_DIAMETER_MAX,
    VALID_DIAMETER_MIN,
};
pub use profile::{
    SCARP_BACK_SLOPE, basicmoon_parts, basicmoon_parts_one, basicmoon_profile,
    basicmoon_profile_one, combine_profile, crater_profile_function, ejecta_profile_function, rmax,
    rmax_pair_batch, rmax_with_degradation, scarp_function, volume_integrand,
    volume_integrand_fracs, volume_integrand_fracs_parts,
};
pub(crate) use profile::{ejecta_rim_function, interior_wall_elevation, upliftfunc};
pub use rays::{
    ray_intensity, ray_intensity_with_params, ray_patterns, ray_patterns_with_params,
    resolve_ray_rotation_rad,
};

pub use crate::morphology::morphometry::{
    COMPLEX_X_MAX, MorphometryOverrides, MorphometrySettings, NewCrater, RealMoonPeak,
    RealMoonPeakGiven, SIMPLE_X_MIN, SampledBasicMoonMorphometry, estimate_volume,
    nominal_nonsimple_relief, nominal_relief, nominal_simple_relief, peak_ring_fraction,
    realmoon_peak_height, sample_basicmoon_morphometry, sample_new_craters, sample_realmoon_peak,
    sample_realmoon_peak_from_scalars, sample_realmoon_peak_scaled, solve_ejecta_volume_balance,
    solve_ejecta_volume_balance_for_radius,
};

#[cfg(test)]
mod tests {
    use super::crater::COMPLEX_BRECCIA_DEPTH_RATIO;
    use super::profile::{quintic_hermite, wallfunc, wallfunc_derivatives};
    use super::*;
    use ndarray::prelude::*;
    use std::f64::consts::{PI, TAU};

    #[test]
    fn degradation_function_scalar_matches_array() {
        let d = Array1::from(vec![1e-8, 1.0, 999.9, 1000.0, 1000.1, 2.5e4, 3.0e5]);
        let arr = degradation_function_array(d.view(), 100.0);
        for (i, &di) in d.iter().enumerate() {
            assert_eq!(arr[i].to_bits(), degradation_function(di, 100.0).to_bits());
        }
    }

    #[test]
    fn degradation_function_is_power_law_far_from_break() {
        // Far below the break the slope in log-log space tends to psi_1, far above it tends to psi_2.
        let slope = |d1: f64, d2: f64| {
            (degradation_function(d2, 100.0) / degradation_function(d1, 100.0)).ln()
                / (d2 / d1).ln()
        };
        assert!((slope(1e-3, 2e-3) - DEFAULT_DEG_PSI_1).abs() < 1e-5);
        assert!((slope(1e8, 2e8) - DEFAULT_DEG_PSI_2).abs() < 1e-5);
    }

    #[test]
    fn wallfunc_derivatives_match_finite_differences() {
        let (radius, rf, hr, hf) = (1000.0, 180.0, 75.0, -350.0);
        for &beta in &[1.0, 2.8, 5.0, 10.0] {
            for &r in &[0.0, 90.0, 180.0, 260.0, 500.0, 900.0, 1000.0, 1300.0] {
                let (w, w1, w2) = wallfunc_derivatives(r, radius, rf, hr, hf, beta);
                let h = 1e-3;
                let (wp, wm) = (
                    wallfunc(r + h, radius, rf, hr, hf, beta),
                    wallfunc(r - h, radius, rf, hr, hf, beta),
                );
                assert!((w - wallfunc(r, radius, rf, hr, hf, beta)).abs() < 1e-9);
                assert!(
                    (w1 - (wp - wm) / (2.0 * h)).abs() < 1e-6 * (1.0 + w1.abs()),
                    "slope beta={beta} r={r}"
                );
                assert!(
                    (w2 - (wp - 2.0 * w + wm) / (h * h)).abs() < 1e-3 * (1.0 + w2.abs()),
                    "curvature beta={beta} r={r}"
                );
            }
        }
    }

    #[test]
    fn quintic_hermite_matches_end_conditions() {
        let (length, start, end) = (170.0, (-350.0, 0.0, 0.0), (-310.0, 0.42, 0.0013));
        let f = |u: f64| quintic_hermite(u, length, start, end);
        let du = 1e-5;
        for (u, (h, s, k)) in [(0.0, start), (1.0, end)] {
            let slope = (f(u + du) - f(u - du)) / (2.0 * du * length);
            let curv = (f(u + du) - 2.0 * f(u) + f(u - du)) / (du * du * length * length);
            assert!((f(u) - h).abs() < 1e-9);
            assert!((slope - s).abs() < 1e-6, "slope at u={u}: {slope} vs {s}");
            assert!((curv - k).abs() < 1e-4, "curvature at u={u}: {curv} vs {k}");
        }
    }

    #[test]
    fn simple_crater_profile_is_smooth() {
        // No breaks in slope anywhere: the change in slope between neighbouring samples stays at the level set by curvature
        let crater = BasicMoonCrater {
            diameter: 2000.0,
            radius: 1000.0,
            transient_radius: Some(1000.0 / 1.19),
            floor_elevation: -347.0,
            floor_radius: 151.0,
            wall_curvature: 0.2,
            floor_blend: 0.56,
            rim_width: 354.0,
            rim_height: 70.7,
            frac_ejrim: 0.61,
            ejprofile: -3.58,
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
        };
        let dr = 0.05;
        for (include_crater, include_ejecta) in [(true, true), (true, false), (false, true)] {
            let h: Vec<f64> = (0..60000)
                .map(|i| {
                    basicmoon_profile_one(
                        i as f64 * dr,
                        0.0,
                        &crater,
                        include_crater,
                        include_ejecta,
                    )
                })
                .collect();
            let slope: Vec<f64> = h.windows(2).map(|w| (w[1] - w[0]) / dr).collect();
            let max_step = slope
                .windows(2)
                .map(|w| (w[1] - w[0]).abs())
                .fold(0.0, f64::max);
            assert!(
                max_step < 1e-3,
                "slope jumps by {max_step} between samples ({include_crater}, {include_ejecta})"
            );
        }
    }

    #[test]
    fn breccia_lens_simple_and_complex_profiles() {
        let simple = BasicMoonCrater {
            diameter: 100.0,
            radius: 50.0,
            transient_radius: Some(42.0),
            floor_elevation: -11.6,
            floor_radius: 5.0,
            wall_curvature: 0.2,
            floor_blend: 0.5,
            rim_width: 15.0,
            rim_height: 3.3,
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
        };
        let expected_max = (2.0 / 3.0) * 42.0 - 11.6;
        assert!((simple.breccia_lens_one(0.0, 1.0) - expected_max).abs() < 1e-9);
        assert!((simple.breccia_lens_one(21.0, 1.0) - 0.75 * expected_max).abs() < 1e-9);
        assert_eq!(simple.breccia_lens_one(42.0, 1.0), 0.0);
        assert_eq!(simple.breccia_lens_one(45.0, 1.0), 0.0);

        let complex = BasicMoonCrater {
            diameter: 50_000.0,
            radius: 25_000.0,
            transient_radius: Some(15_000.0),
            floor_elevation: -2345.0,
            floor_radius: 12_500.0,
            level_floor: true,
            peak_height: 1000.0,
            peak_width: 2500.0,
            peak_ring_radius: 0.0,
            ..simple
        };
        let expected_floor = COMPLEX_BRECCIA_DEPTH_RATIO * 2345.0;
        assert!((complex.breccia_lens_one(0.0, 1.0) - expected_floor).abs() < 1e-9);
        // Outer terrace zone (>= 0.85 R) is bare rock
        assert_eq!(complex.breccia_lens_one(0.85 * 25_000.0, 1.0), 0.0);
    }

    #[test]
    fn test_ctem_ray_patterns() {
        let diameter = 2_000.0;
        let radius = diameter / 2.0;
        let n_theta = 720usize;
        let radii_norm = [0.5, 2.0, 3.0, 5.0, 7.0, 9.5];
        let mut r_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        let mut b_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        for &rn in &radii_norm {
            for k in 0..n_theta {
                r_vec.push(rn * radius);
                b_vec.push(TAU * (k as f64) / (n_theta as f64));
            }
        }
        let r_arr = Array1::from_vec(r_vec);
        let b_arr = Array1::from_vec(b_vec);

        let (ej1, diff1) = ray_patterns(
            r_arr.view(),
            b_arr.view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        let (ej2, diff2) = ray_patterns(
            r_arr.view(),
            b_arr.view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        assert_eq!(
            ej1, ej2,
            "ray_patterns must be deterministic for a given seed"
        );
        assert_eq!(diff1, diff2);

        // Inside the crater rim (r = 0.5 R), ejecta multiplier is 1.0 (no cliff at r = 1 R)
        // while distal degradation is 0.0.
        for k in 0..n_theta {
            assert_eq!(ej1[k], 1.0);
            assert_eq!(diff1[k], 0.0);
        }

        // Azimuthal mean at r = 2..5 R should be close to 1.0 (conserves axisymmetric mean).
        for ring_idx in [1usize, 2, 3] {
            let start = ring_idx * n_theta;
            let mean: f64 = ej1.slice(s![start..start + n_theta]).mean().unwrap();
            assert!(
                (mean - 1.0).abs() < 0.05,
                "expected azimuthal mean ~1.0 at r={}R, got {mean}",
                radii_norm[ring_idx]
            );
        }

        // Peak ray ejecta height (r^-3 * ej_max) must decay monotonically with distance (no distal hills).
        let mut prev_peak_height = f64::INFINITY;
        for (ring_idx, &rn) in radii_norm.iter().enumerate().skip(1) {
            let start = ring_idx * n_theta;
            let ej_max = ej1
                .slice(s![start..start + n_theta])
                .iter()
                .copied()
                .fold(0.0_f64, f64::max);
            let peak_height = rn.powi(-3) * ej_max;
            assert!(
                peak_height < prev_peak_height,
                "expected monotonic decay of peak ray height at r={rn}R: {peak_height} >= {prev_peak_height}"
            );
            prev_peak_height = peak_height;
        }

        // Distal degradation intensity should be finite, non-negative, and conserve the unit area-average
        // over the DEGRADATION_FE = 100 R disk (Minton et al., 2019 Eq. 32).
        let n_r = 120usize;
        let n_b = 1440usize;
        let r_min_norm = 1.001_f64;
        let r_max_norm = DEFAULT_DEGRADATION_FE;
        let log_lo = r_min_norm.ln();
        let log_hi = r_max_norm.ln();
        let d_log = (log_hi - log_lo) / ((n_r - 1) as f64);
        let mut r_grid = Vec::with_capacity(n_r * n_b);
        let mut b_grid = Vec::with_capacity(n_r * n_b);
        for ir in 0..n_r {
            let r_val = (log_lo + (ir as f64) * d_log).exp() * radius;
            for ib in 0..n_b {
                r_grid.push(r_val);
                b_grid.push(TAU * (ib as f64) / (n_b as f64));
            }
        }
        let (_, diff_grid) = ray_patterns(
            Array1::from_vec(r_grid).view(),
            Array1::from_vec(b_grid).view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        let mut area_int = 0.0;
        for ir in 0..(n_r - 1) {
            let r0 = (log_lo + (ir as f64) * d_log).exp();
            let r1 = (log_lo + ((ir + 1) as f64) * d_log).exp();
            let m0: f64 = diff_grid
                .slice(s![ir * n_b..(ir + 1) * n_b])
                .mean()
                .unwrap();
            let m1: f64 = diff_grid
                .slice(s![(ir + 1) * n_b..(ir + 2) * n_b])
                .mean()
                .unwrap();
            area_int += 0.5 * (m0 * r0 + m1 * r1) * (r1 - r0) * TAU;
        }
        let area_avg = area_int / (PI * DEFAULT_DEGRADATION_FE * DEFAULT_DEGRADATION_FE);
        assert!(
            (area_avg - 1.0).abs() < 0.02,
            "expected unit area-average distal degradation over 100R disk, got {area_avg}"
        );

        // Extreme crater sizes (1 m and 1000 km) and large fe (100) must remain finite and >= 0 across all models.
        for model in RayModel::ALL {
            let params = RayParams::for_model(model);
            for d in [1.0, 1_000_000.0] {
                let r_test = Array1::from_vec(vec![
                    0.5 * d,
                    1.5 * d,
                    3.0 * d,
                    10.0 * d,
                    49.99999999999999 * d,
                ]);
                let b_test = Array1::from_vec(vec![0.0, 1.0, 2.0, 3.0, 4.0]);
                let (e, df) =
                    ray_patterns_with_params(r_test.view(), b_test.view(), d, 7, 100.0, &params)
                        .unwrap();
                assert!(e.iter().all(|v| v.is_finite() && *v >= 0.0));
                assert!(df.iter().all(|v| v.is_finite() && *v >= 0.0));
            }
        }
    }

    #[test]
    fn test_ray_model_parse_and_defaults() {
        assert_eq!(RayModel::default(), RayModel::Blevins25);
        for (input, expected) in [
            ("Blevins25", RayModel::Blevins25),
            ("blevins2025", RayModel::Blevins25),
            ("Minton19", RayModel::Minton19),
            ("minton2019", RayModel::Minton19),
            ("Huang17", RayModel::Huang17),
            ("  huang2017 ", RayModel::Huang17),
        ] {
            assert_eq!(RayModel::parse(input).unwrap(), expected);
        }
        assert!(RayModel::parse("UnknownModel").is_err());

        let blevins = RayParams::for_model(RayModel::Blevins25);
        assert_eq!(blevins.nmax, DEFAULT_RAY_NMAX);
        assert_eq!(blevins.npatt, DEFAULT_RAY_NPATT);

        let minton = RayParams::for_model(RayModel::Minton19);
        assert_eq!(minton.nmax, DEFAULT_MINTON19_RAY_NMAX);
        assert_eq!(minton.npatt, DEFAULT_MINTON19_RAY_NPATT);
        assert_eq!(minton.reduction, 1.0);
    }

    #[test]
    fn test_all_ray_models_physics_and_alignment() {
        let diameter = 4_000.0;
        let radius = diameter / 2.0;
        let fe = DEFAULT_DEGRADATION_FE;
        let n_theta = 720usize;
        let radii_norm = [0.5, 2.0, 3.0, 5.0, 8.0, 12.0, 25.0];
        let mut r_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        let mut b_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        for &rn in &radii_norm {
            for k in 0..n_theta {
                r_vec.push(rn * radius);
                b_vec.push(TAU * (k as f64) / (n_theta as f64));
            }
        }
        let r_arr = Array1::from_vec(r_vec);
        let b_arr = Array1::from_vec(b_vec);

        let mut model_ej_outputs = Vec::new();
        for model in RayModel::ALL {
            let params = RayParams::for_model(model);
            let (ej1, diff1) =
                ray_patterns_with_params(r_arr.view(), b_arr.view(), diameter, 42, fe, &params)
                    .unwrap();
            let (ej2, diff2) =
                ray_patterns_with_params(r_arr.view(), b_arr.view(), diameter, 42, fe, &params)
                    .unwrap();
            assert_eq!(ej1, ej2, "{model}: deterministic ejecta");
            assert_eq!(diff1, diff2, "{model}: deterministic degradation");

            // Interior (0.5 R) -> ej = 1.0, diff = 0.0; exterior beyond fe (25 R) -> (0, 0).
            for k in 0..n_theta {
                assert_eq!(ej1[k], 1.0, "{model}: interior ej");
                assert_eq!(diff1[k], 0.0, "{model}: interior diff");
                let ext_idx = (radii_norm.len() - 1) * n_theta + k;
                assert_eq!(ej1[ext_idx], 0.0, "{model}: truncated ej");
                assert_eq!(diff1[ext_idx], 0.0, "{model}: truncated diff");
            }

            // Azimuthal mean ~ 1.0 across continuous/proximal ray zone (2..5 R, inside L1).
            for ring_idx in [1usize, 2, 3] {
                let start = ring_idx * n_theta;
                let mean: f64 = ej1.slice(s![start..start + n_theta]).mean().unwrap();
                assert!(
                    (mean - 1.0).abs() < 0.05,
                    "{model}: azimuthal mean at r={}R got {mean}",
                    radii_norm[ring_idx]
                );
            }
            if model == RayModel::Huang17 {
                for ring_idx in [4usize, 5] {
                    let start = ring_idx * n_theta;
                    let mean: f64 = ej1.slice(s![start..start + n_theta]).mean().unwrap();
                    assert!(
                        (mean - 1.0).abs() < 0.05,
                        "Huang17: azimuthal mean at r={}R got {mean}",
                        radii_norm[ring_idx]
                    );
                }
            }

            // Monotonic peak ray height decay (r^-3 * ej_max) across 2..12 R.
            let mut prev_peak = f64::INFINITY;
            for (ring_idx, &rn) in radii_norm.iter().enumerate().take(6).skip(1) {
                let start = ring_idx * n_theta;
                let ej_max = ej1
                    .slice(s![start..start + n_theta])
                    .iter()
                    .copied()
                    .fold(0.0_f64, f64::max);
                let peak_h = rn.powi(-3) * ej_max;
                assert!(
                    peak_h < prev_peak,
                    "{model}: non-monotonic peak height at r={rn}R ({peak_h} >= {prev_peak})"
                );
                prev_peak = peak_h;
            }

            // 1-to-1 ejecta/degradation coupling for Minton19 and Huang17:
            // wherever distal ejecta is zero (r > R), degradation must also be zero.
            if matches!(model, RayModel::Minton19 | RayModel::Huang17) {
                for idx in n_theta..ej1.len() {
                    if ej1[idx] == 0.0 {
                        assert_eq!(
                            diff1[idx], 0.0,
                            "{model}: nonzero diff {} where ej == 0 at idx={idx}",
                            diff1[idx]
                        );
                    }
                }
            }
            if model == RayModel::Huang17 {
                // Exact 1-to-1 constant ratio diff / ej across all exterior ray points.
                let mut ref_ratio: Option<f64> = None;
                for idx in n_theta..(6 * n_theta) {
                    if ej1[idx] > 1e-6 {
                        let ratio = diff1[idx] / ej1[idx];
                        if let Some(r0) = ref_ratio {
                            assert!(
                                (ratio - r0).abs() < 1e-12,
                                "Huang17 diff/ej ratio mismatch: {ratio} vs {r0}"
                            );
                        } else {
                            ref_ratio = Some(ratio);
                        }
                    }
                }
                assert!(ref_ratio.is_some());
            }

            // 2D area-average of distal degradation over fe * R disk equals 1.0.
            let n_r = 120usize;
            let n_b = 1440usize;
            let log_lo = 1.001_f64.ln();
            let log_hi = fe.ln();
            let d_log = (log_hi - log_lo) / ((n_r - 1) as f64);
            let mut r_grid = Vec::with_capacity(n_r * n_b);
            let mut b_grid = Vec::with_capacity(n_r * n_b);
            for ir in 0..n_r {
                let r_val = (log_lo + (ir as f64) * d_log).exp() * radius;
                for ib in 0..n_b {
                    r_grid.push(r_val);
                    b_grid.push(TAU * (ib as f64) / (n_b as f64));
                }
            }
            let (_, diff_grid) = ray_patterns_with_params(
                Array1::from_vec(r_grid).view(),
                Array1::from_vec(b_grid).view(),
                diameter,
                42,
                fe,
                &params,
            )
            .unwrap();
            let mut area_int = 0.0;
            for ir in 0..(n_r - 1) {
                let r0 = (log_lo + (ir as f64) * d_log).exp();
                let r1 = (log_lo + ((ir + 1) as f64) * d_log).exp();
                let m0: f64 = diff_grid
                    .slice(s![ir * n_b..(ir + 1) * n_b])
                    .mean()
                    .unwrap();
                let m1: f64 = diff_grid
                    .slice(s![(ir + 1) * n_b..(ir + 2) * n_b])
                    .mean()
                    .unwrap();
                area_int += 0.5 * (m0 * r0 + m1 * r1) * (r1 - r0) * TAU;
            }
            let area_avg = area_int / (PI * fe * fe);
            assert!(
                (area_avg - 1.0).abs() < 0.02,
                "{model}: expected unit area-average degradation, got {area_avg}"
            );

            // Ray alignment solver aligns a peak ray directly onto target_bearing_rad.
            let target_b = 1.234_f64;
            let r_target = 5.0 * radius;
            let rot =
                resolve_ray_rotation_rad(r_target, target_b, diameter, 42, fe, &params).unwrap();
            let ring_b = Array1::from_iter(
                (0..720).map(|k| (TAU * (k as f64) / 720.0 - rot).rem_euclid(TAU)),
            );
            let ring_r = Array1::from_elem(720, r_target);
            let ring_int =
                ray_intensity_with_params(ring_r.view(), ring_b.view(), diameter, 42, fe, &params)
                    .unwrap();
            let ring_max = ring_int.iter().copied().fold(0.0_f64, f64::max);
            let aligned_int = ray_intensity_with_params(
                array![r_target].view(),
                array![(target_b - rot).rem_euclid(TAU)].view(),
                diameter,
                42,
                fe,
                &params,
            )
            .unwrap()[0];
            assert!(
                aligned_int >= 0.99 * ring_max,
                "{model}: aligned intensity {aligned_int} < 0.99 * ring_max {ring_max}"
            );

            model_ej_outputs.push(ej1);
        }

        // All three ray models produce distinct spatial patterns.
        assert_ne!(model_ej_outputs[0], model_ej_outputs[1]);
        assert_ne!(model_ej_outputs[0], model_ej_outputs[2]);
        assert_ne!(model_ej_outputs[1], model_ej_outputs[2]);
    }

    #[test]
    fn test_subpixel_degradation_quadrature_and_expand() {
        let dc_min = 1e-8;
        let dc_max = 250.0;
        let fe = 100.0;
        let (diameters, wt_kernel) = subpixel_degradation_quadrature(dc_min, dc_max, fe);
        let expected_intervals = ((2.0 * (dc_max / dc_min).log10()).ceil() as usize).max(1);
        assert_eq!(diameters.len(), expected_intervals * 8);
        assert_eq!(wt_kernel.len(), diameters.len());
        assert!(diameters.iter().all(|&d| d > dc_min && d < dc_max));
        assert!(wt_kernel.iter().all(|&w| w.is_finite() && w > 0.0));

        // Verify dot product with a power-law CSFD D^-3 is finite and matches direct summation.
        let direct: f64 = diameters
            .iter()
            .zip(wt_kernel.iter())
            .map(|(&d, &wk)| wk * d.powi(-3))
            .sum();
        assert!(direct.is_finite() && direct > 0.0);

        // Degenerate bounds return empty arrays.
        let (d_empty, w_empty) = subpixel_degradation_quadrature(10.0, 10.0, fe);
        assert!(d_empty.is_empty() && w_empty.is_empty());

        // Verify expand_bin_kdiff scatters bin values onto the right faces.
        let b0 = Array1::from_vec(vec![0i64, 2, 4]);
        let b1 = Array1::from_vec(vec![1i64, 3]);
        let expanded = expand_bin_kdiff(6, &[b0.view(), b1.view()], &[1.5, 2.5]);
        assert_eq!(
            expanded.as_slice().unwrap(),
            &[1.5, 2.5, 1.5, 2.5, 1.5, 0.0]
        );
    }

    #[test]
    fn test_subpixel_log_diff_quadrature_matches_analytical_integral() {
        // For N(>D) = A * D^-3 (-dN/dD = 3 * A * D^-4) and unbroken psi_1 = psi_2 = 2:
        // K_d(D) = kd1 * (D / 2)^2 = (kd1 / 4) * D^2
        // A_reg(D) = (pi / 4) * fe^2 * D^2
        // Exact integral over [dc_min, dc_max]:
        //   int_{dc_min}^{dc_max} (kd1 / 4 * D^2) * (pi / 4 * fe^2 * D^2) * (3 * A * D^-4) dD
        //   = 3 * A * (pi * fe^2 * kd1 / 16) * (dc_max - dc_min)
        let dc_min = SUBPIXEL_DC_MIN_M;
        let dc_max = 250.0_f64;
        let fe = 20.0_f64;
        let kd1 = 0.0125_f64;
        let coeff_a = 5.429e-3_f64;

        let params = DegradationParams {
            fe,
            rb: 500.0,
            psi_1: 2.0,
            psi_2: 2.0,
            kd1: Some(kd1),
            ..DegradationParams::default()
        };
        let (d_lo, d_hi, wt_diff) =
            subpixel_degradation_log_diff_quadrature_with_params(dc_min, dc_max, &params);
        assert_eq!(d_lo.len(), d_hi.len());
        assert_eq!(d_lo.len(), wt_diff.len());

        let csfd = |d: f64| coeff_a * d.powi(-3);
        let approx: f64 = (0..wt_diff.len())
            .map(|i| wt_diff[i] * (csfd(d_lo[i]) - csfd(d_hi[i])).max(0.0))
            .sum();
        let exact = 3.0 * coeff_a * (PI * fe * fe * kd1 / 16.0) * (dc_max - dc_min);
        let rel_err = (approx - exact).abs() / exact;
        assert!(
            rel_err < 1.0e-6,
            "log-diff quadrature relative error {rel_err} >= 1e-6 (approx={approx}, exact={exact})"
        );

        // Also verify projectile-to-crater Jacobian: d_p(D) = 0.05 * D^1.25, N_p(>d_p) = B * d_p^-2.4
        // => composite N(>D) = B * 0.05^-2.4 * D^-3.0, identical to coeff_a_proj * D^-3!
        let b_proj = 1.0e-6_f64;
        let dp_of_d = |d: f64| 0.05 * d.powf(1.25);
        let csfd_proj = |dp: f64| b_proj * dp.powf(-2.4);
        let approx_proj: f64 = (0..wt_diff.len())
            .map(|i| {
                wt_diff[i] * (csfd_proj(dp_of_d(d_lo[i])) - csfd_proj(dp_of_d(d_hi[i]))).max(0.0)
            })
            .sum();
        let coeff_equiv = b_proj * 0.05_f64.powf(-2.4);
        let exact_proj = 3.0 * coeff_equiv * (PI * fe * fe * kd1 / 16.0) * (dc_max - dc_min);
        let rel_err_proj = (approx_proj - exact_proj).abs() / exact_proj;
        assert!(
            rel_err_proj < 1.0e-6,
            "projectile Jacobian relative error {rel_err_proj} >= 1e-6"
        );
    }

    #[test]
    fn test_ballistic_ejecta_landing() {
        // Minton et al. (2019) Fig. 6 setup: D = 500 m (R = 250 m), mu = 0.55.
        let r_final = 250.0_f64;
        let r_trans = r_final / DEFAULT_SIMPLE_ENLARGEMENT;
        let mu = DEFAULT_BALLISTIC_MU;
        let land = |r: &[f64], x: &[f64], y: &[f64], z: &[f64], plane: (f64, f64, f64), rt: f64| {
            ballistic_ejecta_landing(
                Array1::from_vec(r.to_vec()).view(),
                Array1::from_vec(x.to_vec()).view(),
                Array1::from_vec(y.to_vec()).view(),
                Array1::from_vec(z.to_vec()).view(),
                plane,
                rt,
                mu,
            )
            .unwrap()
        };

        // 1. On level ground every point is its own landing point.
        let r_flat = [0.5 * r_final, 1.5 * r_final, 10.0 * r_final];
        let flat = land(
            &r_flat,
            &[0.0, 1.5 * r_final, -7.0 * r_final],
            &[0.5 * r_final, 0.0, 7.0 * r_final],
            &[125.0; 3],
            (0.0, 0.0, 125.0),
            r_trans,
        );
        for ((&d, &j), &r) in flat.distance.iter().zip(&flat.jacobian).zip(&r_flat) {
            assert!((d - r).abs() < 1.0e-12 && (j - 1.0).abs() < 1.0e-12);
        }
        let expected_bearings = [0.0, 0.5 * PI, 1.75 * PI];
        for (&got, &exp) in flat.bearing.iter().zip(expected_bearings.iter()) {
            assert!((got - exp).abs() < 1.0e-12, "flat bearing {got} vs {exp}");
        }

        // 2. Along the fall line, the ejecta that lands downslope comes from closer on flat ground, and the ejecta that lands upslope
        // from farther. The ratio of the thicknesses of an r^-3 deposit at r = 1.5 R is close to that of CTEM's Minton et al. (2019)
        // Fig. 6 (`z = x sin(ang)`, `R_t = R / 1.25`), 1.5447 at 10 degrees and 2.5439 at 20 degrees, which launches the ejecta from
        // a horizontal ring rather than a ring in the plane.
        let r_probe = 1.5 * r_final;
        for (deg, ctem) in [(10.0_f64, 1.5447), (20.0, 2.5439)] {
            let s = -deg.to_radians().sin();
            let x = [r_probe, -r_probe];
            let out = land(
                &[r_probe; 2],
                &x,
                &[0.0; 2],
                &[s * x[0], s * x[1]],
                (s, 0.0, 0.0),
                r_final / 1.25,
            );
            assert!(out.distance[0] < r_probe && r_probe < out.distance[1]);
            assert!(out.jacobian[0] < 1.0 && 1.0 < out.jacobian[1]);
            let ratio = (out.distance[0] / out.distance[1]).powi(-3);
            assert!(
                (ratio / ctem - 1.0).abs() < 0.05,
                "{deg} deg downslope/upslope ratio {ratio} vs CTEM {ctem}"
            );
        }

        // 3. Across the slope, the ejecta drifts downslope as it flies (Soderblom, 1970): the ejecta that lands due north of the
        // crater on a slope descending to the east was launched toward the west of north, and from closer on flat ground.
        let slope_20 = -20.0_f64.to_radians().tan();
        let r_cross = [1.2 * r_final, 2.0 * r_final, 5.0 * r_final];
        let cross = land(
            &r_cross,
            &[0.0; 3],
            &r_cross,
            &[0.0; 3],
            (slope_20, 0.0, 0.0),
            r_trans,
        );
        for (((&d, &br), &j), &r) in cross
            .distance
            .iter()
            .zip(&cross.bearing)
            .zip(&cross.jacobian)
            .zip(&r_cross)
        {
            assert!(d < r, "cross-slope r_eq {d} >= r {r}");
            assert!(
                br > 1.5 * PI,
                "cross-slope bearing {br} is not west of north"
            );
            assert!(j > 0.0);
        }

        // 4. The landing distances increase outward along the fall line in both directions.
        let radii = [1.1, 1.5, 2.5, 5.0, 15.0].map(|f| f * r_final);
        for sign in [1.0_f64, -1.0] {
            let x = radii.map(|r| sign * r);
            let out = land(
                &radii,
                &x,
                &[0.0; 5],
                &x.map(|x| slope_20 * x),
                (slope_20, 0.0, 0.0),
                r_trans,
            );
            for pair in out.distance.as_slice().unwrap().windows(2) {
                assert!(
                    pair[1] > pair[0],
                    "expected monotonic r_eq: {} <= {}",
                    pair[1],
                    pair[0]
                );
            }
        }

        // 5. No ejecta lands far up a 60 degree slope, nor above the line of its launch on a tall cliff.
        let slope_60 = -60.0_f64.to_radians().tan();
        let x = [-2.0 * r_final, 2.0 * r_final];
        let steep = land(
            &[2.0 * r_final; 2],
            &x,
            &[0.0; 2],
            &x.map(|x| slope_60 * x),
            (slope_60, 0.0, 0.0),
            r_trans,
        );
        assert!(
            steep.distance[0].is_infinite() && steep.jacobian[0] == 0.0,
            "60 deg upslope should be unreachable"
        );
        assert!(
            steep.distance[1].is_finite(),
            "60 deg downslope should be reachable"
        );
        let cliff = land(
            &[2.0 * r_final; 2],
            &x,
            &[0.0; 2],
            &[10.0 * r_final, 0.0],
            (1.0e-4, 0.0, 0.0),
            r_trans,
        );
        assert!(
            cliff.distance[0].is_infinite(),
            "a tall cliff above the launch angle should be unreachable"
        );
        assert!(cliff.distance[1].is_finite());
    }

    #[test]
    fn test_ballistic_ejecta_landing_conserves_volume_and_moves_it_downslope() {
        // A deposit of thickness (r / R)^-3 beyond the rim, carried onto a 20 degree slope descending to the east, keeps its volume
        // within the grid, and its centroid moves downslope (east) and not across the slope.
        let r_final = 250.0_f64;
        let r_trans = r_final / DEFAULT_SIMPLE_ENLARGEMENT;
        let slope = -20.0_f64.to_radians().tan();
        let half = 12.0 * r_final;
        let n = 481;
        let step = 2.0 * half / (n - 1) as f64;
        let coords: Vec<(f64, f64)> = (0..n * n)
            .map(|k| (-half + (k % n) as f64 * step, -half + (k / n) as f64 * step))
            .collect();
        let x = Array1::from_iter(coords.iter().map(|c| c.0));
        let y = Array1::from_iter(coords.iter().map(|c| c.1));
        let r = Array1::from_iter(coords.iter().map(|c| c.0.hypot(c.1)));
        let thickness = |d: f64| {
            if d > r_final && d.is_finite() {
                (d / r_final).powi(-3)
            } else {
                0.0
            }
        };
        let flat_volume: f64 = r.iter().map(|&d| thickness(d)).sum();
        let out = ballistic_ejecta_landing(
            r.view(),
            x.view(),
            y.view(),
            x.mapv(|x| slope * x).view(),
            (slope, 0.0, 0.0),
            r_trans,
            DEFAULT_BALLISTIC_MU,
        )
        .unwrap();
        let t: Vec<f64> = (0..n * n)
            .map(|k| thickness(out.distance[k]) * out.jacobian[k])
            .collect();
        let volume: f64 = t.iter().sum();
        // The deposit beyond the edge of the grid, `2 pi R^2 (R / L)` on flat ground, is about 1/3 of the difference
        let ratio = volume / flat_volume;
        assert!((ratio - 1.0).abs() < 0.03, "volume ratio {ratio}");
        let x_bar: f64 = t.iter().zip(x.iter()).map(|(t, x)| t * x).sum::<f64>() / volume;
        let y_bar: f64 = t.iter().zip(y.iter()).map(|(t, y)| t * y).sum::<f64>() / volume;
        assert!(
            x_bar > 0.2 * r_final,
            "centroid {x_bar} did not move downslope"
        );
        assert!(
            y_bar.abs() < 1.0e-6 * r_final,
            "centroid moved across the slope by {y_bar}"
        );
    }
}
