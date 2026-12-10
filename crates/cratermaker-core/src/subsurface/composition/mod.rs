//! Rust-backed depositional composition layer stack for Cratermaker's `Subsurface` component.
//!
//! Organized into focused submodules:
//! - `types`: Material specifications, age-binning, glass rules, and crater event metadata.
//! - `age`: Sparse `(material_id, age_bin)` histogram entries and merge algebra.
//! - `column`: Per-face `Layer` and `FaceColumn` push/pop/mix/compression operations.
//! - `physics`: Abramov melt scaling, Maxwell Z-model streamtubes, and Minton/Costello Poisson gardening.
//! - `transport`: Crater cavity excavation, inverted-stratigraphy ejecta, melt sheets, and lateral transport.
//! - `stack`: Mesh-wide `CompositionStack` parallel queries and mixing.
//! - `io`: Compact 1-level / 2-level `RaggedFaceData` persistence.

mod age;
mod column;
mod io;
mod physics;
mod stack;
mod transport;
mod types;

pub use age::AgeEntry;
pub use column::{FaceColumn, Layer};
pub use physics::{
    LazyPoissonTracker, PoissonMixingBin, PoissonMixingPlan, PoissonMixingTerm,
    PreparedSecondarySampler, SEC_D_MIN, SEC_H_RATIO, SEC_KP1, SEC_MAX_FRAC, SecondaryMixingParams,
    abramov_melt_fraction, ejected_melt_fraction, maxwell_z_melt_u,
    maxwell_z_streamtube_melt_fraction, minton_costello_secondary_lambda,
    minton_costello_secondary_lambda_with_params, oberbeck_mixing_ratio,
    sample_secondary_poisson_depth, sample_secondary_poisson_depth_with_params,
};
pub use stack::{
    BoreholeLayerSummary, BoreholeSummary, CompositionStack, extract_regolith_fallback_borehole,
};
pub use transport::{
    CraterTransportConfig, apply_crater_transport, apply_interior_melt_sheet,
    apply_lateral_transport, apply_structural_deformation,
};
pub use types::{
    AgeBinConfig, CraterEventInfo, DEFAULT_AGE_PDF_POINTS, DEFAULT_AGE_SAMPLE_DEPTH_M,
    DEFAULT_AGE_SIGMA_MA, DEFAULT_EXCAVATION_RATIO, DEFAULT_GLASS_FRACTION,
    DEFAULT_GLASS_ONSET_RADIUS_RATIO, DEFAULT_MATERIAL_ALBEDO, DEFAULT_MATERIAL_CONDUCTIVITY,
    DEFAULT_MATERIAL_DENSITY, DEFAULT_MAX_LAYERS_PER_FACE, DEFAULT_MELT_ENERGY_J_KG,
    DEFAULT_MERGE_TOLERANCE_M, DEFAULT_MIN_LAYER_THICKNESS_M, DEFAULT_REGOLITH_THRESHOLD,
    DEFAULT_SECONDARY_MIXING_FACTOR, DEFAULT_SHOCK_RADIUS_RATIO, GlassProductionConfig,
    MaterialSpec, SampledCoreArrays, TransportMode, hash_crater_name,
};

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::{Array1, array};

    #[test]
    fn test_column_push_pop_and_surface_fraction() {
        let mut col = FaceColumn::new(0); // basement = anorthosite (0)
        // Push 10 m of basalt (1)
        col.push(10.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        assert_eq!(col.layers.len(), 1);
        assert_eq!(col.surface_fractions(5.0, 2), vec![0.0, 1.0]);

        // Surface fraction over 20 m mixes 10 m basalt + 10 m basement anorthosite
        let sf = col.surface_fractions(20.0, 2);
        assert!((sf[0] - 0.5).abs() < 1e-12);
        assert!((sf[1] - 0.5).abs() < 1e-12);

        // Pop 15 m: removes all 10 m basalt + 5 m basement anorthosite
        let popped = col.pop(15.0, 2);
        assert!((popped[0] - 5.0).abs() < 1e-12);
        assert!((popped[1] - 10.0).abs() < 1e-12);
        assert!(col.layers.is_empty());
    }

    #[test]
    fn test_inverted_stratigraphy_conserves_material_volumes() {
        // 4 faces: 2 cavity faces (inner r=100 has deep anorthosite under 5m basalt, outer r=400 has 20m basalt)
        //          2 ejecta faces (proximal r=1200, distal r=3000)
        let mut cols = vec![
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
        ];
        // Face 0 (center): 5 m basalt over anorthosite basement
        cols[0].push(5.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        // Face 1 (outer cavity): 20 m basalt over anorthosite basement
        cols[1].push(20.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);

        let dist = array![100.0, 400.0, 1200.0, 3000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        // Excavate 15 m at center (5 m basalt + 10 m anorthosite) and 10 m at outer cavity (10 m basalt)
        // Total excavated: 15 m*100 = 1500 basalt, 10 m*100 = 1000 anorthosite (2500 total)
        let crater_dz = array![-15.0, -10.0, 0.0, 0.0];
        // Deposit 15 m at proximal (1500 vol) and 10 m at distal (1000 vol) = 2500 total
        let ejecta = array![0.0, 0.0, 15.0, 10.0];

        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: Vec::new(),
        };
        apply_crater_transport(
            &mut cols,
            dist.view(),
            Array1::<f64>::zeros(dist.len()).view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            None,
        );

        // Distal face (index 3) should receive inner-cavity material (richer in anorthosite = 10/15 = 2/3)
        let distal_f = cols[3].surface_fractions(10.0, 2);
        let prox_f = cols[2].surface_fractions(15.0, 2);
        assert!(
            distal_f[0] > prox_f[0],
            "expected distal ejecta ({}) to be richer in deep anorthosite than proximal ({})",
            distal_f[0],
            prox_f[0]
        );

        // Exact per-material volume conservation across ejecta faces:
        let dep_anorth = distal_f[0] * 10.0 * 100.0 + prox_f[0] * 15.0 * 100.0;
        let dep_basalt = distal_f[1] * 10.0 * 100.0 + prox_f[1] * 15.0 * 100.0;
        assert!(
            (dep_anorth - 1000.0).abs() < 1e-9,
            "anorthosite vol={dep_anorth}"
        );
        assert!(
            (dep_basalt - 1500.0).abs() < 1e-9,
            "basalt vol={dep_basalt}"
        );
    }

    #[test]
    fn test_ragged_roundtrip() {
        let mut stack = CompositionStack::new(4);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .add_initial_layer("basalt", &[0.0, 10.0, 20.0, 0.0], 0.0)
            .unwrap();

        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        assert_eq!(restored.n_face, 4);
        assert_eq!(restored.n_materials(), 2);
        assert_eq!(
            restored.surface_fraction("basalt", 5.0, None).unwrap(),
            array![0.0, 1.0, 1.0, 0.0]
        );
    }

    #[test]
    fn test_vertical_mixing_conserves_material_and_dilutes_thin_veneer() {
        let mut stack = CompositionStack::new(2);
        let mut anorth = MaterialSpec::new("anorthosite");
        anorth.albedo = 0.35;
        let mut basalt = MaterialSpec::new("basalt");
        basalt.albedo = 0.09;
        stack.add_material(anorth).unwrap();
        stack.add_material(basalt).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Face 0: 100 m competent basalt with a 0.1 m fragmented anorthosite ray veneer on top
        // Face 1: bare competent anorthosite basement (mixing converts top 1.0 m into fragmented regolith)
        stack
            .add_initial_layer("basalt", &[100.0, 0.0], 0.0)
            .unwrap();
        stack
            .add_initial_layer("anorthosite", &[0.1, 0.0], 1.0)
            .unwrap();

        // Before mixing: top layer (depth=0) on face 0 is 100% anorthosite veneer; regolith is 0.1 m on face 0, 0 m on face 1
        assert!((stack.surface_fraction("anorthosite", 0.0, None).unwrap()[0] - 1.0).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None).unwrap()[0] - 0.1).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None).unwrap()[1] - 0.0).abs() < 1e-12);

        // Mix top 1.0 m -> 0.1 m anorthosite + 0.9 m basalt => 10% anorthosite / 90% basalt, and 1.0 m regolith on both faces
        stack.apply_vertical_mixing(&[1.0, 1.0]).unwrap();
        let af = stack.surface_fraction("anorthosite", 0.0, None).unwrap();
        let bf = stack.surface_fraction("basalt", 0.0, None).unwrap();
        let reg = stack.regolith_thickness(0.5, None).unwrap();
        assert!((af[0] - 0.1).abs() < 1e-12);
        assert!((bf[0] - 0.9).abs() < 1e-12);
        assert!((af[1] - 1.0).abs() < 1e-12);
        assert!((reg[0] - 1.0).abs() < 1e-12);
        assert!((reg[1] - 1.0).abs() < 1e-12);

        // Surface albedo reflects the 10/90 mix: 0.1*0.35 + 0.9*0.09 = 0.116
        let alb = stack.surface_albedo(0.0, None).unwrap();
        assert!((alb[0] - 0.116).abs() < 1e-12);
        assert!((alb[1] - 0.35).abs() < 1e-12);
    }

    #[test]
    fn test_lateral_transport_of_subnormal_volume_keeps_fractions_finite() {
        // A subnormal transfer volume (as transport-length diffusion can produce on nearly flat ground) must not normalize
        // the zero volumes of the other materials by its overflowing reciprocal into NaN fractions
        let mut stack = CompositionStack::new(2);
        stack.add_material(MaterialSpec::new("regolith")).unwrap();
        stack.add_material(MaterialSpec::new("glass")).unwrap();
        stack.set_basement_uniform("regolith", 0.0).unwrap();
        stack
            .add_initial_layer("regolith", &[1.0, 1.0], 1.0)
            .unwrap();
        let areas = array![2.0e5, 2.0e5];
        let transfers = vec![crate::surface::EdgeTransfer {
            src: 0,
            dst: 1,
            volume: 2.3e-316,
        }];
        stack.apply_lateral_transport_subset(None, areas.view(), &transfers);
        for col in &stack.columns {
            for layer in &col.layers {
                assert!(layer.thickness.is_finite());
                assert!(
                    layer.fractions.iter().all(|f| f.is_finite()),
                    "fractions {:?}",
                    layer.fractions
                );
            }
        }
    }

    #[test]
    fn test_lateral_transport_conserves_volume_exactly() {
        let mut stack = CompositionStack::new(4);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Thick explicit layers on all 4 faces so pops never hit basement:
        // Face 0,1: 50 m basalt; Face 2,3: 50 m anorthosite
        stack
            .add_initial_layer("basalt", &[50.0, 50.0, 0.0, 0.0], 0.0)
            .unwrap();
        stack
            .add_initial_layer("anorthosite", &[0.0, 0.0, 50.0, 50.0], 0.0)
            .unwrap();

        let areas = array![100.0, 150.0, 120.0, 80.0];
        let mut elev = array![100.0, 100.0, 100.0, 100.0];
        let datum = 0.0;
        let before = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);

        // Directed edge transfers including erosion, through-flow (face 1), and multi-donor deposition (face 2)
        let transfers = vec![
            crate::surface::EdgeTransfer {
                src: 0,
                dst: 1,
                volume: 300.0,
            },
            crate::surface::EdgeTransfer {
                src: 1,
                dst: 2,
                volume: 450.0,
            },
            crate::surface::EdgeTransfer {
                src: 3,
                dst: 2,
                volume: 200.0,
            },
            crate::surface::EdgeTransfer {
                src: 0,
                dst: 2,
                volume: 100.0,
            },
        ];
        stack.apply_lateral_transport_subset(None, areas.view(), &transfers);
        for t in &transfers {
            elev[t.src] -= t.volume / areas[t.src];
            elev[t.dst] += t.volume / areas[t.dst];
        }

        let after = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);
        for m in 0..2 {
            let rel_err = (after[m] - before[m]).abs() / before[m].max(1.0);
            assert!(
                rel_err < 1e-14,
                "material {m} volume not conserved: before={}, after={}, rel_err={rel_err}",
                before[m],
                after[m]
            );
        }
        // Face 2 (originally 100% anorthosite) must now have basalt transported onto its surface
        let bf = stack.surface_fraction("basalt", 1.0, None).unwrap();
        assert!(
            bf[2] > 0.5,
            "expected basalt deposited onto face 2, got {}",
            bf[2]
        );
    }

    #[test]
    fn test_huang2018_glass_production_destruction_and_onset_cutoff() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("regolith")).unwrap();
        let mut glass_spec = MaterialSpec::new("impact glass");
        glass_spec.track_age = true;
        stack.add_material(glass_spec).unwrap();
        stack.set_basement_uniform("regolith", 0.0).unwrap();
        stack.set_age_bins(3000.0, 0.0, 50.0).unwrap();
        // Onset distance = 10 R; crater radius = 500 m -> onset = 5000 m
        stack
            .set_glass_production(
                "impact glass",
                0.1,
                10.0,
                1.5,
                3.4e6,
                None,
                None,
                None,
                None,
                false,
            )
            .unwrap();

        // Seed preexisting old glass (age bin 40 -> ~2025 Ma) on BOTH inner (Zone I/III) and outer (Zone II) cavity faces
        let old_bin = stack.age_bin_config.unwrap().bin_index(2025.0).unwrap();
        let old_ages = vec![AgeEntry::new(1, old_bin, 0.2)];
        stack.columns[0].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);
        stack.columns[1].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);

        // Crater radius = 500 m, transient_radius = 400 m, melt_fraction = 0.02 -> r_melt ≈ 109 m, r_shock ≈ 163 m
        // Face 0 (r=50 m < r_shock): Zone I/III -> preexisting old glass destroyed!
        // Face 1 (r=350 m > r_shock): Zone II -> preexisting old glass survives!
        // Face 2 (r=1500 m = 3 R < 10 R): proximal ejecta -> receives surviving old glass, NO newly formed glass!
        // Face 3 (r=8000 m = 16 R >= 10 R): distal ejecta -> receives newly formed young glass (bin for 25 Ma = bin 0)!
        let dist = array![50.0, 350.0, 1500.0, 8000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-10.0, -10.0, 0.0, 0.0];
        let ejecta = array![0.0, 0.0, 10.0, 10.0];
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: stack.age_bin_config,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 500.0,
            transient_radius: 400.0,
            age_ma: Some(25.0),
            melt_fraction: 0.02,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            Array1::<f64>::zeros(dist.len()).view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let n_bins = stack.age_bin_config.unwrap().n_bins();
        let young_bin = stack.age_bin_config.unwrap().bin_index(25.0).unwrap() as usize;
        let prox_hist = stack.columns[2].surface_age_histogram(1, 10.0, n_bins);
        let dist_hist = stack.columns[3].surface_age_histogram(1, 10.0, n_bins);

        // Proximal face (3 R < 10 R): NO newly formed young glass, HAS surviving old glass from Zone II
        assert_eq!(
            prox_hist[young_bin], 0.0,
            "proximal ejecta inside onset should have no new glass"
        );
        assert!(
            prox_hist[old_bin as usize] > 0.15,
            "proximal ejecta should retain surviving old glass from Zone II"
        );

        // Distal face (16 R >= 10 R): HAS newly formed young glass, and old glass from Zone I was destroyed
        assert!(
            dist_hist[young_bin] > 0.0,
            "distal ejecta beyond onset must receive newly formed young glass"
        );
        assert!(
            dist_hist[old_bin as usize] < 1e-12,
            "old glass in Zone I/III must be destroyed"
        );

        // Ragged roundtrip must preserve age histograms identically
        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        let (_, h_orig) = stack.age_distribution("impact glass", 10.0, None).unwrap();
        let (_, h_rest) = restored
            .age_distribution("impact glass", 10.0, None)
            .unwrap();
        for (a, b) in h_orig.iter().zip(h_rest.iter()) {
            assert!(
                (a - b).abs() < 1e-6,
                "age histogram mismatch after ragged roundtrip: {a} vs {b}"
            );
        }
    }

    #[test]
    fn test_rim_uplift_and_cavity_conserve_every_material_and_tracer() {
        // 4 faces: Face 0 (bowl, dz = -100 m), Face 1 (structural rim uplift, dz = +43 m, ejecta = +20 m),
        //          Face 2 (ejecta, +37 m), Face 3 (untouched) => V_cut = 10000, V_uplift = 4300, V_dep = 5700.
        // Shallow crater in 1000 m basalt over anorthosite basement, capped by 1 m inert surface tracer.
        let mut stack = CompositionStack::new(4);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.add_material(MaterialSpec::new("tracer")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .add_initial_layer("basalt", &[1000.0, 1000.0, 1000.0, 1000.0], 0.0)
            .unwrap();
        stack
            .add_initial_layer("tracer", &[1.0, 1.0, 1.0, 1.0], 1.0)
            .unwrap();

        let dist = array![200.0, 1100.0, 2500.0, 5000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let mut elev = array![0.0, 0.0, 0.0, 0.0];
        let crater_dz = array![-100.0, 43.0, 0.0, 0.0];
        let ejecta = array![0.0, 20.0, 37.0, 0.0];
        let datum = -3000.0;

        let before_datum =
            stack.material_volumes_above_datum(area.view(), elev.view(), datum, None);
        let before_explicit = stack.explicit_material_volumes(area.view(), None);

        let cfg = CraterTransportConfig {
            n_materials: 3,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: Vec::new(),
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            Array1::<f64>::zeros(dist.len()).view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            None,
        );
        elev += &(&crater_dz + &ejecta);

        let after_datum = stack.material_volumes_above_datum(area.view(), elev.view(), datum, None);
        let after_explicit = stack.explicit_material_volumes(area.view(), None);

        for m in 0..3 {
            let err = (after_datum[m] - before_datum[m]).abs();
            assert!(
                err < 1e-9,
                "material {m} above datum not conserved: before={}, after={}, err={err}",
                before_datum[m],
                after_datum[m]
            );
            let exp_err = (after_explicit[m] - before_explicit[m]).abs();
            assert!(
                exp_err < 1e-9,
                "explicit material {m} lost/created: before={}, after={}, err={exp_err}",
                before_explicit[m],
                after_explicit[m]
            );
        }
    }

    #[test]
    fn test_source_specific_glass_preserves_surviving_glass_and_other_lithologies() {
        // Inner cavity (Face 0, r=200 > r_shock=150 -> Zone II!) has pure anorthosite + 10% surviving old glass;
        // Outer cavity (Face 1, r=400 > r_shock) has pure basalt.
        // Distal Face 3 (r=8000 >= 10 R) receives inner cavity (anorthosite + old glass):
        // mare_glass rule (source="basalt") must produce ZERO mare_glass on Face 3, highland_glass rule
        // (source="anorthosite") must convert only from anorthosite, and old_glass must remain 0.10 intact!
        let mut stack = CompositionStack::new(4);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap(); // 0
        stack.add_material(MaterialSpec::new("basalt")).unwrap(); // 1
        stack.add_material(MaterialSpec::new("mare_glass")).unwrap(); // 2
        stack
            .add_material(MaterialSpec::new("highland_glass"))
            .unwrap(); // 3
        stack.add_material(MaterialSpec::new("old_glass")).unwrap(); // 4
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .set_glass_production(
                "mare_glass",
                0.10,
                10.0,
                1.5,
                3.4e6,
                Some("basalt"),
                None,
                None,
                None,
                false,
            )
            .unwrap();
        stack
            .set_glass_production(
                "highland_glass",
                0.10,
                10.0,
                1.5,
                3.4e6,
                Some("anorthosite"),
                None,
                None,
                None,
                false,
            )
            .unwrap();
        stack
            .set_glass_production(
                "old_glass",
                0.0,
                10.0,
                1.5,
                3.4e6,
                None,
                None,
                None,
                None,
                false,
            )
            .unwrap();

        // Face 0: 90% anorthosite + 10% old_glass (at r=200 > r_shock ~ 163, so Zone II survives!)
        stack.columns[0].push(10.0, &[0.9, 0.0, 0.0, 0.0, 0.1], 1.0, 1e-3, 1e-4, 64);
        // Face 1: 100% basalt
        stack.columns[1].push(10.0, &[0.0, 1.0, 0.0, 0.0, 0.0], 1.0, 1e-3, 1e-4, 64);

        let dist = array![200.0, 400.0, 1500.0, 8000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-10.0, -10.0, 0.0, 0.0];
        let ejecta = array![0.0, 0.0, 10.0, 10.0];
        let cfg = CraterTransportConfig {
            n_materials: 5,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 500.0,
            transient_radius: 400.0,
            melt_fraction: 0.02,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            Array1::<f64>::zeros(dist.len()).view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let distal = stack.columns[3].surface_fractions(10.0, 5);
        assert_eq!(
            distal[2], 0.0,
            "mare_glass must not form from pure anorthosite streamtube"
        );
        assert!(
            distal[3] > 0.0 && distal[3] < 0.01,
            "highland_glass must form at realistic streamtube rate: {}",
            distal[3]
        );
        assert!(
            (distal[4] - 0.1).abs() < 1e-12,
            "surviving Zone II old_glass must not be overwritten: {}",
            distal[4]
        );
        assert!((distal.iter().sum::<f64>() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn test_poisson_mixing_gardens_bare_unfragmented_basement() {
        let mut stack = CompositionStack::new(2);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        assert!(stack.columns[0].layers.is_empty());

        stack
            .apply_poisson_mixing(&[0, 1], &[0.5, 1.0], &[1.0, 1.0], 42)
            .unwrap();
        let reg = stack.regolith_thickness(0.5, None).unwrap();
        assert!((reg[0] - 1.0).abs() < 1e-12);
        assert!((reg[1] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_minton_costello_secondary_poisson_distribution() {
        let delta_k = 83.3_f64; // ~100 Myr lunar NPF degradation state (m^2)
        let d_primary = 10_000.0_f64; // d_sec_max = 500 m -> z_max = 40 m
        let z_max = SEC_H_RATIO * SEC_MAX_FRAC * d_primary;

        let l_shallow = minton_costello_secondary_lambda(0.05, delta_k, d_primary, 1.0);
        let l_mid = minton_costello_secondary_lambda(0.40, delta_k, d_primary, 1.0);
        let l_deep = minton_costello_secondary_lambda(5.0, delta_k, d_primary, 1.0);
        let l_beyond = minton_costello_secondary_lambda(z_max + 0.1, delta_k, d_primary, 1.0);

        assert!(l_shallow > l_mid && l_mid > l_deep && l_deep > 0.0);
        assert_eq!(l_beyond, 0.0);

        // Across 4,000 face draws, empirical median z_50 must satisfy lambda(z_50) ~= ln(2) (~0.34 m at 100 Myr)
        let mut draws: Vec<f64> = (0..4000)
            .map(|fid| sample_secondary_poisson_depth(delta_k, d_primary, 1.0, 1e-4, 2026, fid))
            .collect();
        draws.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let z_50 = 0.5 * (draws[1999] + draws[2000]);
        let lam_at_z50 = minton_costello_secondary_lambda(z_50, delta_k, d_primary, 1.0);
        assert!(
            (lam_at_z50 - std::f64::consts::LN_2).abs() < 0.05,
            "Expected lambda(z_50) ~= ln(2), got {lam_at_z50} at z_50={z_50}"
        );
        assert!(
            (0.25..=0.55).contains(&z_50),
            "Unexpected 100 Myr median secondary gardening depth z_50={z_50} m"
        );
    }

    #[test]
    fn test_interior_melt_sheet_ponds_in_lowest_floor_contours() {
        // 5 faces inside/outside a crater of R = 1000 m, R_tc = 850 m:
        //   Face 0 (r=300 m, z=-200 m): deepest flat floor ring
        //   Face 1 (r=500 m, z=-195 m): slightly higher floor ring
        //   Face 2 (r=50  m, z=-100 m): central peak summit (above melt pool!)
        //   Face 3 (r=850 m, z=-50  m): crater wall (above melt pool!)
        //   Face 4 (r=1500m, z=-250 m): outside crater rim (must NOT receive interior melt!)
        let mut stack = CompositionStack::new(5);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap(); // 0
        stack
            .add_material(MaterialSpec::new("impact melt"))
            .unwrap(); // 1
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Seed 50 m of fragmented floor breccia on all faces so we verify melt sits coherently on top
        stack
            .add_initial_layer("anorthosite", &[50.0, 50.0, 50.0, 50.0, 50.0], 1.0)
            .unwrap();
        stack
            .set_glass_production(
                "impact melt",
                1.0,
                0.0,
                1.5,
                3.4e6,
                None,
                None,
                None,
                None,
                true,
            )
            .unwrap();

        let dist = array![300.0, 500.0, 50.0, 850.0, 1500.0];
        let area = array![1.0e6, 1.0e6, 2.0e5, 1.0e6, 1.0e6];
        let elev = array![-200.0, -198.0, -100.0, -50.0, -250.0];
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 1000.0,
            transient_radius: 850.0,
            melt_fraction: 0.05,
            ..Default::default()
        };

        let fm_ret = (0.05 - ejected_melt_fraction(0.05)).max(0.0);
        let expected_v_ret = fm_ret * (std::f64::consts::PI / 3.0) * 850.0_f64.powi(3);
        assert!(expected_v_ret > 0.0);

        let before_total_vol: f64 = stack
            .explicit_material_volumes(area.view(), None)
            .iter()
            .sum();

        let modified = apply_interior_melt_sheet(
            &mut stack.columns,
            dist.view(),
            area.view(),
            elev.view(),
            &cfg,
            Some(ev),
        );

        let after_vols = stack.explicit_material_volumes(area.view(), None);
        let after_total_vol: f64 = after_vols.iter().sum();

        // Total column volume is strictly conserved (in-place replacement)
        assert!((after_total_vol - before_total_vol).abs() < 1e-6);
        // Emplaced melt volume matches V_ret to machine precision
        assert!(
            (after_vols[1] - expected_v_ret).abs() / expected_v_ret < 1e-9,
            "emplaced melt vol {} != expected {}",
            after_vols[1],
            expected_v_ret
        );
        // Only the two low floor faces (0 and 1) are submerged; central peak (2), wall (3), and exterior (4) stay unmelted
        assert_eq!(modified.len(), 2);
        assert!(modified.contains(&0) && modified.contains(&1));
        // Face 0 (deepest) has thicker melt sheet than Face 1 (2 m higher)
        let h0 = stack.columns[0].layers.last().unwrap().thickness;
        let h1 = stack.columns[1].layers.last().unwrap().thickness;
        assert!(
            (h0 - h1 - 2.0).abs() < 1e-9,
            "expected h0 - h1 == 2 m, got {h0} vs {h1}"
        );
        // Melt sheet is coherent (fragmented_fraction == 0.0) on top of fragmented breccia (1.0)
        assert_eq!(
            stack.columns[0].layers.last().unwrap().fragmented_fraction,
            0.0
        );
        assert_eq!(stack.columns[0].regolith_thickness(0.5), 0.0);
        assert_eq!(stack.columns[1].regolith_thickness(0.5), 0.0);
        // Central peak, wall, and exterior keep their original 50 m regolith and 0% melt
        for f in [2usize, 3, 4] {
            assert_eq!(stack.columns[f].surface_fractions(1.0, 2)[1], 0.0);
            assert!((stack.columns[f].regolith_thickness(0.5) - 50.0).abs() < 1e-9);
        }
    }

    #[test]
    fn test_maxwell_z_streamtube_radial_melt_enrichment_and_conservation() {
        // 1. Direct verification of Maxwell Z=3 streamtube solver and exact integral conservation
        for &fm_ej in &[1e-4, 0.01, 0.05, 0.25, 0.75, 0.99] {
            let u_m = maxwell_z_melt_u(fm_ej);
            assert!(u_m > 0.0 && u_m < 1.0);
            let check = 4.0 * u_m - 3.0 * u_m.powf(4.0 / 3.0);
            assert!(
                (check - fm_ej).abs() < 1e-13,
                "maxwell_z_melt_u({fm_ej}) = {u_m}, residual = {}",
                (check - fm_ej).abs()
            );

            // Partition [0, 1] into 20 non-uniform intervals; weighted average must equal fm_ej
            let edges: Vec<f64> = (0..=20).map(|i| (i as f64 / 20.0).powi(2)).collect();
            let mut prev_f = 1.0_f64;
            let mut total_integ = 0.0_f64;
            for w in edges.windows(2) {
                let f_avg = maxwell_z_streamtube_melt_fraction(w[0], w[1], u_m);
                assert!(
                    f_avg <= prev_f + 1e-14,
                    "melt fraction must decrease monotonically with u"
                );
                prev_f = f_avg;
                total_integ += f_avg * (w[1] - w[0]);
            }
            assert!(
                (total_integ - fm_ej).abs() < 1e-12,
                "streamtube integral {total_integ} != fm_ej {fm_ej}"
            );
        }

        // 2. End-to-end apply_crater_transport with 1 cavity face and 4 radial ejecta rings
        let mut stack = CompositionStack::new(5);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap(); // 0
        stack
            .add_material(MaterialSpec::new("impact melt"))
            .unwrap(); // 1
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .set_glass_production(
                "impact melt",
                1.0,
                0.0,
                1.0,
                3.4e6,
                None,
                None,
                None,
                None,
                true,
            )
            .unwrap();

        // Face 0: cavity (r=200 m, dz=-40 m)
        // Faces 1..4: ejecta rings at 1.5 R (proximal), 3 R, 6 R, 12 R (distal)
        let dist = array![200.0, 1500.0, 3000.0, 6000.0, 12000.0];
        let area = array![100.0, 100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-40.0, 0.0, 0.0, 0.0, 0.0];
        let ejecta = array![0.0, 25.0, 10.0, 4.0, 1.0]; // V_dep = 4000 m^3 == V_cut
        let fm = 0.08_f64;
        let fm_ej = ejected_melt_fraction(fm);
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-6,
            min_layer_thickness: 1e-6,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 1000.0,
            transient_radius: 850.0,
            melt_fraction: fm,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            Array1::<f64>::zeros(dist.len()).view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let f_prox = stack.columns[1].surface_fractions(1.0, 2)[1];
        let f_mid1 = stack.columns[2].surface_fractions(1.0, 2)[1];
        let f_mid2 = stack.columns[3].surface_fractions(1.0, 2)[1];
        let f_dist = stack.columns[4].surface_fractions(1.0, 2)[1];

        // Strictly increasing melt fraction with distance from crater rim
        assert!(
            f_dist > f_mid2 && f_mid2 > f_mid1 && f_mid1 > f_prox && f_prox > 0.0,
            "expected strictly increasing radial melt enrichment: prox={f_prox}, mid1={f_mid1}, mid2={f_mid2}, dist={f_dist}"
        );
        // Distal ejecta should be strongly melt-enriched compared to average fm_ej, and proximal depleted
        assert!(
            f_dist > 5.0 * fm_ej,
            "distal melt fraction {f_dist} should greatly exceed average {fm_ej}"
        );
        assert!(
            f_prox < 0.5 * fm_ej,
            "proximal melt fraction {f_prox} should be well below average {fm_ej}"
        );

        // Total ejected melt volume must equal fm_ej * V_dep to machine precision
        let total_melt_vol = stack.explicit_material_volumes(area.view(), None)[1];
        let expected_melt_vol = fm_ej * 4000.0;
        assert!(
            (total_melt_vol - expected_melt_vol).abs() / expected_melt_vol < 1e-12,
            "total ejected melt volume {total_melt_vol} != expected {expected_melt_vol}"
        );
    }

    #[test]
    fn test_borehole_extraction_and_fallback() {
        let mut stack = CompositionStack::new(2);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack.columns[0].push(8.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        stack.columns[0].push(2.0, &[0.3, 0.7], 1.0, 1e-3, 1e-4, 64);

        let bh = stack.extract_borehole(0).unwrap();
        assert_eq!(bh.face_idx, 0);
        assert_eq!(bh.layers.len(), 2);
        assert_eq!(bh.layers[0].material_name, "basalt (70%)");
        assert_eq!(bh.layers[0].dominant_material_index, Some(1));
        assert!((bh.layers[0].depth_top_m - 0.0).abs() < 1e-12);
        assert!((bh.layers[0].depth_bottom_m - 2.0).abs() < 1e-12);
        assert_eq!(bh.layers[1].material_name, "basalt");
        assert!((bh.total_depth_m - 10.0).abs() < 1e-12);
        assert_eq!(bh.basement_name, "anorthosite");
        assert_eq!(bh.basement_material_index, Some(0));
        assert!(stack.extract_borehole(99).is_none());

        let fb = extract_regolith_fallback_borehole(1, 3.5, "lunar crust");
        assert_eq!(fb.layers.len(), 1);
        assert_eq!(fb.layers[0].material_name, "regolith");
        assert!((fb.total_depth_m - 3.5).abs() < 1e-12);
        assert_eq!(fb.basement_name, "lunar crust");
    }
}
