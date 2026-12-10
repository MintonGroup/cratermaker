import tempfile
import unittest

import numpy as np

from cratermaker import Crater, Rng, Simulation
from cratermaker.components.morphology import Morphology
from cratermaker.components.surface import Surface
from cratermaker.components.target import Target

morphology_models = Morphology.available()


class TestMorphology(unittest.TestCase):
    def setUp(self):
        # Initialize a target and surface for testing
        self.target = Target(name="Moon")
        self.pix = self.target.radius / 10.0
        self.gridlevel = 5

        self.dummy_crater = Crater(
            location=(0.0, 0.0),
            diameter=100000.0,
        )

    def test_rim_floor_correlation(self):
        """The scatter of the rim height and floor depth of simple craters is anticorrelated, and nominal craters have none."""
        morphology = Morphology("basicmoon", seed=4)
        craters = [morphology.Crater(final_diameter=3e3, morphology=morphology, conserve_volume=False) for _ in range(400)]
        rim = np.log([c.rim_height for c in craters])
        floor = np.log([-c.floor_elevation for c in craters])
        self.assertAlmostEqual(np.corrcoef(rim, floor)[0, 1], -0.496, delta=0.1)
        nominal = [
            morphology.Crater(final_diameter=3e3, morphology=morphology, monte_carlo=False, conserve_volume=False)
            for _ in range(2)
        ]
        self.assertEqual(nominal[0].rim_height, nominal[1].rim_height)
        self.assertEqual(nominal[0].floor_elevation, nominal[1].floor_elevation)

    def test_smooth_volume_balance_penalizes_extreme_frac_ejrim(self):
        """Nominal simple craters balance near frac_ejrim = 0.3, and taller rims adjust frac_ejrim and ejprofile smoothly."""
        morphology = Morphology("basicmoon", seed=12)
        for diameter in (200.0, 1e3, 2e3, 5e3, 10e3):
            c = morphology.Crater(final_diameter=diameter, morphology=morphology, monte_carlo=False)
            excavated = morphology.estimate_volume(c, include_crater=True, include_ejecta=False)
            deposit = c.frac_ejrim * 2 * np.pi * c.rim_height * c.radius**2 / (-c.ejprofile - 2)
            with self.subTest(diameter=diameter):
                self.assertLess(abs(deposit + excavated) / -excavated, 1e-6)
                self.assertGreater(c.frac_ejrim, 0.2)
                self.assertLess(c.frac_ejrim, 0.45)

        # Varying rim height across a factor of two produces a smooth, continuous change in frac_ejrim without collapsing to ~0
        base = morphology.Crater(final_diameter=2e3, morphology=morphology, monte_carlo=False, conserve_volume=False)
        fracs = []
        for scale in np.linspace(0.7, 1.4, 8):
            c = morphology.Crater(
                final_diameter=2e3,
                morphology=morphology,
                monte_carlo=False,
                rim_height=scale * base.rim_height,
                floor_elevation=base.floor_elevation,
                rim_width=base.rim_width,
                floor_radius=base.floor_radius,
                wall_curvature=base.wall_curvature,
                floor_blend=base.floor_blend,
            )
            fracs.append(c.frac_ejrim)
            excavated = morphology.estimate_volume(c, include_crater=True, include_ejecta=False)
            deposit = c.frac_ejrim * 2 * np.pi * c.rim_height * c.radius**2 / (-c.ejprofile - 2)
            self.assertLess(abs(deposit + excavated) / -excavated, 1e-6)
        self.assertGreater(min(fracs), 0.15)
        self.assertLess(np.max(np.abs(np.diff(fracs))), 0.08)

    def test_low_rim_crater_forms(self):
        """Craters with no rim or a very low one form, without NaNs. Ejecta thinner at the rim than the surface's smallest length is not part of the crater (scaling it to conserve volume used to pile the excavated volume onto the faces at the rim, and the diffusion of that pile did not finish)."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for rim_height in (0.0, 1e-10, 1e-2, 1.0):
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    morphology="basicmoon",
                    resolution=200.0,
                    local_radius=15e3,
                    local_location=(0, 0),
                    overwrite=True,
                    seed=1,
                    save_observed=False,
                    save_emplaced=False,
                )
                sim.emplace(
                    diameter=9.5e3,
                    location=(0, 0),
                    rim_height=rim_height,
                    floor_elevation=-1873.0,
                    rim_width=98.0,
                    floor_radius=1000.0,
                    wall_curvature=0.5,
                    floor_blend=0.5,
                )
                elevation = np.asarray(sim.surface.face_elevation)
                with self.subTest(rim_height=rim_height):
                    self.assertFalse(np.any(np.isnan(elevation)))
                    self.assertLess(np.min(elevation), -1500.0)

    def test_floor_tilt(self):
        """The floor tilt is drawn unless given, kept on copies, zero for nominal craters, and tilts the floor as given."""
        morphology = Morphology("basicmoon", seed=2)
        drawn = [morphology.Crater(final_diameter=50e3, morphology=morphology).floor_tilt for _ in range(500)]
        self.assertAlmostEqual(np.median(drawn), 0.43, delta=0.05)
        given = morphology.Crater(final_diameter=50e3, morphology=morphology, floor_tilt=2.0, floor_tilt_bearing=90.0)
        copy = type(given)(crater=given)
        self.assertEqual((copy.floor_tilt, copy.floor_tilt_bearing), (2.0, 90.0))
        self.assertEqual(morphology.Crater(final_diameter=50e3, morphology=morphology, monte_carlo=False).floor_tilt, 0.0)

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                morphology="basicmoon",
                resolution=500.0,
                local_radius=60e3,
                local_location=(0, 0),
                overwrite=True,
                seed=3,
                save_observed=False,
                save_emplaced=False,
            )
            sim.morphology.do_slope_collapse = False
            sim.emplace(diameter=50e3, location=(0, 0), peak_height=0.0, floor_tilt=2.0, floor_tilt_bearing=90.0)
            local = sim.surface.local
            # East and north of the crater center (at 0, 0)
            radius = sim.surface.radius
            lat = np.radians(np.asarray(local.face_lat))
            x = radius * np.cos(lat) * np.radians(np.asarray(local.face_lon))
            y = radius * lat
            z = np.asarray(local.face_elevation)
            floor = np.hypot(x, y) < 10e3
            a, b, _ = np.linalg.lstsq(np.column_stack([x[floor], y[floor], np.ones(floor.sum())]), z[floor], rcond=None)[0]
            # Descending eastward at 2 degrees
            self.assertAlmostEqual(np.degrees(np.arctan(-a)), 2.0, delta=0.2)
            self.assertAlmostEqual(b, 0.0, delta=0.005)

    def test_model_registration(self):
        models = Morphology.available()
        self.assertIn("basicmoon", models)

    def test_model_instantiation(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=self.gridlevel, target=self.target, reset=True)
            for model_name in morphology_models:
                morphology = Morphology(model_name, surface=surface)
                self.assertIsInstance(morphology, object)
                self.assertEqual(morphology.component_name, model_name)

    def test_form_crater_executes(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(model_name, surface=surface)
                morphology.emplace(self.dummy_crater)

    def test_make_morphology(self):
        # Test the make_morphology function
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(morphology=model_name, surface=surface)
                self.assertIsInstance(morphology, Morphology)

    def test_finite_profile_values(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(morphology=model_name, surface=surface)
                crater_radius_values = [1.0, 1e3, 15e3, 50e3, 500e3, 3000e3]
                rvals = np.linspace(0, 10, 1000)
                bvals = np.zeros_like(rvals)
                for radius in crater_radius_values:
                    crater = Crater(radius=radius)
                    crater_shape = morphology.crater_profile(crater, rvals * radius, bvals)
                    self.assertTrue(
                        np.all(np.isfinite(crater_shape)),
                        f"Crater profile for {model_name} contains NaN or Inf values.",
                    )
                    ejecta_shape = morphology.ejecta_profile(crater, rvals * radius, bvals)
                    self.assertTrue(
                        np.all(np.isfinite(ejecta_shape)),
                        f"Ejecta profile for {model_name} contains NaN or Inf values.",
                    )

    def test_ejecta_profile_uses_bearings(self):
        # The realmoon rim varies with bearing, so its ejecta profile near the rim must too. Passing the bearings through to the
        # profile function previously failed silently and every point was evaluated at bearing 0.
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="realmoon", surface=surface)
            crater = morphology.Crater(diameter=50e3, location=(0.0, 0.0))
            rvals = np.full(36, crater.radius)
            bvals = np.linspace(0.0, 350.0, 36)
            ejecta = morphology.ejecta_profile(crater, rvals, bvals)
            ejecta_at_zero = morphology.ejecta_profile(crater, rvals, np.zeros_like(bvals))
            self.assertFalse(np.array_equal(ejecta, ejecta_at_zero), "realmoon ejecta profile ignores bearings")

    def test_ejecta_distribution_executes(self):
        # The ray (do_rays=True) path calls ejecta_profile with bearings as a keyword argument
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(morphology=model_name, surface=surface)
                crater = morphology.Crater(diameter=50e3, location=(0.0, 0.0))
                rvals = np.linspace(0.0, 5.0 * crater.radius, 50)
                bvals = np.linspace(0.0, 350.0, 50)
                thickness, intensity = morphology.ejecta_distribution(crater, rvals, bvals)
                self.assertEqual(thickness.shape, rvals.shape)
                self.assertTrue(np.all(np.isfinite(thickness)) and np.all(np.isfinite(intensity)))

    def test_form_craters_matches_sequential(self):
        # Forming a batch of non-overlapping craters in parallel must give exactly the same surface as forming them one at a time
        locations = [(0.0, 0.0), (90.0, 0.0), (180.0, 0.0), (-90.0, 0.0), (0.0, 60.0), (0.0, -60.0)]
        for model_name in morphology_models:
            results = []
            for batched in (False, True):
                with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                    surface = Surface(
                        sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel
                    )
                    morphology = Morphology(morphology=model_name, surface=surface, ejecta_truncation=5.0, seed=4321)
                    craters = [morphology.Crater(diameter=100e3, location=loc) for loc in locations]
                    face_sets = [set(np.asarray(morphology.overlap_function(c)[1]).tolist()) for c in craters]
                    self.assertTrue(
                        all(not (face_sets[i] & face_sets[j]) for i in range(len(face_sets)) for j in range(i)),
                        "test craters must have non-overlapping regions",
                    )
                    if batched:
                        morphology.form_craters(craters)
                    else:
                        for crater in craters:
                            morphology.form_crater(crater)
                    variables = surface.uxds.variables
                    results.append(
                        [variables[name].data.copy() for name in ("face_elevation", "node_elevation", "regolith_thickness")]
                    )
            for sequential, batched in zip(*results, strict=True):
                np.testing.assert_array_equal(batched, sequential, err_msg=f"{model_name}: batched result differs")

    def test_crater_excavates_regolith_only_to_crater_depth(self):
        """A shallow crater on a thick pre-existing regolith layer must only excavate down to the crater's depth."""
        for model_name in morphology_models:
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    morphology=model_name,
                    overwrite=True,
                    local_location=(0.0, 0.0),
                    local_radius=5e3,
                    resolution=100.0,
                    seed=1234,
                    do_slope_collapse=False,
                    save_observed=False,
                    save_emplaced=False,
                )
                initial_regolith = 1000.0
                sim.surface.add_data(
                    name="regolith_thickness",
                    long_name="regolith thickness",
                    units="m",
                    data=initial_regolith,
                    isfacedata=True,
                    overwrite=True,
                )
                # 2 km simple crater has floor depth ~320 m, well shallower than 1000 m initial regolith
                crater = sim.morphology.Crater(diameter=2e3, location=(0.0, 0.0), monte_carlo=False)
                sim.morphology.form_crater(crater)

                region = sim.surface.extract_region(location=(0.0, 0.0), region_radius=2e3)
                interior = region.face_distance < 0.5 * crater.radius
                self.assertTrue(np.any(interior))
                interior_regolith = region.regolith_thickness[interior]
                interior_elev = region.face_elevation[interior]
                # Pre-existing regolith must be reduced by excavation depth, NOT zeroed out
                self.assertTrue(
                    np.all(interior_regolith > 0.0),
                    f"{model_name}: regolith was completely zeroed inside a crater shallower than the regolith layer",
                )
                self.assertTrue(
                    np.all(interior_regolith < initial_regolith),
                    f"{model_name}: regolith was not excavated inside the crater",
                )
                # On the deep floor (where ejecta is negligible), remaining regolith should be close to initial_regolith + elev
                np.testing.assert_allclose(interior_regolith, initial_regolith + interior_elev, atol=25.0)

    def test_simple_crater_breccia_lens_and_bare_wall(self):
        """A simple crater on thin regolith creates a parabolic breccia lens inside R_t and excavates the outer wall to bedrock."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                morphology="basicmoon",
                overwrite=True,
                local_location=(0.0, 0.0),
                local_radius=5e3,
                resolution=100.0,
                seed=1234,
                do_slope_collapse=False,
                save_observed=False,
                save_emplaced=False,
            )
            sim.surface.add_data(
                name="regolith_thickness",
                long_name="regolith thickness",
                units="m",
                data=10.0,
                isfacedata=True,
                overwrite=True,
            )
            crater = sim.morphology.Crater(diameter=2e3, location=(0.0, 0.0), monte_carlo=False)
            sim.morphology.form_crater(crater)
            self.assertTrue(np.all(sim.surface.regolith_thickness >= 0.0))

            region = sim.surface.extract_region(location=(0.0, 0.0), region_radius=crater.radius)
            r = region.face_distance
            t = region.regolith_thickness
            expected_max = max(0.0, crater.transient_diameter / 3.0 - abs(crater.floor_elevation))

            # Center of the simple crater has the Hirabayashi/Richardson parabolic breccia lens
            center = r < 0.15 * crater.radius
            self.assertTrue(np.any(center))
            np.testing.assert_allclose(
                t[center],
                expected_max * (1.0 - (r[center] / crater.transient_radius) ** 2),
                atol=10.0,
            )

            # Outer wall just beyond R_t (where the crater wall is already near/above the pre-impact surface) has no breccia lens,
            # so regolith stays at or near the pre-existing 10 m layer (plus any minor inner-rim ejecta) rather than getting a lens.
            outer_wall = (r > crater.transient_radius + 20.0) & (r < 0.92 * crater.radius)
            self.assertTrue(np.any(outer_wall))
            self.assertTrue(np.all(t[outer_wall] < 0.25 * expected_max))

    def test_complex_crater_breccia_lens(self):
        """A complex crater forms a floor breccia lens (~0.684 * |floor_elevation|) without adding central-peak regolith."""
        for model_name in morphology_models:
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    morphology=model_name,
                    overwrite=True,
                    local_location=(0.0, 0.0),
                    local_radius=60e3,
                    resolution=1000.0,
                    seed=42,
                    do_slope_collapse=False,
                    save_observed=False,
                    save_emplaced=False,
                )
                crater = sim.morphology.Crater(diameter=50e3, location=(0.0, 0.0), monte_carlo=False)
                sim.morphology.form_crater(crater)
                self.assertTrue(np.all(sim.surface.regolith_thickness >= 0.0))

                region = sim.surface.extract_region(location=(0.0, 0.0), region_radius=crater.radius)
                r = region.face_distance
                t = region.regolith_thickness
                expected_floor = (0.32 / 0.19 - 1.0) * abs(crater.floor_elevation)

                # Off-peak flat floor has ~expected_floor breccia lens thickness
                floor_ring = (r > 0.25 * crater.radius) & (r < 0.45 * crater.radius)
                self.assertTrue(np.any(floor_ring))
                np.testing.assert_allclose(np.median(t[floor_ring]), expected_floor, rtol=0.15)

    def test_regolith_sources_options(self):
        """Morphology.regolith_sources toggles ejecta, breccia_lens, diffusion, and slope_collapse cleanly."""
        all_keys = ("ejecta", "breccia_lens", "diffusion", "slope_collapse")
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                morphology="basicmoon",
                overwrite=True,
                local_location=(0.0, 0.0),
                local_radius=60e3,
                resolution=2000.0,
                seed=42,
                do_slope_collapse=False,
                save_observed=False,
                save_emplaced=False,
            )
            m = sim.morphology
            # Default: all True
            self.assertEqual(m.regolith_sources, dict.fromkeys(all_keys, True))

            # Normalization of all accepted input forms
            m.regolith_sources = False
            self.assertEqual(m.regolith_sources, dict.fromkeys(all_keys, False))
            m.regolith_sources = "all"
            self.assertEqual(m.regolith_sources, dict.fromkeys(all_keys, True))
            m.regolith_sources = "none"
            self.assertEqual(m.regolith_sources, dict.fromkeys(all_keys, False))
            m.regolith_sources = "ejecta"
            self.assertEqual(m.regolith_sources, {k: (k == "ejecta") for k in all_keys})
            m.regolith_sources = ["ejecta", "breccia_lens"]
            self.assertEqual(m.regolith_sources, {k: (k in ("ejecta", "breccia_lens")) for k in all_keys})
            m.regolith_sources = {"diffusion": False}
            self.assertEqual(
                m.regolith_sources,
                {k: (k not in ("diffusion")) for k in all_keys},
            )
            with self.assertRaises(ValueError):
                m.regolith_sources = ["not_a_source"]
            with self.assertRaises(TypeError):
                m.regolith_sources = {"ejecta": "yes"}

        # Behavioral verification on both basicmoon and realmoon
        for model_name in morphology_models:
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                # 1) All sources off -> topography changes, regolith stays 0
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    morphology=model_name,
                    regolith_sources=False,
                    overwrite=True,
                    local_location=(0.0, 0.0),
                    local_radius=60e3,
                    resolution=2000.0,
                    seed=42,
                    do_slope_collapse=True,
                    save_observed=False,
                    save_emplaced=False,
                )
                crater = sim.morphology.Crater(diameter=50e3, location=(0.0, 0.0), monte_carlo=False)
                sim.morphology.form_crater(crater)
                self.assertGreater(np.max(np.abs(sim.surface.face_elevation)), 100.0)
                np.testing.assert_array_equal(sim.surface.regolith_thickness, 0.0)

                # 2) Ejecta only -> exterior > 0, interior floor == 0
                sim.surface.uxds.variables["face_elevation"].data[:] = 0.0
                sim.surface.uxds.variables["node_elevation"].data[:] = 0.0
                sim.surface.uxds.variables["regolith_thickness"].data[:] = 0.0
                sim.morphology.regolith_sources = ["ejecta"]
                sim.morphology.form_crater(crater)
                region = sim.surface.extract_region(location=(0.0, 0.0), region_radius=50e3)
                r = region.face_distance
                t = region.regolith_thickness
                self.assertTrue(np.all(t[r < 0.5 * crater.radius] == 0.0))
                self.assertGreater(np.max(t[r > 1.2 * crater.radius]), 0.0)

                # 3) Breccia lens only -> floor > 0, exterior == 0
                sim.surface.uxds.variables["face_elevation"].data[:] = 0.0
                sim.surface.uxds.variables["node_elevation"].data[:] = 0.0
                sim.surface.uxds.variables["regolith_thickness"].data[:] = 0.0
                sim.morphology.regolith_sources = ["breccia_lens"]
                sim.morphology.form_crater(crater)
                t = region.regolith_thickness
                self.assertGreater(np.median(t[r < 0.4 * crater.radius]), 0.0)
                self.assertTrue(np.all(t[r > 1.2 * crater.radius] == 0.0))

    def test_ejecta_thickness_alias_backwards_compatibility(self):
        """Accessing or plotting 'ejecta_thickness' resolves to 'regolith_thickness' with a DeprecationWarning."""
        import warnings

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="basicmoon", surface=surface, seed=42)
            crater = morphology.Crater(diameter=100e3, location=(0.0, 0.0), monte_carlo=False)
            morphology.form_crater(crater)

            self.assertIn("regolith_thickness", surface.uxds.data_vars)
            self.assertNotIn("ejecta_thickness", surface.uxds.data_vars)

            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", DeprecationWarning)
                alias_vals = surface.ejecta_thickness
            self.assertTrue(any(issubclass(w.category, DeprecationWarning) for w in caught))
            np.testing.assert_array_equal(alias_vals, surface.regolith_thickness)

            region = surface.extract_region(location=(0.0, 0.0), region_radius=100e3)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always", DeprecationWarning)
                local_alias_vals = region.ejecta_thickness
            self.assertTrue(any(issubclass(w.category, DeprecationWarning) for w in caught))
            np.testing.assert_array_equal(local_alias_vals, region.regolith_thickness)

    def test_form_craters_rejects_overlapping_regions(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(morphology=model_name, surface=surface)
                craters = [morphology.Crater(diameter=150e3, location=(0.0, 0.0)) for _ in range(2)]
                with self.assertRaises(ValueError):
                    morphology.form_craters(craters)

    _basicmoon = None

    @staticmethod
    def _morphometry(diameter, morphology_type, seed=0, nominal=True):
        """The basicmoon morphometry of a crater as a dict, drawn without volume conservation (nominal unless `nominal` is False)."""
        from cratermaker.bindings import basicmoon_bindings

        if TestMorphology._basicmoon is None:
            TestMorphology._basicmoon = Morphology("basicmoon")
        settings = TestMorphology._basicmoon._morphometry_settings(nominal, False)
        values = basicmoon_bindings.sample_basicmoon_morphometry(float(diameter), morphology_type, *settings, seed)
        return dict(zip(basicmoon_bindings.morphometry_parameter_names(), values, strict=True))

    def test_peak_ring_layout(self):
        # Central peaks open into peak rings from 200 to 300 km, at a nearly constant fraction of the rim radius
        def ring_radius(d):
            return self._morphometry(d, "complex")["peak_ring_radius"]

        self.assertEqual(ring_radius(150e3), 0.0)
        self.assertAlmostEqual(ring_radius(300e3) / 150e3, 0.460 * (300e3 / 340.2e3) ** 0.107)
        # The ring radius grows monotonically and continuously with diameter
        diameters = np.geomspace(150e3, 1500e3, 400)
        radii = np.array([ring_radius(d) for d in diameters])
        self.assertTrue(np.all(np.diff(radii) >= 0.0))
        self.assertLess(np.max(np.diff(radii)), 0.02 * radii[-1])
        self.assertAlmostEqual(ring_radius(900e3) / 450e3, 0.460 * (900e3 / 340.2e3) ** 0.107)

    def test_ring_layout_capped_at_orientale(self):
        # Beyond Orientale, the ring ratios are not extrapolated and the scatter of the ring radii stays fixed in m
        D0 = 988.6e3
        ring = self._morphometry(3 * D0, "complex")["peak_ring_radius"] / (1.5 * D0)
        self.assertAlmostEqual(ring, self._morphometry(D0, "complex")["peak_ring_radius"] / (0.5 * D0))
        for morphology_type, name in (("complex", "peak_ring_radius"), ("multiring", "scarp_radius")):
            spread = []
            for d in (D0, 3 * D0):
                radii = np.array([self._morphometry(d, morphology_type, seed=i, nominal=False)[name] for i in range(2000)])
                spread.append(np.std(radii))
            self.assertLess(abs(spread[1] / spread[0] - 1.0), 0.1)

    def test_ring_scarp(self):
        # Only multiring basins have a ring scarp; its height grows in from 0 as they grow from 500 to 650 km in proportion to relief
        def scarp(d, morphology_type="multiring"):
            m = self._morphometry(d, morphology_type)
            return m["scarp_radius"], m["scarp_height"], m["scarp_width"], m["rim_height"] - m["floor_elevation"]

        self.assertEqual(scarp(400e3, "complex")[:3], (0.0, 0.0, 0.0))
        self.assertEqual(scarp(500e3)[1], 0.0)
        diameters = np.geomspace(500e3, 700e3, 50)
        heights = [scarp(d)[1] for d in diameters]
        self.assertTrue(np.all(np.diff(heights) >= 0.0))
        _, height, _, relief = scarp(diameters[-1])
        self.assertAlmostEqual(height / relief, 0.30)

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="basicmoon", surface=surface, seed=7)
            crater = morphology.Crater(diameter=1000e3, location=(0.0, 0.0))
            self.assertTrue(crater.has_scarp)
            self.assertGreater(crater.peak_ring_radius, 0.0)
            # The scarp is a ridge added to the profile: its crest is at scarp_radius, scarp_height above the profile without it
            plain = morphology.Crater(crater=crater, scarp_radius=0.0, scarp_height=0.0, scarp_width=0.0)
            self.assertFalse(plain.has_scarp)
            r = np.linspace(0.0, 1.5 * crater.radius, 3001)
            ridge = morphology.crater_profile(crater, r) - morphology.crater_profile(plain, r)
            self.assertAlmostEqual(r[np.argmax(ridge)] / crater.scarp_radius, 1.0, places=2)
            self.assertAlmostEqual(ridge.max() / crater.scarp_height, 1.0, places=3)
            # The steep inner face is narrower than the back slope
            inner = r[(ridge > 0.5 * crater.scarp_height) & (r < crater.scarp_radius)]
            outer = r[(ridge > 0.5 * crater.scarp_height) & (r > crater.scarp_radius)]
            self.assertLess(crater.scarp_radius - inner.min(), outer.max() - crater.scarp_radius)
            self.assertEqual(ridge[r > crater.scarp_radius + 4 * crater.scarp_width].max(), 0.0)

    def test_legacy_ring_rows_are_dropped(self):
        # Files written when the rings of multiring basins were separate ring craters still load: their ring rows are skipped
        from cratermaker.components.crater import _drop_legacy_rings

        self.assertIsNone(_drop_legacy_rings({"id": 2, "morphology_type": "ring", "parent": 1, "isring": True}))
        self.assertEqual(
            _drop_legacy_rings({"id": 1, "morphology_type": "multiring", "isring": False}),
            {"id": 1, "morphology_type": "multiring"},
        )

    def test_morphology_type_classified_by_size(self):
        # Without an explicit morphology_type, craters are classified from their size
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in morphology_models:
                morphology = Morphology(morphology=model_name, surface=surface, seed=7)
                # Only multiring basins have a ring scarp (the Outer Rook ring of Orientale); the terraces of complex craters
                # are variation about the axisymmetric profile
                expected = {1e3: ("simple", False), 60e3: ("complex", False), 600e3: ("multiring", True)}
                for diameter, (morphology_type, has_scarp) in expected.items():
                    crater = morphology.Crater(diameter=diameter, location=(0.0, 0.0))
                    self.assertEqual(crater.morphology_type, morphology_type, f"{model_name} D={diameter}")
                    self.assertEqual(crater.has_scarp, has_scarp, f"{model_name} D={diameter}")
                explicit = morphology.Crater(diameter=15e3, location=(0.0, 0.0), morphology_type="complex")
                self.assertEqual(explicit.morphology_type, "complex")

    def test_realmoon_ejecta_never_negative(self):
        # The field is shared between the uplift and the ejecta in proportion to their parts of the profile's height, so the
        # ejecta part is never negative (and never clipped when the crater forms), and the crater and ejecta parts sum to the total
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="realmoon", surface=surface, seed=11, hfield_pix=1e3)
            for diameter in (60e3, 250e3):
                crater = morphology.Crater(diameter=diameter, location=(0.0, 0.0))
                r = np.repeat(np.linspace(0.0, 2.0 * crater.radius, 400), 72)
                b = np.tile(np.arange(72) * 5.0, 400)
                total = morphology.crater_profile(crater, r, bearings=b, include_crater=True, include_ejecta=True)
                crater_part = morphology.crater_profile(crater, r, bearings=b, include_crater=True, include_ejecta=False)
                ejecta_part = morphology.crater_profile(crater, r, bearings=b, include_crater=False, include_ejecta=True)
                self.assertGreaterEqual(ejecta_part.min(), 0.0)
                # The ejecta takes at most the whole field, so it is never thicker than the crater is high
                self.assertLessEqual(ejecta_part.max(), total.max())
                np.testing.assert_allclose(crater_part + ejecta_part, total, atol=1e-6)

    def test_realmoon_wall_levels(self):
        # Complex craters get stacked wall levels whose outermost one is the rim outline; simple craters get none
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="realmoon", surface=surface, seed=11, hfield_pix=500.0)
            crater = morphology.Crater(diameter=100e3, location=(0.0, 0.0))
            self.assertEqual(crater.morphology_type, "complex")
            nominal, levels, params = crater.wall
            self.assertGreaterEqual(len(nominal), 2)
            self.assertEqual(nominal[0], 1.0)
            self.assertTrue(np.all(np.diff(nominal) < 0))
            self.assertGreaterEqual(nominal[-1], crater.floor_radius / crater.radius)
            rim = crater.hfield[0]
            self.assertEqual(levels.shape, (3, len(nominal), len(rim)))
            # The rim outline is the smooth part (k <= 8) of the crest, the outermost level at each bearing
            F = np.fft.rfft(np.log(levels[0].max(axis=0)))
            F[9:] = 0.0
            np.testing.assert_allclose(rim, np.exp(np.fft.irfft(F, n=len(rim))))
            self.assertTrue(np.all((levels[1] >= 0) & (levels[1] <= 1)))
            r = np.linspace(0, 2 * crater.radius, 200)
            self.assertTrue(np.all(np.isfinite(morphology.crater_profile(crater, r, bearings=np.full(200, 30.0)))))
            simple = morphology.Crater(diameter=2e3, location=(0.0, 0.0))
            self.assertEqual(len(simple.wall[0]), 0)

    def test_make_craters_matches_crater_maker(self):
        # make_craters (drawn in Rust all at once) makes the same craters, from the same draws, as Crater.maker one at a time
        sizes = np.array([1e3, 8e3, 20e3, 60e3, 250e3, 700e3])
        locations = np.column_stack([np.linspace(-170.0, 170.0, sizes.size), np.linspace(-60.0, 60.0, sizes.size)])
        times = np.linspace(4000.0, 10.0, sizes.size)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            for model_name in ("basicmoon", "realmoon"):
                for kind, kind_sizes in (("diameter", sizes), ("projectile_diameter", sizes / 20.0)):
                    with self.subTest(morphology=model_name, kind=kind):
                        batch = Morphology(morphology=model_name, surface=surface, seed=11)
                        loop = Morphology(morphology=model_name, surface=surface, seed=11)
                        self.assertIsNotNone(batch._new_crater_model())
                        fast = batch.make_craters(kind_sizes, locations, times, kind=kind)
                        slow = [
                            loop.Crater(location=tuple(location), time=time, **{kind: size})
                            for size, location, time in zip(kind_sizes, locations, times, strict=True)
                        ]
                        for a, b in zip(fast, slow, strict=True):
                            self.assertIs(type(a), type(b))
                            self.assertEqual(a.as_dict(skip_complex_data=True), b.as_dict(skip_complex_data=True))
                            self.assertIs(a.morphology, batch)
                        self.assertEqual(batch.rng.state, loop.rng.state)

    def test_realmoon_copy_keeps_field(self):
        # Copying a crater (with the constructor or with maker) keeps the field it has already drawn, without drawing any random
        # numbers; a copy with a different size is a different crater, which draws its own
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, target=self.target, reset=True, grid_level=self.gridlevel)
            morphology = Morphology(morphology="realmoon", surface=surface, seed=7)
            crater = morphology.Crater(diameter=600e3, location=(10.0, 5.0))
            rim, field, _ = crater.hfield
            rng_state = morphology.rng.state
            copies = [type(crater)(crater=crater, morphology=morphology), morphology.Crater(crater=crater)]
            for c in copies:
                self.assertEqual(c.id, crater.id)
                self.assertEqual(c.morphology_type, crater.morphology_type)
                self.assertEqual(c.rim_height, crater.rim_height)
                np.testing.assert_array_equal(c.hfield[0], rim)
                np.testing.assert_array_equal(c.hfield[1], field)
            self.assertEqual(morphology.rng.state, rng_state, "copying drew random numbers")
            resized = morphology.Crater(crater=crater, diameter=5e3)
            self.assertEqual(resized.morphology_type, "simple")
            self.assertIsNone(getattr(resized._var, "_hfield", None))

    def test_crater_depth_surface(self):
        # Tests that the surface elevations are expected
        diameter_list = [200e3, 500e3, 1000e3]
        delta_vals = [0.33, 0.33, 0.25]

        surface_args = {
            "icosphere": {"grid_level": 6},
            "arbitrary_resolution": {
                "resolution": 30e3,
            },
            "hireslocal": {
                "resolution": 1.0e3,
                "local_location": (0, 0),
                "local_radius": 100e3,
            },
        }

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for name, args in surface_args.items():
                sim = Simulation(
                    sim_dir=simdir,
                    surface=name,
                    morphology="basicmoon",
                    overwrite=True,
                    seed=8675309,
                    **args,
                )
                for diameter, delta in zip(diameter_list, delta_vals, strict=False):
                    sim.reset()
                    # verify that the surface is flat
                    self.assertAlmostEqual(
                        sim.surface.node_elevation.min(),
                        0.0,
                        delta=1e0,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )
                    self.assertAlmostEqual(
                        sim.surface.face_elevation.min(),
                        0.0,
                        delta=1e0,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )
                    self.assertAlmostEqual(
                        sim.surface.node_elevation.max(),
                        0.0,
                        delta=1e0,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )
                    self.assertAlmostEqual(
                        sim.surface.face_elevation.max(),
                        0.0,
                        delta=1e0,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )

                    crater = sim.Crater(diameter=diameter, location=(0, 0), peak_height=0.0)
                    sim.emplace(crater)

                    # Verify that the crater depth and rim heights are close to the expected values
                    self.assertAlmostEqual(
                        sim.surface.node_elevation.min() / crater.floor_elevation,
                        1.0,
                        delta=delta,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )
                    self.assertAlmostEqual(
                        sim.surface.face_elevation.min() / crater.floor_elevation,
                        1.0,
                        delta=delta,
                        msg=f"Failed for {name} with diameter {diameter}",
                    )
                    # The rim height can only be measured where the surface contains the rim and its mesh resolves it (basins
                    # have narrow rims)
                    if crater.rim_width >= 2 * sim.surface.pix and getattr(sim.surface, "local_radius", np.inf) > crater.radius:
                        self.assertAlmostEqual(
                            sim.surface.node_elevation.max() / crater.rim_height,
                            1.0,
                            delta=2 * delta,
                            msg=f"Failed for {name} with diameter {diameter}",
                        )
                        self.assertAlmostEqual(
                            sim.surface.face_elevation.max() / crater.rim_height,
                            1.0,
                            delta=2 * delta,
                            msg=f"Failed for {name} with diameter {diameter}",
                        )


class TestRealMoon(unittest.TestCase):
    _peak_tmpdir: tempfile.TemporaryDirectory | None = None
    _peak_sim_instance: Simulation | None = None

    @classmethod
    def tearDownClass(cls):
        if cls._peak_tmpdir is not None:
            cls._peak_tmpdir.cleanup()
            cls._peak_tmpdir = None
            cls._peak_sim_instance = None
        super().tearDownClass()

    @classmethod
    def _shared_peak_sim(cls, D: float, rng_seed: int) -> Simulation:
        """Reuse a single 300 m hireslocal mesh across the four D=60 km peak tests, resetting elevations & RNG."""
        if cls._peak_sim_instance is None:
            cls._peak_tmpdir = tempfile.TemporaryDirectory(ignore_cleanup_errors=True)
            cls._peak_sim_instance = Simulation(
                sim_dir=cls._peak_tmpdir.name,
                surface="hireslocal",
                morphology="realmoon",
                local_location=(0, 0),
                local_radius=1.5 * D,
                resolution=D / 200,
                overwrite=True,
                seed=rng_seed,
                save_observed=False,
                save_emplaced=False,
            )
        else:
            cls._peak_sim_instance.reset()
        sim = cls._peak_sim_instance
        rng = Rng(rng_seed)
        sim.rng = rng
        sim.morphology.rng = rng
        sim.scaling.rng = rng
        sim.projectile.rng = rng
        sim.production.rng = rng
        return sim
    """The realistic lunar morphology: the basic crater warped by a rim outline, plus a field of variation (the H-field)."""

    def test_ejecta_balances_crater_without_profile_peak(self):
        """The ejecta of a crater balances its crater part. A realmoon peak takes its volume from the floor, so the balance is with the profile without the basic Gaussian peak; a basicmoon peak is part of the profile."""
        from types import SimpleNamespace

        from cratermaker.components.morphology.basicmoon import _PROFILE_PARAMETERS

        for name in ("basicmoon", "realmoon"):
            morphology = Morphology(name, seed=11)
            for diameter in (12e3, 40e3, 90e3, 200e3):
                crater = morphology.Crater(final_diameter=diameter, morphology=morphology, monte_carlo=False)
                params = SimpleNamespace(**{k: getattr(crater, k) for k in _PROFILE_PARAMETERS})
                if name == "realmoon":
                    params.peak_height = 0.0
                excavated = morphology.estimate_volume(params, include_crater=True, include_ejecta=False)
                deposit = crater.frac_ejrim * 2 * np.pi * crater.rim_height * crater.radius**2 / (-crater.ejprofile - 2)
                with self.subTest(morphology=name, diameter=diameter):
                    self.assertLess(abs(deposit + excavated) / -excavated, 1e-6)

    def test_volume_conserved_and_field_kept_on_copy(self):
        import cratermaker

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                morphology="realmoon",
                local_location=(0, 0),
                local_radius=40e3,
                resolution=400.0,
                overwrite=True,
                seed=5,
                save_observed=False,
                save_emplaced=False,
            )
            area = np.asarray(sim.surface.face_area)
            before = np.array(sim.surface.face_elevation)
            crater = sim.Crater(diameter=25e3, location=(0, 0))
            rim, field, rho_max = crater.hfield
            copy = type(crater)(crater=crater)
            np.testing.assert_array_equal(copy.hfield[1], field)
            # The field extends beyond the model (rho = 2), where the ejecta texture fades out with the ejecta thickness
            self.assertGreater(rho_max, 2.0)
            self.assertTrue(np.allclose(field[:, -1], 0.0))
            self.assertGreater(np.std(field[:, int(field.shape[1] * 2.2 / rho_max)]), 0.0)
            self.assertTrue(np.all(rim > 0))
            self.assertGreater(np.std(field), 0.0)
            sim.emplace(crater)
            change = np.asarray(sim.surface.face_elevation) - before
            self.assertGreater(np.sum(np.abs(change) * area), 0.0)
            self.assertLess(abs(np.sum(change * area)) / np.sum(np.abs(change) * area), 1e-10)

    def test_field_resolution_follows_the_mesh(self):
        from cratermaker.components.morphology import Morphology

        fine = Morphology("realmoon", hfield_pix=20.0, seed=1)
        coarse = Morphology("realmoon", hfield_pix=2000.0, seed=1)
        f = fine.Crater(diameter=20e3, location=(0, 0)).hfield[1]
        c = coarse.Crater(diameter=20e3, location=(0, 0)).hfield[1]
        self.assertGreater(f.shape[0], c.shape[0])
        self.assertGreater(f.shape[1], c.shape[1])

    def test_peak_center(self):
        """A realmoon peak's center is offset at random unless given; a given offset is kept and the peak is built around it."""
        D = 60e3
        changes = {}
        for offset in (True, False):
            sim = self._shared_peak_sim(D, 3)
            random = sim.Crater(diameter=D, location=(0, 0), morphology_type="complex")
            self.assertGreater(random.peak_center_distance, 0.0)
            distance = 0.3 * random.radius
            crater = sim.Crater(
                diameter=D, location=(0, 0), morphology_type="complex", peak_center_distance=distance, peak_center_bearing=90.0
            )
            self.assertEqual(crater.peak_center_distance, distance)
            self.assertEqual(crater.peak_center_bearing, 90.0)
            copy = sim.Crater(crater=crater)
            self.assertEqual((copy.peak_center_distance, copy.peak_center_bearing), (distance, 90.0))
            if not offset:
                crater = sim.Crater(crater=crater, peak_height=0.0)
            region = sim.surface.extract_region((0, 0), 0.75 * D)
            sim.emplace(crater)
            b = np.radians(np.asarray(region.face_bearing))
            r = np.asarray(region.face_distance)
            changes[offset] = (r * np.sin(b), r * np.cos(b), np.asarray(region.face_area), np.array(region.face_elevation))
        x, y, area, with_peak = changes[True]
        peak = np.clip(with_peak - changes[False][3], 0.0, None) * area
        cx, cy = np.sum(peak * x) / np.sum(peak), np.sum(peak * y) / np.sum(peak)
        # The peak is built around the given center, 0.3 R to the east
        self.assertGreater(cx, 0.5 * distance)
        self.assertLess(cx, 1.5 * distance)
        self.assertLess(abs(cy), 0.5 * distance)

    def _peak_sim(self, simdir, D, rng_seed):
        return self._shared_peak_sim(D, rng_seed)

    def test_peak_elongation(self):
        """A given elongation stretches the peak along the given bearing."""
        D = 60e3
        fixed = {
            "diameter": D,
            "location": (0, 0),
            "morphology_type": "complex",
            "rim_height": 1000.0,
            "floor_elevation": -3000.0,
            "floor_radius": 18e3,
            "rim_width": 3e3,
            "wall_curvature": 0.2,
            "floor_blend": 0.5,
            "peak_width": 3240.0,
            "peak_center_distance": 0.0,
            "peak_center_bearing": 0.0,
            "peak_elongation": 3.0,
            "peak_seed": 11,
            "hfield_seed": 12,
            "ray_seed": 13,
        }
        moments = {}
        for bearing in (0.0, 90.0):
            change = {}
            for height in (1000.0, 0.0):
                with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                    sim = self._peak_sim(simdir, D, 5)
                    crater = sim.Crater(peak_height=height, peak_elongation_bearing=bearing, **fixed)
                    self.assertEqual((crater.peak_elongation, crater.peak_elongation_bearing), (3.0, bearing))
                    region = sim.surface.extract_region((0, 0), 0.75 * D)
                    before = np.array(region.face_elevation)
                    sim.emplace(crater)
                    change[height] = np.array(region.face_elevation) - before
            b = np.radians(np.asarray(region.face_bearing))
            r = np.asarray(region.face_distance)
            x, y = r * np.sin(b), r * np.cos(b)
            # The peak, on the floor (removing it also changes the volume balance of the profile, and so the ejecta)
            peak = np.where(r < 18e3, np.clip(change[1000.0] - change[0.0], 0.0, None), 0.0) * np.asarray(region.face_area)
            moments[bearing] = (np.sum(peak * x**2), np.sum(peak * y**2))
        # Long axis north-south: more spread in y than in x; east-west: the reverse
        self.assertGreater(moments[0.0][1], 1.5 * moments[0.0][0])
        self.assertGreater(moments[90.0][0], 1.5 * moments[90.0][1])

    def test_crater_reproducible_from_parameters(self):
        """A realmoon crater given all its parameters and seeds is the same in simulations with different random seeds."""
        from cratermaker.components.morphology.basicmoon import _PROFILE_PARAMETERS

        D = 60e3
        names = [n for n in _PROFILE_PARAMETERS if n not in ("diameter", "radius", "transient_radius")] + [
            "hfield_seed",
            "ray_seed",
        ]
        changes = []
        given = None
        for rng_seed in (21, 22):
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = self._peak_sim(simdir, D, rng_seed)
                if given is None:
                    first = sim.Crater(diameter=D, location=(0, 0), morphology_type="complex", ray_seed=31)
                    given = {n: getattr(first, n) for n in names}
                crater = sim.Crater(diameter=D, location=(0, 0), morphology_type="complex", **given)
                region = sim.surface.extract_region((0, 0), 0.75 * D)
                before = np.array(region.face_elevation)
                sim.emplace(crater)
                changes.append(np.array(region.face_elevation) - before)
        np.testing.assert_allclose(changes[0], changes[1], atol=1e-6)

    def test_central_peak(self):
        """A complex crater gets a central peak of its height that changes nothing beyond the floor and conserves volume."""
        D = 60e3
        sim = self._shared_peak_sim(D, 7)
        base_crater = sim.Crater(diameter=D, location=(0, 0), morphology_type="complex")
        self.assertGreater(base_crater.peak_height, 0.0)

        # The width of an isolated central peak is 0.108 of the rim radius (REALMOON_PEAK_WIDTH, morphometry.rs)
        self.assertAlmostEqual(base_crater.peak_width, 0.108 * base_crater.radius)
        no_peak_crater = sim.Crater(crater=base_crater, peak_height=0.0)
        self.assertEqual(no_peak_crater.peak_height, 0.0)

        surfaces = {}
        for peak, crater in ((True, base_crater), (False, no_peak_crater)):
            sim = self._shared_peak_sim(D, 7)
            region = sim.surface.extract_region((0, 0), 0.75 * D)
            sim.emplace(crater)
            surfaces[peak] = (
                np.asarray(region.face_distance),
                np.asarray(region.face_area),
                np.array(region.face_elevation),
                crater,
            )
        r, area, with_peak, crater = surfaces[True]
        without = surfaces[False][2]
        change = with_peak - without
        # The relaxed peak reaches its height above the floor around it, within the tolerance of the amplitude iteration. The
        # floor is lowered by the layer that holds the peak's volume, thickest at the center, so the height is measured from the
        # lowest point of the floor near the peak (where there are no columns, the change is that of the layer alone)
        near = r < 2.5 * crater.peak_width
        self.assertAlmostEqual((change.max() - change[near].min()) / crater.peak_height, 1.0, delta=0.05)
        # Beyond the floor only the faint tail of the (randomly offset and elongated) envelope remains, and the peak's volume is
        # taken from the floor
        outside = np.abs(change[r > crater.floor_radius * 1.05])
        print(f"largest change beyond the floor: {outside.max():.3g} m of a {crater.peak_height:.0f} m peak")
        self.assertLess(outside.max(), 1e-2 * crater.peak_height)
        self.assertLess(abs(np.sum(change * area)) / np.sum(np.abs(change) * area), 1e-8)

    def test_basin_post_relaxation_scaling_and_determinism(self):
        """Post-relaxation basin depths, rim heights, ejecta volumes and ring scarps vary smoothly from 100 to 2400 km without kinks or inner-scarp overshoot, nominal realmoon craters are deterministic without touching the RNG, and peak rings do not gouge an interior pit below the basin floor."""
        for name in ("basicmoon", "realmoon"):
            morphology = Morphology(name, seed=19)
            diameters = np.geomspace(100e3, 2400e3, 40)
            rng_state = morphology.rng.state
            craters = [
                morphology.Crater(final_diameter=float(d), morphology=morphology, monte_carlo=False) for d in diameters
            ]
            self.assertEqual(morphology.rng.state, rng_state, f"{name} monte_carlo=False touched morphology.rng")
            if name == "realmoon":
                again = morphology.Crater(final_diameter=float(diameters[-1]), morphology=morphology, monte_carlo=False)
                self.assertEqual(craters[-1].peak_height, again.peak_height)
                self.assertEqual(craters[-1].hfield_seed, again.hfield_seed)
                self.assertEqual(craters[-1].peak_center_distance, 0.0)
                self.assertEqual(craters[-1].peak_elongation, 1.0)
            depths = np.array([-c.floor_elevation for c in craters])
            rims = np.array([c.rim_height for c in craters])
            # Post-relaxation floor depth and rim height increase monotonically with diameter (no Orientale shallowing kink)
            self.assertTrue(np.all(np.diff(depths) > 0.0), f"{name} floor depth is not monotonic")
            self.assertTrue(np.all(np.diff(rims) > 0.0), f"{name} rim height is not monotonic")
            # South Pole-Aitken (~2400 km) post-relaxation pre-mare depth ~6.3 km, rim ~3.3 km
            self.assertGreater(depths[-1], 5.5e3)
            self.assertLess(depths[-1], 7.0e3)
            self.assertGreater(rims[-1], 2.8e3)
            self.assertLess(rims[-1], 4.0e3)

            # Smooth crustal-rebound ejecta transition across 250-500 km (no jump at 500 km)
            c499 = morphology.Crater(final_diameter=499e3, morphology=morphology, monte_carlo=False)
            c501 = morphology.Crater(final_diameter=501e3, morphology=morphology, monte_carlo=False)
            self.assertLess(abs(c501.frac_ejrim - c499.frac_ejrim), 2e-3)
            self.assertLess(abs(c501.ejprofile - c499.ejprofile), 2e-3)

            # Ring scarp crest stays below the main rim crest up to megabasin sizes
            for d_basin in (650e3, 988.6e3, 2400e3):
                b = morphology.Crater(final_diameter=d_basin, morphology=morphology, monte_carlo=False)
                r = np.linspace(0.0, 1.2 * b.radius, 600)
                prof = morphology.crater_profile(b, r, bearings=np.zeros_like(r), include_crater=True, include_ejecta=True)
                scarp_band = np.abs(r - b.scarp_radius) <= b.scarp_width
                rim_band = np.abs(r - b.radius) <= b.rim_width
                self.assertLess(prof[scarp_band].max(), prof[rim_band].max(), f"{name} scarp exceeds rim at D={d_basin}")

        # Emplacing a megabasin (2400 km) with a peak ring in realmoon does not excavate a central pit below the basin floor
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="icosphere",
                morphology="realmoon",
                grid_level=6,
                overwrite=True,
                seed=23,
                save_observed=False,
                save_emplaced=False,
            )
            spa = sim.Crater(diameter=2400e3, location=(0.0, 0.0), monte_carlo=False)
            sim.emplace(spa)
            elev = np.asarray(sim.surface.face_elevation)
            self.assertGreater(elev.min(), 1.35 * spa.floor_elevation)
            self.assertLess(elev.max(), 1.6 * spa.rim_height)

    def test_embedded_crater_methods_preserve_linked_objects(self):
        """Embedded Crater methods reuse their linked morphology and surface instead of constructing default ones."""
        from unittest.mock import patch

        from cratermaker.components.morphology.realmoon import RealMoonCrater

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface("icosphere", grid_level=4, sim_dir=simdir)
            for name in ("basicmoon", "realmoon"):
                morphology = Morphology(name, surface=surface, sim_dir=simdir, seed=17)
                crater = morphology.Crater(diameter=50e3, location=(25.0, 30.0), conserve_volume=False)

                with patch.object(Surface, "_generate_grid", side_effect=AssertionError("Unexpected grid generation")):
                    # 1. to_geoseries() without surface= reuses crater.morphology.surface
                    gs = crater.to_geoseries(follow_topography=True)
                    self.assertEqual(len(gs), 1)

                    # 2. Copying via type(crater)(...) preserves crater.morphology
                    copied_kw = type(crater)(crater=crater, measured_radius=crater.radius * 1.1)
                    self.assertIs(copied_kw.morphology, morphology)

                    copied_pos = type(crater)(crater, measured_radius=crater.radius * 1.1)
                    self.assertIs(copied_pos.morphology, morphology)

                    # 3. Wrapped morphology.Crater accepts positional crater argument
                    copied_wrapped = morphology.Crater(crater, measured_radius=crater.radius * 1.1)
                    self.assertIs(copied_wrapped.morphology, morphology)

            # 4. RealMoonCrater.maker without morphology= constructs a default morphology only once
            orig_maker = Morphology.maker
            new_morph_calls = 0

            def counting_maker(morphology=None, **kwargs):
                import warnings

                nonlocal new_morph_calls
                if not isinstance(morphology, Morphology):
                    new_morph_calls += 1
                    kwargs.setdefault("surface", surface)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    return orig_maker(morphology, **kwargs)

            with patch.object(Morphology, "maker", side_effect=counting_maker):
                c = RealMoonCrater(
                    diameter=50e3, location=(0.0, 0.0), conserve_volume=True, sim_dir=simdir
                )
            self.assertEqual(new_morph_calls, 1)
            self.assertIs(c.morphology.surface, surface)

    def test_standalone_morphology_dependency_propagation(self):
        """Standalone Morphology propagates target, common_args, and Crater to its child components without duplicating Counting."""
        from unittest.mock import patch

        from cratermaker import Counting

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            mars_surface = Surface("icosphere", grid_level=4, target="Mars", sim_dir=simdir)

            orig_counting_maker = Counting.maker
            counting_calls = 0

            def counting_spy(*args, **kwargs):
                import warnings

                nonlocal counting_calls
                counting_calls += 1
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", DeprecationWarning)
                    return orig_counting_maker(*args, **kwargs)

            with patch.object(Counting, "maker", side_effect=counting_spy):
                m = Morphology(
                    "realmoon",
                    surface=mars_surface,
                    counting="depthcount",
                    sim_dir=simdir,
                    seed=42,
                )

            self.assertEqual(counting_calls, 1)
            self.assertIs(m.scaling.target, mars_surface.target)
            self.assertIs(m.scaling.projectile.target, mars_surface.target)
            self.assertIs(m.production.target, mars_surface.target)
            self.assertIs(m.production.Crater, m.Crater)
            self.assertIs(m.scaling.rng, m.rng)
            self.assertIs(m.counting.rng, m.rng)
            self.assertIs(m.production.rng, m.rng)

            # Setters propagate target and common_args
            m.production = "neukum"
            self.assertIs(m.production.target, mars_surface.target)
            self.assertIs(m.production.rng, m.rng)
            m.counting = "depthcount"
            self.assertEqual(m.counting.simdir, m.simdir)
            self.assertIs(m.counting.rng, m.rng)

    def test_target_scaled_transition_diameter_morphometry(self):
        """BasicMoon and RealMoon morphometry scale simple/complex/peak-ring/multiring regimes with target transition diameter."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            m_moon = Morphology("basicmoon", target="Moon", sim_dir=f"{simdir}/moon", seed=11)
            m_earth = Morphology("basicmoon", target="Earth", sim_dir=f"{simdir}/earth", seed=11)
            # A 6 km crater is simple on the Moon (D_tr ~ 14.4 km) but non-simple on Earth (D_tr ~ 3.4 km)
            c_moon = m_moon.Crater(diameter=6000.0, monte_carlo=False, compute_nominal=True)
            c_earth = m_earth.Crater(diameter=6000.0, monte_carlo=False, compute_nominal=True)
            self.assertEqual(c_moon.morphology_type, "simple")
            self.assertNotEqual(c_earth.morphology_type, "simple")

    def test_rough_terrain_pre_crater_diffusion_clean_cavity(self):
        """Pre-crater diffusion degrades pre-impact terrain first without leaving diffusion ghosts on a fresh complex floor."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for do_rays in (False, True):
                sim = Simulation(
                    sim_dir=f"{simdir}/rays_{int(do_rays)}",
                    surface="hireslocal",
                    morphology="basicmoon",
                    local_location=(0.0, 0.0),
                    local_radius=60e3,
                    resolution=1000.0,
                    do_rays=do_rays,
                    do_slope_collapse=False,
                    conserve_volume=True,
                    deg_kd1=500.0,
                    fe=2.5,
                    overwrite=True,
                    seed=7,
                    save_observed=False,
                    save_emplaced=False,
                )
                # Emplace a small older crater right at the center before the larger complex crater forms over it
                sim.emplace(diameter=8e3, location=(0.0, 0.0), monte_carlo=False)
                vol_before = float(np.dot(sim.surface.face_elevation, sim.surface.face_area))

                sim.emplace(
                    diameter=30e3,
                    location=(0.0, 0.0),
                    morphology_type="complex",
                    floor_radius=8e3,
                    floor_blend=0.0,
                    peak_height=0.0,
                    floor_tilt=0.0,
                    monte_carlo=False,
                )
                vol_after = float(np.dot(sim.surface.face_elevation, sim.surface.face_area))
                self.assertLess(abs(vol_after - vol_before), 1e3)

                local = sim.surface.local
                dists = sim.surface.compute_distances(
                    np.column_stack([local.face_lon, local.face_lat]),
                    (0.0, 0.0),
                )
                floor_elev = np.asarray(local.face_elevation)[dists < 7e3]
                self.assertGreater(floor_elev.size, 10)
                self.assertLess(np.ptp(floor_elev), 1e-6)
                sim.close()

    def test_ray_models_blevins25_minton19_huang17(self):
        """All three CTEM ray models ('Blevins25', 'Minton19', 'Huang17') expose model-aware defaults, 1-to-1 degradation modulation, ray_target alignment, and volume-conserving emplacement."""
        surf = Surface("icosphere", grid_level=3)
        morph = Morphology("realmoon", surface=surf)
        self.assertEqual(morph.ray_model, "Blevins25")
        self.assertEqual((morph.ray_nmax, morph.ray_npatt, morph.ray_reduction), (5, 8, 0.5))

        morph.ray_model = "minton19"
        self.assertEqual(morph.ray_model, "Minton19")
        self.assertEqual((morph.ray_nmax, morph.ray_npatt, morph.ray_reduction), (16, 1, 1.0))

        morph.ray_model = "huang2017"
        self.assertEqual(morph.ray_model, "Huang17")

        morph.ray_model = "blevins2025"
        self.assertEqual(morph.ray_model, "Blevins25")
        self.assertEqual((morph.ray_nmax, morph.ray_npatt, morph.ray_reduction), (5, 8, 0.5))

        # Explicit ray_nmax override sticks across model switches.
        morph_custom = Morphology("realmoon", surface=surf, ray_model="Minton19", ray_nmax=20)
        self.assertEqual((morph_custom.ray_model, morph_custom.ray_nmax, morph_custom.ray_npatt), ("Minton19", 20, 1))
        morph_custom.ray_model = "Blevins25"
        self.assertEqual((morph_custom.ray_nmax, morph_custom.ray_npatt), (20, 8))

        with self.assertRaises(TypeError):
            morph.ray_model = 123  # type: ignore[assignment]
        with self.assertRaises(ValueError):
            morph.ray_model = "NotARayModel"

        bearings = np.linspace(0.0, 360.0, 720, endpoint=False)
        radii = np.full_like(bearings, 4.0e3)
        c_base = morph.Crater(diameter=2.0e3, location=(0.0, 0.0), ray_seed=42, monte_carlo=False)

        patterns = {}
        for model_name in ("Blevins25", "Minton19", "Huang17"):
            m = Morphology("basicmoon", surface=surf, do_rays=True, ray_model=model_name)
            ej, diff = m.ray_patterns(c_base, radii, bearings)
            ej_only = m.ray_intensity(c_base, radii, bearings)
            np.testing.assert_array_equal(ej, ej_only)
            self.assertAlmostEqual(float(np.mean(ej)), 1.0, delta=0.05)
            self.assertTrue(np.all(diff >= 0.0))
            if model_name in ("Minton19", "Huang17"):
                ej_far, diff_far = m.ray_patterns(c_base, np.full_like(bearings, 8.0e3), bearings)
                np.testing.assert_array_equal(diff_far[ej_far == 0.0], 0.0)
            patterns[model_name] = ej

        self.assertFalse(np.array_equal(patterns["Blevins25"], patterns["Minton19"]))
        self.assertFalse(np.array_equal(patterns["Blevins25"], patterns["Huang17"]))
        self.assertFalse(np.array_equal(patterns["Minton19"], patterns["Huang17"]))

        # Verify emplacement & ray_target alignment on a mesh for all three models.
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for model_name in ("Blevins25", "Minton19", "Huang17"):
                sim = Simulation(
                    sim_dir=f"{simdir}/{model_name}",
                    grid_level=5,
                    morphology="realmoon",
                    do_rays=True,
                    ray_model=model_name,
                    overwrite=True,
                    seed=17,
                    quiet=True,
                    save_actions=[],
                )
                self.assertEqual(sim.morphology.ray_model, model_name)
                vol_before = float(np.dot(sim.surface.face_elevation, sim.surface.face_area))
                target_loc = (6.6, 0.0)
                crater = sim.Crater(
                    diameter=80e3,
                    location=(0.0, 0.0),
                    ray_seed=99,
                    ray_target=target_loc,
                    monte_carlo=False,
                )
                r_target = float(np.atleast_1d(sim.surface.compute_distances(np.asarray(target_loc), (0.0, 0.0)))[0])
                b_target = float(np.atleast_1d(sim.surface.compute_bearings(np.asarray(target_loc), (0.0, 0.0)))[0])
                target_int = float(sim.morphology.ray_intensity(crater, [r_target], [b_target])[0])
                ring_int = sim.morphology.ray_intensity(crater, np.full(360, r_target), np.arange(360, dtype=float))
                self.assertGreaterEqual(target_int, 0.99 * float(np.max(ring_int)))

                sim.emplace(crater)
                vol_after = float(np.dot(sim.surface.face_elevation, sim.surface.face_area))
                self.assertLess(abs(vol_after - vol_before), 1e5)
                sim.close()

    def test_slope_dependent_ballistic_ejecta_warping(self):
        """Ballistic ejecta warping carries the ejecta downslope (Soderblom 1970), close to Minton et al. (2019) Fig. 6 along the fall line, and moves the deposits downslope while conserving volume."""
        from cratermaker.bindings import basicmoon_bindings

        r_final = 250.0
        r_trans = r_final / 1.25
        r_probe = np.array([1.5 * r_final, 1.5 * r_final], dtype=np.float64)
        px = np.array([1.5 * r_final, -1.5 * r_final], dtype=np.float64)
        py = np.zeros(2, dtype=np.float64)

        # Flat plane: every point is its own landing point
        eq_flat, bearing_flat, jac_flat = basicmoon_bindings.ballistic_ejecta_landing(
            r_probe, px, py, np.zeros(2, dtype=np.float64), (0.0, 0.0, 0.0), r_trans
        )
        np.testing.assert_allclose(eq_flat, r_probe, rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(bearing_flat, [90.0, 270.0], rtol=0.0, atol=1e-12)
        np.testing.assert_allclose(jac_flat, 1.0, rtol=0.0, atol=1e-12)

        # Along the fall line, close to CTEM's Minton et al. (2019) Fig. 6 (`z = x * sin(ang)`, `R_t = R / 1.25`, `mu = 0.55`),
        # which launches the ejecta from a horizontal ring rather than from a ring in the plane
        for deg, expected_ratio in ((10.0, 1.5447), (20.0, 2.5439)):
            slope = -np.sin(np.radians(deg))
            eq, _, _ = basicmoon_bindings.ballistic_ejecta_landing(r_probe, px, py, slope * px, (slope, 0.0, 0.0), r_trans)
            self.assertLess(eq[0], r_probe[0])
            self.assertGreater(eq[1], r_probe[1])
            ratio = (eq[0] / eq[1]) ** (-3.0)
            self.assertAlmostEqual(float(ratio) / expected_ratio, 1.0, delta=0.05)

        # Across the slope (north of a crater on a slope descending to the east), the ejecta drifts downslope as it flies: it was
        # launched to the west of north
        _, bearing_cross, _ = basicmoon_bindings.ballistic_ejecta_landing(
            r_probe, py, r_probe, py, (-np.tan(np.radians(20.0)), 0.0, 0.0), r_trans
        )
        self.assertTrue(np.all((bearing_cross > 270.0) & (bearing_cross < 360.0)))

        # End-to-end emplacement of the same crater on a flat and a 15° tilted HiResLocalSurface, for both basicmoon and realmoon.
        # The first moment of the elevation change (in units of the cavity volume times the diameter, the centroid migration of
        # Omura et al. 2021) moves downslope on the slope, and its cross-slope component does not change. Comparing the slope
        # with flat ground removes the random asymmetry of the realmoon crater itself.
        slope_15 = -np.tan(np.radians(15.0))
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for morph_name, do_rays in (("basicmoon", False), ("realmoon", True)):
                moments = {}
                for tilt in (0.0, slope_15):
                    sim = Simulation(
                        sim_dir=f"{simdir}/{morph_name}_{tilt:.3f}",
                        surface="hireslocal",
                        grid_level=4,
                        local_location=(0.0, 0.0),
                        local_radius=8.0e3,
                        resolution=120.0,
                        morphology=morph_name,
                        do_rays=do_rays,
                        do_slope_collapse=False,
                        overwrite=True,
                        seed=31,
                        quiet=True,
                        save_actions=[],
                    )
                    surf = sim.surface
                    locs = np.column_stack((surf.face_lon, surf.face_lat))
                    r = np.asarray(surf.compute_distances(locs, (0.0, 0.0)), dtype=np.float64)
                    b_rad = np.radians(np.asarray(surf.compute_bearings(locs, (0.0, 0.0)), dtype=np.float64))
                    fpx = r * np.sin(b_rad)
                    fpy = r * np.cos(b_rad)
                    surf.update_elevation(tilt * fpx)

                    pre = np.asarray(surf.face_elevation, dtype=np.float64).copy()
                    crater = sim.Crater(diameter=2.4e3, location=(0.0, 0.0), ray_seed=11, monte_carlo=False)
                    sim.emplace(crater)
                    vol = (np.asarray(surf.face_elevation, dtype=np.float64) - pre) * np.asarray(surf.face_area)
                    self.assertLess(abs(vol.sum()), 1.0e-3 * crater.radius**3)
                    local = r < 6.0 * crater.radius
                    scale = -np.minimum(vol, 0.0).sum() * crater.diameter
                    moments[tilt] = (float((vol * fpx)[local].sum() / scale), float((vol * fpy)[local].sum() / scale))
                    sim.close()
                (x_flat, y_flat), (x_slope, y_slope) = moments[0.0], moments[slope_15]
                self.assertGreater(x_slope - x_flat, 0.002, f"{morph_name}: centroid should migrate downslope")
                self.assertLess(abs(y_slope - y_flat), 0.01, f"{morph_name}: centroid should not migrate across the slope")

    def test_broken_power_law_degradation_free_parameters(self):
        """All broken power-law and empirical calibration parameters on Morphology/Simulation scale degradation_function cleanly."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=f"{simdir}/base",
                grid_level=3,
                morphology="basicmoon",
                fe=10.0,
                deg_factor=1.0,
                deg_rb=600.0,
                deg_psi_1=2.0,
                deg_psi_2=1.0,
                deg_delta=0.5,
                overwrite=True,
                quiet=True,
                save_actions=[],
            )
            m = sim.morphology
            k_base_small = float(m.degradation_function(20.0))
            k_base_large = float(m.degradation_function(2.0e5))

            # Empirical deg_factor scales K_d linearly when deg_kd1 is not overridden
            m.deg_factor = 2.5
            self.assertAlmostEqual(float(m.degradation_function(20.0)) / k_base_small, 2.5, places=10)
            self.assertAlmostEqual(float(m.degradation_function(2.0e5)) / k_base_large, 2.5, places=10)

            # Unbroken power law when deg_psi_2 == deg_psi_1
            m.deg_psi_1 = 2.0
            m.deg_psi_2 = 2.0
            slope_unbroken = np.log(m.degradation_function(2.0e5) / m.degradation_function(20.0)) / np.log(2.0e5 / 20.0)
            self.assertAlmostEqual(float(slope_unbroken), 2.0, places=8)

            # Custom broken power law slopes below and above custom deg_rb
            m.deg_rb = 1500.0
            m.deg_psi_1 = 2.15
            m.deg_psi_2 = 0.85
            m.deg_delta = 0.35
            d_lo = np.array([1.0, 2.0])
            d_hi = np.array([1.0e6, 2.0e6])
            k_lo = m.degradation_function(d_lo)
            k_hi = m.degradation_function(d_hi)
            self.assertAlmostEqual(float(np.log(k_lo[1] / k_lo[0]) / np.log(2.0)), 2.15, places=4)
            self.assertAlmostEqual(float(np.log(k_hi[1] / k_hi[0]) / np.log(2.0)), 0.85, places=4)
            sim.close()


if __name__ == "__main__":
    unittest.main()
