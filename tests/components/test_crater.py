import unittest

from cratermaker import Crater, Rng, Target


class TestCrater(unittest.TestCase):
    def test_crater_initialization_with_diameter(self):
        diameter = 1000
        crater = Crater(diameter=diameter)
        self.assertEqual(crater.diameter, diameter)
        self.assertEqual(crater.radius, diameter / 2)
        self.assertIsNotNone(crater.transient_diameter)
        self.assertIsInstance(crater.transient_diameter, float)

    def test_crater_initialization_with_radius(self):
        radius = 500
        crater = Crater(radius=radius)
        self.assertEqual(crater.radius, radius)
        self.assertEqual(crater.diameter, radius * 2)

    def test_crater_initialization_with_transient_diameter(self):
        transient_diameter = 800
        crater = Crater(transient_diameter=transient_diameter)
        self.assertEqual(crater.transient_diameter, transient_diameter)
        self.assertGreater(crater.diameter, transient_diameter)

    def test_crater_initialization_with_transient_radius(self):
        transient_radius = 400
        crater = Crater(transient_radius=transient_radius)
        self.assertEqual(crater.transient_radius, transient_radius)

    def test_invalid_negative_crater_values(self):
        with self.assertRaises(ValueError):
            Crater(diameter=-1000)

    def test_invalid_crater_combinations(self):
        with self.assertRaises(ValueError):
            Crater(diameter=1000, radius=500)

    def test_non_default_target_and_rng(self):
        rng = Rng()
        target = Target("Mars")
        crater = Crater(diameter=1000, target=target, rng=rng)
        self.assertEqual(crater.diameter, 1000)

    def test_invalid_target_or_rng_type(self):
        with self.assertRaises(ValueError):
            Crater(diameter=1000, target="invalid_target")

    def test_projectile_initialization_with_diameter(self):
        diameter = 1000
        crater = Crater(projectile_diameter=diameter, projectile_velocity=20e3)
        self.assertEqual(crater.projectile_diameter, diameter)
        self.assertEqual(crater.projectile_radius, diameter / 2)

    def test_projectile_initialization_with_radius(self):
        radius = 500
        crater = Crater(projectile_radius=radius, projectile_velocity=20e3)
        self.assertEqual(crater.projectile_radius, radius)
        self.assertEqual(crater.projectile_diameter, radius * 2)

    def test_invalid_negative_projectile_values(self):
        with self.assertRaises(ValueError):
            Crater(projectile_diameter=-1000, projectile_velocity=20e3)

    def test_invalid_projectile_combinations(self):
        with self.assertRaises(ValueError):
            Crater(
                projectile_diameter=1000,
                projectile_radius=500,
                projectile_velocity=20e3,
            )
        with self.assertRaises(ValueError):
            Crater(projectile_diameter=1000, diameter=10000)

    def test_non_default_target_and_rng_crater(self):
        rng = Rng()
        crater = Crater(projectile_diameter=1000, rng=rng, projectile_mean_velocity=10e3)
        self.assertEqual(crater.projectile_diameter, 1000)

    def test_invalid_target_or_rng_type_projectile(self):
        with self.assertRaises(ValueError):
            Crater(
                projectile_diameter=1000,
                target="invalid_target",
                projectile_mean_velocity=10e3,
            )

    def test_argument_override(self):
        crater = Crater(diameter=1000, location=(0.0, 0.0))
        self.assertEqual(crater.location, (0.0, 0.0))

    def test_copy_retains_id(self):
        crater1 = Crater(diameter=1000.0)
        crater2 = Crater(crater1, measured_radius=1100.0)
        self.assertEqual(crater1.id, crater2.id)

    def test_projectile_override(self):
        """
        Test for issue #128.
        """
        projectile_density = 7000.0
        meteor_crater = Crater(target="Earth", diameter=1200.0, projectile_density=projectile_density)
        self.assertAlmostEqual(meteor_crater.projectile_density, projectile_density)

    def test_monte_carlo_false_gives_nominal_impact(self):
        # Turning off Monte Carlo sampling for a crater gives a 45-degree impact, due north, at the mean velocity, even when earlier
        # craters made with the same scaling model drew random or explicit values.
        from cratermaker.components.scaling import Scaling

        scaling = Scaling("montecarlo", target="Moon", seed=5)
        Crater(scaling=scaling, diameter=1000.0, location=(0.0, 0.0), projectile_angle=30.0, orientation=45.0)
        Crater(scaling=scaling, diameter=1000.0, location=(0.0, 0.0))

        nominal = Crater(scaling=scaling, diameter=1000.0, location=(0.0, 0.0), monte_carlo=False)
        self.assertEqual(nominal.projectile_angle, 45.0)
        self.assertEqual(nominal.orientation, 0.0)
        self.assertEqual(nominal.projectile_velocity, scaling.projectile.projectile_mean_velocity)

        # Explicit values are still used, and the scaling model goes back to Monte Carlo sampling afterwards
        explicit = Crater(scaling=scaling, diameter=1000.0, location=(0.0, 0.0), monte_carlo=False, projectile_angle=60.0)
        self.assertEqual(explicit.projectile_angle, 60.0)
        self.assertTrue(scaling.monte_carlo)
        self.assertTrue(scaling.projectile.monte_carlo)

    def test_from_scc_and_convert_tuple_vars_non_mutating(self):
        import tempfile

        from cratermaker import Simulation
        from cratermaker.components.crater._io import _convert_tuple_vars, _read_scc_columns_fallback

        # Verify _convert_tuple_vars never mutates the caller's input dictionary
        src = {"longitude": 12.5, "latitude": -34.0, "production_D": 1000.0, "production_N": 1e-4, "production_time": 3500.0}
        snapshot = dict(src)
        inv = _convert_tuple_vars(src, inverse=True)
        self.assertEqual(src, snapshot)
        self.assertEqual(inv["location"], [12.5, -34.0])
        self.assertEqual(inv["production_ND"], [1000.0, 1e-4, 0.0])
        self.assertEqual(inv["production_time"], [3500.0, 0.0])

        # Verify SCC export -> Crater.from_file round-trip on a local region
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(25.0, -15.0),
                local_radius=5000.0,
                resolution=100.0,
                morphology="basicmoon",
                overwrite=True,
                save_actions=[],
                quiet=True,
                seed=12,
            )
            sim.emplace(diameter=1000.0, location=(25.0, -15.0))
            sim.save()
            sim.counting.export(
                driver="SCC",
                crater_type="emplaced",
                interval=sim.interval,
                use_measured_properties=False,
                ask_overwrite=False,
            )
            scc_files = list(sim.counting.export_dir.glob("*.scc"))
            self.assertGreaterEqual(len(scc_files), 1)
            # Exported .scc must always be valid strict UTF-8 (including '<km²>' on Windows)
            scc_text = scc_files[0].read_bytes().decode("utf-8")
            self.assertIn("<km²>", scc_text)
            loaded = Crater.from_file(scc_files[0])
            self.assertEqual(len(loaded), 1)
            self.assertAlmostEqual(loaded[0].diameter, 1000.0, delta=20.0)

            # Legacy CP-1252 encoded .scc files (lone 0xb2 byte for '²') must also load cleanly
            cp1252_scc = scc_files[0].parent / "legacy_cp1252.scc"
            cp1252_scc.write_bytes(scc_text.encode("cp1252"))
            loaded_cp1252 = Crater.from_file(cp1252_scc)
            self.assertEqual(len(loaded_cp1252), 1)
            self.assertAlmostEqual(loaded_cp1252[0].diameter, 1000.0, delta=20.0)

            fb_diams, fb_lons, fb_lats = _read_scc_columns_fallback(scc_files[0])
            self.assertEqual(len(fb_diams), 1)
            self.assertAlmostEqual(fb_diams[0] * 1e3, 1000.0, delta=20.0)
            self.assertAlmostEqual(fb_lons[0], 25.0, delta=0.5)
            self.assertAlmostEqual(fb_lats[0], -15.0, delta=0.5)

    def test_crater_seed_kwarg_and_maker_deprecation(self):
        import warnings

        c1 = Crater(radius=1.0e3, seed=42)
        c2 = Crater(radius=1.0e3, seed=42)
        self.assertEqual(c1.id, c2.id)
        self.assertAlmostEqual(c1.projectile_velocity, c2.projectile_velocity)

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            c_leg = Crater.maker(radius=1.0e3, seed=42)
        self.assertEqual(c_leg.id, c1.id)
        self.assertTrue(any("Crater.maker" in str(w.message) for w in caught))


if __name__ == "__main__":
    unittest.main()
