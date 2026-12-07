import unittest

import numpy as np

from cratermaker.components.production import Production

production_models = Production.available()


class TestProduction(unittest.TestCase):
    def test_production_N_to_time(self):
        for model_name in production_models:
            production = Production(production=model_name)
            for time_orig in np.logspace(np.log10(4500), np.log10(0.1), num=6):
                D = np.logspace(-1, 3, num=40)
                N = production.function(diameter=D, time_start=time_orig)
                age_new = production.age_from_D_N(cumulative_number_density=N, diameter=D)
                np.testing.assert_array_almost_equal(time_orig, age_new, decimal=2)

    def test_production_N_age_to_D(self):
        for model_name in production_models:
            production = Production(production=model_name)
            for time_start in np.logspace(np.log10(4500), np.log10(0.1), num=6):
                D_orig = np.logspace(-1, 3, num=40)
                N = production.function(diameter=D_orig, time_start=time_start)
                D_new = production.D_from_N_age(cumulative_number_density=N, time_start=time_start)
                np.testing.assert_array_almost_equal(D_orig, D_new, decimal=2)

    def test_sample_arguments(self):
        for model_name in production_models:
            production = Production(production=model_name)

            # Test valid arguments
            try:
                production.sample(age=500.0, diameter_range=(10.0, 100.0), area=1e6)
            except ValueError as e:
                self.fail(f"sample() raised ValueError unexpectedly with valid arguments! {e}")

            # Test providing both age and cumulative_number
            with self.assertRaises(ValueError):
                production.sample(age=500, diameter_number=(100, 10), diameter_range=(10, 100))

            # Test providing both time_end and diameter_number_end
            with self.assertRaises(ValueError):
                production.sample(
                    age=1500,
                    time_end=1000,
                    diameter_number_end=(100, 10),
                    diameter_range=(10, 100),
                )

            # Test diameter_range with invalid length
            with self.assertRaises(ValueError):
                production.sample(age=500, diameter_range=(10,), area=1000)

            # Test diameter_range with non-positive minimum diameter
            with self.assertRaises(ValueError):
                production.sample(age=500, diameter_range=(-1, 100), area=1000)

            # Test diameter_range with max diameter less than min diameter
            with self.assertRaises(ValueError):
                production.sample(age=500, diameter_range=(100, 10), area=1000)

            # Test invalid diameter_number length
            with self.assertRaises(ValueError):
                production.sample(diameter_number=(100,), diameter_range=(10, 100))

            # Test negative value in diameter_number
            with self.assertRaises(ValueError):
                production.sample(diameter_number=(-100, 10), diameter_range=(10, 100))

            # Test negative area
            with self.assertRaises(ValueError):
                production.sample(age=500, diameter_range=(10, 100), area=-1000)

            # Test non-scalar age
            with self.assertRaises(ValueError):
                production.sample(age=[500, 1000], diameter_range=(10, 100))

            # This checks if a ValueError is raised for an invalid length of diameter_number_end.
            with self.assertRaises(ValueError):
                production.sample(diameter_number_end=(100,), diameter_range=(10, 100))

            # Testing when a negative value is provided in diameter_number_end.
            with self.assertRaises(ValueError):
                production.sample(diameter_number_end=(-100, 10), diameter_range=(10, 100))

    def test_small_sample(self):
        neukum = Production(production="neukum", version="Moon")
        # Test that the number of craters is zero when the age and area are ridiculously tiny
        diameter, age = neukum.sample(age=1e-6, diameter_range=(300e3, 1000e3), area=1e-6)
        self.assertEqual(diameter.size, 0)
        self.assertEqual(age.size, 0)

    def test_compute_time_follows_the_chronology(self):
        # The ages of the craters formed over an interval follow the production rate within it: uniform for a constant
        # rate (power law), and the share of each part of the interval given by the chronology (Neukum)
        n = 200_000
        for production, (t_start, t_end) in (("powerlaw", (100.0, 0.0)), ("neukum", (4300.0, 4200.0))):
            p = Production(production=production, seed=11)
            ages = p.compute_time(np.full(n, 100.0), time_start=t_start, time_end=t_end)
            self.assertEqual(ages.size, n)
            self.assertTrue(np.all((ages >= t_end) & (ages <= t_start)))
            edges = np.linspace(t_end, t_start, 6)
            counts, _ = np.histogram(ages, bins=edges)
            expected = p.chronology(time_start=edges[1:], time_end=edges[:-1])
            np.testing.assert_allclose(counts / n, expected / expected.sum(), atol=0.005, err_msg=production)

    def test_subclass_of_a_built_in_uses_its_own_chronology(self):
        # A subclass of a built-in production function that replaces the chronology in Python is sampled and inverted with
        # it, not with the built-in's Rust model
        from cratermaker.components.production.neukum import NeukumProduction

        class Constant(NeukumProduction):
            def _chronology(self, time_start, time_end, **kwargs):
                return np.asarray(time_start, dtype=float) - np.asarray(time_end, dtype=float)

        p = Constant(seed=5)
        n = p.function(diameter=1000.0, time_start=4000.0)
        self.assertAlmostEqual(float(n), 4000.0 * float(p.csfd(1000.0)), delta=1e-9 * float(n))
        self.assertAlmostEqual(p.age_from_D_N(1000.0, n), 4000.0, places=4)
        self.assertAlmostEqual(float(p.D_from_N_age(n, 4000.0)), 1000.0, places=3)
        # The ages are uniform at a constant rate (the Neukum chronology would put most of them in the oldest fifth)
        ages = p.compute_time(np.full(100_000, 100.0), time_start=4000.0, time_end=0.0)
        self.assertAlmostEqual(np.mean(ages > 3200.0), 0.2, delta=0.005)
        _, ages = p.sample(time_start=4000.0, diameter_range=(1e3, 1e5), area=1e13)
        self.assertAlmostEqual(np.mean(ages > 3200.0), 0.2, delta=0.02)

    def test_time_varying_size_distribution(self):
        # A production function defined by _function alone, whose size distribution changes with time: an old population
        # with a steep power law (slope -3) that decays with a time constant of 100 My, and a constant-rate population with
        # a shallow one (slope -2). Large craters are then younger, on average, than small ones.
        class TwoPopulations(Production):
            def _function(self, diameter, time_start, time_end, **kwargs):
                def n(age):
                    old = 1e-6 * np.exp(-(4000.0 - age) / 100.0)
                    return old * (diameter / 1000.0) ** -3.0 + 1e-11 * age * (diameter / 1000.0) ** -2.0

                return n(np.asarray(time_start)) - n(np.asarray(time_end))

            @property
            def valid_time(self):
                return (0.0, 4000.0)

        p = TwoPopulations(seed=3)
        # The derived size distribution, chronology, and table layout of function()
        np.testing.assert_allclose(p.csfd([1e3, 1e4]), p._function(np.array([1e3, 1e4]), 1.0, 0.0))
        self.assertAlmostEqual(float(p.chronology(1.0)), 1.0, places=12)
        self.assertEqual(p.function(diameter=[1e3, 2e3, 4e3], time_start=[10.0, 20.0]).shape, (3, 2))
        # Ages and diameters invert the function
        n = float(p.function(diameter=2e3, time_start=3900.0))
        self.assertAlmostEqual(p.age_from_D_N(2e3, n), 3900.0, places=4)
        self.assertAlmostEqual(float(p.D_from_N_age(n, 3900.0)), 2e3, delta=1e-4)
        # The sampled population: its number is the expected one, and large craters are younger than small ones
        area = 3e12
        d, t = p.sample(time_start=4000.0, diameter_range=(1e3, 1e5), area=area)
        expected = float(p.function(1e3, 4000.0) - p.function(1e5, 4000.0)) * area
        self.assertLess(abs(d.size - expected), 5.0 * np.sqrt(expected))
        self.assertTrue(np.all(np.diff(t) <= 0.0), "sorted from oldest to youngest")
        self.assertLess(np.mean(t[d > 1e4]), np.mean(t[d < 2e3]) - 150.0)
        # The fraction of craters larger than 10 km formed in the last 3500 My follows the function
        young = np.mean(t[d > 1e4] < 3500.0)
        n_young = float(p.function(1e4, 3500.0) - p.function(1e5, 3500.0))
        n_all = float(p.function(1e4, 4000.0) - p.function(1e5, 4000.0))
        self.assertAlmostEqual(young, n_young / n_all, delta=0.025)
        # The ages drawn for given diameters depend on the diameters in the same way
        ages = p.compute_time(np.r_[np.full(5000, 1.1e3), np.full(5000, 5e4)], time_start=4000.0, time_end=0.0)
        self.assertLess(np.mean(ages[5000:]), np.mean(ages[:5000]) - 150.0)

    def test_python_and_rust_models_draw_alike(self):
        # A power law written in Python is sampled like the built-in one from the same seed (the tables differ in rounding)
        from cratermaker.components.production.powerlaw import PowerLawProduction

        class PythonPowerLaw(PowerLawProduction):
            def _function(self, diameter, time_start, time_end, **kwargs):
                return self.N1_coef * diameter**self.slope * (time_start - time_end)

        built_in, python = Production(production="powerlaw", seed=21), PythonPowerLaw(seed=21)
        args = {"time_start": 10.0, "diameter_range": (100.0, 1e4), "area": 1e8}
        (d0, t0), (d1, t1) = built_in.sample(**args), python.sample(**args)
        self.assertEqual(d0.size, d1.size)
        np.testing.assert_allclose(d0, d1, rtol=1e-9)
        np.testing.assert_allclose(t0, t1, rtol=1e-9)

    def test_a_production_function_must_be_defined(self):
        class Nothing(Production):
            pass

        class OnlyCsfd(Production):
            def _csfd(self, diameter, **kwargs):
                return diameter**-2.0

        for cls in (Nothing, OnlyCsfd):
            with self.assertRaises(TypeError):
                cls()

    def test_make_production(self):
        # Test that Production.maker returns a valid production model
        for model_name in production_models:
            production = Production(production=model_name)
            self.assertIn(model_name, production_models)
            self.assertIsInstance(production, Production)

    def test_default_production_uses_target(self):
        """Production(None, target=...) selects the target-appropriate production model, version, and flux multiplier."""
        from cratermaker.components.target import Target

        mars_prod = Production(target="Mars")
        self.assertEqual(mars_prod.component_name, "neukum")
        self.assertEqual(mars_prod.version, "Mars")

        mercury_prod = Production(target="Mercury")
        self.assertEqual(mercury_prod.component_name, "neukum")
        self.assertEqual(mercury_prod.version, "Projectile")
        self.assertAlmostEqual(mercury_prod.flux_multiplier, 1.82)

        europa_prod = Production(target="Europa")
        self.assertEqual(europa_prod.component_name, "zahnle")

        # Triton remains on Zahnle Case A, whereas KBOs (Pluto, Charon, Arrokoth) default to kuiperbelt
        triton_prod = Production(target="Triton")
        self.assertEqual(triton_prod.component_name, "zahnle")
        self.assertEqual(triton_prod.version, "Triton")
        self.assertEqual(triton_prod.case, "A")

        for kbo in ("Pluto", "Charon", "Arrokoth"):
            kbo_prod = Production(target=kbo)
            self.assertEqual(kbo_prod.component_name, "kuiperbelt")
            self.assertEqual(kbo_prod.version, kbo)

        # Planetary & main-belt asteroid projectile flux multipliers relative to the Moon
        moon_proj = Production("neukum", version="Projectile", target="Moon")
        base_n = float(moon_proj.function(diameter=1000.0, age=1000.0))
        expected_multipliers = {
            "Moon": 1.0,
            "Mercury": 1.82,
            "Venus": 1.75,
            "Earth": 1.58,
            "Mars": 2.76,
            "Phobos": 2.50,
            "Deimos": 2.41,
            "Vesta": 42.0,
            "Ceres": 34.0,
        }
        for body, mult in expected_multipliers.items():
            p_body = Production("neukum", version="Projectile", target=body)
            self.assertAlmostEqual(p_body.flux_multiplier, mult, msg=body)
            self.assertAlmostEqual(
                float(p_body.function(diameter=1000.0, age=1000.0)) / base_n,
                mult,
                places=6,
                msg=body,
            )

        # Unknown custom targets require an explicit production model
        custom = Target(name="Arrakis", radius=3000e3, mass=5e23, material="Hard Rock")
        with self.assertRaises(ValueError):
            Production(target=custom)

    def test_quasimc_sequence_epoch_windows(self):
        """Verify production_sequence acts as a partial-order epoch window without distorting boundary anchors."""
        from pathlib import Path

        from cratermaker.components.crater import Crater

        prod = Production(production="neukum", version="Moon", seed=42)
        craters = [
            Crater(name="Imb_Erat_Border", diameter=20e3, location=(0.0, 0.0), production_time=(3200.0, 0.0), production_sequence=100),
            Crater(name="Erat_Cop_Border", diameter=20e3, location=(5.0, 0.0), production_time=(800.0, 15.0), production_sequence=200),
        ]
        for k in range(40):
            craters.append(
                Crater(name=f"Erat_{k}", diameter=5e3, location=(1.0, 1.0), production_sequence=150)
            )
            craters.append(
                Crater(name=f"Cop_{k}", diameter=5e3, location=(2.0, 2.0), production_sequence=250)
            )

        prod.quasimc_craters = craters
        by_seq: dict[int, list[float]] = {}
        for c in prod.quasimc_craters:
            by_seq.setdefault(int(c.production_sequence), []).append(float(c.time))

        t_100 = by_seq[100][0]
        t_200 = by_seq[200][0]
        self.assertAlmostEqual(t_100, 3200.0, places=6)
        self.assertTrue(730.0 <= t_200 <= 870.0, f"Anchored Erat/Cop crater was distorted: {t_200}")
        self.assertTrue(all(t_100 >= t >= t_200 for t in by_seq[150]))
        self.assertTrue(all(t_200 >= t >= 0.0 for t in by_seq[250]))
        # Verify unanchored epoch groups span the full windows rather than collapsing to narrow midpoints
        self.assertLess(min(by_seq[150]), 1400.0)
        self.assertGreater(max(by_seq[150]), 2600.0)
        self.assertLess(min(by_seq[250]), 250.0)
        self.assertGreater(max(by_seq[250]), 550.0)

        # Also verify the built-in lunar basin quasimc CSV loads with full monotonic sequence consistency
        qmc_csv = Path(__file__).resolve().parents[2] / "docs" / "_static" / "qmc_input.csv"
        prod_csv = Production(production="neukum", version="Moon", quasimc_file=qmc_csv, seed=7)
        seq_times: dict[int, list[float]] = {}
        for c in prod_csv.quasimc_craters:
            if c.production_sequence is not None:
                seq_times.setdefault(int(c.production_sequence), []).append(float(c.time))
        ordered = sorted(seq_times.keys())
        for s_lo, s_hi in zip(ordered[:-1], ordered[1:], strict=True):
            self.assertGreaterEqual(min(seq_times[s_lo]), max(seq_times[s_hi]))

    def test_protected_zone_and_quasimc_coexistence(self):
        """Verify add_protected_zone excludes large stochastic impacts (with standoff) while preserving quasimc craters."""
        import tempfile

        from cratermaker import Crater, Simulation

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=25e3,
                resolution=1000.0,
                seed=2026,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            # Place a deterministic 31 km crater (like Schubert C) right at the center of the protected zone
            sim.quasimc_craters = [
                Crater(
                    name="Schubert C",
                    diameter=31e3,
                    location=(0.0, 0.0),
                    production_time=(3500.0, 10.0),
                )
            ]
            sim.largest_crater = 150e3
            sim.add_protected_zone(max_diameter=4e3, standoff_radii=3.0, name="LandingSite")

            craters = sim.populate(time_start=3800.0, time_end=0.0, emplace=False)
            names = [c.name for c in craters if c.name is not None]
            self.assertIn("Schubert C", names)

            # Check every stochastic (unnamed) crater with D > 4 km respects dist > 25 km + 3 * (D / 2)
            r_moon = float(sim.surface.radius)
            small_inside = 0
            for c in craters:
                lon_r = np.deg2rad(c.location[0])
                lat_r = np.deg2rad(c.location[1])
                a = np.sin(0.5 * lat_r) ** 2 + np.cos(lat_r) * np.sin(0.5 * lon_r) ** 2
                dist = 2.0 * r_moon * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))
                if c.name == "Schubert C":
                    self.assertLess(dist, 1.0)
                elif c.diameter > 4e3:
                    self.assertGreater(
                        dist,
                        25e3 + 3.0 * 0.5 * c.diameter,
                        f"Stochastic crater D={c.diameter} m violated protected zone at dist={dist} m",
                    )
                elif dist <= 25e3:
                    small_inside += 1
            self.assertGreater(small_inside, 0, "Small stochastic craters (D <= 4 km) should still populate inside the zone")

    def test_robbins_production_chronology_and_comparison(self):
        """Verify Robbins (2014) chronology values, SFD shape, linear/quadratic fits, and NPF crossover."""
        from pathlib import Path

        rpf_quad = Production(production="robbins")
        rpf_lin = Production(production="robbins", fit="linear")
        npf = Production(production="neukum", version="Moon")

        self.assertEqual(rpf_quad.fit, "quadratic")
        self.assertEqual(rpf_lin.fit, "linear")

        # 1. Exact Table 2 N(1) values (per km^2) for quadratic and linear fits
        for age_ma in (100.0, 1000.0, 3200.0, 3600.0, 3920.0):
            t_gyr = age_ma * 1e-3
            expected_quad = 7.26e-41 * (np.exp(22.6 * t_gyr) - 1.0) + 9.49e-4 * t_gyr + 1.88e-4 * t_gyr**2
            expected_lin = 9.83e-31 * (np.exp(16.7 * t_gyr) - 1.0) + 1.19e-3 * t_gyr
            got_quad = float(rpf_quad.function(diameter=1000.0, time_start=age_ma)) * 1e6
            got_lin = float(rpf_lin.function(diameter=1000.0, time_start=age_ma)) * 1e6
            self.assertAlmostEqual(got_quad, expected_quad, places=10)
            self.assertAlmostEqual(got_lin, expected_lin, places=10)

        # 2. Same lunar NPF SFD shape (normalized at D = 1 km)
        diams = np.array([50.0, 200.0, 1000.0, 10e3, 100e3])
        rpf_shape = rpf_quad.csfd(diams) / rpf_quad.csfd(1000.0)
        npf_shape = npf.csfd(diams) / npf.csfd(1000.0)
        np.testing.assert_allclose(rpf_shape, npf_shape, rtol=1e-12)

        # 3. Late Imbrian crossover behavior (Robbins 2014 Fig. 2; Blevins et al. 2025a Fig. 1):
        #    At 3.2 Ga, RPF has higher N(1) than NPF; at 3.75 Ga, RPF has lower N(1) than NPF (steeper decline)
        n1_rpf_32 = float(rpf_quad.function(diameter=1000.0, time_start=3200.0))
        n1_npf_32 = float(npf.function(diameter=1000.0, time_start=3200.0))
        self.assertGreater(n1_rpf_32, n1_npf_32)

        n1_rpf_375 = float(rpf_quad.function(diameter=1000.0, time_start=3750.0))
        n1_npf_375 = float(npf.function(diameter=1000.0, time_start=3750.0))
        self.assertLess(n1_rpf_375, n1_npf_375)

        # 4. Works with quasimc_file initialization
        qmc_csv = Path(__file__).resolve().parents[2] / "docs" / "_static" / "qmc_input.csv"
        rpf_qmc = Production(production="robbins", quasimc_file=qmc_csv, seed=11)
        self.assertGreater(len(rpf_qmc.quasimc_craters), 0)

        with self.assertRaises(ValueError):
            Production(production="robbins", fit="cubic")

    def test_zahnle_production(self):
        import math

        # Default outer solar system target selects ZahnleProduction Case A
        p_eu = Production(target="Europa")
        self.assertEqual(p_eu.component_name, "zahnle")
        self.assertEqual(p_eu.version, "Europa")
        self.assertEqual(p_eu.case, "A")
        self.assertEqual(p_eu.generator_type, "projectile")

        # Europa d=1.08 km (~20 km crater) timescale ~ 2.2 Myr (Zahnle et al. 2003 Table 3)
        area_eu = 4.0 * math.pi * p_eu.target.radius**2
        rate_per_my = float(p_eu.function(diameter=1080.0, time_start=1.0, time_end=0.0)) * area_eu
        self.assertAlmostEqual(1.0 / rate_per_my, 2.2, delta=0.1)

        # Case B has more small comets than Case A, and Case C has more than Case B
        p_b = Production("zahnle", target="Triton", case="B")
        p_c = Production("zahnle", target="Triton", case="C")
        p_a = Production("zahnle", target="Triton", case="A")
        self.assertGreater(float(p_b._csfd(500.0)), float(p_a._csfd(500.0)))
        self.assertGreater(float(p_c._csfd(500.0)), float(p_b._csfd(500.0)))

        # Decay chronology over 4 Gyr integrates to ~2.4x constant flux
        p_const = Production("zahnle", target="Europa", chronology="constant")
        ratio = float(p_eu._chronology(4000.0, 0.0)) / float(p_const._chronology(4000.0, 0.0))
        self.assertAlmostEqual(ratio, 2.39, delta=0.05)

    def test_kuiperbelt_production(self):
        import math

        p_arr = Production("kuiperbelt", target="Arrokoth")
        self.assertEqual(p_arr.component_name, "kuiperbelt")
        self.assertEqual(p_arr.version, "Arrokoth")
        self.assertEqual(p_arr.generator_type, "projectile")
        # Greenstreet et al. (2019) Table 1: 0.017 / Gyr for d >= 2 km on R = 10 km effective sphere
        rate_1gy = float(p_arr.function(diameter=2000.0, time_start=1000.0, time_end=0.0)) * (4.0 * math.pi * (10.0e3) ** 2)
        self.assertAlmostEqual(rate_1gy, 0.017, places=5)

        # Continuity at elbow (2 km) and knee (100 km)
        self.assertAlmostEqual(float(p_arr._csfd(1999.999)), float(p_arr._csfd(2000.001)), delta=1e-16)
        self.assertAlmostEqual(float(p_arr._csfd(99999.99)), float(p_arr._csfd(100000.01)), delta=1e-20)

    def test_robbins_production_and_edge_cases(self):
        p_rob = Production("robbins")
        self.assertEqual(p_rob.component_name, "robbins")
        n_1km = float(p_rob.function(diameter=1000.0, age=3500.0))
        n_10km = float(p_rob.function(diameter=10000.0, age=3500.0))
        self.assertGreater(n_1km, n_10km)
        self.assertGreater(n_10km, 0.0)

        # Invalid options raise clear ValueErrors
        with self.assertRaises(ValueError):
            Production("zahnle", target="Europa", case="Z")
        with self.assertRaises(ValueError):
            Production("zahnle", target="Europa", chronology="invalid")
        with self.assertRaises(ValueError):
            Production("kuiperbelt", version="invalid_body")

    def test_production_to_config_and_broadcast_d_from_n_age(self):
        # PowerLawProduction round-trip preserves custom N1_coef and slope
        pl = Production("powerlaw", N1_coef=1.2e-3, slope=-2.8)
        pl_cfg = pl.to_config(remove_common_args=True)
        self.assertAlmostEqual(pl_cfg["N1_coef"], 1.2e-3)
        self.assertAlmostEqual(pl_cfg["slope"], -2.8)
        pl_reloaded = Production("powerlaw", **pl_cfg)
        self.assertAlmostEqual(pl_reloaded.N1_coef, 1.2e-3)
        self.assertAlmostEqual(pl_reloaded.slope, -2.8)

        # ZahnleProduction and KuiperBeltProduction round-trip preserve chronology_mode
        z_const = Production("zahnle", target="Europa", chronology="constant")
        z_reloaded = Production("zahnle", target="Europa", **z_const.to_config(remove_common_args=True))
        self.assertEqual(z_reloaded.chronology_mode, "constant")

        kb_decay = Production("kuiperbelt", target="Pluto", chronology="decay")
        kb_reloaded = Production("kuiperbelt", target="Pluto", **kb_decay.to_config(remove_common_args=True))
        self.assertEqual(kb_reloaded.chronology_mode, "decay")

        # D_from_N_age supports array-valued time_start and time_end
        npf = Production("neukum")
        ages = np.array([1000.0, 2000.0, 3000.0])
        n_vals = npf.function(diameter=1000.0, time_start=ages, time_end=0.0)
        d_recovered = npf.D_from_N_age(cumulative_number_density=n_vals, time_start=ages, time_end=np.zeros(3))
        np.testing.assert_allclose(d_recovered, 1000.0, rtol=1e-6)

        self.assertIsInstance(npf.N_unit, str)
        self.assertIsInstance(npf.N_D_units, str)

    def test_custom_python_subclass_root_finding(self):
        from unittest.mock import patch

        from scipy.optimize import brentq as scipy_brentq

        from cratermaker.bindings import production_bindings

        class CustomSeparable(Production):
            def _csfd(self, diameter, **kwargs):
                return 1e-3 * (np.asarray(diameter, dtype=np.float64) ** -2.0)

            def _chronology(self, time_start, time_end, **kwargs):
                return np.asarray(time_start, dtype=np.float64) - np.asarray(time_end, dtype=np.float64)

        custom = CustomSeparable(target="Moon")
        n_ref = float(custom.function(diameter=500.0, time_start=1250.0, time_end=0.0))
        self.assertAlmostEqual(float(custom.age_from_D_N(500.0, n_ref)), 1250.0, places=5)
        self.assertAlmostEqual(float(custom.D_from_N_age(n_ref, 1250.0)), 500.0, places=5)

        calls = 0

        def fake_rust_brentq(f, a, b, xtol=2e-12):
            nonlocal calls
            calls += 1
            return float(scipy_brentq(f, a, b, xtol=xtol))

        with patch.object(production_bindings, "brentq", fake_rust_brentq, create=True):
            self.assertAlmostEqual(float(custom.age_from_D_N(500.0, n_ref)), 1250.0, places=5)
            self.assertAlmostEqual(float(custom.D_from_N_age(n_ref, 1250.0)), 500.0, places=5)
        self.assertEqual(calls, 2)


if __name__ == "__main__":
    unittest.main()
