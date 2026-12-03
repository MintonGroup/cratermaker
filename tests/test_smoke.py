"""Fast (<2 s) first-order smoke tests guarding imports, Rust bindings, and core 4-line workflows."""

import tempfile
import unittest

import numpy as np

import cratermaker as cm


class TestSmoke(unittest.TestCase):
    def test_public_exports_and_rust_bindings(self):
        for name in (
            "Simulation",
            "Surface",
            "Target",
            "Production",
            "Morphology",
            "Scaling",
            "Projectile",
            "Counting",
            "Subsurface",
            "Crater",
        ):
            self.assertTrue(hasattr(cm, name), f"Missing top-level export {name}")

        from cratermaker.bindings import (
            basicmoon_bindings,
            counting_bindings,
            realmoon_bindings,
            subsurface_bindings,
            surface_bindings,
        )

        self.assertTrue(callable(surface_bindings.build_icosphere_voronoi))
        self.assertTrue(callable(basicmoon_bindings.form_craters))
        self.assertTrue(hasattr(realmoon_bindings, "HfieldModel"))
        self.assertTrue(callable(counting_bindings.tally_craters))
        self.assertTrue(hasattr(subsurface_bindings, "CompositionStack"))

    def test_four_line_simulation_and_iter_run(self):
        with cm.Simulation(grid_level=3, morphology="basicmoon", do_rays=False, seed=42) as sim:
            sim.emplace(diameter=300e3, location=(0.0, 0.0))
            self.assertGreater(np.ptp(sim.elevation), 0.0)
            steps = list(sim.iter_run(age=200.0, n_intervals=2))
            self.assertEqual(steps, [1, 2])

    def test_save_and_load_roundtrip(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cm.Simulation(sim_dir=simdir, target="Europa", grid_level=3, morphology="basicmoon", seed=7)
            self.assertEqual(sim.production.component_name, "zahnle")
            self.assertEqual(sim.projectile.population, "comets")
            sim.emplace(diameter=250e3, location=(10.0, -10.0))
            sim.save()

            loaded = cm.Simulation.load(simdir)
            self.assertEqual(loaded.target.name, "Europa")
            np.testing.assert_allclose(loaded.elevation, sim.elevation)

    def test_subsurface_fluent_smoke(self):
        with cm.Simulation(
            grid_level=3,
            morphology="basicmoon",
            do_rays=False,
            subsurface="composition",
            seed=3,
        ) as sim:
            comp = sim.subsurface.composition
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35).add_material(
                "basalt", bulk_density=3000.0, albedo=0.09
            ).set_basement("anorthosite").add_initial_layer("basalt", thickness=100.0).set_mixing("none")
            sim.emplace(diameter=300e3, location=(0.0, 0.0))
            self.assertEqual(sim.albedo.shape, (sim.surface.n_face,))


if __name__ == "__main__":
    unittest.main()
