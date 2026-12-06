"""Fast (<2 s) first-order smoke tests guarding imports, Rust bindings, and core 4-line workflows."""

import tempfile
import unittest

import numpy as np
import pytest

import cratermaker as cm

pytestmark = pytest.mark.smoke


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


    def test_bindings_stub_matches_compiled_extension(self):
        """Every submodule and top-level public symbol in cratermaker/bindings.pyi matches cratermaker.bindings without drift."""
        import ast
        from pathlib import Path

        import cratermaker.bindings as bindings

        stub_path = Path(cm.__file__).resolve().parent / "bindings.pyi"
        self.assertTrue(stub_path.is_file(), f"Missing type stub file: {stub_path}")
        tree = ast.parse(stub_path.read_text(encoding="utf-8"))

        stub_submodules: dict[str, dict[str, str]] = {}
        for node in tree.body:
            if isinstance(node, ast.ClassDef) and not node.name.startswith("_"):
                symbols: dict[str, str] = {}
                for item in node.body:
                    if isinstance(item, ast.ClassDef) and not item.name.startswith("_"):
                        symbols[item.name] = "class"
                    elif isinstance(item, ast.FunctionDef) and not item.name.startswith("_"):
                        symbols[item.name] = "function"
                    elif isinstance(item, ast.AnnAssign) and isinstance(item.target, ast.Name) and not item.target.id.startswith("_"):
                        symbols[item.target.id] = "constant"
                stub_submodules[node.name] = symbols

        live_submodules = {name for name in dir(bindings) if not name.startswith("_")}
        # Every compiled submodule must be declared in bindings.pyi
        self.assertEqual(
            live_submodules - set(stub_submodules),
            set(),
            f"Compiled submodules missing from bindings.pyi: {sorted(live_submodules - set(stub_submodules))}",
        )

        for mod_name, stub_syms in sorted(stub_submodules.items()):
            if not hasattr(bindings, mod_name):
                continue
            live_mod = getattr(bindings, mod_name)
            live_syms = {name for name in dir(live_mod) if not name.startswith("_")}

            # Every symbol exported on the compiled submodule must be declared in bindings.pyi
            missing_in_stub = live_syms - set(stub_syms)
            self.assertEqual(
                missing_in_stub,
                set(),
                f"{mod_name} exports undocumented symbols missing from bindings.pyi: {sorted(missing_in_stub)}",
            )

            # Every symbol declared in bindings.pyi that exists on the compiled submodule must match its kind
            for sym_name, expected_kind in stub_syms.items():
                if not hasattr(live_mod, sym_name):
                    continue
                obj = getattr(live_mod, sym_name)
                if expected_kind == "class":
                    self.assertIsInstance(obj, type, f"{mod_name}.{sym_name} is declared as a class in bindings.pyi")
                elif expected_kind == "function":
                    self.assertTrue(callable(obj), f"{mod_name}.{sym_name} is declared as a function in bindings.pyi")
                elif expected_kind == "constant":
                    self.assertFalse(callable(obj), f"{mod_name}.{sym_name} is declared as a constant in bindings.pyi")


if __name__ == "__main__":
    unittest.main()
