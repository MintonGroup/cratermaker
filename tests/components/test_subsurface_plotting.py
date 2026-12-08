"""Tests for default plot styles, isochron plotting, and Subsurface plotters."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cratermaker import Production, Simulation
from cratermaker.utils.plotting_utils import (
    AgeDistributionPlot,
    CorePlot,
    CrossSectionPlot,
    SFDPlot,
    TransectPlot,
    resolve_isochron_ages,
)


class TestDefaultPlotAndIsochrons(unittest.TestCase):
    def test_default_save_actions_adapts_to_counting(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            sim_counting = Simulation(
                sim_dir=Path(td) / "with_counting",
                grid_level=3,
                save_observed=True,
                save_actions="default",
                overwrite=True,
                quiet=True,
            )
            self.assertEqual(len(sim_counting.save_actions), 1)
            action = sim_counting.save_actions[0]
            self.assertIn("plot_panels", action)
            self.assertEqual(tuple(action["plot_panels"]["panels"]), ("hillshade", "csfd"))

            sim_no_counting = Simulation(
                sim_dir=Path(td) / "no_counting",
                grid_level=3,
                save_observed=False,
                save_emplaced=False,
                save_actions="default",
                overwrite=True,
                quiet=True,
            )
            self.assertEqual(len(sim_no_counting.save_actions), 1)
            action_off = sim_no_counting.save_actions[0]
            self.assertIn("plot", action_off)
            self.assertEqual(action_off["plot"]["plot_style"], "hillshade")

    def test_empty_interval0_sfd_and_panels_stable_axes(self):
        """Interval 0 with zero observed craters renders cleanly with finite, stable log axes."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            sim = Simulation(
                sim_dir=Path(td) / "empty_iv0",
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                resolution=250.0,
                overwrite=True,
                save_actions="default",
                quiet=True,
            )
            self.assertEqual(sim.n_observed, 0)
            # Exercise the full Simulation.save() -> save_actions="default" -> plot_panels() path
            sim.save()
            self.assertTrue((sim.surface.plot_dir / "panels000000.png").exists())
            out0 = Path(td) / "panels_iv0.png"
            fig, axes = sim.plot_panels(
                ["hillshade", "csfd"],
                interval=0,
                filename=out0,
                save=True,
                show=False,
                close_when_done=False,
            )
            self.assertTrue(out0.exists() and out0.stat().st_size > 2000)
            xlim0 = axes[1].get_xlim()
            ylim0 = axes[1].get_ylim()
            self.assertTrue(all(np.isfinite(xlim0)) and xlim0[0] > 0 and xlim0[1] > xlim0[0])
            self.assertTrue(all(np.isfinite(ylim0)) and ylim0[0] > 0 and ylim0[1] > ylim0[0])
            plt.close(fig)

            # After emplacing craters, xlim and ylim must remain fixed (identical to interval 0)
            sim.emplace(diameter=1500.0, location=(0.0, 0.0))
            sim.counting.tally()
            self.assertGreater(sim.n_observed, 0)
            fig1, axes1 = sim.plot_panels(
                ["hillshade", "csfd"],
                interval=None,
                save=False,
                show=False,
                close_when_done=False,
            )
            np.testing.assert_allclose(axes1[1].get_xlim(), xlim0)
            np.testing.assert_allclose(axes1[1].get_ylim(), ylim0)
            plt.close(fig1)

    def test_resolve_isochron_ages_options(self):
        self.assertEqual(resolve_isochron_ages([100.0, 10.0, 1000.0]), [10.0, 100.0, 1000.0])
        lin = resolve_isochron_ages(time_start=4000.0, time_end=1000.0, n_isochrons=4, spacing="linear")
        np.testing.assert_allclose(lin, [1000.0, 2000.0, 3000.0, 4000.0])
        stepped = resolve_isochron_ages(time_start=1000.0, time_end=3000.0, step=1000.0)
        np.testing.assert_allclose(stepped, [1000.0, 2000.0, 3000.0])
        logged = resolve_isochron_ages(time_start=10.0, time_end=1000.0, n_isochrons=3, spacing="log")
        np.testing.assert_allclose(logged, [10.0, 100.0, 1000.0])

    def test_isochron_plots_cumulative_and_hartmann(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            # Neukum cumulative (default)
            prod_n = Production("neukum", version="Moon")
            out_cum = Path(td) / "iso_cum.png"
            p_cum = prod_n.plot_isochrons(
                time_start=4000.0,
                time_end=10.0,
                n_isochrons=4,
                spacing="log",
                show_extrapolation=True,
                filename=out_cum,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_cum, SFDPlot)
            self.assertEqual(p_cum.y_axis, "cumulative")
            self.assertTrue(out_cum.exists() and out_cum.stat().st_size > 1000)
            p_cum.close()

            # Hartmann-style axes on Simulation's active production function
            sim = Simulation(
                sim_dir=Path(td) / "sim_iso",
                grid_level=3,
                production="powerlaw",
                overwrite=True,
                quiet=True,
            )
            out_hart = Path(td) / "iso_hartmann.png"
            p_hart = sim.plot_isochrons(
                time_start=3000.0,
                time_end=500.0,
                step=500.0,
                y_axis="hartmann",
                filename=out_hart,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_hart, SFDPlot)
            self.assertEqual(p_hart.y_axis, "hartmann")
            self.assertTrue(out_hart.exists() and out_hart.stat().st_size > 1000)
            p_hart.close()


class TestSubsurfacePlotting(unittest.TestCase):
    def test_core_transect_age_and_panels(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            sim = Simulation(
                sim_dir=Path(td) / "sub_plot",
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                resolution=500.0,
                subsurface=["composition"],
                overwrite=True,
                save_actions=[],
                seed=7,
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)
            comp.add_material("impact glass", bulk_density=2800.0, albedo=0.15, track_age=True)
            comp.set_basement("anorthosite")
            comp.add_initial_layer("basalt", thickness=np.where(sim.surface.face_lon < 0.0, 200.0, 0.0))
            comp.set_age_bins(time_start=1000.0, time_end=0.0, bin_width=100.0)
            comp.set_production("impact glass", model="huang2018_glass", onset_radius_ratio=0.0)
            sim.emplace(diameter=2e3, location=(-0.02, 0.0), time=500.0)

            # 1. CorePlot
            out_core = Path(td) / "core.png"
            p_core = comp.plot_core(
                location=(0.01, 0.0),
                max_depth=20.0,
                filename=out_core,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_core, CorePlot)
            self.assertTrue(out_core.exists() and out_core.stat().st_size > 1000)
            p_core.close()

            # 2. TransectPlot
            out_tr = Path(td) / "transect.png"
            p_tr = comp.plot_transect(
                "basalt",
                depth=1.0,
                bin_width=1000.0,
                min_count=1,
                left_label="Mare",
                right_label="Highland",
                filename=out_tr,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_tr, TransectPlot)
            self.assertTrue(out_tr.exists() and out_tr.stat().st_size > 1000)
            p_tr.close()

            # 3. AgeDistributionPlot
            out_age = Path(td) / "age.png"
            p_age = comp.plot_age_distribution(
                "impact glass",
                depths=(0.1, 1.0),
                sigma=50.0,
                reference_ages=(500.0,),
                filename=out_age,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_age, AgeDistributionPlot)
            self.assertTrue(out_age.exists() and out_age.stat().st_size > 1000)
            p_age.close()

            # 4. Multi-panel with all new shorthands
            out_panels = Path(td) / "sub_panels.png"
            fig, axes = sim.plot_panels(
                [
                    ("composition", {"material": "basalt"}),
                    ("core", {"location": (0.01, 0.0), "max_depth": 20.0}),
                    ("transect", {"material": "basalt", "bin_width": 1000.0, "min_count": 1}),
                    ("age_distribution", {"material": "impact glass", "depths": (0.1,)}),
                    ("isochrons", {"y_axis": "hartmann", "time_start": 3000.0, "time_end": 100.0, "n_isochrons": 3}),
                ],
                filename=out_panels,
                save=True,
                show=False,
                close_when_done=False,
            )
            self.assertTrue(out_panels.exists() and out_panels.stat().st_size > 2000)
            self.assertEqual(len(axes), 5)
            plt.close(fig)

    def test_extract_slice_and_cross_section_plots(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            sim = Simulation(
                sim_dir=Path(td) / "cross_sec",
                surface="hireslocal",
                morphology="basicmoon",
                local_location=(0.0, 0.0),
                local_radius=200.0,
                resolution=2.0,
                subsurface=["composition"],
                overwrite=True,
                save_observed=False,
                do_slope_collapse=False,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("bedrock", bulk_density=2900.0, albedo=0.15)
            comp.add_material("ejecta", bulk_density=2700.0, albedo=0.30)
            comp.add_material("breccia", bulk_density=2800.0, albedo=0.22)
            comp.set_basement("bedrock")
            comp.set_deposit_materials(ejecta="ejecta", breccia="breccia")

            sim.emplace(diameter=100.0, relative_location={"distance": 25.0, "bearing": 270.0}, monte_carlo=False)
            s1 = sim.surface.extract_slice(bearing=90.0, max_distance=150.0)
            self.assertGreater(s1["distance"].size, 20)
            self.assertTrue(np.all(np.diff(s1["distance"]) >= 0.0))
            self.assertTrue(np.all(np.abs(s1["distance"]) <= 150.0))
            z1_orig = s1["face_elevation"].copy()

            sim.emplace(diameter=60.0, relative_location={"distance": 25.0, "bearing": 90.0}, monte_carlo=False)
            s2 = sim.surface.extract_slice(bearing=90.0, max_distance=150.0)
            np.testing.assert_allclose(s1["face_elevation"], z1_orig)
            np.testing.assert_allclose(s1["distance"], s2["distance"])

            # CrossSectionPlot multi-stage regolith evolution
            out_evo = Path(td) / "cross_section_evo.png"
            cs = CrossSectionPlot(x_units="m")
            cs.add_regolith_evolution([s1, s2]).finalize(xlim=(-130, 130))
            cs.save(out_evo)
            self.assertTrue(out_evo.exists() and out_evo.stat().st_size > 1000)
            cs.close()

            # LocalSurface.plot_cross_section with regolith thickness panel
            out_surf = Path(td) / "surface_cross_section.png"
            p_surf = sim.surface.plot_cross_section(
                bearing=90.0,
                max_distance=150.0,
                show_thickness=True,
                filename=out_surf,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_surf, CrossSectionPlot)
            self.assertTrue(out_surf.exists() and out_surf.stat().st_size > 1000)
            p_surf.close()

            # CompositionModel.plot_cross_section (2D stratigraphy)
            out_comp = Path(td) / "comp_cross_section.png"
            p_comp = comp.plot_cross_section(
                bearing=90.0,
                max_distance=150.0,
                max_depth=40.0,
                filename=out_comp,
                save=True,
                show=False,
                return_plot=True,
            )
            self.assertIsInstance(p_comp, CrossSectionPlot)
            self.assertTrue(out_comp.exists() and out_comp.stat().st_size > 1000)
            p_comp.close()


if __name__ == "__main__":
    unittest.main()
