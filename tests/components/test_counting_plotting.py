"""Integration tests for Counting SFD/time-series plots and Simulation composite multi-panel plots."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from cratermaker import Simulation
from cratermaker.utils.plotting_utils import SFDPlot, TimeSeriesPlot


@pytest.fixture(scope="module")
def small_sim(tmp_path_factory):
    """Create a small fast local simulation with saved intervals for plotting tests."""
    simdir = tmp_path_factory.mktemp("sim_plot_test")
    sim = Simulation(
        sim_dir=simdir,
        surface="hireslocal",
        local_radius=2000.0,
        resolution=40.0,
        local_location=(0.0, 0.0),
        morphology="basicmoon",
        overwrite=True,
        save_actions=None,
        seed=3,
    )
    sim.run(age=3000.0, n_intervals=2)
    return sim


class TestCountingAndSimulationPlotting:
    def test_counting_helpers_and_craterstats(self, small_sim):
        cnt = small_sim.counting
        assert cnt.counting_area > 0
        assert cnt.completeness_diameter > 0

        obs_d = cnt.get_diameters("observed")
        emp_d = cnt.get_diameters("emplaced")
        assert obs_d.size > 0
        assert emp_d.size >= obs_d.size

        import importlib.util

        if importlib.util.find_spec("craterstats") is not None:
            cc = cnt.to_craterstats("observed")
            assert cc.area == pytest.approx(cnt.counting_area * 1e-6)
            assert len(cc.diam) == obs_d.size

    def test_counting_sfd_plot_builder_and_one_liner(self, small_sim, tmp_path):
        cnt = small_sim.counting

        # Fluent builder
        p = cnt.sfd_plot(y_axis="cumulative")
        assert isinstance(p, SFDPlot)
        p.add_observed().add_emplaced().add_equilibrium().add_saturation().add_completeness().finalize()
        out = p.save(tmp_path / "builder_csfd.png")
        assert out.exists()
        p.close()

        # One-liner default (Bell & Robbins step + natural ticks)
        ax = cnt.plot_sfd(filename=tmp_path / "one_liner_csfd.png", save=True, show=False)
        assert (tmp_path / "one_liner_csfd.png").exists()
        assert ax is not None

        # Multi-estimator R-plot comparison with return_plot=True
        p_r = cnt.plot_sfd(
            y_axis="rplot",
            observed=["sash", "binned"],
            emplaced="sash",
            completeness=True,
            save=False,
            return_plot=True,
        )
        assert isinstance(p_r, SFDPlot)
        assert p_r.y_axis == "relative"
        p_r.close()

        # Dispatch via Counting.plot(plot_style="csfd")
        ax2 = cnt.plot(plot_style="csfd", filename=tmp_path / "dispatch_csfd.png", save=True, show=False)
        assert (tmp_path / "dispatch_csfd.png").exists()
        assert ax2 is not None

    def test_density_vs_time(self, small_sim, tmp_path):
        p = small_sim.plot_density_vs_time(
            filename=tmp_path / "density_vs_time.png",
            save=True,
            show=False,
            return_plot=True,
        )
        assert isinstance(p, TimeSeriesPlot)
        assert (tmp_path / "density_vs_time.png").exists()
        p.close()

    def test_simulation_plot_sfd_and_plot_panels(self, small_sim, tmp_path):
        # Simulation.plot_sfd auto-wires production & elapsed_n1
        p = small_sim.plot_sfd(save=False, return_plot=True)
        assert any(layer["kind"] == "expected" for layer in p.layers)
        p.close()

        # Classic 2-panel: hillshade + csfd
        out_2p = tmp_path / "panels_hillshade_csfd.png"
        fig, axes = small_sim.plot_panels(["hillshade", "csfd"], filename=out_2p, save=True, show=False)
        assert out_2p.exists() and out_2p.stat().st_size > 2000
        assert len(axes) == 2

        # Customized 2-panel with counting overlay + R-plot + custom callable
        out_3p = tmp_path / "panels_custom.png"
        fig2, axes2 = small_sim.plot_panels(
            [
                ("counting", {"observed_color": "white"}),
                ("rplot", {"observed": ["sash", "binned"], "completeness": True}),
                lambda sim, ax, iv: ax.plot([0, 1], [0, iv]),
            ],
            filename=out_3p,
            save=True,
            show=False,
            close_when_done=False,
        )
        assert out_3p.exists()
        assert len(axes2) == 3
        plt.close(fig2)

    def test_pyvista_custom_crater_list_and_unsaved_emplaced_diameters(self, small_sim):
        cnt = small_sim.counting
        extra = small_sim.crater(diameter=900.0, location=(0.0, 0.0))
        plotter = cnt.pyvista_plotter(crater_type=[extra], enable_interactive=False)
        try:
            assert "custom_rings" in plotter.actors
        finally:
            plotter.close()

        # Adding an unsaved crater in-memory must appear immediately in get_diameters("emplaced")
        before = cnt.get_diameters("emplaced")
        cnt.add(extra, add_to_observed=False, add_to_emplaced=True)
        try:
            after = cnt.get_diameters("emplaced")
            assert after.size == before.size + 1
        finally:
            cnt.emplaced.pop()
