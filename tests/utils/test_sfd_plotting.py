"""Unit tests for cratermaker.utils.sfd_utils and cratermaker.utils.plotting_utils."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest

from cratermaker.components.production import Production
from cratermaker.utils.plotting_utils import SFDPlot, TimeSeriesPlot, format_natural_length
from cratermaker.utils.sfd_utils import (
    compute_count_errors,
    compute_cumulative,
    compute_differential,
    compute_hartmann,
    compute_relative,
    compute_sfd,
    equilibrium_sfd,
    evaluate_production_sfd,
    geometric_saturation_sfd,
    make_diameter_bins,
    normalize_presentation,
    validate_method,
)


def _synthetic_powerlaw_diameters(n: int = 2000, d_min: float = 100.0, alpha: float = 2.0, seed: int = 42) -> np.ndarray:
    """Draw diameters from an exact Pareto / power-law N(>D) = (n / A) * (D / d_min)^(-alpha)."""
    rng = np.random.default_rng(seed)
    u = rng.uniform(0.0, 1.0, size=n)
    return d_min * (1.0 - u) ** (-1.0 / alpha)


class TestSFDUtils:
    def test_presentation_aliases_and_method_validation(self):
        assert normalize_presentation("CSFD") == "cumulative"
        assert normalize_presentation("R-plot") == "relative"
        assert normalize_presentation("dsfd") == "differential"
        assert normalize_presentation("hartmann") == "hartmann"

        assert validate_method("cumulative", "auto") == "step"
        assert validate_method("relative", "auto") == "sash"
        assert validate_method("differential", "auto") == "sash"
        assert validate_method("hartmann", "auto") == "binned"

        with pytest.raises(ValueError, match="not compatible"):
            validate_method("cumulative", "sash")
        with pytest.raises(ValueError, match="not compatible"):
            validate_method("relative", "step")
        with pytest.raises(ValueError, match="not compatible"):
            validate_method("hartmann", "kde")
        with pytest.raises(ValueError, match="Unknown SFD presentation"):
            normalize_presentation("invalid_pres")

    def test_count_errors_gamma_and_sqrt(self):
        counts = np.array([0.0, 1.0, 2.0, 10.0, 1000.0])
        lo, hi = compute_count_errors(counts, method="gamma_log")
        # At N=0: lo=0, hi > 1
        assert lo[0] == 0.0
        assert 1.1 < hi[0] < 1.2
        # At N=1: lo must remain strictly positive (unlike N - sqrt(N) == 0)
        assert lo[1] > 0.5
        assert hi[1] > 2.5
        # At large N=1000: converges close to N +/- sqrt(N)
        assert np.isclose(1000.0 - lo[-1], np.sqrt(1000.0), rtol=0.05)
        assert np.isclose(hi[-1] - 1000.0, np.sqrt(1000.0), rtol=0.05)

        lo_s, hi_s = compute_count_errors(counts, method="sqrt")
        assert lo_s[1] == 0.0
        assert np.isclose(hi_s[3], 10.0 + np.sqrt(10.0))

    def test_make_diameter_bins(self):
        for binning in ("root-2", "4th-root-2", "pseudo-log", "x2", "10/decade", "20/decade"):
            bins = make_diameter_bins(100.0, 2000.0, binning=binning)
            assert bins[0] <= 100.0
            assert bins[-1] >= 2000.0
            assert np.all(np.diff(bins) > 0)

    def test_cumulative_differential_relative_powerlaw_recovery(self):
        area = 1e8  # 100 km^2 in m^2
        d_min = 100.0
        alpha = 2.0
        n = 4000
        ds = _synthetic_powerlaw_diameters(n=n, d_min=d_min, alpha=alpha, seed=123)

        # True cumulative N(>D) = (n / area) * (D / d_min)^(-2)
        # True differential -dN/dD = 2 * (n / area) * d_min^2 * D^(-3)
        # True R(D) = D^3 * (-dN/dD) = 2 * (n / area) * d_min^2 = constant
        r_true = alpha * (n / area) * (d_min**alpha)

        res_step = compute_cumulative(ds, area, method="step")
        assert res_step.n_craters == n
        assert res_step.edges is not None
        assert res_step.y_lo is not None and res_step.y_hi is not None

        res_pts = compute_cumulative(ds, area, method="points", step_midpoints=True)
        assert res_pts.x.size == n - 1

        res_bin = compute_cumulative(ds, area, method="binned", binning="pseudo-log")
        assert res_bin.x.size > 5

        res_r_sash = compute_relative(ds, area, method="sash", d_min=d_min)
        mid = (res_r_sash.x >= 150.0) & (res_r_sash.x <= 800.0)
        assert np.median(res_r_sash.y[mid]) == pytest.approx(r_true, rel=0.12)

        res_r_bin = compute_relative(ds, area, method="binned", binning="root-2", d_min=d_min)
        mid_b = (res_r_bin.x >= 150.0) & (res_r_bin.x <= 800.0)
        assert np.median(res_r_bin.y[mid_b]) == pytest.approx(r_true, rel=0.12)

        res_r_kde = compute_relative(ds, area, method="kde", d_min=d_min)
        mid_k = (res_r_kde.x >= 200.0) & (res_r_kde.x <= 800.0)
        assert np.median(res_r_kde.y[mid_k]) == pytest.approx(r_true, rel=0.15)

        res_dif = compute_differential(ds, area, method="sash", d_min=d_min)
        assert np.allclose(res_dif.y * (res_dif.x**3), res_r_sash.y)

        res_hart = compute_hartmann(ds, area, d_min=d_min)
        assert res_hart.x.size > 3

    def test_reference_curves_and_production_sfd(self):
        d = np.geomspace(50.0, 5000.0, 50)
        # Geometric saturation identities
        gs_c = geometric_saturation_sfd(d, "cumulative")
        gs_d = geometric_saturation_sfd(d, "differential")
        gs_r = geometric_saturation_sfd(d, "relative")
        assert np.allclose(gs_c, 1.54 * d**-2)
        assert np.allclose(gs_d * d**3, gs_r)
        assert np.allclose(gs_r, 3.08)

        eq_r, lbl = equilibrium_sfd(d, "relative", model="minton2019")
        assert "Minton" in lbl
        assert np.allclose(eq_r, 0.0218 * 3.08)

        prod = Production.maker("neukum")
        p_cum = evaluate_production_sfd(prod, d, "cumulative", elapsed_n1=1000.0)
        p_dif = evaluate_production_sfd(prod, d, "differential", elapsed_n1=1000.0)
        p_rel = evaluate_production_sfd(prod, d, "relative", elapsed_n1=1000.0)
        assert np.all(p_cum > 0)
        assert np.all(p_dif > 0)
        assert np.allclose(p_dif * d**3, p_rel)

    def test_empty_diameters_handled_cleanly(self):
        res = compute_sfd(np.array([]), area=1e6, presentation="cumulative", method="step")
        assert res.n_craters == 0
        assert res.x.size == 0


class TestPlottingUtils:
    def test_format_natural_length(self):
        assert format_natural_length(0.5) == "50 cm"
        assert format_natural_length(10.0) == "10 m"
        assert format_natural_length(100.0) == "100 m"
        assert format_natural_length(1000.0) == "1 km"
        assert format_natural_length(2500.0) == "2.5 km"

    def test_sfd_plot_default_and_chaining(self, tmp_path):
        ds = _synthetic_powerlaw_diameters(n=500, d_min=100.0, alpha=2.2)
        area = 3.14e8
        prod = Production.maker("neukum")

        # Default Bell & Robbins step + natural ticks
        p = SFDPlot()
        assert p.y_axis == "cumulative"
        assert p.default_method == "step"
        assert p.units == "auto"

        p.add_observed(diameters_m=ds, area_m2=area)
        p.add_expected(production=prod, elapsed_n1=5000.0)
        p.add_equilibrium("minton2019", inline_label=True)
        p.add_saturation(inline_label=True)
        p.add_completeness(125.0)
        p.finalize(title="Test CSFD")

        out = p.save(tmp_path / "csfd.png")
        assert out.exists() and out.stat().st_size > 1000
        assert p.fig is p.ax.figure
        p.close()

    def test_sfd_plot_rplot_multi_estimator_comparison(self, tmp_path):
        ds = _synthetic_powerlaw_diameters(n=500, d_min=100.0, alpha=2.2)
        area = 3.14e8

        p = SFDPlot(y_axis="rplot", x_axis="diameter", units="auto")
        # Incompatible method rejected immediately
        with pytest.raises(ValueError, match="not compatible"):
            p.add_observed("step", diameters_m=ds, area_m2=area)

        p.add_observed("sash", diameters_m=ds, area_m2=area)
        p.add_observed("binned", diameters_m=ds, area_m2=area, binning="root-2")
        p.add_observed("kde", diameters_m=ds, area_m2=area)
        p.add_equilibrium("minton2019")
        p.finalize()
        out = p.save(tmp_path / "rplot.png")
        assert out.exists()
        assert len(p.layers) == 4
        p.close()

    def test_sfd_plot_on_external_axes_and_radius_units(self):
        ds = _synthetic_powerlaw_diameters(n=200, d_min=100.0, alpha=2.0)
        area = 1e8
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
        p1 = SFDPlot(y_axis="cumulative", x_axis="radius", units="m", ax=ax1)
        p1.add_observed("points", diameters_m=ds, area_m2=area).add_saturation().finalize()
        p2 = SFDPlot(y_axis="differential", x_axis="diameter", units="km", ax=ax2)
        p2.add_observed("binned", diameters_m=ds, area_m2=area).finalize()
        assert p1.fig is fig and p2.fig is fig
        plt.close(fig)

    def test_time_series_plot(self, tmp_path):
        t = np.linspace(0.0, 3.5, 50)
        y = 0.0084 * (1.0 - np.exp(-t))
        tp = TimeSeriesPlot(x_axis="elapsed_time", y_axis="neq1", d_ref_m=125.0)
        tp.add_series(t, y, label="Observed").add_equilibrium(0.0084).add_current_marker(2.0, 0.0072).finalize()
        out = tp.save(tmp_path / "ts.png")
        assert out.exists()
        tp.close()
