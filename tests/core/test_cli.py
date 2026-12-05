"""Unit tests for the unified ``cratermaker`` command-line interface."""

from __future__ import annotations

import pytest

from cratermaker import Simulation
from cratermaker.cli import main as cli_main


def test_cli_info_and_plot(tmp_path, capsys):
    simdir = tmp_path / "cli_sim"
    sim = Simulation(
        sim_dir=simdir,
        grid_level=4,
        overwrite=True,
        save_actions=[],
        quiet=True,
        seed=7,
    )
    sim.emplace(diameter=200e3, location=(10.0, -5.0))
    sim.save()

    rc = cli_main(["info", str(simdir)])
    assert rc == 0
    out = capsys.readouterr().out
    assert "Zarr v3" in out
    assert "Parquet" in out

    out_png = tmp_path / "cli_plot.png"
    rc_plot = cli_main(["plot", str(simdir), "--no-show", "-o", str(out_png)])
    assert rc_plot == 0
    assert out_png.exists() and out_png.stat().st_size > 1000

    # Missing directory returns exit code 1
    rc_missing = cli_main(["info", str(tmp_path / "does_not_exist")])
    assert rc_missing == 1

    # --version exits cleanly with code 0
    with pytest.raises(SystemExit) as exc:
        cli_main(["--version"])
    assert exc.value.code == 0
