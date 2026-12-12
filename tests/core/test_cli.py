"""Unit tests for the unified ``cratermaker`` command-line interface."""

from __future__ import annotations

import shutil
import sys
from unittest.mock import patch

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
    assert f"Mesh       : {sim.surface.n_face:,} faces, {sim.surface.n_node:,} nodes" in out
    assert "Superdomain" not in out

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


def test_cli_info_hireslocal_mesh_counts(tmp_path, capsys):
    simdir = tmp_path / "hireslocal_sim"
    sim = Simulation(
        surface="hireslocal",
        sim_dir=simdir,
        resolution=10e3,
        local_radius=250e3,
        overwrite=True,
        save_actions=[],
        quiet=True,
        seed=7,
    )
    surface = sim.surface
    n_local_face = surface.local.n_face
    n_local_node = surface.local.n_node

    rc = cli_main(["info", str(simdir)])
    assert rc == 0
    out = capsys.readouterr().out
    assert f"Mesh       : {surface.n_face:,} faces, {surface.n_node:,} nodes" in out
    assert f"Local      : {n_local_face:,} faces, {n_local_node:,} nodes" in out
    assert f"Superdomain: {surface.n_face - n_local_face:,} faces, {surface.n_node - n_local_node:,} nodes" in out


def test_cli_info_datasurface_dem_files(tmp_path, capsys):
    # The DEM file lists come from the configuration file alone, so no DEM needs to be read to report them
    import yaml

    simdir = tmp_path / "datasurface_sim"
    simdir.mkdir()
    local_dems = ["https://example.com/local_a.xml", "https://example.com/local_b.xml"]
    superdomain_dem = "https://example.com/superdomain.xml"
    cfg = {
        "target": "Moon",
        "surface": "datasurface",
        "surface_config": {
            "local_radius": 20000.0,
            "dem_file_list": local_dems,
            "superdomain_dem_file": superdomain_dem,
        },
    }
    (simdir / "cratermaker.yaml").write_text(yaml.safe_dump(cfg), encoding="utf-8")

    rc = cli_main(["info", str(simdir)])
    assert rc == 0
    out = capsys.readouterr().out
    assert "Local DEM  : 2 file(s)" in out
    for dem in [*local_dems, superdomain_dem]:
        assert f"    {dem}\n" in out
    assert "Superdomain DEM:" in out
    # The file lists are reported on their own lines, not repeated in the surface configuration
    surface_line = next(line for line in out.splitlines() if line.startswith("  Surface    :"))
    assert "dem_file" not in surface_line


def test_cli_migrate_on_temporary_directory(tmp_path, capsys):
    simdir = tmp_path / "legacy_sim"
    sim = Simulation(
        sim_dir=simdir,
        grid_level=4,
        morphology="basicmoon",
        overwrite=True,
        save_actions=[],
        save_observed=True,
        save_emplaced=True,
        quiet=True,
        seed=123,
    )
    sim.run(age=4100.0, n_intervals=2)

    # Export legacy NetCDF surface and counting interval files, then remove Zarr/Parquet stores
    from cratermaker.utils.general_utils import default_netcdf_engine

    nc_engine = default_netcdf_engine()
    data_dir = sim.data_dir
    uxds = sim.surface.read_saved_output(interval=-1)
    iv_last = int(uxds.interval.values[-1]) if "interval" in uxds.coords and uxds.interval.ndim > 0 else int(sim.interval)
    uxds.to_netcdf(data_dir / f"surface{iv_last:06d}.nc", engine=nc_engine)
    obs_ds, emp_ds = sim.counting.read_saved_output(interval=-1)
    assert obs_ds is not None and emp_ds is not None
    obs_ds.to_netcdf(data_dir / f"observed_craters{iv_last:06d}.nc", engine=nc_engine)
    emp_ds.to_netcdf(data_dir / f"emplaced_craters{iv_last:06d}.nc", engine=nc_engine)

    shutil.rmtree(sim.surface.zarr_store_path)
    shutil.rmtree(sim.counting.parquet_store_path)
    assert not sim.surface.zarr_store_path.exists()
    assert not sim.counting.parquet_store_path.exists()

    rc_mig = cli_main(["migrate", str(simdir), "--verify", "all", "--remove-legacy", "--quiet"])
    assert rc_mig == 0
    out = capsys.readouterr().out
    assert "[OK surface]" in out
    assert "[OK counting]" in out
    assert sim.surface.zarr_store_path.exists()
    assert sim.counting.parquet_store_path.exists()
    assert not (data_dir / f"surface{iv_last:06d}.nc").exists()
    assert not (data_dir / f"observed_craters{iv_last:06d}.nc").exists()


def test_cli_gui_help_forwarding_and_missing_binary(tmp_path, capsys):
    # `cratermaker gui --help` prints subcommand help and exits with code 0
    with pytest.raises(SystemExit) as exc:
        cli_main(["gui", "--help"])
    assert exc.value.code == 0
    help_out = capsys.readouterr().out
    assert "cratermaker-gui" in help_out

    # Missing binary prints clear Cargo build instructions and returns non-zero
    with patch("cratermaker.cli._find_gui_binary", return_value=None):
        rc_missing = cli_main(["gui", "--open", str(tmp_path)])
    assert rc_missing != 0
    err_out = capsys.readouterr().err
    assert "cargo run --release -p cratermaker-gui" in err_out
    assert 'pip install "cratermaker[gui]"' in err_out

    # Present binary under `<repo_root>/target/release/cratermaker-gui` launches and forwards extra flags
    if sys.platform != "win32":
        release_dir = tmp_path / "repo" / "target" / "release"
        release_dir.mkdir(parents=True)
        fake_bin = release_dir / "cratermaker-gui"
        args_log = tmp_path / "forwarded_args.txt"
        fake_bin.write_text(f"#!/bin/sh\nprintf '%s\\n' \"$@\" > '{args_log}'\nexit 0\n")
        fake_bin.chmod(0o755)
        # `None` in sys.modules makes `import cratermaker_gui` fail even where the GUI wheel is installed
        with patch("cratermaker.cli.shutil.which", return_value=None), patch.dict(sys.modules, {"cratermaker_gui": None}):
            from cratermaker.cli import _find_gui_binary

            found = _find_gui_binary(repo_root=tmp_path / "repo")
            assert found == fake_bin
        with patch("cratermaker.cli._find_gui_binary", return_value=fake_bin):
            rc_ok = cli_main(["gui", "--open", str(tmp_path), "--mode", "local"])
        assert rc_ok == 0
        assert args_log.read_text().splitlines() == ["--open", str(tmp_path), "--mode", "local"]


def test_cli_gui_prefers_installed_gui_wheel(tmp_path):
    """The executable from an installed `cratermaker-gui` wheel wins over PATH and a source checkout's target/."""
    import types

    from cratermaker.cli import _find_gui_binary

    bundled = tmp_path / "cratermaker_gui" / "bin" / "cratermaker-gui"
    bundled.parent.mkdir(parents=True)
    bundled.write_text("")
    fake_module = types.ModuleType("cratermaker_gui")
    fake_module.executable = lambda: bundled
    with (
        patch.dict(sys.modules, {"cratermaker_gui": fake_module}),
        patch("cratermaker.cli.shutil.which", return_value=str(tmp_path / "elsewhere" / "cratermaker-gui")),
    ):
        assert _find_gui_binary(repo_root=tmp_path / "repo") == bundled

    # A package whose executable is missing (e.g. a broken install) falls through to the other locations
    bundled.unlink()
    with (
        patch.dict(sys.modules, {"cratermaker_gui": fake_module}),
        patch("cratermaker.cli.shutil.which", return_value=None),
    ):
        assert _find_gui_binary(repo_root=tmp_path / "repo") is None


def test_cli_without_command_launches_gui(tmp_path, capsys):
    """A bare `cratermaker` is `cratermaker gui`; without the GUI it explains how to install it."""
    with patch("cratermaker.cli._find_gui_binary", return_value=None):
        rc = cli_main([])
    assert rc != 0
    err_out = capsys.readouterr().err
    assert 'pip install "cratermaker[gui]"' in err_out
    assert "cratermaker --help" in err_out

    if sys.platform != "win32":
        args_log = tmp_path / "forwarded_args.txt"
        fake_bin = tmp_path / "cratermaker-gui"
        fake_bin.write_text(f"#!/bin/sh\nprintf 'called %s\\n' \"$#\" > '{args_log}'\nexit 0\n")
        fake_bin.chmod(0o755)
        with patch("cratermaker.cli._find_gui_binary", return_value=fake_bin):
            assert cli_main([]) == 0
        assert args_log.read_text().splitlines() == ["called 0"]
