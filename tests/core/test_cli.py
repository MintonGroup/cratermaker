"""Unit tests for the `cratermaker` command-line interface."""

import contextlib
import io
import tempfile
import unittest
from pathlib import Path

import cratermaker as cm
from cratermaker.cli import main


class TestCLI(unittest.TestCase):
    def test_info_command_on_saved_simulation(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cm.Simulation(sim_dir=simdir, grid_level=3, morphology="basicmoon", seed=1)
            sim.emplace(diameter=300e3, location=(0.0, 0.0))
            sim.save()

            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                rc = main(["info", simdir])
            self.assertEqual(rc, 0)
            out = buf.getvalue()
            self.assertIn("Moon", out)

    def test_info_command_missing_directory_returns_nonzero(self):
        missing = str(Path(tempfile.gettempdir()) / "cratermaker_definitely_does_not_exist_12345")
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            rc = main(["info", missing])
        self.assertNotEqual(rc, 0)

    def test_help_exits_cleanly(self):
        buf = io.StringIO()
        with self.assertRaises(SystemExit) as ctx, contextlib.redirect_stdout(buf):
            main(["--help"])
        self.assertEqual(ctx.exception.code, 0)
        out = buf.getvalue()
        for subcmd in ("info", "plot", "show3d", "migrate"):
            self.assertIn(subcmd, out)


if __name__ == "__main__":
    unittest.main()
