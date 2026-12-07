"""The prebuilt ``cratermaker-gui`` executable, packaged for installation with pip.

The executable and the data it needs live inside this package::

    cratermaker_gui/bin/cratermaker-gui[.exe]
    cratermaker_gui/share/gdal/                 GDAL data files
    cratermaker_gui/share/cratermaker/          hfield_model.nc
    cratermaker_gui/share/certs/cacert.pem      CA certificates for HTTPS (Linux and macOS)

The executable finds ``share/`` next to its own ``bin/`` folder, so it works the same however it is started.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

from ._version import __version__

__all__ = ["__version__", "executable", "main"]


def executable() -> Path:
    """Return the path of the bundled ``cratermaker-gui`` executable."""
    name = "cratermaker-gui.exe" if sys.platform == "win32" else "cratermaker-gui"
    return Path(__file__).resolve().parent / "bin" / name


def main() -> int:
    """Run the bundled executable with this process's command-line arguments (the ``cratermaker-gui`` command)."""
    exe = executable()
    args = [str(exe), *sys.argv[1:]]
    if sys.platform == "win32":
        # The release executable is a windowed (not console) program: it only gets stdout/stderr when they are passed
        # to it, which --help, --version and --self-test need.
        try:
            handles = {"stdout": sys.stdout.fileno(), "stderr": sys.stderr.fileno()}
        except (AttributeError, OSError, ValueError):
            handles = {}
        return subprocess.run(args, check=False, **handles).returncode  # noqa: S603
    # Replace this Python process, so signals, exit status and the terminal behave exactly as if the executable
    # had been started directly.
    os.execv(exe, args)  # noqa: S606
    return 1  # pragma: no cover  (execv does not return)
