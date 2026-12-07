"""Hatch build hook: tag the wheel for the one platform its executable was built for.

The wheel holds no Python extension modules, so it works with every Python 3 version (``py3-none``), but the
executable inside it is platform specific. build_gui_wheel.py passes the platform tag in
``CRATERMAKER_GUI_WHEEL_PLATFORM`` (``linux_x86_64``, ``macosx_14_0_arm64``, ``win_amd64``, ...). On Linux the
wheel is then retagged ``manylinux_2_28_*`` by auditwheel, which checks that the executable qualifies.
"""

from __future__ import annotations

import os

from hatchling.builders.hooks.plugin.interface import BuildHookInterface


class CustomBuildHook(BuildHookInterface):
    def initialize(self, version: str, build_data: dict) -> None:
        if self.target_name != "wheel":
            return
        platform_tag = os.environ.get("CRATERMAKER_GUI_WHEEL_PLATFORM")
        if not platform_tag:
            raise RuntimeError(
                "CRATERMAKER_GUI_WHEEL_PLATFORM is not set. Build this wheel with packaging/gui_wheel/build_gui_wheel.py."
            )
        build_data["pure_python"] = False
        build_data["tag"] = f"py3-none-{platform_tag}"
