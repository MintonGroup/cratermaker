# cratermaker-gui

The prebuilt `cratermaker-gui` desktop workbench for [Cratermaker](https://github.com/MintonGroup/cratermaker): a native 3D
tool for setting up, running and inspecting Cratermaker simulations.

Install it together with the matching Cratermaker version:

```console
pip install "cratermaker[gui]"
```

Then start it with `cratermaker gui` or `cratermaker-gui`. Run `cratermaker-gui --help` for its options.

The executable is self-contained: GDAL, PROJ and their dependencies are built into it, and the data files they need ship
inside this package. It does not use, and is not affected by, any other GDAL installed on the system.

See the [Cratermaker documentation](https://cratermaker.readthedocs.io/) for details.
