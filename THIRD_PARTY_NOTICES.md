# Third-Party Notices and Attributions

Cratermaker is distributed under the GNU General Public License v3.0 or later
(see `LICENSE` / `COPYING`). Portions of Cratermaker interact with, follow
conventions from, or adapt published mathematical algorithms associated with the
following open-source projects and public-domain works:

---

## 1. UXarray and UGRID Conventions

Cratermaker's unstructured mesh representation and NetCDF/Zarr variable naming
conventions (`face_x`, `face_y`, `face_z`, `node_x`, `node_y`, `node_z`,
`face_node_connectivity`, `edge_node_connectivity`, `face_face_connectivity`,
etc.) follow the UGRID Conventions and interoperate with UXarray.

- **UXarray**: Copyright (c) 2022–present, University Corporation for
  Atmospheric Research (UCAR) and UXarray developers. Licensed under the
  Apache License, Version 2.0 (`https://www.apache.org/licenses/LICENSE-2.0`),
  which is compatible with GPLv3+.
- **UGRID Conventions**: Jagers, B. et al., *UGRID Conventions*
  (`https://ugrid-conventions.github.io/ugrid-conventions/`), CC-BY.

---

## 2. SciPy Numerical Conventions

Certain API parameter defaults and numerical tolerances (such as default
tolerances `xtol = 2e-12`, `rtol = 4 * f64::EPSILON`, `maxiter = 100` in
bracketed root-finding) follow conventions established by SciPy. Cratermaker's
Rust implementations are written from primary mathematical literature and
public-domain references (Brent 1973; NIST DLMF §8.7 & §8.9; Abramowitz &
Stegun 1964, NBS Applied Mathematics Series 55, §26.2.23, U.S. Government work
in the public domain).

- **SciPy**: Copyright (c) 2001–2002 Enthought, Inc.; 2003–present SciPy
  Developers. Licensed under the BSD 3-Clause License:

  Redistribution and use in source and binary forms, with or without
  modification, are permitted provided that the following conditions are met:
  1. Redistributions of source code must retain the above copyright notice, this
     list of conditions and the following disclaimer.
  2. Redistributions in binary form must reproduce the above copyright notice,
     this list of conditions and the following disclaimer in the documentation
     and/or other materials provided with the distribution.
  3. Neither the name of Enthought nor the names of the SciPy Developers may be
     used to endorse or promote products derived from this software without
     specific prior written permission.

  THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
  AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
  IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
  DISCLAIMED.

---

## 3. Adaptive Exact Geometric Predicates

Spherical convex hull and Delaunay triangulation in `cratermaker-core`
use the GeoRust `robust` crate (`MIT OR Apache-2.0`), which adapts Jonathan
Richard Shewchuk's adaptive precision floating-point geometric predicates:

- Shewchuk, J. R. (1997), "Adaptive Precision Floating-Point Arithmetic and Fast
  Robust Geometric Predicates," *Discrete & Computational Geometry* 18(3),
  305–363 (placed in the public domain by the author).

---

## 4. NumPy Numerical Conventions

Certain array-grid helper conventions (such as endpoint-inclusive `linspace` and
`geomspace` spacing and histogram binning semantics) follow conventions
established by NumPy for interoperability with scientific array workflows.

- **NumPy**: Copyright (c) 2005–present, NumPy Developers. Licensed under the
  BSD 3-Clause License (`https://numpy.org/doc/stable/license.html`), which is
  compatible with GPLv3+.

---

## 5. Cratered Terrain Evolution Model (CTEM)

Cratermaker's scientific modeling of impact crater emplacement, topographic
diffusive degradation, ejecta blanket superposition, and regolith evolution
builds upon the heritage of the Cratered Terrain Evolution Model (CTEM):

- **CTEM**: Developed by James E. Richardson, David A. Minton, and
  collaborators (Richardson 2009; Minton et al. 2015, 2019). Distributed under
  the GNU General Public License v3.0 or later (GPLv3+).

---

## 6. Swiftest and NASA/JPL HORIZONS

Target-body catalogue conventions and planetary physical/ephemeris reference
parameters follow Swiftest and NASA/JPL Solar System Dynamics data:

- **Swiftest**: Copyright (c) David A. Minton and Swiftest contributors
  (`https://github.com/MintonGroup/swiftest`). Licensed under the GNU General
  Public License v3.0 or later (GPLv3+).
- **NASA/JPL HORIZONS & Solar System Dynamics**: Planetary and satellite
  radii, masses, surface gravities, and ephemeris reference values published by
  the Jet Propulsion Laboratory, California Institute of Technology, under
  contract with NASA (U.S. Government public-domain data).

---

## 7. Craterstats and OpenCraterTools (`.scc` Specification)

Spatial Crater Count (`.scc`) file import/export and buffered/Poisson crater
size-frequency distribution (SFD) uncertainty conventions interoperate with
Craterstats and OpenCraterTools:

- **Craterstats**: Copyright (c) Greg G. Michael (`https://github.com/ggmichael/craterstats`;
  Michael & Neukum 2010; Michael 2013). Licensed under the BSD 3-Clause License.
- **OpenCraterTools**: Riedel, C. et al. (2018), `.scc` geometry and buffered
  crater counting conventions, compatible under BSD 3-Clause / open format
  specifications.

---

## 8. GDAL (Geospatial Data Abstraction Library)

When built with the optional `gdal` Cargo feature, `cratermaker-core` links
against GDAL via the `gdal` Rust bindings for geospatial raster and vector I/O:

- **GDAL**: Copyright (c) 1998–present, Frank Warmerdam, Even Rouault, and
  GDAL/OGR contributors (`https://gdal.org`). Licensed under the MIT/X License,
  which is compatible with GPLv3+.
