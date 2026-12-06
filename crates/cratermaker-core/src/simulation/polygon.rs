//! Spherical region geometry (Caps & Polygons) for regional subsurface deposits,
//! local ENU extraction, crater filtering, and CSFD area computation.

use crate::surface::geodesy::{
    compute_one_distance, lonlat_deg_to_unit_xyz, unit_xyz_to_lonlat_deg,
};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Spherical region specification supporting both Caps and Polygons as well as full/local domains.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RegionShape {
    /// Entire global planetary mesh (`4 * pi * R^2`).
    FullDomain,
    /// Built-in `"local"` region of a `HiResLocal` or `DataSurface` mesh.
    LocalRegion,
    /// Spherical cap centered at `(lon_deg, lat_deg)` with surface arc radius `radius_m` (meters).
    SphericalCap {
        lon_deg: f64,
        lat_deg: f64,
        radius_m: f64,
    },
    /// Closed spherical polygon defined by ordered `(lon_deg, lat_deg)` vertices (`>= 3`).
    SphericalPolygon { vertices_lonlat: Vec<(f64, f64)> },
}

impl RegionShape {
    /// Human-readable short summary of the region.
    pub fn summary_label(&self) -> String {
        match self {
            Self::FullDomain => "Full Domain (Global)".to_string(),
            Self::LocalRegion => "Native Local Region".to_string(),
            Self::SphericalCap {
                lon_deg,
                lat_deg,
                radius_m,
            } => format!(
                "Cap ({lon_deg:.1}°, {lat_deg:.1}°, r={:.1} km)",
                radius_m * 1e-3
            ),
            Self::SphericalPolygon { vertices_lonlat } => {
                format!("Polygon ({} vertices)", vertices_lonlat.len())
            }
        }
    }

    /// Return the approximate center `(lon_deg, lat_deg)` and bounding arc radius `radius_m`
    /// if the shape is localized (`SphericalCap` or `SphericalPolygon`).
    pub fn bounding_cap(&self, body_radius_m: f64) -> Option<(f64, f64, f64)> {
        match self {
            Self::FullDomain | Self::LocalRegion => None,
            Self::SphericalCap {
                lon_deg,
                lat_deg,
                radius_m,
            } => Some((*lon_deg, *lat_deg, *radius_m)),
            Self::SphericalPolygon { vertices_lonlat } => {
                if vertices_lonlat.len() < 3 {
                    return None;
                }
                let center = polygon_unit_centroid(vertices_lonlat)?;
                let (clon, clat) = unit_xyz_to_lonlat_deg(center);
                let clon_r = clon.to_radians();
                let clat_r = clat.to_radians();
                let max_dist = vertices_lonlat
                    .iter()
                    .map(|&(lo, la)| {
                        compute_one_distance(
                            clon_r,
                            clat_r,
                            lo.to_radians(),
                            la.to_radians(),
                            body_radius_m,
                        )
                    })
                    .fold(0.0_f64, f64::max);
                Some((clon, clat, max_dist.max(1.0)))
            }
        }
    }

    /// Test whether `(lon_deg, lat_deg)` lies inside this region (ignoring `LocalRegion` face index membership,
    /// which requires the mesh's `local_faces` list).
    pub fn contains_lonlat(&self, lon_deg: f64, lat_deg: f64, body_radius_m: f64) -> bool {
        match self {
            Self::FullDomain | Self::LocalRegion => true,
            Self::SphericalCap {
                lon_deg: c_lon,
                lat_deg: c_lat,
                radius_m,
            } => {
                let d = compute_one_distance(
                    c_lon.to_radians(),
                    c_lat.to_radians(),
                    lon_deg.to_radians(),
                    lat_deg.to_radians(),
                    body_radius_m,
                );
                d <= *radius_m
            }
            Self::SphericalPolygon { vertices_lonlat } => {
                point_in_spherical_polygon(lon_deg, lat_deg, vertices_lonlat)
            }
        }
    }
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn polygon_unit_centroid(vertices_lonlat: &[(f64, f64)]) -> Option<[f64; 3]> {
    if vertices_lonlat.len() < 3 {
        return None;
    }
    let mut sum = [0.0_f64; 3];
    for &(lon, lat) in vertices_lonlat {
        let p = lonlat_deg_to_unit_xyz(lon, lat);
        sum[0] += p[0];
        sum[1] += p[1];
        sum[2] += p[2];
    }
    let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if norm <= 1e-12 {
        return None;
    }
    Some([sum[0] / norm, sum[1] / norm, sum[2] / norm])
}

/// Pre-projected gnomonic tangent-plane representation of a spherical polygon so batch point-in-polygon
/// queries over millions of faces perform zero heap allocations or repeated centroid/basis calculations.
struct ProjectedSphericalPolygon {
    center: [f64; 3],
    e1: [f64; 3],
    e2: [f64; 3],
    proj_verts: Vec<(f64, f64)>,
}

impl ProjectedSphericalPolygon {
    fn new(vertices_lonlat: &[(f64, f64)]) -> Option<Self> {
        let center = polygon_unit_centroid(vertices_lonlat)?;
        let ref_axis = if center[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let raw_e1 = cross3(ref_axis, center);
        let n1 = dot3(raw_e1, raw_e1).sqrt();
        if n1 <= 1e-15 {
            return None;
        }
        let e1 = [raw_e1[0] / n1, raw_e1[1] / n1, raw_e1[2] / n1];
        let e2 = cross3(center, e1);

        let mut proj_verts = Vec::with_capacity(vertices_lonlat.len());
        for &(vlon, vlat) in vertices_lonlat {
            let v = lonlat_deg_to_unit_xyz(vlon, vlat);
            let cv = dot3(center, v);
            if cv <= 1e-9 {
                return None;
            }
            proj_verts.push((dot3(v, e1) / cv, dot3(v, e2) / cv));
        }

        Some(Self {
            center,
            e1,
            e2,
            proj_verts,
        })
    }

    #[inline]
    fn contains_lonlat(&self, lon_deg: f64, lat_deg: f64) -> bool {
        let p = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
        let cp = dot3(self.center, p);
        if cp <= 1e-9 {
            return false;
        }
        let px = dot3(p, self.e1) / cp;
        let py = dot3(p, self.e2) / cp;

        let mut inside = false;
        let n = self.proj_verts.len();
        let mut j = n - 1;
        for i in 0..n {
            let (xi, yi) = self.proj_verts[i];
            let (xj, yj) = self.proj_verts[j];
            let intersects =
                ((yi > py) != (yj > py)) && (px < (xj - xi) * (py - yi) / (yj - yi) + xi);
            if intersects {
                inside = !inside;
            }
            j = i;
        }
        inside
    }
}

/// Point-in-spherical-polygon test using gnomonic projection onto the tangent plane at the
/// polygon's normalized 3D centroid. Because great circles map to exact straight line segments
/// under gnomonic projection, this test is exact for any spherical polygon contained within a
/// hemisphere and is completely immune to antimeridian (`±180°`) and polar singularities.
pub fn point_in_spherical_polygon(
    lon_deg: f64,
    lat_deg: f64,
    vertices_lonlat: &[(f64, f64)],
) -> bool {
    ProjectedSphericalPolygon::new(vertices_lonlat)
        .is_some_and(|poly| poly.contains_lonlat(lon_deg, lat_deg))
}

/// Exact area of a spherical cap (`m^2`) with surface arc radius `radius_m` on a sphere of `body_radius_m`.
#[inline]
pub fn spherical_cap_area_m2(radius_m: f64, body_radius_m: f64) -> f64 {
    if radius_m <= 0.0 || body_radius_m <= 0.0 {
        return 0.0;
    }
    let theta = (radius_m / body_radius_m).clamp(0.0, PI);
    2.0 * PI * body_radius_m * body_radius_m * (1.0 - theta.cos())
}

/// Signed spherical triangle area on the unit sphere (Van Oosterom & Strackee 1983).
#[inline]
fn signed_spherical_triangle_area_sr(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let triple = dot3(a, cross3(b, c));
    let denom = 1.0 + dot3(a, b) + dot3(b, c) + dot3(c, a);
    2.0 * triple.atan2(denom)
}

/// Area (`m^2`) of a closed spherical polygon on a sphere of `body_radius_m`.
pub fn spherical_polygon_area_m2(vertices_lonlat: &[(f64, f64)], body_radius_m: f64) -> f64 {
    if vertices_lonlat.len() < 3 || body_radius_m <= 0.0 {
        return 0.0;
    }
    let Some(c) = polygon_unit_centroid(vertices_lonlat) else {
        return 0.0;
    };
    let pts: Vec<[f64; 3]> = vertices_lonlat
        .iter()
        .map(|&(lo, la)| lonlat_deg_to_unit_xyz(lo, la))
        .collect();
    let mut sum_sr = 0.0_f64;
    for i in 0..pts.len() {
        let next = (i + 1) % pts.len();
        sum_sr += signed_spherical_triangle_area_sr(c, pts[i], pts[next]);
    }
    sum_sr.abs() * body_radius_m * body_radius_m
}

/// Select global mesh face indices belonging to `shape`, returning `(selected_faces, area_m2)`.
pub fn select_faces_and_area(
    shape: &RegionShape,
    face_lon: &[f64],
    face_lat: &[f64],
    face_area_m2: &[f64],
    local_faces: Option<&[i64]>,
    body_radius_m: f64,
) -> (Vec<usize>, f64) {
    let n_face = face_lon.len().min(face_lat.len()).min(face_area_m2.len());
    match shape {
        RegionShape::FullDomain => {
            let faces: Vec<usize> = (0..n_face).collect();
            let area = 4.0 * PI * body_radius_m * body_radius_m;
            (faces, area)
        }
        RegionShape::LocalRegion => {
            if let Some(lf) = local_faces {
                let faces: Vec<usize> = lf
                    .iter()
                    .filter_map(|&idx| {
                        (idx >= 0 && (idx as usize) < n_face).then_some(idx as usize)
                    })
                    .collect();
                let area: f64 = faces.iter().map(|&f| face_area_m2[f]).sum();
                (faces, area)
            } else {
                let faces: Vec<usize> = (0..n_face).collect();
                let area = 4.0 * PI * body_radius_m * body_radius_m;
                (faces, area)
            }
        }
        RegionShape::SphericalCap {
            lon_deg,
            lat_deg,
            radius_m,
        } => {
            let lon0 = lon_deg.to_radians();
            let lat0 = lat_deg.to_radians();
            let r_cap = *radius_m;
            let faces: Vec<usize> = (0..n_face)
                .into_par_iter()
                .with_min_len(512)
                .filter(|&f| {
                    compute_one_distance(
                        lon0,
                        lat0,
                        face_lon[f].to_radians(),
                        face_lat[f].to_radians(),
                        body_radius_m,
                    ) <= r_cap
                })
                .collect();
            let geom_area = spherical_cap_area_m2(r_cap, body_radius_m);
            let mesh_area: f64 = faces.iter().map(|&f| face_area_m2[f]).sum();
            (
                faces,
                if geom_area > 0.0 {
                    geom_area
                } else {
                    mesh_area
                },
            )
        }
        RegionShape::SphericalPolygon { vertices_lonlat } => {
            let faces: Vec<usize> =
                if let Some(poly) = ProjectedSphericalPolygon::new(vertices_lonlat) {
                    (0..n_face)
                        .into_par_iter()
                        .with_min_len(512)
                        .filter(|&f| poly.contains_lonlat(face_lon[f], face_lat[f]))
                        .collect()
                } else {
                    Vec::new()
                };
            let geom_area = spherical_polygon_area_m2(vertices_lonlat, body_radius_m);
            let mesh_area: f64 = faces.iter().map(|&f| face_area_m2[f]).sum();
            (
                faces,
                if geom_area > 0.0 {
                    geom_area
                } else {
                    mesh_area
                },
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spherical_polygon_handles_dateline_and_poles() {
        // Polygon straddling the antimeridian (±180°)
        let poly = vec![(175.0, -5.0), (-175.0, -5.0), (-175.0, 5.0), (175.0, 5.0)];
        assert!(point_in_spherical_polygon(179.5, 0.0, &poly));
        assert!(point_in_spherical_polygon(-179.5, 0.0, &poly));
        assert!(!point_in_spherical_polygon(0.0, 0.0, &poly));

        // Polygon enclosing the North Pole
        let polar = vec![(0.0, 80.0), (90.0, 80.0), (180.0, 80.0), (-90.0, 80.0)];
        assert!(point_in_spherical_polygon(45.0, 89.5, &polar));
        assert!(!point_in_spherical_polygon(45.0, 70.0, &polar));

        let area = spherical_polygon_area_m2(&poly, 1737.53e3);
        assert!(area > 5.0e10 && area < 2.0e11, "area={area}");

        let lons = vec![179.5, -179.5, 0.0];
        let lats = vec![0.0, 0.0, 0.0];
        let areas = vec![10.0, 10.0, 10.0];
        let (sel, sel_area) = select_faces_and_area(
            &RegionShape::SphericalPolygon {
                vertices_lonlat: poly,
            },
            &lons,
            &lats,
            &areas,
            None,
            1737.53e3,
        );
        assert_eq!(sel, vec![0, 1]);
        assert!((sel_area - area).abs() < 1e-6);
    }
}
