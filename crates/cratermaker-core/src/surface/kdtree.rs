//! 3D unit-sphere KD-tree for exact nearest-neighbor and spherical-cap radius queries.

use rayon::prelude::*;

const LEAF_SIZE: usize = 16;

#[derive(Clone, Copy)]
struct PointItem {
    xyz: [f64; 3],
    idx: u32,
}

enum KdNode {
    Leaf {
        start: usize,
        end: usize,
    },
    Internal {
        axis: u8,
        split: f64,
        left: usize,
        right: usize,
    },
}

/// Fast 3D unit-sphere KD-tree for nearest-neighbor and spherical-cap radius queries.
///
/// Chord distance `2 * sin(theta / 2)` on the unit sphere is strictly monotonic in great-circle
/// angular distance `theta`, so exact 3D Euclidean nearest-neighbor and radius queries return
/// exact geodesic results with zero trig per candidate point.
pub struct SphericalKDTree {
    points: Vec<PointItem>,
    nodes: Vec<KdNode>,
}

pub use crate::surface::geodesy::lonlat_deg_to_unit_xyz;

#[inline]
fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    dx * dx + dy * dy + dz * dz
}

impl SphericalKDTree {
    /// Build a KD-tree directly from unit-sphere Cartesian vectors `[x, y, z]`.
    pub fn from_unit_dirs(unit_dirs: &[[f64; 3]]) -> Self {
        let n = unit_dirs.len();
        let mut points: Vec<PointItem> = unit_dirs
            .iter()
            .enumerate()
            .map(|(i, &p)| {
                let norm = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                let xyz = if norm > 0.0 && norm.is_finite() {
                    let inv = 1.0 / norm;
                    [p[0] * inv, p[1] * inv, p[2] * inv]
                } else {
                    [0.0, 0.0, 0.0]
                };
                PointItem { xyz, idx: i as u32 }
            })
            .collect();
        let mut nodes = Vec::with_capacity((n / LEAF_SIZE) * 2 + 1);
        if n > 0 {
            Self::build_node(&mut points, &mut nodes, 0, n);
        }
        Self { points, nodes }
    }

    /// Build a KD-tree from 3D Cartesian coordinates normalized radially onto the unit sphere.
    pub fn from_xyz(x: &[f64], y: &[f64], z: &[f64], _radius: f64) -> Self {
        let n = x.len().min(y.len()).min(z.len());
        let mut points: Vec<PointItem> = (0..n)
            .map(|i| {
                let (px, py, pz) = (x[i], y[i], z[i]);
                let norm = (px * px + py * py + pz * pz).sqrt();
                let xyz = if norm > 0.0 && norm.is_finite() {
                    let inv = 1.0 / norm;
                    [px * inv, py * inv, pz * inv]
                } else {
                    [0.0, 0.0, 0.0]
                };
                PointItem { xyz, idx: i as u32 }
            })
            .collect();
        let mut nodes = Vec::with_capacity((n / LEAF_SIZE) * 2 + 1);
        if n > 0 {
            Self::build_node(&mut points, &mut nodes, 0, n);
        }
        Self { points, nodes }
    }

    fn build_node(
        points: &mut [PointItem],
        nodes: &mut Vec<KdNode>,
        start: usize,
        end: usize,
    ) -> usize {
        let node_idx = nodes.len();
        if end - start <= LEAF_SIZE {
            nodes.push(KdNode::Leaf { start, end });
            return node_idx;
        }

        // Choose axis with maximum spread
        let mut min_v = [f64::INFINITY; 3];
        let mut max_v = [f64::NEG_INFINITY; 3];
        for p in &points[start..end] {
            for a in 0..3 {
                if p.xyz[a] < min_v[a] {
                    min_v[a] = p.xyz[a];
                }
                if p.xyz[a] > max_v[a] {
                    max_v[a] = p.xyz[a];
                }
            }
        }
        let s0 = max_v[0] - min_v[0];
        let s1 = max_v[1] - min_v[1];
        let s2 = max_v[2] - min_v[2];
        let axis: usize = if s0 >= s1 && s0 >= s2 {
            0
        } else if s1 >= s2 {
            1
        } else {
            2
        };

        let mid = start + (end - start) / 2;
        points[start..end]
            .select_nth_unstable_by(mid - start, |a, b| a.xyz[axis].total_cmp(&b.xyz[axis]));
        let split = points[mid].xyz[axis];

        // Reserve placeholder slot so parent index stays `node_idx`
        nodes.push(KdNode::Leaf { start: 0, end: 0 });
        let left = Self::build_node(points, nodes, start, mid);
        let right = Self::build_node(points, nodes, mid, end);
        nodes[node_idx] = KdNode::Internal {
            axis: axis as u8,
            split,
            left,
            right,
        };
        node_idx
    }

    /// Return the index of the nearest point to `(lon_deg, lat_deg)`, or `None` if empty.
    #[inline]
    pub fn query_nearest_index(&self, lon_deg: f64, lat_deg: f64) -> Option<usize> {
        let idx = self.query_nearest(lon_deg, lat_deg);
        (idx >= 0).then_some(idx as usize)
    }

    /// Return the index of the nearest point to `(lon_deg, lat_deg)`.
    #[inline]
    pub fn query_nearest(&self, lon_deg: f64, lat_deg: f64) -> i64 {
        if self.nodes.is_empty() {
            return -1;
        }
        let q = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
        let mut best_d2 = f64::INFINITY;
        let mut best_idx = 0u32;
        self.nearest_rec(0, q, &mut best_d2, &mut best_idx);
        best_idx as i64
    }

    fn nearest_rec(&self, node_idx: usize, q: [f64; 3], best_d2: &mut f64, best_idx: &mut u32) {
        match self.nodes[node_idx] {
            KdNode::Leaf { start, end } => {
                for p in &self.points[start..end] {
                    let d2 = dist2(q, p.xyz);
                    if d2 < *best_d2 {
                        *best_d2 = d2;
                        *best_idx = p.idx;
                    }
                }
            }
            KdNode::Internal {
                axis,
                split,
                left,
                right,
            } => {
                let diff = q[axis as usize] - split;
                let (near, far) = if diff <= 0.0 {
                    (left, right)
                } else {
                    (right, left)
                };
                self.nearest_rec(near, q, best_d2, best_idx);
                if diff * diff <= *best_d2 {
                    self.nearest_rec(far, q, best_d2, best_idx);
                }
            }
        }
    }

    /// Return indices of all points within geodesic angle `angle_rad` of `(lon_deg, lat_deg)`.
    pub fn query_radius(&self, lon_deg: f64, lat_deg: f64, angle_rad: f64) -> Vec<i64> {
        if self.nodes.is_empty() || angle_rad < 0.0 {
            return Vec::new();
        }
        let q = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
        let chord = 2.0 * (0.5 * angle_rad.min(std::f64::consts::PI)).sin();
        let r2 = chord * chord;
        let mut out = Vec::new();
        self.radius_rec(0, q, r2, &mut out);
        out
    }

    fn radius_rec(&self, node_idx: usize, q: [f64; 3], r2: f64, out: &mut Vec<i64>) {
        match self.nodes[node_idx] {
            KdNode::Leaf { start, end } => {
                for p in &self.points[start..end] {
                    if dist2(q, p.xyz) <= r2 {
                        out.push(p.idx as i64);
                    }
                }
            }
            KdNode::Internal {
                axis,
                split,
                left,
                right,
            } => {
                let diff = q[axis as usize] - split;
                if diff <= 0.0 {
                    self.radius_rec(left, q, r2, out);
                    if diff * diff <= r2 {
                        self.radius_rec(right, q, r2, out);
                    }
                } else {
                    self.radius_rec(right, q, r2, out);
                    if diff * diff <= r2 {
                        self.radius_rec(left, q, r2, out);
                    }
                }
            }
        }
    }

    /// Parallel nearest-neighbor query for many `(lon_deg, lat_deg)` points.
    pub fn query_nearest_many(&self, lons_deg: &[f64], lats_deg: &[f64]) -> Vec<i64> {
        debug_assert_eq!(lons_deg.len(), lats_deg.len());
        let n = lons_deg.len().min(lats_deg.len());
        if n < 1024 {
            lons_deg[..n]
                .iter()
                .zip(lats_deg[..n].iter())
                .map(|(&lo, &la)| self.query_nearest(lo, la))
                .collect()
        } else {
            lons_deg[..n]
                .par_iter()
                .zip(lats_deg[..n].par_iter())
                .map(|(&lo, &la)| self.query_nearest(lo, la))
                .collect()
        }
    }

    /// Query spherical-cap point indices for a batch of `(lon_deg, lat_deg, angle_rad)` requests,
    /// parallelizing across Rayon workers when `queries.len() >= 32`.
    pub fn query_radii_batch(&self, queries: &[(f64, f64, f64)]) -> Vec<Vec<i64>> {
        if queries.len() < 32 {
            queries
                .iter()
                .map(|&(lo, la, ang)| self.query_radius(lo, la, ang))
                .collect()
        } else {
            queries
                .par_iter()
                .map(|&(lo, la, ang)| self.query_radius(lo, la, ang))
                .collect()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::meshgen::build_icosphere_voronoi;

    #[test]
    fn test_kdtree_nearest_and_radius_exact() {
        let mesh = build_icosphere_voronoi(2, -1);
        let xs: Vec<f64> = mesh
            .node_lon
            .iter()
            .zip(mesh.node_lat.iter())
            .map(|(&lo, &la)| la.to_radians().cos() * lo.to_radians().cos())
            .collect();
        let ys: Vec<f64> = mesh
            .node_lon
            .iter()
            .zip(mesh.node_lat.iter())
            .map(|(&lo, &la)| la.to_radians().cos() * lo.to_radians().sin())
            .collect();
        let zs: Vec<f64> = mesh
            .node_lat
            .iter()
            .map(|&la| la.to_radians().sin())
            .collect();

        let tree = SphericalKDTree::from_xyz(&xs, &ys, &zs, 1.0);
        // Query every node itself -> must return exact index
        for i in 0..mesh.n_node {
            assert_eq!(
                tree.query_nearest(mesh.node_lon[i], mesh.node_lat[i]),
                i as i64
            );
        }
        // Radius query matches brute-force
        let angle: f64 = 0.4;
        let q = lonlat_deg_to_unit_xyz(12.3, -45.6);
        let chord2 = (2.0 * (0.5 * angle).sin()).powi(2);
        let mut expected: Vec<i64> = (0..mesh.n_node)
            .filter(|&i| dist2(q, [xs[i], ys[i], zs[i]]) <= chord2)
            .map(|i| i as i64)
            .collect();
        let mut got = tree.query_radius(12.3, -45.6, angle);
        expected.sort();
        got.sort();
        assert_eq!(got, expected);
    }
}
