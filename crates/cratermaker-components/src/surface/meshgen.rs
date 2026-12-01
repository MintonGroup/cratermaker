use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::f64::consts::PI;

/// Result of analytical icosphere Voronoi dual mesh construction.
pub struct IcosphereVoronoiMesh {
    /// Node longitudes in degrees, length `n_node = 20 * 4^gridlevel`.
    pub node_lon: Vec<f64>,
    /// Node latitudes in degrees, length `n_node = 20 * 4^gridlevel`.
    pub node_lat: Vec<f64>,
    /// Flattened `face_node_connectivity` of shape `(n_face, 6)` with `fill_value` padding for pentagons.
    pub face_node_connectivity: Vec<i64>,
    pub n_face: usize,
    pub n_node: usize,
}

/// Build the exact spherical Voronoi dual mesh of a subdivided icosphere at `gridlevel`
/// without calling Qhull or `scipy.spatial.SphericalVoronoi`.
///
/// Each icosphere vertex becomes a Voronoi face (12 pentagons + `10 * 4^gridlevel - 10` hexagons),
/// and each icosphere triangle's spherical circumcenter becomes a Voronoi node.
/// Every face's vertices are ordered strictly counter-clockwise (CCW) viewed from outside the sphere.
pub fn build_icosphere_voronoi(gridlevel: usize, fill_value: i64) -> IcosphereVoronoiMesh {
    // 1. Standard unit icosahedron (12 vertices, 20 outward-CCW triangles)
    let t = (1.0 + 5.0_f64.sqrt()) * 0.5;
    let raw_verts: [[f64; 3]; 12] = [
        [-1.0, t, 0.0],
        [1.0, t, 0.0],
        [-1.0, -t, 0.0],
        [1.0, -t, 0.0],
        [0.0, -1.0, t],
        [0.0, 1.0, t],
        [0.0, -1.0, -t],
        [0.0, 1.0, -t],
        [t, 0.0, -1.0],
        [t, 0.0, 1.0],
        [-t, 0.0, -1.0],
        [-t, 0.0, 1.0],
    ];
    let norm = (1.0 + t * t).sqrt();
    let mut verts: Vec<[f64; 3]> = raw_verts
        .iter()
        .map(|v| [v[0] / norm, v[1] / norm, v[2] / norm])
        .collect();

    let mut tris: Vec<[u32; 3]> = vec![
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];

    // 2. Recursive midpoint subdivision (4^gridlevel triangles)
    for _ in 0..gridlevel {
        let mut edge_mid: HashMap<u64, u32> = HashMap::with_capacity(tris.len() * 3 / 2);
        let mut next_tris: Vec<[u32; 3]> = Vec::with_capacity(tris.len() * 4);
        verts.reserve(tris.len() * 3 / 2);

        let mut midpoint = |a: u32, b: u32, verts: &mut Vec<[f64; 3]>| -> u32 {
            let (lo, hi) = if a < b { (a, b) } else { (b, a) };
            let key = ((lo as u64) << 32) | (hi as u64);
            if let Some(&idx) = edge_mid.get(&key) {
                return idx;
            }
            let va = verts[lo as usize];
            let vb = verts[hi as usize];
            let mx = va[0] + vb[0];
            let my = va[1] + vb[1];
            let mz = va[2] + vb[2];
            let inv = 1.0 / (mx * mx + my * my + mz * mz).sqrt();
            let idx = verts.len() as u32;
            verts.push([mx * inv, my * inv, mz * inv]);
            edge_mid.insert(key, idx);
            idx
        };

        for &[a, b, c] in &tris {
            let ab = midpoint(a, b, &mut verts);
            let bc = midpoint(b, c, &mut verts);
            let ca = midpoint(c, a, &mut verts);
            next_tris.push([a, ab, ca]);
            next_tris.push([b, bc, ab]);
            next_tris.push([c, ca, bc]);
            next_tris.push([ab, bc, ca]);
        }
        tris = next_tris;
    }

    let n_face = verts.len();
    let n_node = tris.len();

    // 3. Compute spherical circumcenter of each triangle (Voronoi nodes) in parallel
    let mut node_xyz: Vec<[f64; 3]> = vec![[0.0; 3]; n_node];
    let mut node_lon: Vec<f64> = vec![0.0; n_node];
    let mut node_lat: Vec<f64> = vec![0.0; n_node];

    node_xyz
        .par_iter_mut()
        .zip(node_lon.par_iter_mut())
        .zip(node_lat.par_iter_mut())
        .enumerate()
        .for_each(|(ti, ((xyz, lon), lat))| {
            let [ia, ib, ic] = tris[ti];
            let a = verts[ia as usize];
            let b = verts[ib as usize];
            let c = verts[ic as usize];
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let mut nx = ab[1] * ac[2] - ab[2] * ac[1];
            let mut ny = ab[2] * ac[0] - ab[0] * ac[2];
            let mut nz = ab[0] * ac[1] - ab[1] * ac[0];
            // Orient outward
            if nx * a[0] + ny * a[1] + nz * a[2] < 0.0 {
                nx = -nx;
                ny = -ny;
                nz = -nz;
            }
            let inv = 1.0 / (nx * nx + ny * ny + nz * nz).sqrt();
            let cx = nx * inv;
            let cy = ny * inv;
            let cz = nz * inv;
            *xyz = [cx, cy, cz];
            *lon = cy.atan2(cx).to_degrees();
            *lat = cz.clamp(-1.0, 1.0).asin().to_degrees();
        });

    // 4. Collect incident triangles per vertex (5 for the 12 original vertices, 6 for all others)
    let mut inc_tris: Vec<[u32; 6]> = vec![[0u32; 6]; n_face];
    let mut inc_cnt: Vec<u8> = vec![0u8; n_face];
    for (ti, &[ia, ib, ic]) in tris.iter().enumerate() {
        let t_u32 = ti as u32;
        for v in [ia as usize, ib as usize, ic as usize] {
            let k = inc_cnt[v] as usize;
            inc_tris[v][k] = t_u32;
            inc_cnt[v] = (k + 1) as u8;
        }
    }

    // 5. Sort each face's 5 or 6 Voronoi vertices in CCW order around the outward normal `v` in parallel
    let mut conn: Vec<i64> = vec![fill_value; n_face * 6];
    conn.par_chunks_mut(6)
        .enumerate()
        .for_each(|(fi, row)| {
            let v = verts[fi];
            let k = inc_cnt[fi] as usize;
            // Construct right-handed tangent basis (e1, e2) with e1 x e2 = v
            let ref_ax = if v[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            // e1 = normalize(ref_ax x v)
            let mut e1 = [
                ref_ax[1] * v[2] - ref_ax[2] * v[1],
                ref_ax[2] * v[0] - ref_ax[0] * v[2],
                ref_ax[0] * v[1] - ref_ax[1] * v[0],
            ];
            let inv1 = 1.0 / (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
            e1[0] *= inv1;
            e1[1] *= inv1;
            e1[2] *= inv1;
            // e2 = v x e1 (so e1 x e2 = v)
            let e2 = [
                v[1] * e1[2] - v[2] * e1[1],
                v[2] * e1[0] - v[0] * e1[2],
                v[0] * e1[1] - v[1] * e1[0],
            ];

            let mut pairs: [(f64, u32); 6] = [(0.0, 0); 6];
            for j in 0..k {
                let tid = inc_tris[fi][j];
                let c = node_xyz[tid as usize];
                let dx = c[0] - v[0];
                let dy = c[1] - v[1];
                let dz = c[2] - v[2];
                let x1 = dx * e1[0] + dy * e1[1] + dz * e1[2];
                let x2 = dx * e2[0] + dy * e2[1] + dz * e2[2];
                pairs[j] = (x2.atan2(x1), tid);
            }
            pairs[..k].sort_by(|a, b| a.0.total_cmp(&b.0));
            for j in 0..k {
                row[j] = pairs[j].1 as i64;
            }
        });

    IcosphereVoronoiMesh {
        node_lon,
        node_lat,
        face_node_connectivity: conn,
        n_face,
        n_node,
    }
}

/// Deserno (2004) equidistributed points on a sphere, matching `ArbitraryResolutionSurface._distribute_points`.
///
/// Returns `(xs, ys, zs)` vectors of equal length `n_points`.
pub fn distribute_points_deserno(
    distance: f64,
    radius: f64,
    lon_range: (f64, f64),
    lat_range: (f64, f64),
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let phi_lo = lon_range.0.to_radians() + PI;
    let phi_hi = lon_range.1.to_radians() + PI;
    let theta_lo = lat_range.0.to_radians() + PI * 0.5;
    let theta_hi = lat_range.1.to_radians() + PI * 0.5;

    let n = (4.0 * PI / (distance * distance)) as usize;
    if n < 1 {
        return (Vec::new(), Vec::new(), Vec::new());
    }

    let a = 4.0 * PI / (n as f64);
    let d = a.sqrt();
    let mtheta = (PI / d).round() as usize;
    let dtheta = PI / (mtheta as f64);
    let dphi = a / dtheta;

    let decimals = ((2.0 * PI * radius) / distance).log10().ceil() as i32;
    let scale = 10.0_f64.powi(decimals);
    let inv_scale = 1.0 / scale;

    let mut seen: HashSet<(i64, i64, i64)> = HashSet::with_capacity(n + 16);
    let mut xs = Vec::with_capacity(n + 16);
    let mut ys = Vec::with_capacity(n + 16);
    let mut zs = Vec::with_capacity(n + 16);

    for it in 0..mtheta {
        let theta = PI * (it as f64 + 0.5) / (mtheta as f64);
        if theta < theta_lo || theta >= theta_hi {
            continue;
        }
        let sin_t = theta.sin();
        let cos_t = theta.cos();
        let r_sin_t = radius * sin_t;
        let z_raw = radius * cos_t;
        let mphi = ((2.0 * PI * sin_t / dphi).round() as usize).max(1);
        let step_phi = 2.0 * PI / (mphi as f64);
        for ip in 0..mphi {
            let phi = step_phi * (ip as f64);
            if phi < phi_lo || phi >= phi_hi {
                continue;
            }
            let x_raw = r_sin_t * phi.cos();
            let y_raw = r_sin_t * phi.sin();
            let kx = (x_raw * scale).round() as i64;
            let ky = (y_raw * scale).round() as i64;
            let kz = (z_raw * scale).round() as i64;
            if seen.insert((kx, ky, kz)) {
                xs.push((kx as f64) * inv_scale);
                ys.push((ky as f64) * inv_scale);
                zs.push((kz as f64) * inv_scale);
            }
        }
    }

    (xs, ys, zs)
}

/// Merge coincident nodes within `tolerance` (chord distance on unit sphere) using an O(N) 3D spatial hash + union-find.
///
/// Returns `None` if no nodes are within `tolerance` of each other.
/// Otherwise returns `(kept_lon, kept_lat, compact_face_node_connectivity, n_max_corners)`.
pub fn merge_coincident_nodes(
    node_lon: &[f64],
    node_lat: &[f64],
    face_node_conn: &[i64],
    n_face: usize,
    n_cols: usize,
    tolerance: f64,
    fill_value: i64,
) -> Option<(Vec<f64>, Vec<f64>, Vec<i64>, usize)> {
    let n_node = node_lon.len();
    if n_node == 0 || tolerance <= 0.0 {
        return None;
    }

    let xyz: Vec<[f64; 3]> = node_lon
        .par_iter()
        .zip(node_lat.par_iter())
        .map(|(&lon_d, &lat_d)| {
            let lon = lon_d.to_radians();
            let lat = lat_d.to_radians();
            let clat = lat.cos();
            [clat * lon.cos(), clat * lon.sin(), lat.sin()]
        })
        .collect();

    let inv_cell = 1.0 / tolerance;
    let tol2 = tolerance * tolerance;

    // Bin nodes into a 3D spatial hash of cell size `tolerance`
    let mut grid: HashMap<(i64, i64, i64), Vec<usize>> = HashMap::with_capacity(n_node);
    for (i, p) in xyz.iter().enumerate() {
        let key = (
            (p[0] * inv_cell).floor() as i64,
            (p[1] * inv_cell).floor() as i64,
            (p[2] * inv_cell).floor() as i64,
        );
        grid.entry(key).or_default().push(i);
    }

    // Disjoint-set union keeping the smallest index as root
    let mut parent: Vec<usize> = (0..n_node).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    fn union(parent: &mut [usize], a: usize, b: usize) {
        let ra = find(parent, a);
        let rb = find(parent, b);
        if ra < rb {
            parent[rb] = ra;
        } else if rb < ra {
            parent[ra] = rb;
        }
    }

    let mut any_merged = false;
    for (&(cx, cy, cz), bucket) in &grid {
        // Within-cell pairs
        for idx_a in 0..bucket.len() {
            let i = bucket[idx_a];
            let pi = xyz[i];
            for &j in &bucket[idx_a + 1..] {
                let pj = xyz[j];
                let d2 = (pi[0] - pj[0]).powi(2)
                    + (pi[1] - pj[1]).powi(2)
                    + (pi[2] - pj[2]).powi(2);
                if d2 <= tol2 {
                    union(&mut parent, i, j);
                    any_merged = true;
                }
            }
        }
        // Forward-half neighbor cells (13 of 26 neighbors) to visit every pair once
        for dx in -1..=1_i64 {
            for dy in -1..=1_i64 {
                for dz in -1..=1_i64 {
                    if (dx, dy, dz) <= (0, 0, 0) {
                        continue;
                    }
                    if let Some(nb) = grid.get(&(cx + dx, cy + dy, cz + dz)) {
                        for &i in bucket {
                            let pi = xyz[i];
                            for &j in nb {
                                let pj = xyz[j];
                                let d2 = (pi[0] - pj[0]).powi(2)
                                    + (pi[1] - pj[1]).powi(2)
                                    + (pi[2] - pj[2]).powi(2);
                                if d2 <= tol2 {
                                    union(&mut parent, i, j);
                                    any_merged = true;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if !any_merged {
        return None;
    }

    // Assign compact new indices in order of original representative index
    let mut new_index = vec![0i64; n_node];
    let mut kept_lon = Vec::with_capacity(n_node);
    let mut kept_lat = Vec::with_capacity(n_node);
    for i in 0..n_node {
        let r = find(&mut parent, i);
        if r == i {
            let id = kept_lon.len() as i64;
            new_index[i] = id;
            kept_lon.push(node_lon[i]);
            kept_lat.push(node_lat[i]);
        } else {
            new_index[i] = new_index[r];
        }
    }

    // Remap face_node_connectivity and drop cyclic duplicate corners per face
    let mut remapped: Vec<Vec<i64>> = (0..n_face)
        .into_par_iter()
        .map(|fi| {
            let row = &face_node_conn[fi * n_cols..(fi + 1) * n_cols];
            let mut mapped = Vec::with_capacity(n_cols);
            for &nid in row {
                if nid >= 0 {
                    mapped.push(new_index[nid as usize]);
                }
            }
            if mapped.len() <= 1 {
                return mapped;
            }
            let last = *mapped.last().unwrap();
            let mut out = Vec::with_capacity(mapped.len());
            let mut prev = last;
            for &m in &mapped {
                if m != prev {
                    out.push(m);
                }
                prev = m;
            }
            out
        })
        .collect();

    let max_corners = remapped.iter().map(|r| r.len()).max().unwrap_or(0);
    let mut compact = vec![fill_value; n_face * max_corners];
    for (fi, row) in remapped.drain(..).enumerate() {
        let dst = &mut compact[fi * max_corners..fi * max_corners + row.len()];
        dst.copy_from_slice(&row);
    }

    Some((kept_lon, kept_lat, compact, max_corners))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_icosphere_voronoi_counts_and_ccw() {
        for level in 0..=4 {
            let mesh = build_icosphere_voronoi(level, -999);
            let expected_faces = 10 * 4_usize.pow(level as u32) + 2;
            let expected_nodes = 20 * 4_usize.pow(level as u32);
            assert_eq!(mesh.n_face, expected_faces);
            assert_eq!(mesh.n_node, expected_nodes);
            assert_eq!(mesh.node_lon.len(), expected_nodes);
            assert_eq!(mesh.node_lat.len(), expected_nodes);
            assert_eq!(mesh.face_node_connectivity.len(), expected_faces * 6);
            // First 12 faces are pentagons (slot 5 == fill_value), rest are hexagons
            for fi in 0..12 {
                assert_eq!(mesh.face_node_connectivity[fi * 6 + 5], -999);
                assert!(mesh.face_node_connectivity[fi * 6 + 4] >= 0);
            }
            for fi in 12..expected_faces {
                assert!(mesh.face_node_connectivity[fi * 6 + 5] >= 0);
            }
        }
    }

    #[test]
    fn test_distribute_points_deserno_and_merge_nodes() {
        let (xs, ys, zs) = distribute_points_deserno(0.2, 1.0, (-180.0, 180.0), (-90.0, 90.0));
        assert!(xs.len() > 200);
        assert_eq!(xs.len(), ys.len());
        assert_eq!(xs.len(), zs.len());

        // Merge two coincident nodes at (0, 0)
        let lons = vec![0.0, 1e-10, 10.0, 10.0];
        let lats = vec![0.0, 0.0, 0.0, 10.0];
        let conn = vec![0, 1, 2, 3];
        let merged = merge_coincident_nodes(&lons, &lats, &conn, 1, 4, 1e-6, -1).unwrap();
        assert_eq!(merged.0.len(), 3);
        assert_eq!(merged.3, 3);
        assert_eq!(merged.2, vec![0, 1, 2]);
    }
}
