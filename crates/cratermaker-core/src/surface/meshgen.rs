//! Spherical mesh generation: analytical icosphere Voronoi dual, convex-hull spherical Voronoi dual,
//! Deserno (2004) equidistributed sphere sampling, and parallel coincident-node merging.

use crate::morphology::basicmoon::{
    BasicMoonCrater, DegradationParams, MorphometryOverrides, MorphometrySettings,
    rmax_with_degradation, sample_basicmoon_morphometry,
};
use crate::rng::new_rng;
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq};
use crate::scaling::FinalScaling;
use crate::surface::geodesy::{lonlat_deg_to_unit_xyz, unit_xyz_to_lonlat_deg};
use crate::{CratermakerError, Result, check_cancelled};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::f64::consts::{PI, TAU};
use std::sync::atomic::AtomicBool;

/// Maximum face count permitted in interactive/local mesh construction before refusing allocation (`100M` faces).
pub const MAX_SAFE_GRID_FACES: u64 = 100_000_000;

/// Minimum allowed `pix / target_radius` ratio for `HiResLocalSurface`.
pub const HIRESLOCAL_PIX_THRESHOLD_FACTOR: f64 = 1.6e-7;

/// Compute the outward-oriented unit-sphere circumcenter of a spherical triangle `(a, b, c)`.
///
/// For small triangles (`a · b > 0.5` and `a · c > 0.5`), evaluates the cross product in the
/// orthonormal tangent frame `(e1, e2, a_hat)` using exact spherical chord depressions
/// `cos(alpha) - 1 = -sin^2(alpha) / (1 + cos(alpha))`, avoiding catastrophic `f64` cancellation
/// when `pix / radius << 1` (e.g. meter-scale `HiResLocalSurface` meshes on planetary bodies).
#[inline]
fn triangle_outward_circumcenter(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [f64; 3] {
    let norm_unit = |p: [f64; 3]| -> [f64; 3] {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt().max(1e-30);
        [p[0] / n, p[1] / n, p[2] / n]
    };
    let an = norm_unit(a);
    let bn = norm_unit(b);
    let cn = norm_unit(c);

    let dot_ab = an[0] * bn[0] + an[1] * bn[1] + an[2] * bn[2];
    let dot_ac = an[0] * cn[0] + an[1] * cn[1] + an[2] * cn[2];
    if dot_ab > 0.5 && dot_ac > 0.5 {
        let (e1, e2) = tangent_basis_ccw(an);
        let db = [bn[0] - an[0], bn[1] - an[1], bn[2] - an[2]];
        let dc = [cn[0] - an[0], cn[1] - an[1], cn[2] - an[2]];
        let u1 = db[0] * e1[0] + db[1] * e1[1] + db[2] * e1[2];
        let u2 = db[0] * e2[0] + db[1] * e2[1] + db[2] * e2[2];
        let v1 = dc[0] * e1[0] + dc[1] * e1[1] + dc[2] * e1[2];
        let v2 = dc[0] * e2[0] + dc[1] * e2[1] + dc[2] * e2[2];

        let sin2_b = (u1 * u1 + u2 * u2).min(1.0);
        let sin2_c = (v1 * v1 + v2 * v2).min(1.0);
        let rb = -sin2_b / (1.0 + (1.0 - sin2_b).sqrt());
        let rc = -sin2_c / (1.0 + (1.0 - sin2_c).sqrt());

        let mut c1 = u2 * rc - rb * v2;
        let mut c2 = rb * v1 - u1 * rc;
        let mut cn_comp = u1 * v2 - u2 * v1;
        let norm2 = c1 * c1 + c2 * c2 + cn_comp * cn_comp;
        if norm2 > 1e-60 {
            if cn_comp < 0.0 {
                c1 = -c1;
                c2 = -c2;
                cn_comp = -cn_comp;
            }
            let inv = 1.0 / norm2.sqrt();
            c1 *= inv;
            c2 *= inv;
            cn_comp *= inv;
            let px = c1 * e1[0] + c2 * e2[0] + cn_comp * an[0];
            let py = c1 * e1[1] + c2 * e2[1] + cn_comp * an[1];
            let pz = c1 * e1[2] + c2 * e2[2] + cn_comp * an[2];
            return norm_unit([px, py, pz]);
        }
    }

    let ab = [bn[0] - an[0], bn[1] - an[1], bn[2] - an[2]];
    let ac = [cn[0] - an[0], cn[1] - an[1], cn[2] - an[2]];
    let mut nx = ab[1] * ac[2] - ab[2] * ac[1];
    let mut ny = ab[2] * ac[0] - ab[0] * ac[2];
    let mut nz = ab[0] * ac[1] - ab[1] * ac[0];
    let norm2 = nx * nx + ny * ny + nz * nz;
    if norm2 > 1e-30 {
        if nx * an[0] + ny * an[1] + nz * an[2] < 0.0 {
            nx = -nx;
            ny = -ny;
            nz = -nz;
        }
        let inv = 1.0 / norm2.sqrt();
        [nx * inv, ny * inv, nz * inv]
    } else {
        norm_unit([
            an[0] + bn[0] + cn[0],
            an[1] + bn[1] + cn[1],
            an[2] + bn[2] + cn[2],
        ])
    }
}

/// Construct a right-handed tangent basis `(e1, e2)` at unit normal `v` such that `e1 x e2 = v`.
#[inline]
fn tangent_basis_ccw(v: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let ref_ax = if v[2].abs() < 0.9 {
        [0.0, 0.0, 1.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    let mut e1 = [
        ref_ax[1] * v[2] - ref_ax[2] * v[1],
        ref_ax[2] * v[0] - ref_ax[0] * v[2],
        ref_ax[0] * v[1] - ref_ax[1] * v[0],
    ];
    let inv1 = 1.0 / (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]).sqrt();
    e1[0] *= inv1;
    e1[1] *= inv1;
    e1[2] *= inv1;
    let e2 = [
        v[1] * e1[2] - v[2] * e1[1],
        v[2] * e1[0] - v[0] * e1[2],
        v[0] * e1[1] - v[1] * e1[0],
    ];
    (e1, e2)
}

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
    build_icosphere_voronoi_cancellable(gridlevel, fill_value, None)
        .expect("icosphere gridlevel within bounds")
}

/// Cancellable variant of [`build_icosphere_voronoi`] with safety bounds on extreme `gridlevel`.
pub fn build_icosphere_voronoi_cancellable(
    gridlevel: usize,
    fill_value: i64,
    cancel: Option<&AtomicBool>,
) -> Result<IcosphereVoronoiMesh> {
    check_cancelled(cancel)?;
    let pow4 = (2usize)
        .checked_mul(gridlevel)
        .and_then(|sh| (sh < 64).then(|| 1u64 << sh))
        .unwrap_or(u64::MAX);
    let est_faces = 10u64.saturating_mul(pow4).saturating_add(2);
    if est_faces > MAX_SAFE_GRID_FACES {
        return Err(CratermakerError::InvalidInput(format!(
            "Icosphere grid_level={gridlevel} would allocate {est_faces} faces, exceeding the safety limit ({MAX_SAFE_GRID_FACES})"
        )));
    }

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
        check_cancelled(cancel)?;
        let mut edge_mid: FxHashMap<u64, u32> =
            FxHashMap::with_capacity_and_hasher(tris.len() * 3 / 2, Default::default());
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

        for (ti, &[a, b, c]) in tris.iter().enumerate() {
            if ti & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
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

    check_cancelled(cancel)?;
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
        .try_for_each(|(ti, ((xyz, lon), lat))| -> Result<()> {
            if ti & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            let [ia, ib, ic] = tris[ti];
            let c = triangle_outward_circumcenter(
                verts[ia as usize],
                verts[ib as usize],
                verts[ic as usize],
            );
            *xyz = c;
            let (l, la) = unit_xyz_to_lonlat_deg(c);
            *lon = l;
            *lat = la;
            Ok(())
        })?;

    check_cancelled(cancel)?;
    // 4. Collect incident triangles per vertex (5 for the 12 original vertices, 6 for all others)
    let mut inc_tris: Vec<[u32; 6]> = vec![[0u32; 6]; n_face];
    let mut inc_cnt: Vec<u8> = vec![0u8; n_face];
    for (ti, &[ia, ib, ic]) in tris.iter().enumerate() {
        if ti & 0x7FFF == 0 {
            check_cancelled(cancel)?;
        }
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
        .try_for_each(|(fi, row)| -> Result<()> {
            if fi & 0x1FFF == 0 {
                check_cancelled(cancel)?;
            }
            let v = verts[fi];
            let k = inc_cnt[fi] as usize;
            let (e1, e2) = tangent_basis_ccw(v);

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
            Ok(())
        })?;

    Ok(IcosphereVoronoiMesh {
        node_lon,
        node_lat,
        face_node_connectivity: conn,
        n_face,
        n_node,
    })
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
    distribute_points_deserno_cancellable(distance, radius, lon_range, lat_range, None)
        .expect("deserno point count within bounds")
}

/// Cancellable variant of [`distribute_points_deserno`] with safety bounds on point count.
pub fn distribute_points_deserno_cancellable(
    distance: f64,
    radius: f64,
    lon_range: (f64, f64),
    lat_range: (f64, f64),
    cancel: Option<&AtomicBool>,
) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    check_cancelled(cancel)?;
    if !(distance > 0.0 && distance.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "distribute_points_deserno requires finite positive angular distance".into(),
        ));
    }
    let phi_lo = lon_range.0.to_radians() + PI;
    let phi_hi = lon_range.1.to_radians() + PI;
    let theta_lo = lat_range.0.to_radians() + PI * 0.5;
    let theta_hi = lat_range.1.to_radians() + PI * 0.5;

    let n_f64 = 4.0 * PI / (distance * distance);
    if n_f64 > MAX_SAFE_GRID_FACES as f64 * 2.0 {
        return Err(CratermakerError::InvalidInput(format!(
            "Requested Deserno point count (~{n_f64:.0}) exceeds safety limit ({MAX_SAFE_GRID_FACES})"
        )));
    }
    let n = n_f64 as usize;
    if n < 1 {
        return Ok((Vec::new(), Vec::new(), Vec::new()));
    }

    let a = 4.0 * PI / (n as f64);
    let d = a.sqrt();
    let mtheta = ((PI / d).round() as usize).max(1);
    let dtheta = PI / (mtheta as f64);
    let dphi = a / dtheta;

    let mut xs = Vec::with_capacity(n.min(MAX_SAFE_GRID_FACES as usize) + 16);
    let mut ys = Vec::with_capacity(n.min(MAX_SAFE_GRID_FACES as usize) + 16);
    let mut zs = Vec::with_capacity(n.min(MAX_SAFE_GRID_FACES as usize) + 16);

    for it in 0..mtheta {
        if it & 0xF == 0 {
            check_cancelled(cancel)?;
        }
        let theta = PI * (it as f64 + 0.5) / (mtheta as f64);
        if theta < theta_lo || theta >= theta_hi {
            continue;
        }
        let (sin_t, cos_t) = theta.sin_cos();
        let r_sin_t = radius * sin_t;
        let z_val = radius * cos_t;
        let mphi = ((2.0 * PI * sin_t / dphi).round() as usize).max(1);
        let step_phi = 2.0 * PI / (mphi as f64);
        for ip in 0..mphi {
            if ip & 0x7FFF == 0 {
                check_cancelled(cancel)?;
            }
            let phi = step_phi * (ip as f64);
            if phi < phi_lo || phi >= phi_hi {
                continue;
            }
            let (sin_p, cos_p) = phi.sin_cos();
            xs.push(r_sin_t * cos_p);
            ys.push(r_sin_t * sin_p);
            zs.push(z_val);
        }
    }

    Ok((xs, ys, zs))
}

/// Find all pairs of 3D points within chord distance `tolerance` using a flat sorted 3D spatial hash
/// (zero per-cell heap allocations) and Rayon parallel neighbor search, returning union-find parents
/// keeping the smallest index as root, or `None` if no points are within `tolerance`.
fn cluster_coincident_xyz(xyz: &[[f64; 3]], tolerance: f64) -> Option<Vec<usize>> {
    let n = xyz.len();
    if n < 2 || tolerance <= 0.0 {
        return None;
    }

    let inv_cell = 1.0 / tolerance;
    let tol2 = tolerance * tolerance;

    let mut entries: Vec<((i64, i64, i64), u32)> = xyz
        .par_iter()
        .enumerate()
        .map(|(i, p)| {
            (
                (
                    (p[0] * inv_cell).floor() as i64,
                    (p[1] * inv_cell).floor() as i64,
                    (p[2] * inv_cell).floor() as i64,
                ),
                i as u32,
            )
        })
        .collect();
    entries.par_sort_unstable_by_key(|&(k, _)| k);

    // Build contiguous cell runs: (cell_key, start, end)
    let mut cells: Vec<((i64, i64, i64), usize, usize)> = Vec::new();
    let mut pos = 0;
    while pos < n {
        let key = entries[pos].0;
        let mut end = pos + 1;
        while end < n && entries[end].0 == key {
            end += 1;
        }
        cells.push((key, pos, end));
        pos = end;
    }

    // Discover all close pairs in parallel across cells
    const FORWARD_OFFSETS: [(i64, i64, i64); 13] = [
        (0, 0, 1),
        (0, 1, -1),
        (0, 1, 0),
        (0, 1, 1),
        (1, -1, -1),
        (1, -1, 0),
        (1, -1, 1),
        (1, 0, -1),
        (1, 0, 0),
        (1, 0, 1),
        (1, 1, -1),
        (1, 1, 0),
        (1, 1, 1),
    ];

    let pairs: Vec<(u32, u32)> = cells
        .par_iter()
        .flat_map_iter(|&((cx, cy, cz), start, end)| {
            let mut local_pairs = Vec::new();
            let bucket = &entries[start..end];
            // Within-cell pairs
            for a in 0..bucket.len() {
                let i = bucket[a].1 as usize;
                let pi = xyz[i];
                for &(_, j_u32) in &bucket[a + 1..] {
                    let j = j_u32 as usize;
                    let pj = xyz[j];
                    let dx = pi[0] - pj[0];
                    let dy = pi[1] - pj[1];
                    let dz = pi[2] - pj[2];
                    if dx * dx + dy * dy + dz * dz <= tol2 {
                        local_pairs.push((bucket[a].1, j_u32));
                    }
                }
            }
            // 13 forward-half neighbor cells
            for &(ox, oy, oz) in &FORWARD_OFFSETS {
                let nb_key = (cx + ox, cy + oy, cz + oz);
                if let Ok(ci) = cells.binary_search_by_key(&nb_key, |&(k, _, _)| k) {
                    let (_, nb_start, nb_end) = cells[ci];
                    let nb = &entries[nb_start..nb_end];
                    for &(_, i_u32) in bucket {
                        let pi = xyz[i_u32 as usize];
                        for &(_, j_u32) in nb {
                            let pj = xyz[j_u32 as usize];
                            let dx = pi[0] - pj[0];
                            let dy = pi[1] - pj[1];
                            let dz = pi[2] - pj[2];
                            if dx * dx + dy * dy + dz * dz <= tol2 {
                                local_pairs.push((i_u32, j_u32));
                            }
                        }
                    }
                }
            }
            local_pairs
        })
        .collect();

    if pairs.is_empty() {
        return None;
    }

    let mut parent: Vec<usize> = (0..n).collect();
    #[inline]
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    for (a, b) in pairs {
        let ra = find(&mut parent, a as usize);
        let rb = find(&mut parent, b as usize);
        if ra < rb {
            parent[rb] = ra;
        } else if rb < ra {
            parent[ra] = rb;
        }
    }
    // Fully flatten paths so parent[i] is the canonical root
    for i in 0..n {
        let r = find(&mut parent, i);
        parent[i] = r;
    }
    Some(parent)
}

/// Result of spherical Voronoi dual mesh construction from a 3D unit-sphere convex hull.
pub struct SphericalVoronoiMesh {
    /// Node longitudes in degrees.
    pub node_lon: Vec<f64>,
    /// Node latitudes in degrees.
    pub node_lat: Vec<f64>,
    /// Flattened `face_node_connectivity` of shape `(n_face, n_max_corners)` padded with `fill_value`.
    pub face_node_connectivity: Vec<i64>,
    pub n_face: usize,
    pub n_node: usize,
    pub n_max_corners: usize,
}

/// Build the spherical Voronoi dual mesh from unit-sphere site coordinates `points` `(n_face, 3)`
/// and convex-hull triangles `simplices` `(n_tri, 3)`, optionally merging Voronoi vertices within
/// chord distance `merge_tolerance` on the unit sphere.
///
/// Every face's vertices are ordered strictly counter-clockwise (CCW) viewed from outside the sphere.
pub fn build_spherical_voronoi_from_hull(
    points: &[[f64; 3]],
    simplices: &[[i32; 3]],
    merge_tolerance: f64,
    fill_value: i64,
) -> SphericalVoronoiMesh {
    build_spherical_voronoi_from_hull_cancellable(
        points,
        simplices,
        merge_tolerance,
        fill_value,
        None,
    )
    .expect("uncancelled spherical Voronoi build")
}

/// Cancellable variant of [`build_spherical_voronoi_from_hull`].
pub fn build_spherical_voronoi_from_hull_cancellable(
    points: &[[f64; 3]],
    simplices: &[[i32; 3]],
    merge_tolerance: f64,
    fill_value: i64,
    cancel: Option<&AtomicBool>,
) -> Result<SphericalVoronoiMesh> {
    check_cancelled(cancel)?;
    let n_face = points.len();
    // 1. Compute outward-oriented unit-sphere circumcenter of every valid hull triangle in parallel
    let valid_simplices: Vec<[usize; 3]> = simplices
        .iter()
        .filter_map(|&[ia, ib, ic]| {
            if ia >= 0
                && ib >= 0
                && ic >= 0
                && (ia as usize) < n_face
                && (ib as usize) < n_face
                && (ic as usize) < n_face
            {
                Some([ia as usize, ib as usize, ic as usize])
            } else {
                None
            }
        })
        .collect();
    check_cancelled(cancel)?;
    let n_tri = valid_simplices.len();
    let tri_xyz: Vec<[f64; 3]> = valid_simplices
        .par_iter()
        .enumerate()
        .map(|(ti, &[ia, ib, ic])| {
            if ti & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            Ok(triangle_outward_circumcenter(
                points[ia], points[ib], points[ic],
            ))
        })
        .collect::<Result<_>>()?;
    check_cancelled(cancel)?;

    // 2. Optionally merge coincident/co-circular Voronoi vertices in XYZ space
    let (kept_xyz, tri_to_node): (Vec<[f64; 3]>, Vec<i64>) =
        if let Some(parent) = cluster_coincident_xyz(&tri_xyz, merge_tolerance) {
            check_cancelled(cancel)?;
            let mut new_index = vec![0i64; n_tri];
            let mut kept = Vec::with_capacity(n_tri);
            for i in 0..n_tri {
                let r = parent[i];
                if r == i {
                    let id = kept.len() as i64;
                    new_index[i] = id;
                    kept.push(tri_xyz[i]);
                } else {
                    new_index[i] = new_index[r];
                }
            }
            (kept, new_index)
        } else {
            let idx = (0..n_tri as i64).collect();
            (tri_xyz, idx)
        };
    check_cancelled(cancel)?;

    let n_node = kept_xyz.len();

    // 3. Convert kept node XYZ -> (lon, lat) in degrees in parallel
    let mut node_lon = vec![0.0_f64; n_node];
    let mut node_lat = vec![0.0_f64; n_node];
    node_lon
        .par_iter_mut()
        .zip(node_lat.par_iter_mut())
        .enumerate()
        .try_for_each(|(i, (lon, lat))| -> Result<()> {
            if i & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            let (l, la) = unit_xyz_to_lonlat_deg(kept_xyz[i]);
            *lon = l;
            *lat = la;
            Ok(())
        })?;
    check_cancelled(cancel)?;

    // 4. Build CSR incidence list mapping each site (face) -> incident Voronoi node IDs
    let mut counts = vec![0u32; n_face];
    for &[ia, ib, ic] in &valid_simplices {
        counts[ia] += 1;
        counts[ib] += 1;
        counts[ic] += 1;
    }
    let mut offsets = vec![0usize; n_face + 1];
    for fi in 0..n_face {
        offsets[fi + 1] = offsets[fi] + counts[fi] as usize;
    }
    let mut cursor = offsets[..n_face].to_vec();
    let mut site_nodes = vec![0i64; offsets[n_face]];
    for (ti, &[ia, ib, ic]) in valid_simplices.iter().enumerate() {
        if ti & 0x7FFF == 0 {
            check_cancelled(cancel)?;
        }
        let nid = tri_to_node[ti];
        for v in [ia, ib, ic] {
            let pos = cursor[v];
            site_nodes[pos] = nid;
            cursor[v] = pos + 1;
        }
    }

    // 5. Deduplicate and sort each face's Voronoi vertices CCW around its site vector in parallel
    let faces: Vec<Vec<i64>> = (0..n_face)
        .into_par_iter()
        .map(|fi| -> Result<Vec<i64>> {
            if fi & 0x1FFF == 0 {
                check_cancelled(cancel)?;
            }
            let raw = &site_nodes[offsets[fi]..offsets[fi + 1]];
            let mut uniq: Vec<i64> = Vec::with_capacity(raw.len());
            for &nid in raw {
                if !uniq.contains(&nid) {
                    uniq.push(nid);
                }
            }
            if uniq.len() < 3 {
                return Ok(Vec::new());
            }
            let v = points[fi];
            let v_inv = 1.0 / (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(1e-30);
            let vn = [v[0] * v_inv, v[1] * v_inv, v[2] * v_inv];
            let (e1, e2) = tangent_basis_ccw(vn);
            let mut pairs: Vec<(f64, i64)> = uniq
                .into_iter()
                .map(|nid| {
                    let c = kept_xyz[nid as usize];
                    let dx = c[0] - vn[0];
                    let dy = c[1] - vn[1];
                    let dz = c[2] - vn[2];
                    let x1 = dx * e1[0] + dy * e1[1] + dz * e1[2];
                    let x2 = dx * e2[0] + dy * e2[1] + dz * e2[2];
                    (x2.atan2(x1), nid)
                })
                .collect();
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            Ok(pairs.into_iter().map(|(_, nid)| nid).collect())
        })
        .collect::<Result<_>>()?;
    check_cancelled(cancel)?;

    let n_max_corners = faces.iter().map(|r| r.len()).max().unwrap_or(0);
    let mut conn = vec![fill_value; n_face * n_max_corners];
    if n_max_corners > 0 {
        conn.par_chunks_mut(n_max_corners)
            .zip(faces.par_iter())
            .for_each(|(dst, row)| {
                dst[..row.len()].copy_from_slice(row);
            });
    }

    Ok(SphericalVoronoiMesh {
        node_lon,
        node_lat,
        face_node_connectivity: conn,
        n_face,
        n_node,
        n_max_corners,
    })
}

/// Merge coincident nodes within `tolerance` (chord distance on unit sphere) using an O(N) 3D spatial hash + union-find.
///
/// Returns `None` if no nodes are within `tolerance` of each other.
/// Otherwise returns `(kept_lon, kept_lat, compact_face_node_connectivity, n_max_corners)`.
pub type MergedNodes = (Vec<f64>, Vec<f64>, Vec<i64>, usize);

pub fn merge_coincident_nodes(
    node_lon: &[f64],
    node_lat: &[f64],
    face_node_conn: &[i64],
    n_face: usize,
    n_cols: usize,
    tolerance: f64,
    fill_value: i64,
) -> Option<MergedNodes> {
    let n_node = node_lon.len();
    if n_node == 0 || tolerance <= 0.0 {
        return None;
    }

    let xyz: Vec<[f64; 3]> = node_lon
        .par_iter()
        .zip(node_lat.par_iter())
        .map(|(&lon_d, &lat_d)| lonlat_deg_to_unit_xyz(lon_d, lat_d))
        .collect();

    let parent = cluster_coincident_xyz(&xyz, tolerance)?;

    // Assign compact new indices in order of original representative index
    let mut new_index = vec![0i64; n_node];
    let mut kept_lon = Vec::with_capacity(n_node);
    let mut kept_lat = Vec::with_capacity(n_node);
    for i in 0..n_node {
        let r = parent[i];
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
                if nid != fill_value && nid >= 0 && (nid as usize) < n_node {
                    mapped.push(new_index[nid as usize]);
                }
            }
            if mapped.len() < 3 {
                return Vec::new();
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
            if out.len() < 3 { Vec::new() } else { out }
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

/// Effective superdomain cell size (m) at great-circle distance `r` (m) from the local center.
#[inline]
pub fn superdomain_pix(r: f64, pix: f64, local_radius: f64, slope: f64, exponent: f64) -> f64 {
    let beyond = (r - local_radius).max(0.0);
    pix + slope * beyond.powf(exponent)
}

/// Fit a 2-parameter power law `y = a * x^b` via separable nonlinear least squares (variable projection):
/// for any exponent `b`, the globally optimal amplitude is `a(b) = (sum x_i^b y_i) / (sum x_i^{2b})`,
/// reducing the problem to a 1D stationary equation `d/db ||a(b) x^b - y||^2 = 0` solved via [`brentq`].
fn fit_power_law_lm(xs: &[f64], ys: &[f64]) -> Option<(f64, f64)> {
    if xs.len() < 2 || xs.len() != ys.len() {
        return None;
    }
    if xs.iter().any(|&x| !(x > 0.0 && x.is_finite())) || ys.iter().any(|&y| !y.is_finite()) {
        return None;
    }
    let ln_xs: Vec<f64> = xs.iter().map(|&x| x.ln()).collect();

    let optimal_a = |b: f64| -> Option<f64> {
        let mut num = 0.0_f64;
        let mut den = 0.0_f64;
        for (&lx, &y) in ln_xs.iter().zip(ys) {
            let xb = (b * lx).exp();
            if !xb.is_finite() {
                return None;
            }
            num += xb * y;
            den += xb * xb;
        }
        if den > 0.0 && den.is_finite() && num.is_finite() {
            Some(num / den)
        } else {
            None
        }
    };

    let grad_b = |b: f64| -> Result<f64> {
        let a = optimal_a(b).ok_or_else(|| {
            CratermakerError::ConvergenceFailure("overflow in power-law fit".into())
        })?;
        let mut g = 0.0_f64;
        for ((&lx, &y), _) in ln_xs.iter().zip(ys).zip(xs) {
            let xb = (b * lx).exp();
            g += a * (a * xb - y) * xb * lx;
        }
        Ok(g)
    };

    // Initial log-OLS estimate on strictly positive `ys`
    let mut b_init = 1.0_f64;
    let pos: Vec<(f64, f64)> = ln_xs
        .iter()
        .zip(ys)
        .filter(|&(_, &y)| y > 0.0)
        .map(|(&lx, &y)| (lx, y.ln()))
        .collect();
    if pos.len() >= 2 {
        let n_f = pos.len() as f64;
        let mx = pos.iter().map(|p| p.0).sum::<f64>() / n_f;
        let my = pos.iter().map(|p| p.1).sum::<f64>() / n_f;
        let sxx: f64 = pos.iter().map(|p| (p.0 - mx).powi(2)).sum();
        let sxy: f64 = pos.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum();
        if sxx > 0.0 {
            let slope = sxy / sxx;
            if slope.is_finite() {
                b_init = slope.clamp(-8.0, 8.0);
            }
        }
    }

    // Search expanding brackets around `b_init` for a sign change of `grad_b`
    let mut best_b = b_init;
    for half in [0.5, 2.0, 6.0, 12.0] {
        let lo = (b_init - half).max(-15.0);
        let hi = (b_init + half).min(15.0);
        if let (Ok(glo), Ok(ghi)) = (grad_b(lo), grad_b(hi))
            && (glo == 0.0 || ghi == 0.0 || glo.is_sign_negative() != ghi.is_sign_negative())
            && let Ok(BrentqResult::Converged(b_opt)) =
                brentq(grad_b, lo, hi, BRENTQ_XTOL, BRENTQ_RTOL, BRENTQ_MAXITER)
        {
            best_b = b_opt;
            break;
        }
    }
    let a = optimal_a(best_b)?;
    if a.is_finite() && best_b.is_finite() {
        Some((a, best_b))
    } else {
        None
    }
}

/// Compute `HiResLocalSurface` superdomain power-law parameters `(slope, exponent)` in pure Rust
/// from the nominal `BasicMoonCrater` ejecta/degradation reach across antipodal distances.
pub fn fit_superdomain_parameters(
    target_radius: f64,
    pix: f64,
    transition_nominal: f64,
    scaling: Option<&FinalScaling>,
    fe: f64,
    deg_params: &DegradationParams,
) -> (f64, f64) {
    let antipode_distance = PI * target_radius;
    let min_face_area = pix * pix;
    let settings = MorphometrySettings {
        valid_d_min: 0.0,
        valid_d_max: f64::INFINITY,
        compute_nominal: true,
        conserve_volume: false,
        peak_in_profile: true,
        ejecta_truncation: 20.0,
        transition_diameter: transition_nominal,
    };
    let overrides = MorphometryOverrides::default();

    let mut distance = 1.0_f64;
    let mut superdomain_size = distance * 0.1;
    let mut dvals = Vec::new();
    let mut sdvals = Vec::new();

    let log_hi = (2.0 * target_radius).log10();
    let mut dummy_rng = new_rng(Some(0), 0);
    let nom_factors = scaling.map(FinalScaling::nominal);

    while distance < antipode_distance {
        let log_lo = superdomain_size.max(1e-9).log10();
        for k in 0..1000 {
            let diameter = 10.0_f64.powf(log_lo + (log_hi - log_lo) * (k as f64 / 999.0));
            let radius = 0.5 * diameter;
            let (transient_radius, mtype_str) =
                if let (Some(sc), Some(nom)) = (scaling, nom_factors.as_ref()) {
                    let mt = sc.morphology_type(diameter, &mut dummy_rng, false);
                    let dt = nom.final_to_transient(diameter, mt);
                    (Some(0.5 * dt), mt.as_str())
                } else if diameter < transition_nominal {
                    (Some(radius / 1.19), "simple")
                } else {
                    (Some(radius / 1.3), "complex")
                };
            let m = sample_basicmoon_morphometry(diameter, mtype_str, &settings, &overrides, 0);
            let crater = BasicMoonCrater {
                diameter,
                radius,
                transient_radius,
                floor_elevation: m.floor_elevation,
                floor_radius: m.floor_radius,
                wall_curvature: m.wall_curvature,
                floor_blend: m.floor_blend,
                rim_width: m.rim_width,
                rim_height: m.rim_height,
                frac_ejrim: m.frac_ejrim,
                ejprofile: m.ejprofile,
                peak_height: m.peak_height,
                peak_width: m.peak_width,
                peak_ring_radius: m.peak_ring_radius,
                peak_center_distance: 0.0,
                peak_center_bearing: 0.0,
                peak_elongation: 1.0,
                peak_elongation_bearing: 0.0,
                peak_seed: 0,
                floor_tilt: m.floor_tilt,
                floor_tilt_bearing: m.floor_tilt_bearing,
                level_floor: false,
                scarp_radius: m.scarp_radius,
                scarp_height: m.scarp_height,
                scarp_width: m.scarp_width,
            };
            let lower_limit = radius * 1.0001;
            let upper_limit = antipode_distance;
            let mut eff_deg = *deg_params;
            eff_deg.fe = fe;
            let r_ext = rmax_with_degradation(
                &crater,
                1e-3,
                true,
                lower_limit,
                upper_limit,
                Some(min_face_area),
                &eff_deg,
            )
            .unwrap_or(radius);
            if r_ext >= distance {
                superdomain_size = diameter;
                break;
            }
        }
        dvals.push(distance);
        sdvals.push(superdomain_size);
        distance += superdomain_size;
    }

    fit_power_law_lm(&dvals, &sdvals).unwrap_or((1.0, 1.0))
}

/// Rotate unit-sphere points so `[0, 0, 1]` moves to `(lon_deg, lat_deg)` via Rodrigues' rotation formula.
pub fn rotate_point_cloud_from_north_pole(
    points: &[[f64; 3]],
    lon_deg: f64,
    lat_deg: f64,
) -> Vec<[f64; 3]> {
    let lon_rad = lon_deg.to_radians();
    let lat_rad = lat_deg.to_radians();
    let (sin_lat, cos_lat) = lat_rad.sin_cos();
    let (sin_lon, cos_lon) = lon_rad.sin_cos();
    let target = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];
    // original = [0, 0, 1] => original x target = [-target[1], target[0], 0]
    let ax = -target[1];
    let ay = target[0];
    let axis_norm = ax.hypot(ay);

    if axis_norm < 1e-10 {
        if target[2] < 0.0 {
            return points.iter().map(|&p| [p[0], -p[1], -p[2]]).collect();
        }
        return points.to_vec();
    }

    let kx = ax / axis_norm;
    let ky = ay / axis_norm;
    let cos_ang = target[2].clamp(-1.0, 1.0);
    let sin_ang = (1.0 - cos_ang * cos_ang).max(0.0).sqrt();
    let one_minus_cos = 1.0 - cos_ang;

    points
        .par_iter()
        .with_min_len(512)
        .map(|&p| {
            // k = [kx, ky, 0]
            let k_dot_p = kx * p[0] + ky * p[1];
            let k_cross_p = [ky * p[2], -kx * p[2], kx * p[1] - ky * p[0]];
            [
                p[0] * cos_ang + k_cross_p[0] * sin_ang + kx * k_dot_p * one_minus_cos,
                p[1] * cos_ang + k_cross_p[1] * sin_ang + ky * k_dot_p * one_minus_cos,
                p[2] * cos_ang + k_cross_p[2] * sin_ang,
            ]
        })
        .collect()
}

/// Generate staggered concentric superdomain rings on the unit sphere from `theta_start` to `PI`.
pub fn build_superdomain_rings(
    theta_start: f64,
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    slope: f64,
    exponent: f64,
) -> Vec<[f64; 3]> {
    build_superdomain_rings_cancellable(
        theta_start,
        pix,
        local_radius,
        target_radius,
        slope,
        exponent,
        None,
    )
    .expect("superdomain ring count within bounds")
}

/// Cancellable variant of [`build_superdomain_rings`] with safety bounds on extreme ring counts.
pub fn build_superdomain_rings_cancellable(
    theta_start: f64,
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    slope: f64,
    exponent: f64,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<[f64; 3]>> {
    check_cancelled(cancel)?;
    let mut exterior = Vec::new();
    let mut theta = theta_start;
    let mut ring_idx = 0usize;
    while theta < PI {
        check_cancelled(cancel)?;
        let arc_distance = target_radius * theta;
        let pix_local = superdomain_pix(arc_distance, pix, local_radius, slope, exponent).max(1e-6);
        if (PI * target_radius - arc_distance) < pix_local {
            break;
        }
        let step_theta = (pix_local / target_radius).max(1e-12);
        let theta_next = theta + step_theta;
        let (sin_theta, cos_theta) = theta.sin_cos();
        let n_phi_f64 = (TAU * target_radius * sin_theta / pix_local)
            .round()
            .max(1.0);
        if (exterior.len() as u64).saturating_add(n_phi_f64 as u64) > MAX_SAFE_GRID_FACES {
            return Err(CratermakerError::InvalidInput(format!(
                "Superdomain ring point count exceeds safety limit ({MAX_SAFE_GRID_FACES})"
            )));
        }
        let n_phi = n_phi_f64 as usize;
        let phi_offset = if ring_idx % 2 == 1 {
            PI / (n_phi as f64)
        } else {
            0.0
        };
        for k in 0..n_phi {
            if k & 0x7FFF == 0 {
                check_cancelled(cancel)?;
            }
            let phi = (TAU * (k as f64) / (n_phi as f64) + phi_offset).rem_euclid(TAU);
            let (sin_phi, cos_phi) = phi.sin_cos();
            exterior.push([sin_theta * cos_phi, sin_theta * sin_phi, cos_theta]);
        }
        theta = theta_next;
        ring_idx += 1;
    }
    Ok(exterior)
}

/// Build the interior local grid + staggered concentric superdomain rings for `HiResLocalSurface`,
/// deduplicate, and rotate from `[0, 0, 1]` to `(local_lon_deg, local_lat_deg)`.
///
/// Returns `(n_interior, n_exterior, rotated_points)`.
pub fn build_hireslocal_face_distribution(
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    local_lon_deg: f64,
    local_lat_deg: f64,
    slope: f64,
    exponent: f64,
) -> Result<(usize, usize, Vec<[f64; 3]>)> {
    build_hireslocal_face_distribution_cancellable(
        pix,
        local_radius,
        target_radius,
        local_lon_deg,
        local_lat_deg,
        slope,
        exponent,
        None,
    )
}

/// Cancellable variant of [`build_hireslocal_face_distribution`] with safety bounds on face count.
#[allow(clippy::too_many_arguments)]
pub fn build_hireslocal_face_distribution_cancellable(
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    local_lon_deg: f64,
    local_lat_deg: f64,
    slope: f64,
    exponent: f64,
    cancel: Option<&AtomicBool>,
) -> Result<(usize, usize, Vec<[f64; 3]>)> {
    check_cancelled(cancel)?;
    if pix / target_radius < HIRESLOCAL_PIX_THRESHOLD_FACTOR {
        return Err(CratermakerError::InvalidInput(format!(
            "the value of pix is too small. Must be > {}",
            HIRESLOCAL_PIX_THRESHOLD_FACTOR * target_radius
        )));
    }
    let ratio = (local_radius / pix).floor().max(0.0);
    let approx_interior = PI * ratio * ratio;
    if !approx_interior.is_finite() || approx_interior > MAX_SAFE_GRID_FACES as f64 {
        return Err(CratermakerError::InvalidInput(format!(
            "HiResLocal interior face count (~{approx_interior:.0}) exceeds safety limit ({MAX_SAFE_GRID_FACES}). Increase pix or reduce local_radius."
        )));
    }
    let delta = pix / target_radius;
    let n = ratio as i64;
    let n2 = n.saturating_mul(n);
    let mut pts = Vec::with_capacity((approx_interior as usize).saturating_add(16));
    for i in -n..=n {
        check_cancelled(cancel)?;
        let i2 = i * i;
        let lat = (i as f64) * delta;
        let (sin_lat, cos_lat) = lat.sin_cos();
        let j_max = ((n2 - i2).max(0) as f64).sqrt().floor() as i64;
        for j in -j_max..=j_max {
            if (j & 0x3FFF) == 0 {
                check_cancelled(cancel)?;
            }
            if i2 + j * j <= n2 {
                let lon = (j as f64) * delta;
                let (sin_lon, cos_lon) = lon.sin_cos();
                pts.push([cos_lat * sin_lon, sin_lat, cos_lat * cos_lon]);
            }
        }
    }
    let n_interior = pts.len();
    let theta_start = (n as f64 + 0.5) * delta;
    let exterior = build_superdomain_rings_cancellable(
        theta_start,
        pix,
        local_radius,
        target_radius,
        slope,
        exponent,
        cancel,
    )?;
    let n_exterior = exterior.len();
    if (n_interior as u64).saturating_add(n_exterior as u64) > MAX_SAFE_GRID_FACES {
        return Err(CratermakerError::InvalidInput(format!(
            "Total HiResLocal face count ({}) exceeds safety limit ({MAX_SAFE_GRID_FACES})",
            n_interior + n_exterior
        )));
    }
    pts.extend_from_slice(&exterior);
    check_cancelled(cancel)?;

    // Match `np.unique(points, axis=0)`: lexicographic sort and exact deduplication
    pts.par_sort_unstable_by(|a, b| {
        a[0].total_cmp(&b[0])
            .then_with(|| a[1].total_cmp(&b[1]))
            .then_with(|| a[2].total_cmp(&b[2]))
    });
    pts.dedup();
    check_cancelled(cancel)?;

    // The rotation from the pole to the region turns directions at the pole by `local_lon_deg` relative to local north, so
    // the lattice is first turned about the pole by that angle, to run north-south and east-west in the region, as the
    // pixels of its rasters do
    let (sin_lon, cos_lon) = local_lon_deg.to_radians().sin_cos();
    pts.par_iter_mut().with_min_len(512).for_each(|p| {
        *p = [
            p[0] * cos_lon - p[1] * sin_lon,
            p[0] * sin_lon + p[1] * cos_lon,
            p[2],
        ]
    });
    let rotated = rotate_point_cloud_from_north_pole(&pts, local_lon_deg, local_lat_deg);
    Ok((n_interior, n_exterior, rotated))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hireslocal_lattice_runs_north_south_and_east_west() {
        let body_r = 1_737_400.0;
        for (lon, lat) in [
            (40.0f64, -88.096f64),
            (123.0, 30.0),
            (0.0, 0.0),
            (-75.0, 60.0),
        ] {
            let (n_interior, _, pts) =
                build_hireslocal_face_distribution(1000.0, 10_000.0, body_r, lon, lat, 0.18, 0.87)
                    .unwrap();
            assert!(n_interior > 300);
            let (sin_lat, cos_lat) = lat.to_radians().sin_cos();
            let (sin_lon, cos_lon) = lon.to_radians().sin_cos();
            let center = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];
            let east = [-sin_lon, cos_lon, 0.0];
            let north = [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat];
            let dot = |a: &[f64; 3], b: &[f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let mut by_distance: Vec<&[f64; 3]> = pts.iter().collect();
            by_distance.sort_by(|a, b| dot(b, &center).total_cmp(&dot(a, &center)));
            assert!(
                dot(by_distance[0], &center) > 1.0 - 1e-15,
                "a face is centered on the region"
            );
            for p in &by_distance[1..5] {
                let d = [p[0] - center[0], p[1] - center[1], p[2] - center[2]];
                let angle = dot(&d, &north)
                    .atan2(dot(&d, &east))
                    .to_degrees()
                    .rem_euclid(90.0);
                let off_axis = angle.min(90.0 - angle);
                assert!(
                    off_axis < 1e-6,
                    "({lon}, {lat}): a neighbor of the center is {off_axis} degrees off the axes"
                );
            }
        }
    }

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

    #[test]
    fn small_square_spherical_circumcenters_coincide() {
        // 3 m square cell on the Moon (`d ~ 1.72e-6 rad`) at `(0°E, 0°N)` where `x ~ 1 - O(1e-12)`.
        let d = 3.0 / 1_737_400.0;
        let to_xyz = |lon_rad: f64, lat_rad: f64| -> [f64; 3] {
            [
                lat_rad.cos() * lon_rad.cos(),
                lat_rad.cos() * lon_rad.sin(),
                lat_rad.sin(),
            ]
        };
        let p00 = to_xyz(0.0, 0.0);
        let p10 = to_xyz(d, 0.0);
        let p11 = to_xyz(d, d);
        let p01 = to_xyz(0.0, d);

        let c1 = triangle_outward_circumcenter(p00, p10, p11);
        let c2 = triangle_outward_circumcenter(p00, p11, p01);
        let dist =
            ((c1[0] - c2[0]).powi(2) + (c1[1] - c2[1]).powi(2) + (c1[2] - c2[2]).powi(2)).sqrt();
        // Without tangent-frame chord depression, `dist` was ~1.8e-10 rad (~0.32 mm, > 10x merge tol);
        // with tangent-frame formulation it agrees to ~1e-16 rad.
        assert!(dist < 1e-14, "circumcenter mismatch dist={dist:e}");
    }
}
