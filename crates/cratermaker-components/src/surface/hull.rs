//! Pure-Rust 3D spherical convex hull / spherical Delaunay triangulation on `S^2`
//! with Shewchuk-style adaptive exact geometric predicates and BRIO Morton spatial ordering.

use crate::surface::meshgen::{SphericalVoronoiMesh, build_spherical_voronoi_from_hull};
use crate::{CratermakerError, Result};

/// Fast error-free transformation `a + b = x + y` (`|a| >= |b|` not required).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let x = a + b;
    let b_virt = x - a;
    let a_virt = x - b_virt;
    let b_round = b - b_virt;
    let a_round = a - a_virt;
    (x, a_round + b_round)
}

/// Fast error-free transformation `a - b = x + y`.
#[inline]
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let x = a - b;
    let b_virt = a - x;
    let a_virt = x + b_virt;
    let b_round = b_virt - b;
    let a_round = a - a_virt;
    (x, a_round + b_round)
}

/// Exact IEEE-754 product `a * b = x + y` using hardware FMA (`f64::mul_add`).
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let x = a * b;
    let y = a.mul_add(b, -x);
    (x, y)
}

/// Shewchuk `grow_expansion_zeroelim`: add scalar `b` to non-overlapping expansion `e`.
fn grow_expansion(e: &[f64], b: f64, out: &mut Vec<f64>) {
    out.clear();
    let mut q = b;
    for &enow in e {
        let (q_new, hh) = two_sum(q, enow);
        q = q_new;
        if hh != 0.0 {
            out.push(hh);
        }
    }
    if q != 0.0 || out.is_empty() {
        out.push(q);
    }
}

/// Shewchuk `fast_expansion_sum_zeroelim`: sum two non-overlapping expansions `e` and `f`.
fn expansion_sum(e: &[f64], f: &[f64]) -> Vec<f64> {
    if e.is_empty() {
        return f.to_vec();
    }
    if f.is_empty() {
        return e.to_vec();
    }
    let mut cur = e.to_vec();
    let mut next = Vec::with_capacity(e.len() + f.len());
    for &fval in f {
        grow_expansion(&cur, fval, &mut next);
        std::mem::swap(&mut cur, &mut next);
    }
    cur
}

/// Shewchuk `scale_expansion_zeroelim`: multiply non-overlapping expansion `e` by scalar `b`.
fn scale_expansion(e: &[f64], b: f64) -> Vec<f64> {
    if e.is_empty() || b == 0.0 {
        return vec![0.0];
    }
    let mut h = Vec::with_capacity(e.len() * 2);
    let (mut q, hh0) = two_prod(e[0], b);
    if hh0 != 0.0 {
        h.push(hh0);
    }
    for &enow in &e[1..] {
        let (ti, ti_lo) = two_prod(enow, b);
        let (q_mid, hh1) = two_sum(q, ti_lo);
        if hh1 != 0.0 {
            h.push(hh1);
        }
        let (q_new, hh2) = two_sum(ti, q_mid);
        q = q_new;
        if hh2 != 0.0 {
            h.push(hh2);
        }
    }
    if q != 0.0 || h.is_empty() {
        h.push(q);
    }
    h
}

/// Exact expansion of `u0 * v1 - u1 * v0` (length <= 4).
fn exact_2x2(u0: f64, u1: f64, v0: f64, v1: f64) -> Vec<f64> {
    let (p_hi, p_lo) = two_prod(u0, v1);
    let (q_hi, q_lo) = two_prod(-u1, v0);
    let mut e1 = Vec::with_capacity(2);
    if p_lo != 0.0 {
        e1.push(p_lo);
    }
    e1.push(p_hi);
    let mut e2 = Vec::with_capacity(2);
    if q_lo != 0.0 {
        e2.push(q_lo);
    }
    e2.push(q_hi);
    expansion_sum(&e1, &e2)
}

/// Exact sign (`-1`, `0`, `+1`) of `det([a, b, c]) = a . (b x c)`.
#[inline]
pub fn orient_sphere_sign(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> i8 {
    let bc_x = b[1] * c[2] - b[2] * c[1];
    let bc_y = b[2] * c[0] - b[0] * c[2];
    let bc_z = b[0] * c[1] - b[1] * c[0];
    let det = a[0] * bc_x + a[1] * bc_y + a[2] * bc_z;

    let perm = a[0].abs() * ((b[1] * c[2]).abs() + (b[2] * c[1]).abs())
        + a[1].abs() * ((b[2] * c[0]).abs() + (b[0] * c[2]).abs())
        + a[2].abs() * ((b[0] * c[1]).abs() + (b[1] * c[0]).abs());
    let errbound = 7.771561172376096e-16 * perm; // (7 + 56 eps) * eps
    if det > errbound {
        return 1;
    }
    if det < -errbound {
        return -1;
    }

    let m0 = scale_expansion(&exact_2x2(b[1], b[2], c[1], c[2]), a[0]);
    let m1 = scale_expansion(&exact_2x2(b[2], b[0], c[2], c[0]), a[1]);
    let m2 = scale_expansion(&exact_2x2(b[0], b[1], c[0], c[1]), a[2]);
    let s01 = expansion_sum(&m0, &m1);
    let total = expansion_sum(&s01, &m2);
    let top = *total.last().unwrap_or(&0.0);
    if top > 0.0 {
        1
    } else if top < 0.0 {
        -1
    } else {
        0
    }
}

/// Exact sign (`-1`, `0`, `+1`) of `(d - a) . ((b - a) x (c - a))`.
#[inline]
pub fn orient3d_sign(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> i8 {
    let bx = b[0] - a[0];
    let by = b[1] - a[1];
    let bz = b[2] - a[2];
    let cx = c[0] - a[0];
    let cy = c[1] - a[1];
    let cz = c[2] - a[2];
    let dx = d[0] - a[0];
    let dy = d[1] - a[1];
    let dz = d[2] - a[2];

    let bc_x = by * cz - bz * cy;
    let bc_y = bz * cx - bx * cz;
    let bc_z = bx * cy - by * cx;
    let det = dx * bc_x + dy * bc_y + dz * bc_z;

    let perm = dx.abs() * ((by * cz).abs() + (bz * cy).abs())
        + dy.abs() * ((bz * cx).abs() + (bx * cz).abs())
        + dz.abs() * ((bx * cy).abs() + (by * cx).abs());
    let errbound = 7.771561172376096e-16 * perm;
    if det > errbound {
        return 1;
    }
    if det < -errbound {
        return -1;
    }

    // Exact expansion of det([b - a, c - a, d - a])
    let exact_diff_2x2 = |u0: f64, u0a: f64, u1: f64, u1a: f64, v0: f64, v0a: f64, v1: f64, v1a: f64| -> Vec<f64> {
        let (du0_hi, du0_lo) = two_diff(u0, u0a);
        let (du1_hi, du1_lo) = two_diff(u1, u1a);
        let (dv0_hi, dv0_lo) = two_diff(v0, v0a);
        let (dv1_hi, dv1_lo) = two_diff(v1, v1a);
        let du0 = if du0_lo != 0.0 { vec![du0_lo, du0_hi] } else { vec![du0_hi] };
        let du1 = if du1_lo != 0.0 { vec![du1_lo, du1_hi] } else { vec![du1_hi] };
        let mut p1 = scale_expansion(&du0, dv1_hi);
        if dv1_lo != 0.0 {
            p1 = expansion_sum(&p1, &scale_expansion(&du0, dv1_lo));
        }
        let mut p2 = scale_expansion(&du1, -dv0_hi);
        if dv0_lo != 0.0 {
            p2 = expansion_sum(&p2, &scale_expansion(&du1, -dv0_lo));
        }
        expansion_sum(&p1, &p2)
    };

    let c0 = exact_diff_2x2(b[1], a[1], b[2], a[2], c[1], a[1], c[2], a[2]);
    let c1 = exact_diff_2x2(b[2], a[2], b[0], a[0], c[2], a[2], c[0], a[0]);
    let c2 = exact_diff_2x2(b[0], a[0], b[1], a[1], c[0], a[0], c[1], a[1]);

    let scale_by_diff = |exp: &[f64], d_val: f64, a_val: f64| -> Vec<f64> {
        let (hi, lo) = two_diff(d_val, a_val);
        let s_hi = scale_expansion(exp, hi);
        if lo != 0.0 {
            expansion_sum(&s_hi, &scale_expansion(exp, lo))
        } else {
            s_hi
        }
    };

    let t0 = scale_by_diff(&c0, d[0], a[0]);
    let t1 = scale_by_diff(&c1, d[1], a[1]);
    let t2 = scale_by_diff(&c2, d[2], a[2]);
    let s01 = expansion_sum(&t0, &t1);
    let total = expansion_sum(&s01, &t2);
    let top = *total.last().unwrap_or(&0.0);
    if top > 0.0 {
        1
    } else if top < 0.0 {
        -1
    } else {
        0
    }
}

/// Strictly `true` iff `d` lies strictly on the outward side of the plane through outward-CCW triangle `(a, b, c)`.
#[inline]
pub fn orient3d_outward_positive(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> bool {
    orient3d_sign(a, b, c, d) > 0
}

#[inline]
fn orient_ray_sign(origin: Option<[f64; 3]>, a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> i8 {
    match origin {
        None => orient_sphere_sign(a, b, c),
        Some(o) => orient3d_sign(o, a, b, c),
    }
}

#[inline]
fn expand_bits_10(mut v: u32) -> u32 {
    v = (v.wrapping_mul(0x0001_0001)) & 0xFF00_00FF;
    v = (v.wrapping_mul(0x0000_0101)) & 0x0F00_F00F;
    v = (v.wrapping_mul(0x0000_0011)) & 0xC30C_30C3;
    v = (v.wrapping_mul(0x0000_0005)) & 0x4924_9249;
    v
}

#[inline]
fn morton3d_unit(p: [f64; 3]) -> u32 {
    let q = |c: f64| -> u32 { (((c.clamp(-1.0, 1.0) + 1.0) * 511.5) as u32).min(1023) };
    (expand_bits_10(q(p[0])) << 2) | (expand_bits_10(q(p[1])) << 1) | expand_bits_10(q(p[2]))
}

/// Select 4 initial unit-sphere vertices `(u, v, w, d)` and an interior reference origin `origin`:
/// `None` when `(0, 0, 0)` lies strictly inside the tetrahedron, or `Some(barycenter)` when all
/// points lie in a single hemisphere (non-coplanar cap mesh).
fn find_seed_tetrahedron(pts: &[[f64; 3]]) -> Result<([usize; 4], Option<[f64; 3]>)> {
    let n = pts.len();
    if n < 4 {
        return Err(CratermakerError::InvalidInput(
            "spherical_convex_hull requires at least 4 points".into(),
        ));
    }

    let check_tet = |a: usize, b: usize, c: usize, d: usize| -> Option<[usize; 4]> {
        if a == b || a == c || a == d || b == c || b == d || c == d {
            return None;
        }
        let s012 = orient_sphere_sign(pts[a], pts[b], pts[c]);
        if s012 == 0 {
            return None;
        }
        let (u, v, w) = if s012 > 0 { (a, b, c) } else { (a, c, b) };
        // Origin is strictly inside iff all 4 outward faces `(u, v, w)`, `(u, d, v)`, `(v, d, w)`, `(w, d, u)` have det > 0
        if orient_sphere_sign(pts[u], pts[d], pts[v]) > 0
            && orient_sphere_sign(pts[v], pts[d], pts[w]) > 0
            && orient_sphere_sign(pts[w], pts[d], pts[u]) > 0
        {
            Some([u, v, w, d])
        } else {
            None
        }
    };

    // Fast path: 4 points closest to a regular tetrahedron
    let dirs: [[f64; 3]; 4] = [
        [0.0, 0.0, 1.0],
        [0.9428090415820634, 0.0, -0.3333333333333333],
        [-0.4714045207910317, 0.816496580927726, -0.3333333333333333],
        [-0.4714045207910317, -0.816496580927726, -0.3333333333333333],
    ];
    let mut cand = [0usize; 4];
    for (k, dir) in dirs.iter().enumerate() {
        let mut best_i = 0usize;
        let mut best_dot = f64::NEG_INFINITY;
        for (i, p) in pts.iter().enumerate() {
            let dot = p[0] * dir[0] + p[1] * dir[1] + p[2] * dir[2];
            if dot > best_dot {
                best_dot = dot;
                best_i = i;
            }
        }
        cand[k] = best_i;
    }
    if let Some(tet) = check_tet(cand[0], cand[1], cand[2], cand[3]) {
        return Ok((tet, None));
    }

    // Fallback 1: search for an origin-enclosing tetrahedron
    let i0 = 0usize;
    let mut i1 = 1usize;
    let mut best_d = -1.0_f64;
    for (i, p) in pts.iter().enumerate().skip(1) {
        let dx = p[0] - pts[i0][0];
        let dy = p[1] - pts[i0][1];
        let dz = p[2] - pts[i0][2];
        let d2 = dx * dx + dy * dy + dz * dz;
        if d2 > best_d {
            best_d = d2;
            i1 = i;
        }
    }
    if n <= 512 {
        for i2 in 0..n {
            if i2 == i0 || i2 == i1 || orient_sphere_sign(pts[i0], pts[i1], pts[i2]) == 0 {
                continue;
            }
            for i3 in 0..n {
                if let Some(tet) = check_tet(i0, i1, i2, i3) {
                    return Ok((tet, None));
                }
            }
        }
    }

    // Fallback 2 (single-hemisphere / cap mesh where `(0, 0, 0)` lies outside `conv(pts)`):
    // greedily pick a maximum-volume 3D tetrahedron `(u, v, w, d)` and use its interior barycenter as `origin`.
    let mut i2_best = None;
    let mut best_area2 = 0.0_f64;
    let e01 = [
        pts[i1][0] - pts[i0][0],
        pts[i1][1] - pts[i0][1],
        pts[i1][2] - pts[i0][2],
    ];
    for (i, p) in pts.iter().enumerate() {
        if i == i0 || i == i1 {
            continue;
        }
        let e02 = [p[0] - pts[i0][0], p[1] - pts[i0][1], p[2] - pts[i0][2]];
        let cx = e01[1] * e02[2] - e01[2] * e02[1];
        let cy = e01[2] * e02[0] - e01[0] * e02[2];
        let cz = e01[0] * e02[1] - e01[1] * e02[0];
        let area2 = cx * cx + cy * cy + cz * cz;
        if area2 > best_area2 {
            best_area2 = area2;
            i2_best = Some(i);
        }
    }
    let Some(i2) = i2_best else {
        return Err(CratermakerError::InvalidInput(
            "spherical_convex_hull points are collinear".into(),
        ));
    };

    let e02 = [
        pts[i2][0] - pts[i0][0],
        pts[i2][1] - pts[i0][1],
        pts[i2][2] - pts[i0][2],
    ];
    let nx = e01[1] * e02[2] - e01[2] * e02[1];
    let ny = e01[2] * e02[0] - e01[0] * e02[2];
    let nz = e01[0] * e02[1] - e01[1] * e02[0];
    let mut i3_best = None;
    let mut best_vol = 0.0_f64;
    for (i, p) in pts.iter().enumerate() {
        if i == i0 || i == i1 || i == i2 {
            continue;
        }
        let vol = ((p[0] - pts[i0][0]) * nx + (p[1] - pts[i0][1]) * ny + (p[2] - pts[i0][2]) * nz).abs();
        if vol > best_vol {
            best_vol = vol;
            i3_best = Some(i);
        }
    }
    if let Some(i3) = i3_best {
        let s = orient3d_sign(pts[i0], pts[i1], pts[i2], pts[i3]);
        if s != 0 {
            // Orient `(u, v, w)` outward (away from `d = i3`, so `orient3d_sign(u, v, w, d) < 0`)
            let (u, v, w, d) = if s < 0 {
                (i0, i1, i2, i3)
            } else {
                (i0, i2, i1, i3)
            };
            let o = [
                0.25 * (pts[u][0] + pts[v][0] + pts[w][0] + pts[d][0]),
                0.25 * (pts[u][1] + pts[v][1] + pts[w][1] + pts[d][1]),
                0.25 * (pts[u][2] + pts[v][2] + pts[w][2] + pts[d][2]),
            ];
            if orient3d_sign(o, pts[u], pts[v], pts[w]) > 0
                && orient3d_sign(o, pts[u], pts[d], pts[v]) > 0
                && orient3d_sign(o, pts[v], pts[d], pts[w]) > 0
                && orient3d_sign(o, pts[w], pts[d], pts[u]) > 0
            {
                return Ok(([u, v, w, d], Some(o)));
            }
        }
    }

    Err(CratermakerError::InvalidInput(
        "spherical_convex_hull points are coplanar".into(),
    ))
}

/// Build a BRIO (Biased Randomized / Multi-Scale Morton) insertion order over indices not in `seed_tet`.
fn build_brio_morton_order(pts: &[[f64; 3]], seed_tet: [usize; 4]) -> Vec<usize> {
    let n = pts.len();
    let mut rem: Vec<usize> = (0..n).filter(|i| !seed_tet.contains(i)).collect();
    if rem.len() <= 64 {
        rem.sort_by_key(|&i| morton3d_unit(pts[i]));
        return rem;
    }
    // O(m) collision-free coprime golden-ratio stride permutation followed by geometric round Morton sorts
    fn gcd(mut a: usize, mut b: usize) -> usize {
        while b != 0 {
            let r = a % b;
            a = b;
            b = r;
        }
        a
    }
    let m = rem.len();
    let mut step = ((m as f64 * 0.6180339887498949) as usize).clamp(1, m - 1);
    while gcd(step, m) != 1 {
        step += 1;
        if step >= m {
            step = 1;
            break;
        }
    }
    let mut perm = Vec::with_capacity(m);
    let mut idx = 0usize;
    for _ in 0..m {
        perm.push(rem[idx]);
        idx += step;
        if idx >= m {
            idx -= m;
        }
    }

    // Partition into doubling rounds `[0..r0], [r0..r1], ..., [..m]` and Morton-sort each round
    let mut bounds = Vec::new();
    let mut end = m;
    while end > 64 {
        let start = end / 2;
        bounds.push((start, end));
        end = start;
    }
    bounds.push((0, end));
    bounds.reverse();

    for (s, e) in bounds {
        perm[s..e].sort_by_key(|&i| morton3d_unit(pts[i]));
    }
    perm
}

#[inline]
fn next_he(he: usize) -> usize {
    let base = (he / 3) * 3;
    base + (he + 1 - base) % 3
}

#[inline]
fn prev_he(he: usize) -> usize {
    let base = (he / 3) * 3;
    base + (he + 2 - base) % 3
}

/// Compute the exact 3D spherical convex hull / spherical Delaunay triangulation of unit-sphere `points`.
///
/// Returns `(2 * n_unique - 4)` outward-CCW triangles `[i, j, k]`.
pub fn spherical_convex_hull(points: &[[f64; 3]]) -> Result<Vec<[i32; 3]>> {
    let n = points.len();
    if n < 4 {
        return Err(CratermakerError::InvalidInput(
            "spherical_convex_hull requires at least 4 points".into(),
        ));
    }

    // Normalize every input vector onto S^2
    let mut pts = Vec::with_capacity(n);
    for (idx, &p) in points.iter().enumerate() {
        let norm2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        if !(norm2 > 0.0 && norm2.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "spherical_convex_hull point {idx} has zero or non-finite norm"
            )));
        }
        let inv = 1.0 / norm2.sqrt();
        pts.push([p[0] * inv, p[1] * inv, p[2] * inv]);
    }

    let ([u, v, w, d], ray_origin) = find_seed_tetrahedron(&pts)?;
    let o_vec = ray_origin.unwrap_or([0.0, 0.0, 0.0]);

    // Preallocate flat triangle vertex array (`tris`) and twin half-edge array (`opp`)
    let max_tris = 2 * n - 4;
    let mut tris: Vec<u32> = Vec::with_capacity(max_tris * 3);
    let mut opp: Vec<usize> = Vec::with_capacity(max_tris * 3);

    // 4 outward-CCW faces of tetrahedron `(u, v, w, d)`:
    // T0: (u, v, w)   he 0: u->v, 1: v->w, 2: w->u
    // T1: (u, d, v)   he 3: u->d, 4: d->v, 5: v->u
    // T2: (v, d, w)   he 6: v->d, 7: d->w, 8: w->v
    // T3: (w, d, u)   he 9: w->d, 10: d->u, 11: u->w
    tris.extend_from_slice(&[
        u as u32, v as u32, w as u32,
        u as u32, d as u32, v as u32,
        v as u32, d as u32, w as u32,
        w as u32, d as u32, u as u32,
    ]);
    opp.extend_from_slice(&[
        5, 8, 11,
        10, 6, 0,
        4, 9, 1,
        7, 3, 2,
    ]);

    let order = build_brio_morton_order(&pts, [u, v, w, d]);
    let mut cur_tri = 0usize;
    let mut stack: Vec<usize> = Vec::with_capacity(64);

    for p_idx in order {
        let p = pts[p_idx];
        let p_u32 = p_idx as u32;

        // 1. Spherical visibility walk from `cur_tri` to the triangle (or great-circle edge) containing `p`
        let mut t = cur_tri;
        let n_tris_now = tris.len() / 3;
        let mut steps = 0usize;
        let mut zero_he: Option<usize> = None;
        let mut duplicate = false;

        loop {
            let base = 3 * t;
            let va = tris[base] as usize;
            let vb = tris[base + 1] as usize;
            let vc = tris[base + 2] as usize;

            // Fast dot-product check for exact duplicate of a triangle corner
            for corner in [va, vb, vc] {
                let q = pts[corner];
                let dx = p[0] - q[0];
                let dy = p[1] - q[1];
                let dz = p[2] - q[2];
                if dx * dx + dy * dy + dz * dz <= 1e-28 {
                    duplicate = true;
                    break;
                }
            }
            if duplicate {
                break;
            }

            let s0 = orient_ray_sign(ray_origin, pts[va], pts[vb], p);
            let s1 = orient_ray_sign(ray_origin, pts[vb], pts[vc], p);
            let s2 = orient_ray_sign(ray_origin, pts[vc], pts[va], p);

            if s0 >= 0 && s1 >= 0 && s2 >= 0 {
                // `p` is inside or on an edge of triangle `t`!
                zero_he = if s0 == 0 {
                    Some(base)
                } else if s1 == 0 {
                    Some(base + 1)
                } else if s2 == 0 {
                    Some(base + 2)
                } else {
                    None
                };
                break;
            }

            // Step across the edge with the most negative determinant (`((a - o) x (b - o)) . (p - o)`)
            let det_approx = |a: [f64; 3], b: [f64; 3]| -> f64 {
                let (ax, ay, az) = (a[0] - o_vec[0], a[1] - o_vec[1], a[2] - o_vec[2]);
                let (bx, by, bz) = (b[0] - o_vec[0], b[1] - o_vec[1], b[2] - o_vec[2]);
                let (px, py, pz) = (p[0] - o_vec[0], p[1] - o_vec[1], p[2] - o_vec[2]);
                (ay * bz - az * by) * px + (az * bx - ax * bz) * py + (ax * by - ay * bx) * pz
            };
            let mut best_edge = None;
            let mut min_val = f64::INFINITY;
            for (m, (sm, pair)) in [(s0, (va, vb)), (s1, (vb, vc)), (s2, (vc, va))]
                .into_iter()
                .enumerate()
            {
                if sm < 0 {
                    let val = det_approx(pts[pair.0], pts[pair.1]);
                    if val < min_val {
                        min_val = val;
                        best_edge = Some(base + m);
                    }
                }
            }
            if let Some(he) = best_edge {
                t = opp[he] / 3;
            }
            steps += 1;
            if steps > n_tris_now + 8 {
                // Exhaustive linear scan fallback if antipodal jump encountered
                let mut found = None;
                for cand_t in 0..n_tris_now {
                    let cb = 3 * cand_t;
                    let (ca, c_b, cc) = (
                        tris[cb] as usize,
                        tris[cb + 1] as usize,
                        tris[cb + 2] as usize,
                    );
                    let z0 = orient_ray_sign(ray_origin, pts[ca], pts[c_b], p);
                    let z1 = orient_ray_sign(ray_origin, pts[c_b], pts[cc], p);
                    let z2 = orient_ray_sign(ray_origin, pts[cc], pts[ca], p);
                    if z0 >= 0 && z1 >= 0 && z2 >= 0 {
                        found = Some((cand_t, z0, z1, z2));
                        break;
                    }
                }
                if let Some((ct, z0, z1, z2)) = found {
                    t = ct;
                    let cb = 3 * ct;
                    zero_he = if z0 == 0 {
                        Some(cb)
                    } else if z1 == 0 {
                        Some(cb + 1)
                    } else if z2 == 0 {
                        Some(cb + 2)
                    } else {
                        None
                    };
                    break;
                }
                return Err(CratermakerError::ConvergenceFailure(
                    "spherical_convex_hull point location failed to find containing spherical triangle".into(),
                ));
            }
        }

        if duplicate {
            cur_tri = t;
            continue;
        }

        stack.clear();

        if let Some(he_ab) = zero_he {
            // 2 -> 4 split along great-circle edge `a -> b` shared by `t1 = (a, b, c)` and `t2 = (b, a, d)`
            let he_bc = next_he(he_ab);
            let he_ca = prev_he(he_ab);
            let he_ba = opp[he_ab];
            let he_ad = next_he(he_ba);
            let he_db = prev_he(he_ba);

            let a = tris[he_ab];
            let b = tris[he_bc];
            let c = tris[he_ca];
            let d_v = tris[he_db];

            let opp_bc = opp[he_bc];
            let opp_ca = opp[he_ca];
            let opp_ad = opp[he_ad];
            let opp_db = opp[he_db];

            let t1 = he_ab / 3;
            let t2 = he_ba / 3;
            let t3 = tris.len() / 3;
            let t4 = t3 + 1;
            tris.resize((t4 + 1) * 3, 0);
            opp.resize((t4 + 1) * 3, 0);

            // t1: (a, p, c)   he: 0: a->p, 1: p->c, 2: c->a
            // t2: (p, b, c)   he: 0: p->b, 1: b->c, 2: c->p
            // t3: (b, p, d_v) he: 0: b->p, 1: p->d, 2: d->b
            // t4: (p, a, d_v) he: 0: p->a, 1: a->d, 2: d->p
            let (b1, b2, b3, b4) = (3 * t1, 3 * t2, 3 * t3, 3 * t4);
            tris[b1..b1 + 3].copy_from_slice(&[a, p_u32, c]);
            tris[b2..b2 + 3].copy_from_slice(&[p_u32, b, c]);
            tris[b3..b3 + 3].copy_from_slice(&[b, p_u32, d_v]);
            tris[b4..b4 + 3].copy_from_slice(&[p_u32, a, d_v]);

            opp[b1] = b4;
            opp[b4] = b1;
            opp[b1 + 1] = b2 + 2;
            opp[b2 + 2] = b1 + 1;
            opp[b1 + 2] = opp_ca;
            opp[opp_ca] = b1 + 2;

            opp[b2] = b3;
            opp[b3] = b2;
            opp[b2 + 1] = opp_bc;
            opp[opp_bc] = b2 + 1;

            opp[b3 + 1] = b4 + 2;
            opp[b4 + 2] = b3 + 1;
            opp[b3 + 2] = opp_db;
            opp[opp_db] = b3 + 2;

            opp[b4 + 1] = opp_ad;
            opp[opp_ad] = b4 + 1;

            cur_tri = t1;
            stack.extend_from_slice(&[b1 + 2, b2 + 1, b3 + 2, b4 + 1]);
        } else {
            // 1 -> 3 interior split of `t0 = (a, b, c)` into `(a, b, p)`, `(b, c, p)`, `(c, a, p)`
            let t0 = t;
            let b0 = 3 * t0;
            let a = tris[b0];
            let b = tris[b0 + 1];
            let c = tris[b0 + 2];
            let opp_ab = opp[b0];
            let opp_bc = opp[b0 + 1];
            let opp_ca = opp[b0 + 2];

            let t1 = tris.len() / 3;
            let t2 = t1 + 1;
            tris.resize((t2 + 1) * 3, 0);
            opp.resize((t2 + 1) * 3, 0);
            let (b1, b2) = (3 * t1, 3 * t2);

            // t0: (a, b, p)  0: a->b, 1: b->p, 2: p->a
            // t1: (b, c, p)  0: b->c, 1: c->p, 2: p->b
            // t2: (c, a, p)  0: c->a, 1: a->p, 2: p->c
            tris[b0..b0 + 3].copy_from_slice(&[a, b, p_u32]);
            tris[b1..b1 + 3].copy_from_slice(&[b, c, p_u32]);
            tris[b2..b2 + 3].copy_from_slice(&[c, a, p_u32]);

            opp[b0] = opp_ab;
            opp[opp_ab] = b0;
            opp[b0 + 1] = b1 + 2;
            opp[b1 + 2] = b0 + 1;
            opp[b0 + 2] = b2 + 1;
            opp[b2 + 1] = b0 + 2;

            opp[b1] = opp_bc;
            opp[opp_bc] = b1;
            opp[b1 + 1] = b2 + 2;
            opp[b2 + 2] = b1 + 1;

            opp[b2] = opp_ca;
            opp[opp_ca] = b2;

            cur_tri = t0;
            stack.extend_from_slice(&[b0, b1, b2]);
        }

        // 2. General Lawson edge-flip stack
        let flip_stack = |tris: &mut [u32], opp: &mut [usize], stack: &mut Vec<usize>, cur_tri: &mut usize| {
            while let Some(he_ab) = stack.pop() {
                let he_ba = opp[he_ab];
                if he_ba / 3 == he_ab / 3 {
                    continue;
                }
                let he_bc = next_he(he_ab);
                let he_ca = prev_he(he_ab);
                let he_ad = next_he(he_ba);
                let he_db = prev_he(he_ba);

                let a = tris[he_ab];
                let b = tris[he_bc];
                let c_v = tris[he_ca];
                let d_v = tris[he_db];
                if c_v == d_v {
                    continue;
                }

                if orient3d_outward_positive(
                    pts[a as usize],
                    pts[b as usize],
                    pts[c_v as usize],
                    pts[d_v as usize],
                ) && orient_ray_sign(ray_origin, pts[a as usize], pts[d_v as usize], pts[c_v as usize]) > 0
                    && orient_ray_sign(ray_origin, pts[d_v as usize], pts[b as usize], pts[c_v as usize]) > 0
                {
                    let opp_bc = opp[he_bc];
                    let opp_ca = opp[he_ca];
                    let opp_ad = opp[he_ad];
                    let opp_db = opp[he_db];

                    let b_l = (he_ab / 3) * 3;
                    let b_r = (he_ba / 3) * 3;

                    tris[b_l..b_l + 3].copy_from_slice(&[a, d_v, c_v]);
                    tris[b_r..b_r + 3].copy_from_slice(&[d_v, b, c_v]);

                    opp[b_l] = opp_ad;
                    opp[opp_ad] = b_l;
                    opp[b_l + 1] = b_r + 2;
                    opp[b_r + 2] = b_l + 1;
                    opp[b_l + 2] = opp_ca;
                    opp[opp_ca] = b_l + 2;

                    opp[b_r] = opp_db;
                    opp[opp_db] = b_r;
                    opp[b_r + 1] = opp_bc;
                    opp[opp_bc] = b_r + 1;

                    *cur_tri = b_l / 3;
                    stack.extend_from_slice(&[b_l, b_l + 2, b_r, b_r + 1]);
                }
            }
        };

        flip_stack(&mut tris, &mut opp, &mut stack, &mut cur_tri);
    }

    // Final global verification sweep over all half-edges to guarantee 100% global convexity
    stack.clear();
    for he in 0..tris.len() {
        if he < opp[he] {
            let a = tris[he] as usize;
            let b = tris[next_he(he)] as usize;
            let c_v = tris[prev_he(he)] as usize;
            let d_v = tris[prev_he(opp[he])] as usize;
            if orient3d_outward_positive(pts[a], pts[b], pts[c_v], pts[d_v]) {
                stack.push(he);
            }
        }
    }
    if !stack.is_empty() {
        while let Some(he_ab) = stack.pop() {
            let he_ba = opp[he_ab];
            if he_ba / 3 == he_ab / 3 {
                continue;
            }
            let he_bc = next_he(he_ab);
            let he_ca = prev_he(he_ab);
            let he_ad = next_he(he_ba);
            let he_db = prev_he(he_ba);
            let (a, b, c_v, d_v) = (tris[he_ab], tris[he_bc], tris[he_ca], tris[he_db]);
            if c_v == d_v {
                continue;
            }
            if orient3d_outward_positive(
                pts[a as usize],
                pts[b as usize],
                pts[c_v as usize],
                pts[d_v as usize],
            ) && orient_ray_sign(ray_origin, pts[a as usize], pts[d_v as usize], pts[c_v as usize]) > 0
                && orient_ray_sign(ray_origin, pts[d_v as usize], pts[b as usize], pts[c_v as usize]) > 0
            {
                let (opp_bc, opp_ca, opp_ad, opp_db) = (opp[he_bc], opp[he_ca], opp[he_ad], opp[he_db]);
                let (b_l, b_r) = ((he_ab / 3) * 3, (he_ba / 3) * 3);
                tris[b_l..b_l + 3].copy_from_slice(&[a, d_v, c_v]);
                tris[b_r..b_r + 3].copy_from_slice(&[d_v, b, c_v]);
                opp[b_l] = opp_ad;
                opp[opp_ad] = b_l;
                opp[b_l + 1] = b_r + 2;
                opp[b_r + 2] = b_l + 1;
                opp[b_l + 2] = opp_ca;
                opp[opp_ca] = b_l + 2;
                opp[b_r] = opp_db;
                opp[opp_db] = b_r;
                opp[b_r + 1] = opp_bc;
                opp[opp_bc] = b_r + 1;
                stack.extend_from_slice(&[b_l, b_l + 2, b_r, b_r + 1]);
            }
        }
    }

    let out: Vec<[i32; 3]> = tris
        .chunks_exact(3)
        .map(|c| [c[0] as i32, c[1] as i32, c[2] as i32])
        .collect();
    Ok(out)
}

/// Build the spherical Voronoi dual mesh directly from 3D site coordinates `points` `(n_face, 3)`
/// (arbitrary positive radial scale) in pure Rust without calling external Qhull / `scipy.spatial.ConvexHull`.
pub fn build_spherical_voronoi(
    points: &[[f64; 3]],
    merge_tolerance: f64,
    fill_value: i64,
) -> Result<SphericalVoronoiMesh> {
    let mut unit_pts = Vec::with_capacity(points.len());
    for (idx, &p) in points.iter().enumerate() {
        let norm2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        if !(norm2 > 0.0 && norm2.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "build_spherical_voronoi point {idx} has zero or non-finite norm"
            )));
        }
        let inv = 1.0 / norm2.sqrt();
        unit_pts.push([p[0] * inv, p[1] * inv, p[2] * inv]);
    }
    let simplices = spherical_convex_hull(&unit_pts)?;
    Ok(build_spherical_voronoi_from_hull(
        &unit_pts,
        &simplices,
        merge_tolerance,
        fill_value,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::meshgen::distribute_points_deserno;

    #[test]
    fn hull_satisfies_exact_empty_circumcircle_and_euler_counts() {
        let (xs, ys, zs) = distribute_points_deserno(0.15, 1.0, (-180.0, 180.0), (-90.0, 90.0));
        let pts: Vec<[f64; 3]> = xs
            .into_iter()
            .zip(ys)
            .zip(zs)
            .map(|((x, y), z)| {
                let inv = 1.0 / (x * x + y * y + z * z).sqrt();
                [x * inv, y * inv, z * inv]
            })
            .collect();
        let n = pts.len();
        let simplices = spherical_convex_hull(&pts).unwrap();
        assert_eq!(simplices.len(), 2 * n - 4);

        // Verify global convex hull supporting plane property for every triangle against all N points
        for &[ia, ib, ic] in &simplices {
            let (a, b, c) = (pts[ia as usize], pts[ib as usize], pts[ic as usize]);
            assert_eq!(orient_sphere_sign(a, b, c), 1);
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let nx = ab[1] * ac[2] - ab[2] * ac[1];
            let ny = ab[2] * ac[0] - ab[0] * ac[2];
            let nz = ab[0] * ac[1] - ab[1] * ac[0];
            let norm = (nx * nx + ny * ny + nz * nz).sqrt();
            let rhs = (nx * a[0] + ny * a[1] + nz * a[2]) / norm;
            for p in &pts {
                let lhs = (nx * p[0] + ny * p[1] + nz * p[2]) / norm;
                assert!(lhs <= rhs + 1e-12, "hull violation: {lhs} > {rhs}");
            }
        }

        let vor = build_spherical_voronoi(&pts, 1e-9, -999).unwrap();
        assert_eq!(vor.n_face, n);
        assert!(vor.n_max_corners >= 5);
    }

    #[test]
    fn hull_handles_cocircular_grid_and_equatorial_edges() {
        // Construct a regular local grid around [0, 0, 1] + concentric superdomain rings (including equator z=0)
        let mut pts: Vec<[f64; 3]> = Vec::new();
        let delta = 0.04_f64;
        for i in -4..=4 {
            for j in -4..=4 {
                if i * i + j * j <= 16 {
                    let lat = i as f64 * delta;
                    let lon = j as f64 * delta;
                    pts.push([lat.cos() * lon.sin(), lat.sin(), lat.cos() * lon.cos()]);
                }
            }
        }
        // Add equatorial and southern rings
        for &(theta, n_phi) in &[
            (0.35_f64, 16usize),
            (std::f64::consts::FRAC_PI_2, 24),
            (2.2, 16),
            (2.8, 8),
        ] {
            let (st, ct) = theta.sin_cos();
            for k in 0..n_phi {
                let phi = std::f64::consts::TAU * (k as f64) / (n_phi as f64);
                pts.push([st * phi.cos(), st * phi.sin(), ct]);
            }
        }
        pts.push([0.0, 0.0, -1.0]);

        let simplices = spherical_convex_hull(&pts).unwrap();
        assert_eq!(simplices.len(), 2 * pts.len() - 4);
        let vor = build_spherical_voronoi(&pts, 1e-6, -1).unwrap();
        assert_eq!(vor.n_face, pts.len());
    }

    #[test]
    fn hull_handles_single_hemisphere_cap_mesh() {
        let r = 1_737_530.0_f64;
        let pix = r / 10.0;
        let local_radius = 2.0 * pix;
        let slope = (99.0 * pix) / (std::f64::consts::PI * r - 2.0 * local_radius);
        let (_, _, pts) = crate::surface::meshgen::build_hireslocal_face_distribution(
            pix,
            local_radius,
            r,
            0.0,
            0.0,
            slope,
            1.0,
        )
        .unwrap();
        assert_eq!(pts.len(), 21);
        let simplices = spherical_convex_hull(&pts).unwrap();
        assert_eq!(simplices.len(), 38);
        for &[ia, ib, ic] in &simplices {
            let (a, b, c) = (pts[ia as usize], pts[ib as usize], pts[ic as usize]);
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let nx = ab[1] * ac[2] - ab[2] * ac[1];
            let ny = ab[2] * ac[0] - ab[0] * ac[2];
            let nz = ab[0] * ac[1] - ab[1] * ac[0];
            let norm = (nx * nx + ny * ny + nz * nz).sqrt();
            let rhs = (nx * a[0] + ny * a[1] + nz * a[2]) / norm;
            for p in &pts {
                let lhs = (nx * p[0] + ny * p[1] + nz * p[2]) / norm;
                assert!(lhs <= rhs + 1e-12, "cap hull violation: {lhs} > {rhs}");
            }
        }
        let vor = build_spherical_voronoi(&pts, 1e-5, -999).unwrap();
        assert_eq!(vor.n_face, 21);
        for row in vor.face_node_connectivity.chunks_exact(vor.n_max_corners) {
            let valid = row.iter().filter(|&&v| v >= 0).count();
            assert!(valid >= 3, "degenerate face with {valid} corners");
        }
    }
}
