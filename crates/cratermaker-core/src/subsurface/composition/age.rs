//! Sparse `(material_id, age_bin)` volume-fraction tracking and merging helpers.

use super::types::non_positive_or_nan;

/// Minimum fractional abundance kept in a layer's sparse age histogram (0.1 ppm).
///
/// Pruning sub-0.1-ppm diffusion dust keeps age histograms genuinely sparse over multi-Ga
/// simulations with 80+ age bins (e.g. Blevins et al., 2025a,b basin melt distributions).
pub(super) const AGE_ENTRY_EPS: f32 = 1e-7;

/// Compact 8-byte `(material_id, bin_id, fraction)` entry for a layer's flat sorted age histogram.
///
/// `key` packs `((mat_id as u32) << 16) | (bin_id as u32)` so entries sort, merge, and search by a single `u32`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AgeEntry {
    pub key: u32,
    pub val: f32,
}

impl AgeEntry {
    #[inline]
    pub fn new(mat: usize, bin: u16, val: f32) -> Self {
        Self {
            key: ((mat as u32) << 16) | (bin as u32),
            val,
        }
    }

    #[inline]
    pub fn mat(self) -> usize {
        (self.key >> 16) as usize
    }

    #[inline]
    pub fn bin(self) -> u16 {
        (self.key & 0xFFFF) as u16
    }
}

/// Linear-time sorted merge of two flat `AgeEntry` slices into `out` (`out.len() >= a.len() + b.len()`),
/// returning the number of kept entries (`> AGE_ENTRY_EPS`).
fn merge_age_entries_into_slice(
    a: &[AgeEntry],
    w_a: f64,
    b: &[AgeEntry],
    w_b: f64,
    out: &mut [AgeEntry],
) -> usize {
    let (mut i, mut j, mut k) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        let ea = a[i];
        let eb = b[j];
        if ea.key == eb.key {
            let v = (ea.val as f64 * w_a + eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out[k] = AgeEntry {
                    key: ea.key,
                    val: v,
                };
                k += 1;
            }
            i += 1;
            j += 1;
        } else if ea.key < eb.key {
            let v = (ea.val as f64 * w_a) as f32;
            if v > AGE_ENTRY_EPS {
                out[k] = AgeEntry {
                    key: ea.key,
                    val: v,
                };
                k += 1;
            }
            i += 1;
        } else {
            let v = (eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out[k] = AgeEntry {
                    key: eb.key,
                    val: v,
                };
                k += 1;
            }
            j += 1;
        }
    }
    while i < a.len() {
        let ea = a[i];
        let v = (ea.val as f64 * w_a) as f32;
        if v > AGE_ENTRY_EPS {
            out[k] = AgeEntry {
                key: ea.key,
                val: v,
            };
            k += 1;
        }
        i += 1;
    }
    while j < b.len() {
        let eb = b[j];
        let v = (eb.val as f64 * w_b) as f32;
        if v > AGE_ENTRY_EPS {
            out[k] = AgeEntry {
                key: eb.key,
                val: v,
            };
            k += 1;
        }
        j += 1;
    }
    k
}

fn merge_age_entries_into_vec(
    a: &[AgeEntry],
    w_a: f64,
    b: &[AgeEntry],
    w_b: f64,
    out: &mut Vec<AgeEntry>,
) {
    out.clear();
    out.reserve(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let ea = a[i];
        let eb = b[j];
        if ea.key == eb.key {
            let v = (ea.val as f64 * w_a + eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry {
                    key: ea.key,
                    val: v,
                });
            }
            i += 1;
            j += 1;
        } else if ea.key < eb.key {
            let v = (ea.val as f64 * w_a) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry {
                    key: ea.key,
                    val: v,
                });
            }
            i += 1;
        } else {
            let v = (eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry {
                    key: eb.key,
                    val: v,
                });
            }
            j += 1;
        }
    }
    while i < a.len() {
        let ea = a[i];
        let v = (ea.val as f64 * w_a) as f32;
        if v > AGE_ENTRY_EPS {
            out.push(AgeEntry {
                key: ea.key,
                val: v,
            });
        }
        i += 1;
    }
    while j < b.len() {
        let eb = b[j];
        let v = (eb.val as f64 * w_b) as f32;
        if v > AGE_ENTRY_EPS {
            out.push(AgeEntry {
                key: eb.key,
                val: v,
            });
        }
        j += 1;
    }
}

/// Linear-time sorted merge of `w_a * (*dst) + w_b * b` into `dst`, reusing `dst`'s heap slice
/// in-place whenever the merged entry count matches `dst.len()` (zero heap alloc/free) and
/// avoiding `Vec::into_boxed_slice` `shrink_to_fit` reallocations via a stack buffer.
#[inline]
pub(super) fn merge_age_entries_in_place(
    dst: &mut Box<[AgeEntry]>,
    w_a: f64,
    b: &[AgeEntry],
    w_b: f64,
) {
    let max_len = dst.len() + b.len();
    if max_len == 0 {
        return;
    }
    if max_len <= 128 {
        let mut buf = [AgeEntry { key: 0, val: 0.0 }; 128];
        let m = merge_age_entries_into_slice(dst, w_a, b, w_b, &mut buf);
        if m == dst.len() {
            dst.copy_from_slice(&buf[..m]);
        } else if m == 0 {
            *dst = Box::default();
        } else {
            *dst = Box::from(&buf[..m]);
        }
    } else {
        let mut vec = Vec::new();
        merge_age_entries_into_vec(dst, w_a, b, w_b, &mut vec);
        if vec.len() == dst.len() {
            dst.copy_from_slice(&vec);
        } else if vec.is_empty() {
            *dst = Box::default();
        } else {
            *dst = Box::from(vec.as_slice());
        }
    }
}

/// Linear-time sorted merge of two flat `AgeEntry` slices: `w_a * a + w_b * b`, pruning `<= AGE_ENTRY_EPS`.
#[allow(dead_code)]
pub(super) fn merge_age_entries(
    a: &[AgeEntry],
    w_a: f64,
    b: &[AgeEntry],
    w_b: f64,
) -> Box<[AgeEntry]> {
    let max_len = a.len() + b.len();
    if max_len == 0 {
        return Box::default();
    }
    if max_len <= 128 {
        let mut buf = [AgeEntry { key: 0, val: 0.0 }; 128];
        let m = merge_age_entries_into_slice(a, w_a, b, w_b, &mut buf);
        if m == 0 {
            Box::default()
        } else {
            Box::from(&buf[..m])
        }
    } else {
        let mut out = Vec::new();
        merge_age_entries_into_vec(a, w_a, b, w_b, &mut out);
        if out.is_empty() {
            Box::default()
        } else {
            Box::from(out.as_slice())
        }
    }
}

/// L1 difference between two sorted flat `AgeEntry` slices across all materials.
pub(super) fn age_entries_l1_diff(a: &[AgeEntry], b: &[AgeEntry]) -> f64 {
    let (mut i, mut j) = (0, 0);
    let mut diff = 0.0_f64;
    while i < a.len() && j < b.len() {
        let ea = a[i];
        let eb = b[j];
        if ea.key == eb.key {
            diff += (ea.val as f64 - eb.val as f64).abs();
            i += 1;
            j += 1;
        } else if ea.key < eb.key {
            diff += (ea.val as f64).abs();
            i += 1;
        } else {
            diff += (eb.val as f64).abs();
            j += 1;
        }
    }
    while i < a.len() {
        diff += (a[i].val as f64).abs();
        i += 1;
    }
    while j < b.len() {
        diff += (b[j].val as f64).abs();
        j += 1;
    }
    diff
}

/// Add `scale * src` (from `AgeEntry` fractions) in `f64` into a sorted `(key, val)` accumulator,
/// using `scratch` as a ping-pong buffer so repeated calls perform zero heap allocations.
pub(super) fn add_age_entries_to_vol_with_scratch(
    acc: &mut Vec<(u32, f64)>,
    src: &[AgeEntry],
    scale: f64,
    scratch: &mut Vec<(u32, f64)>,
) {
    if src.is_empty() || non_positive_or_nan(scale) {
        return;
    }
    if acc.is_empty() {
        acc.extend(src.iter().filter_map(|e| {
            let sv = (e.val as f64) * scale;
            if sv > 1e-18 { Some((e.key, sv)) } else { None }
        }));
        return;
    }
    if src.len() == 1 {
        let e = src[0];
        let sv = (e.val as f64) * scale;
        if sv.is_nan() || sv <= 1e-18 {
            return;
        }
        match acc.binary_search_by_key(&e.key, |&(k, _)| k) {
            Ok(pos) => acc[pos].1 += sv,
            Err(pos) => acc.insert(pos, (e.key, sv)),
        }
        return;
    }
    scratch.clear();
    scratch.reserve(acc.len() + src.len());
    let (mut i, mut j) = (0, 0);
    while i < acc.len() && j < src.len() {
        let (ka, va) = acc[i];
        let eb = src[j];
        if ka == eb.key {
            let v = va + (eb.val as f64) * scale;
            if v > 1e-18 {
                scratch.push((ka, v));
            }
            i += 1;
            j += 1;
        } else if ka < eb.key {
            scratch.push((ka, va));
            i += 1;
        } else {
            let v = (eb.val as f64) * scale;
            if v > 1e-18 {
                scratch.push((eb.key, v));
            }
            j += 1;
        }
    }
    scratch.extend_from_slice(&acc[i..]);
    while j < src.len() {
        let eb = src[j];
        let v = (eb.val as f64) * scale;
        if v > 1e-18 {
            scratch.push((eb.key, v));
        }
        j += 1;
    }
    std::mem::swap(acc, scratch);
}

/// Add `scale * src` into a sorted `(key, f64)` volume accumulator using `scratch` as a reusable
/// ping-pong buffer so repeated calls perform zero heap allocations.
pub(super) fn add_vol_pairs_with_scratch(
    acc: &mut Vec<(u32, f64)>,
    src: &[(u32, f64)],
    scale: f64,
    scratch: &mut Vec<(u32, f64)>,
) {
    if src.is_empty() || non_positive_or_nan(scale) {
        return;
    }
    if acc.is_empty() {
        acc.extend(src.iter().filter_map(|&(k, v)| {
            let sv = v * scale;
            if sv > 1e-18 { Some((k, sv)) } else { None }
        }));
        return;
    }
    if src.len() == 1 {
        let (k, v) = src[0];
        let sv = v * scale;
        if sv.is_nan() || sv <= 1e-18 {
            return;
        }
        match acc.binary_search_by_key(&k, |&(ak, _)| ak) {
            Ok(pos) => acc[pos].1 += sv,
            Err(pos) => acc.insert(pos, (k, sv)),
        }
        return;
    }
    scratch.clear();
    scratch.reserve(acc.len() + src.len());
    let (mut i, mut j) = (0, 0);
    while i < acc.len() && j < src.len() {
        let (ka, va) = acc[i];
        let (kb, vb) = src[j];
        if ka == kb {
            let v = va + vb * scale;
            if v > 1e-18 {
                scratch.push((ka, v));
            }
            i += 1;
            j += 1;
        } else if ka < kb {
            scratch.push((ka, va));
            i += 1;
        } else {
            let v = vb * scale;
            if v > 1e-18 {
                scratch.push((kb, v));
            }
            j += 1;
        }
    }
    scratch.extend_from_slice(&acc[i..]);
    while j < src.len() {
        let (kb, vb) = src[j];
        let v = vb * scale;
        if v > 1e-18 {
            scratch.push((kb, v));
        }
        j += 1;
    }
    std::mem::swap(acc, scratch);
}

/// Add `scale * src` in-place into a sorted `(key, f64)` volume accumulator.
pub(super) fn add_vol_pairs_in_place(acc: &mut Vec<(u32, f64)>, src: &[(u32, f64)], scale: f64) {
    let mut scratch = Vec::new();
    add_vol_pairs_with_scratch(acc, src, scale, &mut scratch);
}

/// Add a single `(mat, bin, frac)` into a sorted `Vec<AgeEntry>` in-place.
#[inline]
pub(super) fn add_age_entry_in_place(acc: &mut Vec<AgeEntry>, mat: usize, bin: u16, delta: f64) {
    let dv = delta as f32;
    if dv.is_nan() || dv <= AGE_ENTRY_EPS {
        return;
    }
    let key = ((mat as u32) << 16) | (bin as u32);
    match acc.binary_search_by_key(&key, |e| e.key) {
        Ok(pos) => acc[pos].val += dv,
        Err(pos) => acc.insert(pos, AgeEntry { key, val: dv }),
    }
}

/// Convert sorted `(key, volume)` pairs into normalized `AgeEntry` fractions (`val / total > AGE_ENTRY_EPS`),
/// writing into `out` so callers can reuse buffer capacity across faces.
#[inline]
pub(super) fn normalize_age_vols_into(vols: &[(u32, f64)], total: f64, out: &mut Vec<AgeEntry>) {
    out.clear();
    if vols.is_empty() || non_positive_or_nan(total) {
        return;
    }
    let inv = 1.0 / total;
    out.extend(vols.iter().filter_map(|&(key, v)| {
        let f = (v * inv) as f32;
        if f > AGE_ENTRY_EPS {
            Some(AgeEntry { key, val: f })
        } else {
            None
        }
    }));
}

/// Convert sorted `(key, volume)` pairs into normalized `AgeEntry` fractions (`val / total > AGE_ENTRY_EPS`).
#[inline]
pub(super) fn normalize_age_vols(vols: &[(u32, f64)], total: f64) -> Vec<AgeEntry> {
    let mut out = Vec::with_capacity(vols.len());
    normalize_age_vols_into(vols, total, &mut out);
    out
}
