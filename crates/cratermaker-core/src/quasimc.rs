//! Quasi-Monte Carlo crater sequence isotonic regression, epoch-window sampling,
//! population merging, and protected-zone exclusion masks.

use crate::production::ProductionModel;
use crate::rng::{SimRng, normal, truncated_normal, uniform};
use crate::surface::geodesy::compute_one_distance;
use crate::{CratermakerError, Result};
use std::collections::BTreeMap;

/// Reference diameter (m) defining `N(1)` (`D = 1 km`).
pub const DSTD_M: f64 = 1000.0;

/// Spherical exclusion zone protecting a region from stochastic impacts larger than `max_diameter`.
#[derive(Clone, Copy, Debug)]
pub struct ProtectedZone {
    /// Center longitude (degrees).
    pub lon_deg: f64,
    /// Center latitude (degrees).
    pub lat_deg: f64,
    /// Protected zone radius (m).
    pub radius: f64,
    /// Maximum stochastic diameter (m) permitted inside the zone.
    pub max_diameter: f64,
    /// Exterior standoff multiplier in units of impact crater radius (`D / 2`).
    pub standoff_radii: f64,
    /// Optional start age (My before present) of the protection window.
    pub time_start: Option<f64>,
    /// Optional end age (My before present) of the protection window.
    pub time_end: Option<f64>,
}

/// Return a boolean mask (`true` where blocked) for impacts excluded by at least one [`ProtectedZone`].
pub fn protected_zone_mask(
    diameters: &[f64],
    lons_deg: &[f64],
    lats_deg: &[f64],
    times: Option<&[f64]>,
    zones: &[ProtectedZone],
    body_radius: f64,
) -> Result<Vec<bool>> {
    let n = diameters.len();
    if lons_deg.len() != n || lats_deg.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "diameters, lons_deg, and lats_deg must have the same length".into(),
        ));
    }
    if let Some(t) = times
        && t.len() != n
    {
        return Err(CratermakerError::DimensionMismatch(
            "times must match diameters length".into(),
        ));
    }
    let mut blocked = vec![false; n];
    if zones.is_empty() || n == 0 {
        return Ok(blocked);
    }

    let lons_rad: Vec<f64> = lons_deg.iter().map(|&v| v.to_radians()).collect();
    let lats_rad: Vec<f64> = lats_deg.iter().map(|&v| v.to_radians()).collect();

    for zone in zones {
        let lon0 = zone.lon_deg.to_radians();
        let lat0 = zone.lat_deg.to_radians();

        for i in 0..n {
            if blocked[i] || diameters[i] <= zone.max_diameter {
                continue;
            }
            if let Some(t_arr) = times {
                let ti = t_arr[i];
                if let Some(ts) = zone.time_start
                    && ti > ts
                {
                    continue;
                }
                if let Some(te) = zone.time_end
                    && ti < te
                {
                    continue;
                }
            }
            let dist = compute_one_distance(lon0, lat0, lons_rad[i], lats_rad[i], body_radius);
            let allowed = zone.radius + zone.standoff_radii * 0.5 * diameters[i];
            if dist <= allowed {
                blocked[i] = true;
            }
        }
    }
    Ok(blocked)
}

/// Merge stochastic (`rng_*`) and Quasi-Monte Carlo (`qmc_*`) populations in 1-for-1 diameter order
/// (appending protected-zone QMC craters directly) and return `(is_qmc, original_index)` sorted
/// in descending order of emplacement age.
pub fn quasimc_merge_order(
    rng_diameters: &[f64],
    rng_times: &[f64],
    qmc_diameters: &[f64],
    qmc_times: &[f64],
    qmc_in_zone: &[bool],
) -> Result<Vec<(bool, usize)>> {
    if rng_diameters.len() != rng_times.len() {
        return Err(CratermakerError::DimensionMismatch(
            "rng_diameters and rng_times must have the same length".into(),
        ));
    }
    if qmc_diameters.len() != qmc_times.len() || qmc_diameters.len() != qmc_in_zone.len() {
        return Err(CratermakerError::DimensionMismatch(
            "qmc_diameters, qmc_times, and qmc_in_zone must have the same length".into(),
        ));
    }

    let mut rng_order: Vec<usize> = (0..rng_diameters.len()).collect();
    rng_order.sort_by(|&a, &b| rng_diameters[a].total_cmp(&rng_diameters[b]));

    let mut qmc_order: Vec<usize> = (0..qmc_diameters.len()).collect();
    qmc_order.sort_by(|&a, &b| qmc_diameters[a].total_cmp(&qmc_diameters[b]));

    let mut direct_qmc = Vec::new();
    let mut swap_qmc = Vec::new();
    for idx in qmc_order {
        if qmc_in_zone[idx] {
            direct_qmc.push(idx);
        } else {
            swap_qmc.push(idx);
        }
    }

    let mut merged: Vec<(bool, usize)> =
        Vec::with_capacity(rng_order.len() + swap_qmc.len() + direct_qmc.len());
    let mut qidx = 0usize;
    let n_swap = swap_qmc.len();
    for r_idx in rng_order {
        if qidx < n_swap {
            let q_idx = swap_qmc[qidx];
            if rng_diameters[r_idx] < qmc_diameters[q_idx] {
                merged.push((false, r_idx));
            } else {
                merged.push((true, q_idx));
                qidx += 1;
            }
        } else {
            merged.push((false, r_idx));
        }
    }
    while qidx < n_swap {
        merged.push((true, swap_qmc[qidx]));
        qidx += 1;
    }
    for q_idx in direct_qmc {
        merged.push((true, q_idx));
    }

    merged.sort_by(|&(q_a, idx_a), &(q_b, idx_b)| {
        let t_a = if q_a {
            qmc_times[idx_a]
        } else {
            rng_times[idx_a]
        };
        let t_b = if q_b {
            qmc_times[idx_b]
        } else {
            rng_times[idx_b]
        };
        t_b.total_cmp(&t_a)
    });
    Ok(merged)
}

/// Raw chronological anchor metadata on a single Quasi-Monte Carlo crater.
#[derive(Clone, Copy, Debug)]
pub enum RawQuasiMcAnchor {
    /// No direct `production_ND` or `production_time` (must carry `production_sequence`).
    Unanchored,
    /// Cumulative density anchor at an arbitrary reference diameter in SI units.
    Nd {
        /// Reference crater diameter (m) at which cumulative density is measured.
        prod_diam_m: f64,
        /// Mean cumulative crater density `N(>D)` (`m^-2`).
        nmean_si: f64,
        /// 1-sigma uncertainty in cumulative crater density (`m^-2`).
        nsig_si: f64,
    },
    /// Pre-converted `N(1)` cumulative density `(n1_mean, n1_sig)` at `D = 1 km` (`m^-2`).
    N1 {
        /// Mean cumulative density `N(1)` (`m^-2`).
        n1_mean: f64,
        /// 1-sigma uncertainty in `N(1)` (`m^-2`).
        n1_sig: f64,
    },
    /// Direct emplacement age `(tmean, tsig)` in My before present.
    Time {
        /// Mean emplacement age (My before present).
        tmean: f64,
        /// 1-sigma uncertainty in emplacement age (My).
        tsig: f64,
    },
}

/// Input record for solving Quasi-Monte Carlo crater emplacement ages.
#[derive(Clone, Copy, Debug)]
pub struct QuasiMcRecord {
    /// Optional stratigraphic sequence index (smaller sequence numbers are older).
    pub sequence: Option<i64>,
    /// Chronological anchor constraint for this crater.
    pub anchor: RawQuasiMcAnchor,
}

#[derive(Clone, Copy, Debug)]
enum ResolvedAnchor {
    Unanchored,
    N1 { nmean: f64, nsig: f64 },
    Time { tmean: f64, tsig: f64 },
}

fn n1_from_nd_model(
    model: &ProductionModel,
    diameter: f64,
    number: f64,
    sigma: f64,
) -> Result<(f64, f64)> {
    let t_max = model.valid_time().1;
    let n_max = t_max.map_or(f64::INFINITY, |tm| model.function(diameter, tm, 0.0));
    let n1_max = t_max.map_or(f64::INFINITY, |tm| model.function(DSTD_M, tm, 0.0));
    let to_n1 = |n: f64| -> Result<f64> {
        if n <= 0.0 {
            return Ok(0.0);
        }
        if n >= n_max {
            return Ok(n * n1_max / n_max);
        }
        let age = model.age_from_d_n(diameter, n)?;
        Ok(model.function(DSTD_M, age, 0.0))
    };
    let n1 = to_n1(number)?;
    let sig1 = if sigma > 0.0 {
        to_n1(number + sigma)? - n1
    } else {
        0.0
    };
    Ok((n1, sig1))
}

fn sequence_is_consistent(times: &[Option<f64>], groups: &BTreeMap<i64, Vec<usize>>) -> bool {
    let seqs: Vec<&Vec<usize>> = groups.values().collect();
    for grp in &seqs {
        if grp.iter().any(|&i| times[i].is_none()) {
            return false;
        }
    }
    for pair in seqs.windows(2) {
        let lo_min = pair[0]
            .iter()
            .filter_map(|&i| times[i])
            .fold(f64::INFINITY, f64::min);
        let hi_max = pair[1]
            .iter()
            .filter_map(|&i| times[i])
            .fold(f64::NEG_INFINITY, f64::max);
        if lo_min < hi_max || lo_min.is_nan() || hi_max.is_nan() {
            return false;
        }
    }
    true
}

/// Solve Quasi-Monte Carlo emplacement ages (My) using Pool-Adjacent-Violators isotonic regression,
/// non-overlapping epoch walls, anchored rejection sampling, and unanchored gap partitioning.
pub fn solve_quasimc_times_with<FN, FA>(
    rng: &mut SimRng,
    records: &[QuasiMcRecord],
    valid_time_max: Option<f64>,
    mut n1_from_age: FN,
    mut age_from_n1: FA,
) -> Result<Vec<f64>>
where
    FN: FnMut(f64) -> Result<f64>,
    FA: FnMut(f64) -> Result<f64>,
{
    if records.is_empty() {
        return Ok(Vec::new());
    }
    let max_valid_n1 = match valid_time_max {
        Some(tm) => n1_from_age(tm)? * (1.0 - 1e-12),
        None => f64::INFINITY,
    };

    let mut anchors = Vec::with_capacity(records.len());
    for rec in records {
        let res = match rec.anchor {
            RawQuasiMcAnchor::Unanchored => ResolvedAnchor::Unanchored,
            RawQuasiMcAnchor::N1 { n1_mean, n1_sig } => ResolvedAnchor::N1 {
                nmean: n1_mean,
                nsig: n1_sig,
            },
            RawQuasiMcAnchor::Time { tmean, tsig } => ResolvedAnchor::Time { tmean, tsig },
            RawQuasiMcAnchor::Nd { .. } => {
                return Err(CratermakerError::InvalidInput(
                    "RawQuasiMcAnchor::Nd must be resolved to N1 before solve_quasimc_times_with"
                        .into(),
                ));
            }
        };
        anchors.push(res);
    }

    let mut untagged_idx = Vec::new();
    let mut tagged_idx = Vec::new();
    let mut sequence_groups: BTreeMap<i64, Vec<usize>> = BTreeMap::new();

    for (i, rec) in records.iter().enumerate() {
        match rec.sequence {
            None => untagged_idx.push(i),
            Some(s) => {
                tagged_idx.push(i);
                sequence_groups.entry(s).or_default().push(i);
            }
        }
    }

    // Compute isotonic N(1) walls across anchored sequence groups
    let mut anchored_extents: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
    let mut companion_stats: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
    let mut anchored_seqs: Vec<i64> = Vec::new();

    if let Some((&lowest_seq, _)) = sequence_groups.iter().next() {
        let mut orig_nmean: BTreeMap<i64, f64> = BTreeMap::new();
        let mut orig_nsig: BTreeMap<i64, f64> = BTreeMap::new();

        for (&s, idxs) in &sequence_groups {
            let mut n_list = Vec::new();
            let mut sig_list = Vec::new();
            for &i in idxs {
                match anchors[i] {
                    ResolvedAnchor::Unanchored => {}
                    ResolvedAnchor::N1 { nmean, nsig } => {
                        n_list.push(nmean);
                        sig_list.push(nsig);
                    }
                    ResolvedAnchor::Time { tmean, tsig } => {
                        let tlo = (tmean - tsig).max(0.0);
                        let thi = match valid_time_max {
                            Some(tm) => (tmean + tsig).min(tm),
                            None => tmean + tsig,
                        };
                        let nlo = n1_from_age(tlo)?;
                        let nhi = n1_from_age(thi)?;
                        n_list.push(0.5 * (nhi + nlo));
                        sig_list.push(0.5 * (nhi - nlo).abs());
                    }
                }
            }
            if !n_list.is_empty() {
                anchored_seqs.push(s);
                let len_f = n_list.len() as f64;
                let mean = n_list.iter().sum::<f64>() / len_f;
                let sum_sq_err: f64 = sig_list.iter().map(|&v| v * v).sum();
                let mean_err = sum_sq_err.sqrt() / len_f;
                let group_spread = if n_list.len() > 1 {
                    let var = n_list
                        .iter()
                        .map(|&v| {
                            let d = v - mean;
                            d * d
                        })
                        .sum::<f64>()
                        / len_f;
                    var.max(0.0).sqrt()
                } else {
                    0.0
                };
                orig_nmean.insert(s, mean);
                orig_nsig.insert(s, mean_err.hypot(group_spread));
            } else if s == lowest_seq {
                return Err(CratermakerError::InvalidInput(
                    "At least one crater with the lowest production_sequence number must have either a production_time or production_ND value"
                        .into(),
                ));
            }
        }

        // Pool-Adjacent-Violators (isotonic non-increasing) across anchored groups
        let mut blocks: Vec<Vec<usize>> = Vec::new();
        let mut block_means: Vec<f64> = Vec::new();
        let mut block_weights: Vec<f64> = Vec::new();

        for (k_idx, &s) in anchored_seqs.iter().enumerate() {
            let nm = orig_nmean[&s];
            let ns = orig_nsig[&s];
            let sig_eff = ns.max((nm * 1e-6).max(1e-18));
            let w = 1.0 / (sig_eff * sig_eff);
            blocks.push(vec![k_idx]);
            block_means.push(nm);
            block_weights.push(w);
            while blocks.len() >= 2
                && block_means[block_means.len() - 2] < block_means[block_means.len() - 1]
            {
                let last = blocks.len() - 1;
                let w_tot = block_weights[last - 1] + block_weights[last];
                let m_pool = (block_weights[last - 1] * block_means[last - 1]
                    + block_weights[last] * block_means[last])
                    / w_tot;
                let popped_blk = blocks.pop().unwrap();
                blocks[last - 1].extend(popped_blk);
                block_means.pop();
                block_means[last - 1] = m_pool;
                block_weights.pop();
                block_weights[last - 1] = w_tot;
            }
        }

        let n_anch = anchored_seqs.len();
        let mut m_vals = vec![0.0_f64; n_anch];
        let mut prev_floor = max_valid_n1;
        for (b_idx, (blk, &m_pool)) in blocks.iter().zip(&block_means).enumerate() {
            if blk.len() == 1 {
                let val = m_pool.max(0.0).min(prev_floor);
                m_vals[blk[0]] = val;
                prev_floor = val;
            } else {
                let sig_pool = blk
                    .iter()
                    .map(|&j| orig_nsig[&anchored_seqs[j]])
                    .sum::<f64>()
                    / blk.len() as f64;
                let mut hi_pool = (m_pool + sig_pool).min(prev_floor);
                let next_ceil = if b_idx + 1 < block_means.len() {
                    block_means[b_idx + 1]
                } else {
                    0.0
                };
                let mut lo_pool = (m_pool - sig_pool).max(next_ceil).max(0.0);
                if hi_pool < lo_pool {
                    let v = m_pool.max(0.0).min(prev_floor);
                    hi_pool = v;
                    lo_pool = v;
                }
                let m_len = blk.len();
                for (sub_j, &k_idx) in blk.iter().enumerate() {
                    let e0 = hi_pool + (lo_pool - hi_pool) * (sub_j as f64 / m_len as f64);
                    let e1 = hi_pool + (lo_pool - hi_pool) * ((sub_j + 1) as f64 / m_len as f64);
                    m_vals[k_idx] = 0.5 * (e0 + e1);
                }
                prev_floor = m_vals[*blk.last().unwrap()];
            }
        }

        let mut walls = vec![0.0_f64; n_anch + 1];
        if n_anch > 0 {
            let sig_first = orig_nsig[&anchored_seqs[0]];
            walls[0] = if sig_first > 0.0 {
                (m_vals[0] + 3.0 * sig_first).min(max_valid_n1)
            } else {
                m_vals[0].min(max_valid_n1)
            };
            walls[n_anch] = 0.0;
            for k in 1..n_anch {
                let sig_prev = orig_nsig[&anchored_seqs[k - 1]];
                let sig_curr = orig_nsig[&anchored_seqs[k]];
                let lo_prev = (m_vals[k - 1] - sig_prev).max(0.0);
                let hi_curr = m_vals[k] + sig_curr;
                let raw_wall = if lo_prev >= hi_curr {
                    0.5 * (lo_prev + hi_curr)
                } else if sig_prev + sig_curr > 0.0 {
                    (sig_curr * m_vals[k - 1] + sig_prev * m_vals[k]) / (sig_prev + sig_curr)
                } else {
                    0.5 * (m_vals[k - 1] + m_vals[k])
                };
                walls[k] = raw_wall.clamp(m_vals[k], m_vals[k - 1].min(walls[k - 1]));
            }

            for (k, &s) in anchored_seqs.iter().enumerate() {
                let nlo = walls[k + 1].max(0.0);
                let nhi = walls[k].max(nlo);
                anchored_extents.insert(s, (nlo, nhi));
                companion_stats.insert(s, (m_vals[k].clamp(nlo, nhi), orig_nsig[&s]));
            }
        }
    }

    // Precompute age extents `(seq_tlo, seq_thi)` for each anchored sequence so we don't repeat root-finds per crater/attempt
    let mut anchored_time_extents: BTreeMap<i64, (f64, f64)> = BTreeMap::new();
    for (&s, &(raw_nlo, raw_nhi)) in &anchored_extents {
        let seq_nlo = raw_nlo.clamp(0.0, max_valid_n1);
        let seq_nhi = raw_nhi.max(seq_nlo).clamp(0.0, max_valid_n1);
        let tlo = if seq_nlo > 0.0 {
            age_from_n1(seq_nlo)?
        } else {
            0.0
        };
        let thi = if seq_nhi > 0.0 {
            age_from_n1(seq_nhi)?
        } else {
            0.0
        };
        anchored_time_extents.insert(s, (tlo, thi));
    }

    let mut draw_one = |idx: usize, use_extents: bool, rng_ref: &mut SimRng| -> Result<f64> {
        let seq = records[idx].sequence;
        let seq_info = if use_extents {
            if let Some(s) = seq {
                let (raw_nlo, raw_nhi) = anchored_extents[&s];
                let seq_nlo = raw_nlo.clamp(0.0, max_valid_n1);
                let seq_nhi = raw_nhi.max(seq_nlo).clamp(0.0, max_valid_n1);
                let seq_nmean = 0.5 * (seq_nlo + seq_nhi);
                let mut seq_nsig = 0.5 * (seq_nhi - seq_nlo);
                if seq_nmean <= 0.0 || seq_nsig / seq_nmean < 1e-12 {
                    seq_nsig = 0.0;
                }
                let (seq_tlo, seq_thi) = anchored_time_extents[&s];
                let seq_tmean = 0.5 * (seq_tlo + seq_thi);
                let mut seq_tsig = 0.5 * (seq_thi - seq_tlo);
                if seq_tmean <= 0.0 || seq_tsig / seq_tmean < 1e-12 {
                    seq_tsig = 0.0;
                }
                Some((
                    s, seq_nlo, seq_nhi, seq_nmean, seq_nsig, seq_tlo, seq_thi, seq_tsig,
                ))
            } else {
                None
            }
        } else {
            None
        };

        match anchors[idx] {
            ResolvedAnchor::Unanchored => {
                let Some((s, seq_nlo, seq_nhi, seq_nmean, seq_nsig, _, _, _)) = seq_info else {
                    return Err(CratermakerError::InvalidInput(
                        "Craters without production_time or production_ND need a production_sequence and sequence_extents"
                            .into(),
                    ));
                };
                let (c_mean, c_sig) = companion_stats
                    .get(&s)
                    .copied()
                    .unwrap_or((seq_nmean, seq_nsig));
                let mut nval = if c_sig > 0.0 && seq_nsig > 0.0 {
                    truncated_normal(rng_ref, c_mean, c_sig, seq_nlo, seq_nhi)?
                } else {
                    c_mean.clamp(seq_nlo, seq_nhi)
                };
                nval = nval.clamp(0.0, max_valid_n1);
                if nval > 0.0 {
                    age_from_n1(nval)
                } else {
                    Ok(0.0)
                }
            }
            ResolvedAnchor::N1 { nmean, nsig } => {
                let mut nval = if let Some((_, seq_nlo, seq_nhi, _, seq_nsig, _, _, _)) = seq_info {
                    if nsig > 0.0 && seq_nsig > 0.0 {
                        truncated_normal(rng_ref, nmean, nsig, seq_nlo, seq_nhi)?
                    } else {
                        nmean.clamp(seq_nlo, seq_nhi)
                    }
                } else if nsig > 0.0 {
                    normal(rng_ref, nmean, nsig)
                } else {
                    nmean
                };
                nval = nval.clamp(0.0, max_valid_n1);
                if nval > 0.0 {
                    age_from_n1(nval)
                } else {
                    Ok(0.0)
                }
            }
            ResolvedAnchor::Time { tmean, tsig } => {
                let t = if let Some((_, _, _, _, _, seq_tlo, seq_thi, seq_tsig)) = seq_info {
                    if tsig > 0.0 && seq_tsig > 0.0 {
                        truncated_normal(rng_ref, tmean, tsig, seq_tlo, seq_thi)?
                    } else {
                        tmean.clamp(seq_tlo, seq_thi)
                    }
                } else if tsig > 0.0 {
                    normal(rng_ref, tmean, tsig)
                } else {
                    tmean
                };
                Ok(t.max(0.0))
            }
        }
    };

    let mut times: Vec<Option<f64>> = vec![None; records.len()];
    for &i in &untagged_idx {
        times[i] = Some(draw_one(i, false, rng)?);
    }

    if !tagged_idx.is_empty() {
        let mut anchored_groups: BTreeMap<i64, Vec<usize>> = BTreeMap::new();
        for &s in &anchored_seqs {
            anchored_groups.insert(s, sequence_groups[&s].clone());
        }

        let mut ok = false;
        for _ in 0..200 {
            for &s in &anchored_seqs {
                for &i in &sequence_groups[&s] {
                    times[i] = Some(draw_one(i, true, rng)?);
                }
            }
            if sequence_is_consistent(&times, &anchored_groups) {
                ok = true;
                break;
            }
        }
        if !ok {
            return Err(CratermakerError::ConvergenceFailure(
                "Could not satisfy production_sequence ordering constraints".into(),
            ));
        }

        // Stage 2: Draw purely unanchored sequence groups across realized N(1) epoch windows
        let all_seqs: Vec<i64> = sequence_groups.keys().copied().collect();
        let mut pos = 0usize;
        while pos < all_seqs.len() {
            if anchored_extents.contains_key(&all_seqs[pos]) {
                pos += 1;
                continue;
            }
            let gap_start = pos;
            while pos < all_seqs.len() && !anchored_extents.contains_key(&all_seqs[pos]) {
                pos += 1;
            }
            let gap_seqs = &all_seqs[gap_start..pos];
            let s_left = all_seqs[gap_start - 1];
            let t_hi = sequence_groups[&s_left]
                .iter()
                .filter_map(|&i| times[i])
                .fold(f64::INFINITY, f64::min);
            let n_hi = n1_from_age(t_hi)?.clamp(0.0, max_valid_n1);

            let (t_lo_bound, sub_walls): (f64, Vec<f64>) = if pos < all_seqs.len() {
                let s_right = all_seqs[pos];
                let t_lo = sequence_groups[&s_right]
                    .iter()
                    .filter_map(|&i| times[i])
                    .fold(f64::NEG_INFINITY, f64::max);
                let n_lo = if t_lo > 0.0 {
                    n1_from_age(t_lo)?.clamp(0.0, n_hi)
                } else {
                    0.0
                };
                let mut wall_keys = Vec::with_capacity(gap_seqs.len() + 1);
                wall_keys.push(s_left as f64);
                for pair in gap_seqs.windows(2) {
                    wall_keys.push(0.5 * (pair[0] as f64 + pair[1] as f64));
                }
                wall_keys.push(s_right as f64);
                let denom = (s_right - s_left) as f64;
                let sw = wall_keys
                    .into_iter()
                    .map(|wk| {
                        let frac = ((wk - s_left as f64) / denom).clamp(0.0, 1.0);
                        n_hi + frac * (n_lo - n_hi)
                    })
                    .collect();
                (t_lo, sw)
            } else {
                let m_len = gap_seqs.len();
                let sw = (0..=m_len)
                    .map(|j| n_hi * (1.0 - j as f64 / m_len as f64))
                    .collect();
                (0.0, sw)
            };

            for (g_idx, &s_gap) in gap_seqs.iter().enumerate() {
                let sub_nhi = sub_walls[g_idx].max(sub_walls[g_idx + 1]);
                let sub_nlo = sub_walls[g_idx].min(sub_walls[g_idx + 1]).max(0.0);
                let idxs = &sequence_groups[&s_gap];
                let n_draws: Vec<f64> = if sub_nhi > sub_nlo {
                    (0..idxs.len())
                        .map(|_| uniform(rng, sub_nlo, sub_nhi))
                        .collect()
                } else {
                    vec![sub_nlo; idxs.len()]
                };
                for (&i_crater, &nd) in idxs.iter().zip(&n_draws) {
                    let t_val = if nd > 0.0 {
                        age_from_n1(nd.clamp(0.0, max_valid_n1))?.clamp(t_lo_bound, t_hi)
                    } else {
                        0.0
                    };
                    times[i_crater] = Some(t_val);
                }
            }
        }

        if !sequence_is_consistent(&times, &sequence_groups) {
            return Err(CratermakerError::ConvergenceFailure(
                "Could not satisfy production_sequence ordering constraints".into(),
            ));
        }
    }

    times
        .into_iter()
        .map(|opt| {
            opt.ok_or_else(|| {
                CratermakerError::InvalidInput("QuasiMC crater failed to receive an age".into())
            })
        })
        .collect()
}

/// Solve Quasi-Monte Carlo emplacement ages directly against a built-in [`ProductionModel`].
pub fn solve_quasimc_times_model(
    rng: &mut SimRng,
    model: &ProductionModel,
    records: &[QuasiMcRecord],
) -> Result<Vec<f64>> {
    let mut resolved = Vec::with_capacity(records.len());
    for rec in records {
        let anchor = match rec.anchor {
            RawQuasiMcAnchor::Nd {
                prod_diam_m,
                nmean_si,
                nsig_si,
            } => {
                let (n1_mean, n1_sig) = n1_from_nd_model(model, prod_diam_m, nmean_si, nsig_si)?;
                RawQuasiMcAnchor::N1 { n1_mean, n1_sig }
            }
            other => other,
        };
        resolved.push(QuasiMcRecord {
            sequence: rec.sequence,
            anchor,
        });
    }
    solve_quasimc_times_with(
        rng,
        &resolved,
        model.valid_time().1,
        |t| Ok(model.function(DSTD_M, t, 0.0)),
        |n| model.age_from_d_n(DSTD_M, n),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn protected_zone_excludes_large_impacts_with_standoff() {
        let zones = [ProtectedZone {
            lon_deg: 0.0,
            lat_deg: 0.0,
            radius: 100e3,
            max_diameter: 10e3,
            standoff_radii: 2.0,
            time_start: Some(3000.0),
            time_end: Some(1000.0),
        }];
        // D = 20 km -> allowed = 100 km + 2 * 10 km = 120 km
        let mask = protected_zone_mask(
            &[5e3, 20e3, 20e3, 20e3],
            &[0.0, 0.0, 3.8, 0.0],
            &[0.0, 0.0, 0.0, 0.0],
            Some(&[2000.0, 2000.0, 2000.0, 3500.0]),
            &zones,
            1737.53e3,
        )
        .unwrap();
        assert_eq!(mask, vec![false, true, true, false]);
    }

    #[test]
    fn merge_order_and_pav_isotonic_age_solver() {
        use rand::SeedableRng;

        // Swap-mode QMC crater (qmc_in_zone = false) replaces the matching >=20 km random crater,
        // then merges oldest-to-youngest.
        let order = quasimc_merge_order(
            &[25e3, 5e3],
            &[3000.0, 1000.0],
            &[20e3],
            &[2000.0],
            &[false],
        )
        .unwrap();
        assert_eq!(order, vec![(true, 0), (false, 1)]);

        // PAV isotonic solver resolves inverted sequence anchors cleanly
        let model = ProductionModel::neukum("Moon").unwrap();
        let mut rng = SimRng::seed_from_u64(99);
        let records = vec![
            QuasiMcRecord {
                sequence: Some(1),
                anchor: RawQuasiMcAnchor::Time {
                    tmean: 3800.0,
                    tsig: 50.0,
                },
            },
            QuasiMcRecord {
                sequence: Some(2),
                anchor: RawQuasiMcAnchor::Time {
                    // Inverted nominal age (3900 > 3800) triggers PAV pooling
                    tmean: 3900.0,
                    tsig: 50.0,
                },
            },
            QuasiMcRecord {
                sequence: Some(3),
                anchor: RawQuasiMcAnchor::Unanchored,
            },
        ];
        let times = solve_quasimc_times_model(&mut rng, &model, &records).unwrap();
        assert_eq!(times.len(), 3);
        assert!(times[0] >= times[1] && times[1] >= times[2] && times[2] >= 0.0);

        // Missing anchor on the lowest sequence number must return InvalidInput
        let bad_records = vec![QuasiMcRecord {
            sequence: Some(1),
            anchor: RawQuasiMcAnchor::Unanchored,
        }];
        assert!(solve_quasimc_times_model(&mut rng, &model, &bad_records).is_err());
    }
}
