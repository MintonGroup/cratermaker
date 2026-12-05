//! Crater excavation, Maxwell-Z ejecta deposition, melt-sheet ponding, and lateral edge transport.

use super::age::{
    AGE_ENTRY_EPS, AgeEntry, add_age_entry_in_place, add_vol_pairs_in_place, normalize_age_vols,
};
use super::column::FaceColumn;
use super::physics::{
    SecondaryMixingParams, ejected_melt_fraction, maxwell_z_melt_u,
    maxwell_z_streamtube_melt_fraction,
};
use super::types::{
    AgeBinConfig, CraterEventInfo, GlassProductionConfig, TransportMode, non_positive_or_nan,
};
use ndarray::ArrayView1;

/// Configuration passed into [`apply_crater_transport`] for a single crater.
#[derive(Clone, Debug)]
pub struct CraterTransportConfig {
    pub n_materials: usize,
    pub merge_tolerance: f64,
    pub min_layer_thickness: f64,
    pub max_layers_per_face: usize,
    pub transport_mode: TransportMode,
    /// Secondary-crater / ballistic-sedimentation mixing multiplier (`z_sec = factor * sqrt(2 * K_c)`).
    pub secondary_mixing_factor: f64,
    /// Minton et al. (2019) -> Costello et al. (2018, 2020) secondary-gardening conversion parameters.
    pub secondary_mixing_params: SecondaryMixingParams,
    /// Optional age-binning configuration.
    pub age_bin_config: Option<AgeBinConfig>,
    /// Impact glass spherule production & shock/melt destruction rules.
    pub glass_productions: Vec<GlassProductionConfig>,
    /// Optional registered material ID into which emplaced crater ejecta is converted.
    pub ejecta_material_id: Option<usize>,
    /// Optional registered material ID into which crater floor breccia lenses are converted.
    pub breccia_material_id: Option<usize>,
    /// Whether `ejecta_material_id` has age tracking enabled.
    pub ejecta_track_age: bool,
    /// Whether `breccia_material_id` has age tracking enabled.
    pub breccia_track_age: bool,
}

/// Apply crater excavation, floor breccia deposition, and ejecta deposition to a crater's local
/// face columns, including optional Huang et al. (2018) impact glass production & shock/melt destruction.
#[allow(clippy::too_many_arguments)]
pub fn apply_crater_transport(
    columns: &mut [FaceColumn],
    face_distance: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    crater_elevation_change: ArrayView1<'_, f64>,
    breccia_thickness: Option<ArrayView1<'_, f64>>,
    ejecta_thickness: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
    crater_event: Option<CraterEventInfo>,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 {
        return;
    }

    // Active glass rules with valid target material IDs
    let valid_glass_rules: Vec<GlassProductionConfig> = cfg
        .glass_productions
        .iter()
        .filter(|gp| gp.material_id < nm)
        .cloned()
        .collect();
    let glass_id_set: Vec<bool> = {
        let mut s = vec![false; nm];
        for gp in &valid_glass_rules {
            s[gp.material_id] = true;
        }
        s
    };

    // Precompute shock-destruction radius for each valid glass rule using each rule's own `melt_energy`
    let rule_r_shock: Vec<(GlassProductionConfig, f64)> = valid_glass_rules
        .iter()
        .map(|gp| {
            let r_s = match crater_event {
                Some(ev) => {
                    let fm = ev.melt_fraction_for(gp.melt_energy);
                    if fm > 0.0 {
                        let r_tc = if ev.transient_radius > 0.0 {
                            ev.transient_radius
                        } else {
                            0.85 * ev.radius
                        };
                        let r_melt = r_tc * fm.cbrt();
                        (gp.shock_radius_ratio * r_melt).min(r_tc)
                    } else {
                        0.0
                    }
                }
                None => 0.0,
            };
            (gp.clone(), r_s)
        })
        .collect();

    let event_age_bin: Option<u16> = match (cfg.age_bin_config, crater_event) {
        (Some(ab), Some(ev)) => ev.age_ma.and_then(|t| ab.bin_index(t)),
        _ => None,
    };
    let new_glass_bin: Option<u16> = if !valid_glass_rules.is_empty() {
        event_age_bin
    } else {
        None
    };
    let track_any_ages = cfg.age_bin_config.is_some();

    let destroy_shocked_glass =
        |f: usize, basement_id: usize, popped: &mut [f64], popped_ages: &mut Vec<(u32, f64)>| {
            for &(ref gp, r_shock) in &rule_r_shock {
                if face_distance[f] < r_shock && popped[gp.material_id] > 0.0 {
                    let destroyed = popped[gp.material_id];
                    popped[gp.material_id] = 0.0;
                    if !popped_ages.is_empty() {
                        let mid = gp.material_id as u32;
                        popped_ages.retain(|&(k, _)| (k >> 16) != mid);
                    }
                    let host = gp
                        .source_material_id
                        .filter(|&sid| sid < nm && !glass_id_set[sid])
                        .unwrap_or_else(|| {
                            if basement_id < nm && !glass_id_set[basement_id] {
                                basement_id
                            } else {
                                (0..nm).find(|&m| !glass_id_set[m]).unwrap_or(0)
                            }
                        });
                    popped[host] += destroyed;
                }
            }
        };

    // Measure cavity cut volume (dz < 0), structural rim uplift volume (dz > 0), and ejecta deposit volume.
    // Separating ballistically excavated upper cavity (`f_ej * |dz| -> ejecta`) from structurally displaced
    // lower cavity (`(1 - f_ej) * |dz| -> uplifted rim base`) eliminates artificial material sinks.
    let mut v_cut = 0.0_f64;
    let mut v_uplift = 0.0_f64;
    let mut v_dep = 0.0_f64;
    for f in 0..nf {
        let area = face_area[f];
        if non_positive_or_nan(area) {
            continue;
        }
        let dz = crater_elevation_change[f];
        if dz < 0.0 {
            v_cut += (-dz) * area;
        } else if dz > 0.0 {
            v_uplift += dz * area;
        }
        let et = ejecta_thickness[f];
        if et > 0.0 {
            v_dep += et * area;
        }
    }

    if non_positive_or_nan(v_cut) {
        return;
    }

    let f_ej = if non_positive_or_nan(v_dep) {
        0.0
    } else if v_dep < v_cut {
        (v_dep / v_cut).clamp(0.0, 1.0)
    } else {
        1.0
    };

    // 1. Excavate upper `f_ej * |dz|` into the ballistic ejecta stream, and displace lower
    //    `(1 - f_ej) * |dz|` into the structural rim uplift (`dz > 0`).
    struct ExcItem {
        dist: f64,
        vol_total: f64,
        vol_mat: Vec<f64>,
        vol_ages: Vec<(u32, f64)>,
    }

    let mut exc_items: Vec<ExcItem> = Vec::new();
    let mut total_exc_mat = vec![0.0_f64; nm];
    let mut total_exc_ages: Vec<(u32, f64)> = Vec::new();
    let mut total_exc_vol = 0.0_f64;

    let mut disp_mat = vec![0.0_f64; nm];
    let mut disp_ages: Vec<(u32, f64)> = Vec::new();
    let mut total_disp_vol = 0.0_f64;

    for f in 0..nf {
        let dz = crater_elevation_change[f];
        if dz < 0.0 {
            let depth = -dz;
            let area = face_area[f];
            if non_positive_or_nan(area) {
                continue;
            }
            let d_ej = depth * f_ej;
            let d_disp = depth - d_ej;
            let basement_id = columns[f].basement_id;

            if d_ej > 0.0 {
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(d_ej, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);

                let mut vol_mat = vec![0.0_f64; nm];
                let mut v_tot = 0.0;
                for m in 0..nm {
                    let vm = popped[m] * area;
                    vol_mat[m] = vm;
                    total_exc_mat[m] += vm;
                    v_tot += vm;
                }
                let vol_ages: Vec<(u32, f64)> = if track_any_ages && !popped_ages.is_empty() {
                    for (_, h) in &mut popped_ages {
                        *h *= area;
                    }
                    add_vol_pairs_in_place(&mut total_exc_ages, &popped_ages, 1.0);
                    popped_ages
                } else {
                    Vec::new()
                };
                if v_tot > 0.0 {
                    total_exc_vol += v_tot;
                    exc_items.push(ExcItem {
                        dist: face_distance[f],
                        vol_total: v_tot,
                        vol_mat,
                        vol_ages,
                    });
                }
            }

            if d_disp > 0.0 {
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(d_disp, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);
                for m in 0..nm {
                    let vm = popped[m] * area;
                    disp_mat[m] += vm;
                    total_disp_vol += vm;
                }
                if track_any_ages && !popped_ages.is_empty() {
                    add_vol_pairs_in_place(&mut disp_ages, &popped_ages, area);
                }
            }
        }
    }

    // Emplace structurally displaced deep-cavity rock at the base of uplifted rim columns (`dz > 0`).
    if v_uplift > 0.0 {
        if total_disp_vol > 0.0 {
            let disp_frac: Vec<f64> = disp_mat.iter().map(|&v| v / total_disp_vol).collect();
            let disp_age_fracs: Vec<AgeEntry> = if track_any_ages {
                normalize_age_vols(&disp_ages, total_disp_vol)
            } else {
                Vec::new()
            };
            for f in 0..nf {
                let dz = crater_elevation_change[f];
                if dz > 0.0 && face_area[f] > 0.0 {
                    columns[f].push_bottom_with_ages(
                        dz,
                        &disp_frac,
                        0.0,
                        &disp_age_fracs,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        } else {
            // Unconserved fallback (`v_dep >= v_cut`): thicken the local bottom unit rather than basement
            for f in 0..nf {
                let dz = crater_elevation_change[f];
                if dz > 0.0
                    && face_area[f] > 0.0
                    && let Some(bot) = columns[f].layers.first_mut()
                {
                    bot.thickness += dz;
                }
            }
        }
    }

    // 2. Floor breccia lens: volume-conserving in-cavity brecciation / slumping pool.
    if let Some(breccia) = breccia_thickness {
        let mut breccia_mat = vec![0.0_f64; nm];
        let mut breccia_ages: Vec<(u32, f64)> = Vec::new();
        let mut breccia_vol = 0.0_f64;
        for f in 0..nf {
            let bt = breccia[f];
            let area = face_area[f];
            if bt > 0.0 && area > 0.0 {
                let basement_id = columns[f].basement_id;
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(bt, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);
                for m in 0..nm {
                    let vm = popped[m] * area;
                    breccia_mat[m] += vm;
                    breccia_vol += vm;
                }
                if track_any_ages && !popped_ages.is_empty() {
                    add_vol_pairs_in_place(&mut breccia_ages, &popped_ages, area);
                }
            }
        }
        if breccia_vol > 0.0 {
            let (breccia_frac, breccia_age_fracs): (Vec<f64>, Vec<AgeEntry>) =
                if let Some(bid) = cfg.breccia_material_id.filter(|&id| id < nm) {
                    let mut frac = vec![0.0_f64; nm];
                    frac[bid] = 1.0;
                    let mut ages_out = Vec::new();
                    if cfg.breccia_track_age
                        && let Some(b) = event_age_bin
                    {
                        add_age_entry_in_place(&mut ages_out, bid, b, 1.0);
                    }
                    (frac, ages_out)
                } else {
                    let frac: Vec<f64> = breccia_mat.iter().map(|&v| v / breccia_vol).collect();
                    let ages_out: Vec<AgeEntry> = if track_any_ages {
                        normalize_age_vols(&breccia_ages, breccia_vol)
                    } else {
                        Vec::new()
                    };
                    (frac, ages_out)
                };
            for f in 0..nf {
                let bt = breccia[f];
                if bt > 0.0 {
                    columns[f].push_with_ages(
                        bt,
                        &breccia_frac,
                        1.0,
                        &breccia_age_fracs,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }

    if non_positive_or_nan(total_exc_vol) || non_positive_or_nan(v_dep) {
        return;
    }

    let mixed_frac: Vec<f64> = total_exc_mat.iter().map(|&v| v / total_exc_vol).collect();
    let mixed_ages: Vec<AgeEntry> = if track_any_ages {
        normalize_age_vols(&total_exc_ages, total_exc_vol)
    } else {
        Vec::new()
    };

    // Precompute streamtube-local distal glass/melt conversion parameters per matching production rule
    // (Huang et al., 2018 SI; Cintala & Grieve, 1998; Liu et al., 2022; Blevins et al., 2025a,b):
    // under `InvertedStratigraphy`, each deposit face receives the exact Maxwell Z=3 streamtube melt
    // fraction for its cumulative distal volume interval `[u0, u1]` (melt-rich distally, clast-rich
    // proximally, conserving total ejected melt volume `fm_ej * V_dep` to machine precision); under
    // `WellMixed`, the cavity-averaged rate `fm_ej * glass_fraction` is applied uniformly.
    struct ActiveGlassInjection {
        material_id: usize,
        source_material_id: Option<usize>,
        r_onset: f64,
        glass_fraction: f64,
        fm_ej: f64,
        u_m: f64,
        track_age: bool,
    }
    let mut active_injections: Vec<ActiveGlassInjection> = Vec::new();
    if let Some(ev) = crater_event {
        let claimed_by_named_rule = ev.crater_name_hash.is_some_and(|h| {
            valid_glass_rules
                .iter()
                .any(|gp| gp.crater_name_hash() == Some(h))
        });
        for gp in &valid_glass_rules {
            if let Some(rule_h) = gp.crater_name_hash() {
                if ev.crater_name_hash != Some(rule_h) {
                    continue;
                }
            } else if claimed_by_named_rule {
                continue;
            }
            if let Some(min_d) = gp.min_crater_distance
                && !ev.distance_from_local.is_some_and(|d| d >= min_d)
            {
                continue;
            }
            if let Some(max_d) = gp.max_crater_distance
                && !ev.distance_from_local.is_some_and(|d| d <= max_d)
            {
                continue;
            }
            if let Some(sid) = gp.source_material_id
                && (sid >= nm || glass_id_set[sid])
            {
                continue;
            }
            let fm = ev.melt_fraction_for(gp.melt_energy);
            let fm_ej = ejected_melt_fraction(fm);
            let glass_fraction = gp.glass_fraction.clamp(0.0, 1.0);
            if fm_ej > 0.0 && glass_fraction > 0.0 {
                active_injections.push(ActiveGlassInjection {
                    material_id: gp.material_id,
                    source_material_id: gp.source_material_id,
                    r_onset: gp.onset_radius_ratio * ev.radius,
                    glass_fraction,
                    fm_ej,
                    u_m: maxwell_z_melt_u(fm_ej),
                    track_age: gp.track_age,
                });
            }
        }
    }

    let has_source_specific_rules = active_injections
        .iter()
        .any(|inj| inj.source_material_id.is_some());

    let inject_new_glass = |dist: f64,
                            u_interval: Option<(f64, f64)>,
                            fracs: &mut Vec<f64>,
                            ages: &mut Vec<AgeEntry>| {
        if active_injections.is_empty() {
            return;
        }
        let any_eligible = active_injections.iter().any(|inj| dist >= inj.r_onset);
        if !any_eligible {
            return;
        }

        let rate_for = |inj: &ActiveGlassInjection| -> f64 {
            let melt_f = match u_interval {
                Some((u0, u1)) => maxwell_z_streamtube_melt_fraction(u0, u1, inj.u_m),
                None => inj.fm_ej,
            };
            (melt_f * inj.glass_fraction).clamp(0.0, 1.0)
        };

        // 1. Source-specific rules (`source_material_id = Some(sid)`)
        if has_source_specific_rules {
            let orig_fracs = fracs.clone();
            for sid in 0..nm {
                if glass_id_set[sid] || non_positive_or_nan(orig_fracs[sid]) {
                    continue;
                }
                let mut sum_conv = 0.0_f64;
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id == Some(sid) {
                        sum_conv += rate_for(inj);
                    }
                }
                if non_positive_or_nan(sum_conv) {
                    continue;
                }
                let scale = if sum_conv > 1.0 { 1.0 / sum_conv } else { 1.0 };
                let removed_frac = (sum_conv * scale).clamp(0.0, 1.0);
                let keep = (1.0 - removed_frac).max(0.0);
                fracs[sid] = orig_fracs[sid] * keep;
                if !ages.is_empty() {
                    let sid_u32 = sid as u32;
                    for e in ages.iter_mut() {
                        if (e.key >> 16) == sid_u32 {
                            e.val = ((e.val as f64) * keep) as f32;
                        }
                    }
                }
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id == Some(sid) {
                        let add = orig_fracs[sid] * (rate_for(inj) * scale);
                        fracs[inj.material_id] += add;
                        if inj.track_age
                            && let Some(b) = new_glass_bin
                        {
                            add_age_entry_in_place(ages, inj.material_id, b, add);
                        }
                    }
                }
            }
        }

        // 2. Bulk host-rock rules (`source_material_id = None`): convert proportionally from any
        //    remaining non-glass host rock while leaving surviving Zone II glasses untouched.
        let mut sum_bulk_conv = 0.0_f64;
        for inj in &active_injections {
            if dist >= inj.r_onset && inj.source_material_id.is_none() {
                sum_bulk_conv += rate_for(inj);
            }
        }
        if sum_bulk_conv > 0.0 {
            let host_sum: f64 = (0..nm)
                .filter(|&m| !glass_id_set[m])
                .map(|m| fracs[m])
                .sum();
            if host_sum > 0.0 {
                let scale = if sum_bulk_conv > 1.0 {
                    1.0 / sum_bulk_conv
                } else {
                    1.0
                };
                let removed_frac = (sum_bulk_conv * scale).clamp(0.0, 1.0);
                let keep = (1.0 - removed_frac).max(0.0);
                for m in 0..nm {
                    if !glass_id_set[m] {
                        fracs[m] *= keep;
                    }
                }
                if !ages.is_empty() {
                    for e in ages.iter_mut() {
                        let m = e.mat();
                        if m < nm && !glass_id_set[m] {
                            e.val = ((e.val as f64) * keep) as f32;
                        }
                    }
                }
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id.is_none() {
                        let add = host_sum * (rate_for(inj) * scale);
                        fracs[inj.material_id] += add;
                        if inj.track_age
                            && let Some(b) = new_glass_bin
                        {
                            add_age_entry_in_place(ages, inj.material_id, b, add);
                        }
                    }
                }
            }
        }
    };

    // Optional host-ejecta material conversion (preserving any pre-existing glass/melt if glass rules are active)
    let convert_ejecta_material = |fracs: &mut Vec<f64>, ages: &mut Vec<AgeEntry>| {
        if let Some(eid) = cfg.ejecta_material_id.filter(|&id| id < nm) {
            let mut host_sum = 0.0_f64;
            for m in 0..nm {
                if !glass_id_set[m] {
                    host_sum += fracs[m];
                    fracs[m] = 0.0;
                }
            }
            if host_sum > 0.0 {
                fracs[eid] += host_sum;
                if !ages.is_empty() {
                    ages.retain(|e| {
                        let mid = (e.key >> 16) as usize;
                        mid < nm && glass_id_set[mid]
                    });
                }
                if cfg.ejecta_track_age
                    && let Some(b) = event_age_bin
                {
                    add_age_entry_in_place(ages, eid, b, host_sum);
                }
            }
        }
    };

    // 3. Ejecta deposition
    match cfg.transport_mode {
        TransportMode::WellMixed => {
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    convert_ejecta_material(&mut fracs, &mut ages);
                    inject_new_glass(face_distance[f], None, &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        et,
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
        TransportMode::InvertedStratigraphy => {
            // Collect deposit faces
            let mut dep_faces: Vec<(usize, f64, f64)> = Vec::new();
            let mut total_dep_vol = 0.0_f64;
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let v = et * face_area[f];
                    if v > 0.0 {
                        total_dep_vol += v;
                        dep_faces.push((f, face_distance[f], v));
                    }
                }
            }
            if dep_faces.is_empty() || non_positive_or_nan(total_dep_vol) {
                return;
            }

            // Sort excavation items: inner/deepest (smallest r) first
            exc_items.sort_unstable_by(|a, b| a.dist.total_cmp(&b.dist));
            // Sort deposit faces: farthest/distal (largest r) first
            dep_faces.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));

            // Scale excavated volumes so total excavated stream == total deposited stream
            // (equals 1.0 whenever `v_dep <= v_cut`, preserving 100% of surficial layers).
            let scale = total_dep_vol / total_exc_vol;
            let mut exc_idx = 0usize;
            let mut exc_rem = exc_items[0].vol_total * scale;
            let mut cum_dep_vol = 0.0_f64;
            let mut dep_frac = vec![0.0_f64; nm];
            let mut dep_age_vols: Vec<(u32, f64)> = Vec::new();
            let mut dep_ages: Vec<AgeEntry> = Vec::new();

            for (f, dist, dep_vol) in dep_faces {
                let u0 = cum_dep_vol / total_dep_vol;
                cum_dep_vol += dep_vol;
                let u1 = (cum_dep_vol / total_dep_vol).min(1.0);

                dep_frac.fill(0.0);
                dep_age_vols.clear();
                let mut need = dep_vol;
                while need > 0.0 && exc_idx < exc_items.len() {
                    let take = need.min(exc_rem);
                    let item = &exc_items[exc_idx];
                    let item_tot = item.vol_total;
                    if item_tot > 0.0 {
                        let ratio = take / item_tot;
                        for (df, &vm) in dep_frac.iter_mut().zip(item.vol_mat.iter()) {
                            *df += vm * ratio;
                        }
                        if track_any_ages && !item.vol_ages.is_empty() {
                            add_vol_pairs_in_place(&mut dep_age_vols, &item.vol_ages, ratio);
                        }
                    }
                    need -= take;
                    exc_rem -= take;
                    if exc_rem <= 1e-15 * total_dep_vol {
                        exc_idx += 1;
                        if exc_idx < exc_items.len() {
                            exc_rem = exc_items[exc_idx].vol_total * scale;
                        }
                    }
                }
                // Normalize dep_frac & dep_ages, inject newly formed melt/glass via Maxwell Z=3
                // streamtube melt fraction for `[u0, u1]` if dist >= r_onset, and push
                let fsum: f64 = dep_frac.iter().sum();
                if fsum > 0.0 {
                    let inv = 1.0 / fsum;
                    for v in &mut dep_frac {
                        *v *= inv;
                    }
                    dep_ages.clear();
                    if !dep_age_vols.is_empty() {
                        for &(key, v) in &dep_age_vols {
                            let fv = (v * inv) as f32;
                            if fv > AGE_ENTRY_EPS {
                                dep_ages.push(AgeEntry { key, val: fv });
                            }
                        }
                    }
                    convert_ejecta_material(&mut dep_frac, &mut dep_ages);
                    inject_new_glass(dist, Some((u0, u1)), &mut dep_frac, &mut dep_ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &dep_frac,
                        1.0,
                        &dep_ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                } else {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    inject_new_glass(dist, Some((u0, u1)), &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }
}

/// Emplace the retained interior impact melt volume `(f_m - f_{m,ej}) * V_tc * glass_fraction`
/// as a coherent (`fragmented_fraction = 0.0`) melt sheet ponded in the lowest elevation contours
/// of the crater floor on top of the floor breccia lens.
///
/// Uses exact hypsometric water-filling across interior faces (`face_distance[f] < ev.radius`)
/// so the melt sheet naturally fills the flat crater floor and laps around any central peak,
/// peak ring, or crater walls without overflowing the rim. Does not alter `face_elevation`;
/// instead replaces the top `h_melt = z_pool - z_f` meters of each submerged column in-place with
/// coherent impact melt. Returns the list of face indices where coherent melt was emplaced.
pub fn apply_interior_melt_sheet(
    columns: &mut [FaceColumn],
    face_distance: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_elevation: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
    crater_event: Option<CraterEventInfo>,
) -> Vec<usize> {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 || cfg.glass_productions.is_empty() {
        return Vec::new();
    }
    let Some(ev) = crater_event else {
        return Vec::new();
    };
    if !ev.radius.is_finite() || ev.radius <= 0.0 {
        return Vec::new();
    }

    let valid_glass_rules: Vec<&GlassProductionConfig> = cfg
        .glass_productions
        .iter()
        .filter(|gp| gp.material_id < nm)
        .collect();
    if valid_glass_rules.is_empty() {
        return Vec::new();
    }
    let mut glass_id_set = vec![false; nm];
    for gp in &valid_glass_rules {
        glass_id_set[gp.material_id] = true;
    }

    let claimed_by_named_rule = ev.crater_name_hash.is_some_and(|h| {
        valid_glass_rules
            .iter()
            .any(|gp| gp.crater_name_hash() == Some(h))
    });

    // Collect interior faces (`r < R`) sorted ascending by post-impact floor elevation.
    let mut interior: Vec<(usize, f64, f64)> = Vec::new();
    for f in 0..nf {
        let d = face_distance[f];
        let a = face_area[f];
        let z = face_elevation[f];
        if d < ev.radius && a > 0.0 && z.is_finite() {
            interior.push((f, z, a));
        }
    }
    if interior.is_empty() {
        return Vec::new();
    }

    // Optional interior lithology weights if any active rule filters on `source_material_id`.
    let needs_source_weights = valid_glass_rules
        .iter()
        .any(|gp| gp.emplace_interior_melt && gp.source_material_id.is_some());
    let interior_source_fracs: Vec<f64> = if needs_source_weights {
        let mut sums = vec![0.0_f64; nm];
        let mut area_sum = 0.0_f64;
        for &(f, _, a) in &interior {
            let fracs = columns[f].surface_fractions(1.0, nm);
            for m in 0..nm {
                sums[m] += fracs[m] * a;
            }
            area_sum += a;
        }
        if area_sum > 0.0 {
            sums.into_iter().map(|s| s / area_sum).collect()
        } else {
            vec![0.0_f64; nm]
        }
    } else {
        Vec::new()
    };

    let r_tc = if ev.transient_radius > 0.0 && ev.transient_radius.is_finite() {
        ev.transient_radius
    } else {
        0.85 * ev.radius
    };
    let v_tc = (std::f64::consts::PI / 3.0) * r_tc * r_tc * r_tc;
    if !v_tc.is_finite() || v_tc <= 0.0 {
        return Vec::new();
    }

    let mut rule_vols = vec![0.0_f64; nm];
    let mut v_tot = 0.0_f64;
    for gp in &valid_glass_rules {
        if !gp.emplace_interior_melt {
            continue;
        }
        if let Some(rule_h) = gp.crater_name_hash() {
            if ev.crater_name_hash != Some(rule_h) {
                continue;
            }
        } else if claimed_by_named_rule {
            continue;
        }
        if let Some(min_d) = gp.min_crater_distance
            && !ev.distance_from_local.is_some_and(|d| d >= min_d)
        {
            continue;
        }
        if let Some(max_d) = gp.max_crater_distance
            && !ev.distance_from_local.is_some_and(|d| d <= max_d)
        {
            continue;
        }
        let source_weight = if let Some(sid) = gp.source_material_id {
            if sid >= nm || glass_id_set[sid] {
                continue;
            }
            interior_source_fracs[sid]
        } else {
            1.0
        };
        if non_positive_or_nan(source_weight) {
            continue;
        }
        let fm = ev.melt_fraction_for(gp.melt_energy);
        let fm_ej = ejected_melt_fraction(fm);
        let fm_ret = (fm - fm_ej).max(0.0);
        let v_ret = fm_ret * v_tc * gp.glass_fraction * source_weight;
        if v_ret > 0.0 {
            rule_vols[gp.material_id] += v_ret;
            v_tot += v_ret;
        }
    }
    if non_positive_or_nan(v_tot) {
        return Vec::new();
    }

    // Exact hypsometric water-filling across interior faces sorted ascending by elevation.
    interior.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let z_min = interior[0].1;
    let z_max = interior[interior.len() - 1].1;
    let total_area: f64 = interior.iter().map(|x| x.2).sum();
    if non_positive_or_nan(total_area) {
        return Vec::new();
    }
    let z_pool = if z_max <= z_min + 1e-12 {
        // Uniform-elevation floor: pond uniformly across the interior, capped at 0.25 R
        z_min + (v_tot / total_area).min(0.25 * ev.radius)
    } else {
        let mut cum_area = 0.0_f64;
        let mut cum_vol = 0.0_f64;
        let mut found_z = None;
        for i in 0..(interior.len() - 1) {
            cum_area += interior[i].2;
            let dz = interior[i + 1].1 - interior[i].1;
            if dz > 0.0 {
                let next_vol = cum_vol + cum_area * dz;
                if next_vol >= v_tot {
                    found_z = Some(interior[i].1 + (v_tot - cum_vol) / cum_area);
                    break;
                }
                cum_vol = next_vol;
            }
        }
        // Cap at z_max so the ponded melt sheet never overflows the crater rim
        found_z.unwrap_or(z_max)
    };

    let inv_v = 1.0 / v_tot;
    let melt_fracs: Vec<f64> = rule_vols.iter().map(|&v| v * inv_v).collect();
    let new_glass_bin: Option<u16> = cfg
        .age_bin_config
        .and_then(|ab| ev.age_ma.and_then(|age| ab.bin_index(age)));
    let melt_ages: Vec<AgeEntry> = if let Some(b) = new_glass_bin {
        melt_fracs
            .iter()
            .enumerate()
            .filter_map(|(m, &f)| {
                let tracks = valid_glass_rules
                    .iter()
                    .any(|gp| gp.material_id == m && gp.track_age);
                let fv = f as f32;
                if tracks && fv > AGE_ENTRY_EPS {
                    Some(AgeEntry::new(m, b, fv))
                } else {
                    None
                }
            })
            .collect()
    } else {
        Vec::new()
    };

    let mut modified_faces = Vec::new();
    for &(f, z_f, _) in &interior {
        let h_melt = z_pool - z_f;
        if non_positive_or_nan(h_melt) {
            break;
        }
        // Replace the top `h_melt` meters of the floor column in-place with coherent
        // (`fragmented_fraction = 0.0`) impact melt sitting on top of the breccia lens.
        columns[f].pop(h_melt, nm);
        columns[f].push_with_ages(
            h_melt,
            &melt_fracs,
            0.0,
            &melt_ages,
            cfg.merge_tolerance,
            cfg.min_layer_thickness,
            cfg.max_layers_per_face,
        );
        modified_faces.push(f);
    }
    modified_faces
}

/// Apply volume-conserving deep structural deformation (e.g., central peak / peak ring uplift
/// coupled to surrounding crater-floor subsidence, where `sum(elevation_delta * face_area) == 0`).
pub fn apply_structural_deformation(
    columns: &mut [FaceColumn],
    face_area: ArrayView1<'_, f64>,
    elevation_delta: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 {
        return;
    }
    let track_any_ages = cfg.age_bin_config.is_some();
    let mut sub_mat = vec![0.0_f64; nm];
    let mut sub_ages: Vec<(u32, f64)> = Vec::new();
    let mut sub_vol = 0.0_f64;
    let mut up_vol = 0.0_f64;

    for f in 0..nf {
        let area = face_area[f];
        if non_positive_or_nan(area) {
            continue;
        }
        let dz = elevation_delta[f];
        if dz < 0.0 {
            let depth = -dz;
            let (popped, popped_ages) = columns[f].pop_bottom_with_ages(depth, nm);
            for m in 0..nm {
                let vm = popped[m] * area;
                sub_mat[m] += vm;
                sub_vol += vm;
            }
            if track_any_ages && !popped_ages.is_empty() {
                add_vol_pairs_in_place(&mut sub_ages, &popped_ages, area);
            }
        } else if dz > 0.0 {
            up_vol += dz * area;
        }
    }

    if non_positive_or_nan(up_vol) {
        return;
    }

    if sub_vol > 0.0 {
        let up_frac: Vec<f64> = sub_mat.iter().map(|&v| v / sub_vol).collect();
        let up_ages: Vec<AgeEntry> = if track_any_ages {
            normalize_age_vols(&sub_ages, sub_vol)
        } else {
            Vec::new()
        };
        for f in 0..nf {
            let dz = elevation_delta[f];
            if dz > 0.0 && face_area[f] > 0.0 {
                // Central peaks expose deep uplifted rock (`fragmented_fraction = 0.0`) at the summit/flanks
                columns[f].push_with_ages(
                    dz,
                    &up_frac,
                    0.0,
                    &up_ages,
                    cfg.merge_tolerance,
                    cfg.min_layer_thickness,
                    cfg.max_layers_per_face,
                );
            }
        }
    }
}

/// Apply exact volume-conserving lateral material transport across mesh edges from a diffusion
/// or slope-collapse step (preserving both material fractions and sparse age histograms).
pub fn apply_lateral_transport(
    columns: &mut [FaceColumn],
    face_area: ArrayView1<'_, f64>,
    transfers: &[crate::surface::EdgeTransfer],
    cfg: &CraterTransportConfig,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 || transfers.is_empty() {
        return;
    }
    let track_any_ages = cfg.age_bin_config.is_some();

    // 1. Accumulate total outgoing volume per donor face
    let mut out_vol = vec![0.0_f64; nf];
    for t in transfers {
        if t.volume > 0.0 && t.src < nf && t.dst < nf {
            out_vol[t.src] += t.volume;
        }
    }

    // 2. Pop total outgoing thickness from each donor face -> exact popped material volumes & age volumes [m^3]
    let mut popped_mat_vol = vec![0.0_f64; nf * nm];
    let mut has_popped = vec![false; nf];
    let mut popped_age_vol: Vec<Vec<(u32, f64)>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for f in 0..nf {
        let vo = out_vol[f];
        let area = face_area[f];
        if vo > 0.0 && area > 0.0 {
            let depth = vo / area;
            let (popped, mut popped_ages) = columns[f].pop_with_ages(depth, nm);
            let base = f * nm;
            for m in 0..nm {
                popped_mat_vol[base + m] = popped[m] * area;
            }
            has_popped[f] = true;
            if track_any_ages && !popped_ages.is_empty() {
                for (_, h) in &mut popped_ages {
                    *h *= area;
                }
                popped_age_vol[f] = popped_ages;
            }
        }
    }

    // 3. Route each edge's exact fractional share of donor material & age volume to its receiver face
    let mut in_mat_vol = vec![0.0_f64; nf * nm];
    let mut has_in = vec![false; nf];
    let mut in_age_vol: Vec<Vec<(u32, f64)>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for t in transfers {
        if non_positive_or_nan(t.volume) || t.src >= nf || t.dst >= nf {
            continue;
        }
        let vo = out_vol[t.src];
        if non_positive_or_nan(vo) || !has_popped[t.src] {
            continue;
        }
        let share = t.volume / vo;
        let src_base = t.src * nm;
        let dst_base = t.dst * nm;
        for m in 0..nm {
            in_mat_vol[dst_base + m] += popped_mat_vol[src_base + m] * share;
        }
        has_in[t.dst] = true;
        if track_any_ages && !popped_age_vol[t.src].is_empty() {
            add_vol_pairs_in_place(&mut in_age_vol[t.dst], &popped_age_vol[t.src], share);
        }
    }

    // 4. Push combined incoming deposit onto each receiver face
    let mut frac = vec![0.0_f64; nm];
    let mut ages_buf: Vec<AgeEntry> = Vec::new();
    for f in 0..nf {
        if !has_in[f] {
            continue;
        }
        let area = face_area[f];
        if non_positive_or_nan(area) {
            continue;
        }
        let base = f * nm;
        let mut tot_vol = 0.0_f64;
        for m in 0..nm {
            tot_vol += in_mat_vol[base + m];
        }
        if non_positive_or_nan(tot_vol) {
            continue;
        }
        let thickness = tot_vol / area;
        for m in 0..nm {
            frac[m] = in_mat_vol[base + m] / tot_vol;
        }
        ages_buf.clear();
        if track_any_ages && !in_age_vol[f].is_empty() {
            for &(key, v) in &in_age_vol[f] {
                let fv = (v / tot_vol) as f32;
                if fv > AGE_ENTRY_EPS {
                    ages_buf.push(AgeEntry { key, val: fv });
                }
            }
        }
        columns[f].push_with_ages(
            thickness,
            &frac,
            1.0,
            &ages_buf,
            cfg.merge_tolerance,
            cfg.min_layer_thickness,
            cfg.max_layers_per_face,
        );
    }
}

