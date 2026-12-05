"""Quasi-Monte Carlo crater merging, sequence isotonic regression, and protected-zone filtering."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.components.crater import Crater
from cratermaker.constants import _DSTD, PairOfFloats
from cratermaker.utils.general_utils import format_large_units, parameter
from cratermaker.utils.montecarlo_utils import bounded_norm


def _protected_zone_mask(
    diameters: ArrayLike,
    locations: ArrayLike,
    times: ArrayLike | None,
    protected_zones: Sequence[dict[str, Any]] | None,
    body_radius: float,
) -> NDArray[np.bool_]:
    """Return a boolean mask that is True for impacts excluded by at least one protected zone."""
    diam_arr = np.asarray(diameters, dtype=np.float64)
    blocked = np.zeros(diam_arr.shape, dtype=bool)
    if not protected_zones or diam_arr.size == 0:
        return blocked

    loc_arr = np.asarray(locations, dtype=np.float64)
    lons = np.deg2rad(loc_arr[..., 0])
    lats = np.deg2rad(loc_arr[..., 1])
    time_arr = np.asarray(times, dtype=np.float64) if times is not None else None

    for zone in protected_zones:
        max_d = float(zone.get("max_diameter", 0.0))
        cand = diam_arr > max_d
        if time_arr is not None:
            t_start = zone.get("time_start")
            t_end = zone.get("time_end")
            if t_start is not None:
                cand &= time_arr <= float(t_start)
            if t_end is not None:
                cand &= time_arr >= float(t_end)
        if not np.any(cand):
            continue

        z_lon_deg, z_lat_deg = zone["location"]
        lon0 = np.deg2rad(float(z_lon_deg))
        lat0 = np.deg2rad(float(z_lat_deg))
        dlon = lons[cand] - lon0
        dlat = lats[cand] - lat0
        a = np.sin(0.5 * dlat) ** 2 + np.cos(lat0) * np.cos(lats[cand]) * np.sin(0.5 * dlon) ** 2
        dist = 2.0 * body_radius * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

        z_radius = float(zone["radius"])
        standoff = float(zone.get("standoff_radii", 0.0))
        allowed_dist = z_radius + standoff * 0.5 * diam_arr[cand]
        cand_indices = np.flatnonzero(cand)
        blocked[cand_indices[dist <= allowed_dist]] = True

    return blocked


class _ProductionQuasiMCMixin:
    """Quasi-Monte Carlo crater management and merging methods for :class:`Production`."""

    def quasimc_merge(
        self,
        craters: list[Crater],
        time_start: float | None = None,
        time_end: float | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        protected_zones: Sequence[dict[str, Any]] | None = None,
        surface: Any | None = None,
        **kwargs,
    ):
        """
        Merge a randomly-generated list of craters with the quasi-Monte Carlo craters over a given time interval.

        It will extract any craters from |production.quasimc_craters| that have time values that overlap those of the arguments. Craters outside protected zones replace similar-sized random Monte Carlo craters one-for-one, while quasi-Monte Carlo craters inside an active protected zone (where random Monte Carlo craters of that size were already excluded) are appended directly.

        Parameters
        ----------
        craters : list[Crater]
            The list of Crater objects to merge with the quasi-Monte Carlo craters.
        time_start : float, optional
            The starting time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        time_end : float, optional
            The ending time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        N_D : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the start of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        N_D_end : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the end of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        protected_zones : Sequence[dict[str, Any]], optional
            Active protected-zone specifications from :py:meth:`~cratermaker.core.simulation.Simulation.add_protected_zone`.
        surface : Surface, optional
            Surface object used to determine spherical radius when evaluating `protected_zones`.
        **kwargs: Any
            |kwargs|

        Returns
        -------
        list[Crater]
            The merged list of Crater objects, sorted in order of decreasing age.
        """
        if not isinstance(craters, (list, tuple)) or (len(craters) > 0 and any(not isinstance(c, Crater) for c in craters)):
            raise ValueError("craters must be a list of Crater objects.")

        arguments = {
            "time_start": time_start,
            "time_end": time_end,
            "N_D": N_D,
            "N_D_end": N_D_end,
            **kwargs,
        }
        arguments = self._validate_sample_args(**arguments)
        time_start = arguments["time_start"]
        time_end = arguments["time_end"]
        rnglist = []
        if len(craters) > 0:
            rnglist = [c for c in craters if c.time is not None and c.time <= time_start and c.time > time_end]
            untimed_craters = [c for c in craters if c.time is None]
            time_vals = self.compute_time(
                diameters=np.array([c.diameter for c in untimed_craters]),
                time_start=time_start,
                time_end=time_end,
            )
            for c, t in zip(untimed_craters, time_vals, strict=True):
                rnglist.append(self.Crater.maker(crater=c, time=t, **vars(self.common_args)))

            rnglist.sort(key=lambda c: c.diameter, reverse=False)

        if self.quasimc_craters is not None:
            qmclist = [c for c in self.quasimc_craters if c.time <= time_start and c.time > time_end]
            qmclist.sort(key=lambda c: c.diameter, reverse=False)
        else:
            return rnglist

        if protected_zones and len(qmclist) > 0:
            body_radius = (
                float(surface.radius)
                if surface is not None and hasattr(surface, "radius") and surface.radius is not None
                else float(self.target.radius)
            )
            in_zone = _protected_zone_mask(
                diameters=[c.diameter for c in qmclist],
                locations=[c.location for c in qmclist],
                times=[c.time for c in qmclist],
                protected_zones=protected_zones,
                body_radius=body_radius,
            )
            direct_qmc = [c for c, flag in zip(qmclist, in_zone, strict=True) if flag]
            swap_qmc = [c for c, flag in zip(qmclist, in_zone, strict=True) if not flag]
        else:
            direct_qmc = []
            swap_qmc = qmclist

        merged = []
        qidx = 0
        nqmc = len(swap_qmc)
        for c in rnglist:
            if qidx < nqmc:
                qmc = swap_qmc[qidx]
                if c.diameter < qmc.diameter:
                    merged.append(c)
                else:
                    merged.append(qmc)
                    qidx += 1
            else:
                merged.append(c)
        if qidx < nqmc:
            merged += swap_qmc[qidx:]
        if direct_qmc:
            merged += direct_qmc
        merged.sort(key=lambda c: c.time, reverse=True)
        return merged

    def _process_quasimc_craters(self, craters: list[Crater], **kwargs: Any) -> list[Crater]:
        """
        Process a list of quasi-Monte Carlo craters to set their emplacement time using computing production_ND, production_time, and/or production_sequence if present, and will drop craters that have no production metadata.

        `production_sequence` defines a strict partial order across epoch windows:
        craters with equal `production_sequence` have no mutual ordering constraint, while
        `sequence(a) < sequence(b)` enforces `time(a) >= time(b)`. Sequence groups containing
        only unanchored craters (neither `production_ND` nor `production_time`) span the full
        N(1) epoch window between their bounding anchored sequence groups (or down to 0 My
        when placed after the last anchored group).

        Parameters
        ----------
        craters : list[Crater]
            The list of Crater objects to process.

        Returns
        -------
        list[Crater]
            The list of processed Crater objects with their emplacement time set, and any craters without production metadata dropped.
        """
        max_valid_n1 = (
            float(self.function(diameter=_DSTD, time_start=self.valid_time[1], validate_inputs=False)) * (1.0 - 1e-12)
            if self.valid_time[1] is not None
            else np.inf
        )

        def _has_anchor(crater: Crater) -> bool:
            has_nd = crater.production_ND is not None and crater.production_ND != [None, None, None]
            has_t = crater.production_time is not None and crater.production_time != [None, None]
            return has_nd or has_t

        def _draw_anchored_or_companion_time(
            crater: Crater,
            sequence_extents: dict[int, tuple[float, float]] | None = None,
            companion_stats: dict[int, tuple[float, float]] | None = None,
        ) -> float | None:
            """Draw one time sample for an untagged crater, an anchored crater, or an unanchored companion sharing an anchored sequence."""
            if sequence_extents is not None and crater.production_sequence is not None:
                s = int(crater.production_sequence)
                seq_nlo, seq_nhi = sequence_extents[s]
                seq_nlo = float(np.clip(seq_nlo, 0.0, max_valid_n1))
                seq_nhi = float(np.clip(max(seq_nhi, seq_nlo), 0.0, max_valid_n1))
                seq_nmean = 0.5 * (seq_nlo + seq_nhi)
                seq_nsig = 0.5 * (seq_nhi - seq_nlo)
                if seq_nmean <= 0.0 or seq_nsig / seq_nmean < 1e-12:
                    seq_nsig = 0.0
                seq_tlo = float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=seq_nlo)) if seq_nlo > 0.0 else 0.0
                seq_thi = float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=seq_nhi)) if seq_nhi > 0.0 else 0.0
                seq_tmean = 0.5 * (seq_tlo + seq_thi)
                seq_tsig = 0.5 * (seq_thi - seq_tlo)
                if seq_tmean <= 0.0 or seq_tsig / seq_tmean < 1e-12:
                    seq_tsig = 0.0
                has_sequence = True
            else:
                s = None
                has_sequence = False

            if not _has_anchor(crater):
                if not has_sequence:
                    raise ValueError(
                        "Craters without production_time or production_ND need a production_sequence and sequence_extents"
                    )
                if companion_stats is not None and s in companion_stats:
                    c_mean, c_sig = companion_stats[s]
                else:
                    c_mean, c_sig = seq_nmean, seq_nsig
                if c_sig > 0.0 and seq_nsig > 0.0:
                    nval = bounded_norm(loc=c_mean, scale=c_sig, lower_bound=seq_nlo, upper_bound=seq_nhi, rng=self.rng)
                else:
                    nval = max(min(c_mean, seq_nhi), seq_nlo)
                nval = float(np.clip(np.asarray(nval).item(), 0.0, max_valid_n1))
                return float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=nval)) if nval > 0.0 else 0.0
            elif crater.production_ND is not None and crater.production_ND != [None, None, None]:
                # N(D) values take precedence over time values
                prod_diam, nmean, nsig = crater.production_ND
                nsig = 0.0 if nsig is None else float(nsig)
                prod_diam = float(prod_diam) * 1e3
                nmean = float(nmean) / self.N_conversion_factor
                nsig /= self.N_conversion_factor
                # Convert from N(prod_diam) to N(1) for alignment
                nmean, nsig = self._N1_from_ND(prod_diam, nmean, nsig)
                if has_sequence:
                    if nsig > 0.0 and seq_nsig > 0.0:
                        nval = bounded_norm(loc=nmean, scale=nsig, lower_bound=seq_nlo, upper_bound=seq_nhi, rng=self.rng)
                    else:
                        nval = max(min(nmean, seq_nhi), seq_nlo)
                else:
                    nval = self.rng.normal(loc=nmean, scale=nsig) if nsig > 0.0 else nmean
                nval = float(np.clip(np.asarray(nval).item(), 0.0, max_valid_n1))
                return float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=nval)) if nval > 0.0 else 0.0
            elif crater.production_time is not None and crater.production_time != [None, None]:
                tmean, tsig = crater.production_time
                tmean = float(tmean)
                tsig = 0.0 if tsig is None else float(tsig)
                if has_sequence:
                    if tsig > 0.0 and seq_tsig > 0.0:
                        t = bounded_norm(loc=tmean, scale=tsig, lower_bound=seq_tlo, upper_bound=seq_thi, rng=self.rng)
                    else:
                        t = max(min(tmean, seq_thi), seq_tlo)
                else:
                    t = self.rng.normal(loc=tmean, scale=tsig) if tsig > 0.0 else tmean
                if isinstance(t, np.ndarray):
                    t = t.item()
                t = max(float(t), 0.0)
                return t
            else:
                return None

        def _sequence_is_consistent(
            times_by_idx: dict[int, float | None],
            groups_to_check: dict[int, list[int]],
        ) -> bool:
            """For increasing sequence number, times must be non-increasing: seq(a) < seq(b) ==> time(a) >= time(b)."""
            ordered_sequence = sorted(groups_to_check.keys())
            for s in ordered_sequence:
                if any(times_by_idx.get(i) is None for i in groups_to_check[s]):
                    return False
            for s_lo, s_hi in zip(ordered_sequence[:-1], ordered_sequence[1:], strict=True):
                lo_min = min(times_by_idx[i] for i in groups_to_check[s_lo])
                hi_max = max(times_by_idx[i] for i in groups_to_check[s_hi])
                if not (lo_min >= hi_max):
                    return False
            return True

        def _get_anchored_extents(
            valid_craters: list[Crater],
            sequence_groups: dict[int, list[int]],
        ) -> tuple[dict[int, tuple[float, float]], dict[int, tuple[float, float]], list[int]]:
            """
            Compute non-overlapping N(1) walls across sequence groups that contain at least one anchored crater, without allowing unanchored epoch groups to distort anchored boundary ages.
            """
            if len(sequence_groups) == 0:
                return {}, {}, []

            sequence_numbers = list(sequence_groups.keys())
            lowest_sequence_number = sequence_numbers[0]

            orig_nmean: dict[int, float] = {}
            orig_nsig: dict[int, float] = {}
            anchored_seqs: list[int] = []

            for s, idxs in sequence_groups.items():
                n_list: list[float] = []
                sig_list: list[float] = []
                for i in idxs:
                    crater = valid_craters[i]
                    if crater.production_ND is not None and crater.production_ND != [None, None, None]:
                        prod_diam, nmean, nstdev = crater.production_ND
                        nstdev = 0.0 if nstdev is None else float(nstdev)
                        prod_diam = float(prod_diam) * 1e3
                        nmean = float(nmean) / self.N_conversion_factor
                        nstdev /= self.N_conversion_factor
                        n1, n1_sig = self._N1_from_ND(prod_diam, nmean, nstdev)
                        n_list.append(n1)
                        sig_list.append(n1_sig)
                    elif crater.production_time is not None and crater.production_time != [None, None]:
                        tmean, tstdev = crater.production_time
                        tmean = float(tmean)
                        tstdev = 0.0 if tstdev is None else float(tstdev)
                        tlo = max(tmean - tstdev, 0.0)
                        thi = min(tmean + tstdev, self.valid_time[1]) if self.valid_time[1] is not None else tmean + tstdev
                        nlo = float(self.function(diameter=_DSTD, time_start=tlo, validate_inputs=False))
                        nhi = float(self.function(diameter=_DSTD, time_start=thi, validate_inputs=False))
                        n_list.append(0.5 * (nhi + nlo))
                        sig_list.append(0.5 * abs(nhi - nlo))
                if len(n_list) > 0:
                    anchored_seqs.append(s)
                    mean_err = float(np.sqrt(np.sum(np.square(sig_list))) / len(n_list))
                    group_spread = float(np.std(n_list)) if len(n_list) > 1 else 0.0
                    orig_nmean[s] = float(np.mean(n_list))
                    orig_nsig[s] = float(np.hypot(mean_err, group_spread))
                elif s == lowest_sequence_number:
                    raise ValueError(
                        "At least one crater with the lowest production_sequence number must have either a production_time or production_ND value"
                    )

            # Pool-adjacent-violators (isotonic non-increasing) across anchored groups only
            blocks: list[list[int]] = []
            block_means: list[float] = []
            block_weights: list[float] = []
            for k_idx, s in enumerate(anchored_seqs):
                sig_eff = max(orig_nsig[s], max(orig_nmean[s] * 1e-6, 1e-18))
                w = 1.0 / (sig_eff * sig_eff)
                blocks.append([k_idx])
                block_means.append(orig_nmean[s])
                block_weights.append(w)
                while len(blocks) >= 2 and block_means[-2] < block_means[-1]:
                    w_tot = block_weights[-2] + block_weights[-1]
                    m_pool = (block_weights[-2] * block_means[-2] + block_weights[-1] * block_means[-1]) / w_tot
                    blocks[-2].extend(blocks[-1])
                    blocks.pop()
                    block_means[-2] = m_pool
                    block_means.pop()
                    block_weights[-2] = w_tot
                    block_weights.pop()

            m_vals = np.empty(len(anchored_seqs), dtype=np.float64)
            prev_floor = max_valid_n1
            for b_idx, (blk, m_pool) in enumerate(zip(blocks, block_means, strict=True)):
                if len(blk) == 1:
                    val = min(max(m_pool, 0.0), prev_floor)
                    m_vals[blk[0]] = val
                    prev_floor = val
                else:
                    sig_pool = float(np.mean([orig_nsig[anchored_seqs[j]] for j in blk]))
                    hi_pool = min(m_pool + sig_pool, prev_floor)
                    next_ceil = block_means[b_idx + 1] if b_idx + 1 < len(block_means) else 0.0
                    lo_pool = max(m_pool - sig_pool, next_ceil, 0.0)
                    if hi_pool < lo_pool:
                        hi_pool = lo_pool = min(max(m_pool, 0.0), prev_floor)
                    edges = np.linspace(hi_pool, lo_pool, len(blk) + 1)
                    for sub_j, k_idx in enumerate(blk):
                        m_vals[k_idx] = 0.5 * (edges[sub_j] + edges[sub_j + 1])
                    prev_floor = float(m_vals[blk[-1]])

            # Place non-overlapping dividing walls between adjacent anchored sequence groups
            n_anch = len(anchored_seqs)
            walls = np.zeros(n_anch + 1, dtype=np.float64)
            sig_first = orig_nsig[anchored_seqs[0]]
            walls[0] = min(m_vals[0] + 3.0 * sig_first, max_valid_n1) if sig_first > 0.0 else min(m_vals[0], max_valid_n1)
            walls[n_anch] = 0.0
            for k in range(1, n_anch):
                s_prev = anchored_seqs[k - 1]
                s_curr = anchored_seqs[k]
                sig_prev = orig_nsig[s_prev]
                sig_curr = orig_nsig[s_curr]
                lo_prev = max(m_vals[k - 1] - sig_prev, 0.0)
                hi_curr = m_vals[k] + sig_curr
                if lo_prev >= hi_curr:
                    walls[k] = 0.5 * (lo_prev + hi_curr)
                elif sig_prev + sig_curr > 0.0:
                    walls[k] = (sig_curr * m_vals[k - 1] + sig_prev * m_vals[k]) / (sig_prev + sig_curr)
                else:
                    walls[k] = 0.5 * (m_vals[k - 1] + m_vals[k])
                walls[k] = float(np.clip(walls[k], m_vals[k], min(m_vals[k - 1], walls[k - 1])))

            anchored_extents: dict[int, tuple[float, float]] = {}
            companion_stats: dict[int, tuple[float, float]] = {}
            for k, s in enumerate(anchored_seqs):
                nlo = float(max(walls[k + 1], 0.0))
                nhi = float(max(walls[k], nlo))
                anchored_extents[s] = (nlo, nhi)
                companion_stats[s] = (float(np.clip(m_vals[k], nlo, nhi)), orig_nsig[s])

            return anchored_extents, companion_stats, anchored_seqs

        # Keep only craters that can produce a time
        valid_craters: list[Crater] = []
        for c in craters:
            if _has_anchor(c) or (c.production_sequence is not None):
                valid_craters.append(c)
            else:
                print(
                    f"Skipping crater {c.name if c.name is not None else format_large_units(c.diameter, quantity='length')} because it has no production metadata"
                )

        # Partition craters between those tagged with a sequence number vs untagged
        tagged_idx: list[int] = []
        untagged_idx: list[int] = []
        sequence_groups: dict[int, list[int]] = {}

        for i, c in enumerate(valid_craters):
            sequence = c.production_sequence
            if sequence is None:
                untagged_idx.append(i)
            else:
                sequence = int(sequence)
                tagged_idx.append(i)
                sequence_groups.setdefault(sequence, []).append(i)

        sequence_groups = dict(sorted(sequence_groups.items()))
        anchored_extents, companion_stats, anchored_seqs = _get_anchored_extents(valid_craters, sequence_groups)

        # Draw untagged once (unconstrained)
        times_by_idx: dict[int, float | None] = {}
        for i in untagged_idx:
            times_by_idx[i] = _draw_anchored_or_companion_time(valid_craters[i])
        for i in tagged_idx:
            times_by_idx[i] = None

        # Stage 1: Draw all sequence groups that contain anchored craters (plus any companions sharing those sequence numbers)
        if tagged_idx:
            anchored_groups = {s: sequence_groups[s] for s in anchored_seqs}
            max_attempts = 200
            for _attempt in range(max_attempts):
                for s in anchored_seqs:
                    for i in sequence_groups[s]:
                        times_by_idx[i] = _draw_anchored_or_companion_time(valid_craters[i], anchored_extents, companion_stats)
                if _sequence_is_consistent(times_by_idx, anchored_groups):
                    break
            else:
                raise RuntimeError("Could not satisfy production_sequence ordering constraints ")

            # Stage 2: Draw purely unanchored sequence groups across the full realized N(1) epoch windows between anchors
            anchored_set = set(anchored_seqs)
            all_seqs = list(sequence_groups.keys())
            pos = 0
            while pos < len(all_seqs):
                if all_seqs[pos] in anchored_set:
                    pos += 1
                    continue
                gap_start = pos
                while pos < len(all_seqs) and all_seqs[pos] not in anchored_set:
                    pos += 1
                gap_seqs = all_seqs[gap_start:pos]

                s_left = all_seqs[gap_start - 1]
                t_hi = min(times_by_idx[i] for i in sequence_groups[s_left])
                n_hi = float(np.clip(self.function(diameter=_DSTD, time_start=t_hi, validate_inputs=False), 0.0, max_valid_n1))

                if pos < len(all_seqs):
                    s_right = all_seqs[pos]
                    t_lo = max(times_by_idx[i] for i in sequence_groups[s_right])
                    n_lo = (
                        float(np.clip(self.function(diameter=_DSTD, time_start=t_lo, validate_inputs=False), 0.0, n_hi))
                        if t_lo > 0.0
                        else 0.0
                    )
                    # Partition [n_lo, n_hi] monotonically across multiple unanchored sequences in the same gap
                    wall_keys = [float(s_left)]
                    for g_a, g_b in zip(gap_seqs[:-1], gap_seqs[1:], strict=True):
                        wall_keys.append(0.5 * (g_a + g_b))
                    wall_keys.append(float(s_right))
                    sub_walls = np.interp(wall_keys, [float(s_left), float(s_right)], [n_hi, n_lo])
                else:
                    n_lo = 0.0
                    sub_walls = np.linspace(n_hi, n_lo, len(gap_seqs) + 1)

                for g_idx, s_gap in enumerate(gap_seqs):
                    sub_nhi = float(max(sub_walls[g_idx], sub_walls[g_idx + 1]))
                    sub_nlo = float(max(min(sub_walls[g_idx], sub_walls[g_idx + 1]), 0.0))
                    idxs = sequence_groups[s_gap]
                    if sub_nhi > sub_nlo:
                        n_draws = self.rng.uniform(sub_nlo, sub_nhi, size=len(idxs))
                    else:
                        n_draws = np.full(len(idxs), sub_nlo, dtype=np.float64)
                    pos_mask = n_draws > 0.0
                    t_draws = np.zeros(len(idxs), dtype=np.float64)
                    if np.any(pos_mask):
                        pos_n = np.clip(n_draws[pos_mask], 0.0, max_valid_n1)
                        ages = self.age_from_D_N(
                            diameter=np.full(pos_n.shape, _DSTD, dtype=np.float64),
                            cumulative_number_density=pos_n,
                        )
                        t_draws[pos_mask] = np.clip(np.atleast_1d(ages), t_lo if pos < len(all_seqs) else 0.0, t_hi)
                    for i_crater, t_val in zip(idxs, t_draws, strict=True):
                        times_by_idx[i_crater] = float(t_val)

            if not _sequence_is_consistent(times_by_idx, sequence_groups):
                raise RuntimeError("Could not satisfy production_sequence ordering constraints ")

        # Build output crater list
        processed: list[self.Crater] = []
        smallest_diameter = self.diameter_range[1]
        for i, c in enumerate(valid_craters):
            t = times_by_idx.get(i)
            if t is None:
                continue
            processed.append(self.Crater.maker(crater=c, time=t, **vars(self.common_args)))
            if self.generator_type == "crater":
                smallest_diameter = min(smallest_diameter, c.diameter)
            else:
                smallest_diameter = min(smallest_diameter, c.projectile_diameter)

        self.diameter_range = (self.diameter_range[0], smallest_diameter)

        processed.sort(key=lambda c: c.time, reverse=True)
        return processed

    @parameter
    def quasimc_file(self) -> Path:
        """
        File containing the quasi-Monte Carlo craters.

        When assigned, the file will be read and processed to set the |production.quasimc_craters| list. The file must be in a format that can be read by the |Crater.from_file| method, and the craters must have production metadata (production_time, production_ND, and/or production_sequence) to be included in the quasimc_craters list. When accessed, it will return the Path to the file containing the quasi-Monte Carlo craters.
        """
        return self._quasimc_file

    @quasimc_file.setter
    def quasimc_file(self, value) -> None:
        if value is not None:
            if isinstance(value, str):
                value = Path(value)
            if isinstance(value, Path):
                if not value.exists():
                    raise FileNotFoundError(f"quasimc_file {str(value)} not found")
                self._quasimc_file = value
            else:
                raise TypeError("quasimc_file must be a string or Path")

            self.quasimc_craters = self.Crater.from_file(self._quasimc_file, **vars(self.common_args))
        return

    @property
    def quasimc_craters(self) -> list[Crater]:
        """
        List of craters to be emplaced using quasi-Monte Carlo.

        When assigned a list of Crater objects with production metadata (production_time, production_ND, and/or production_sequence), they will be processed to set their |crater.time| value. Any craters without production metadata will be dropped. When accessed, if any of the craters have a None value for time, they will be reprocessed to set their time value. This allows for the quasimc_craters to be dynamically updated.
        """
        if len(self._quasimc_craters) > 0:
            reprocess = False
            for crater in self._quasimc_craters:
                if crater.time is None:
                    reprocess = True
                    break
            if reprocess:
                self._quasimc_craters = self._process_quasimc_craters(self._quasimc_craters)
        return self._quasimc_craters

    @quasimc_craters.setter
    def quasimc_craters(self, value: list[Crater] | None):
        if value is None or value == []:
            self._quasimc_craters = []
        elif not isinstance(value, list) or not all(isinstance(c, Crater) for c in value):
            raise TypeError("quasimc_craters must be a list of Crater objects")
        else:
            self._quasimc_craters = self._process_quasimc_craters(value)
