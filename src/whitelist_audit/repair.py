"""Minimal-churn conflict resolution and verified drop-in barcode replacement synthesis.

Algorithm:
1. Remove bio-QC flagged barcodes first (when `repair_bio=True`), which simultaneously
   eliminates any collision edges incident to those barcodes.
2. Decompose the remaining conflict graph into connected components:
   - Component size 2: drop the higher bio-penalty barcode (exact, O(1)).
   - Component size 3..22: exact minimum-cardinality (tie-broken by max removed bio-penalty)
     vertex cover via branch-and-bound.
   - Component size >22: bio-weighted highest-degree greedy vertex cover + redundancy pruning.
3. Synthesize verified safe drop-in replacements satisfying ALL biological filters and ZERO
   target-channel collisions against the ENTIRE retained whitelist + other replacements:
   - Small/medium kept sets (<=80K, t=1, windowed): direct occupied B_1 window set (~15 us/cand).
   - Million-scale kept sets (>80K, t=1, windowed/full-read/isolated): exact B_1(B_1(r))
     symmetry theorem against packed kept set (~1.5 ms/cand, zero extra RAM).
   - Hamming (t=1): exact H_2(r) check against packed kept set (~80 us/cand).
   - General t>=2: exact Theorem B/D/E (d_L >= 4t+1, d_box, O(n*t^3) DP).
4. Independently post-verify every suggested replacement before returning.
"""
from __future__ import annotations

from collections import deque
import random
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .bio_qc import BioPolicy, bio_penalty, check_barcode_bio, gc_fraction, max_homopolymer_run
from .engine import (
    CHANNELS,
    INT_TO_BASE,
    dna_to_int,
    dp_distances,
    hamming_ball_ints_t2,
    hamming_str,
    int_to_dna,
    window_ball_ints_t1,
    window_overlap_dp,
    window_two_hop_ball_ints_t1,
)


def _exact_min_vertex_cover_component(
    nodes: List[int],
    adj_local: List[int],
    penalties_local: List[float],
) -> List[int]:
    """Exact minimum-cardinality vertex cover (breaking ties by MAX total removed bio-penalty)."""
    k = len(nodes)
    # Build edge bitmasks; branch on highest-degree remaining vertex
    best_size = k + 1
    best_pen = -1.0
    best_mask = (1 << k) - 1

    # Order vertices for fast pruning
    def dfs(rem_mask: int, chosen_mask: int, chosen_cnt: int, chosen_pen: float) -> None:
        nonlocal best_size, best_pen, best_mask
        if chosen_cnt > best_size:
            return
        if chosen_cnt == best_size and chosen_pen <= best_pen:
            return

        # Find highest-degree vertex in induced subgraph on rem_mask
        v_pick = -1
        max_deg = 0
        tmp = rem_mask
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            deg = (adj_local[v] & rem_mask).bit_count()
            if deg > max_deg:
                max_deg = deg
                v_pick = v
            tmp ^= lsb

        if max_deg == 0:
            # All edges covered!
            if chosen_cnt < best_size or (chosen_cnt == best_size and chosen_pen > best_pen):
                best_size = chosen_cnt
                best_pen = chosen_pen
                best_mask = chosen_mask
            return

        # Simple matching lower bound: count greedy edge-disjoint pairs in rem_mask
        # (fast admissible lower bound)
        lb = 0
        m_rem = rem_mask
        while m_rem:
            lsb = m_rem & -m_rem
            u = lsb.bit_length() - 1
            nbrs = adj_local[u] & m_rem
            m_rem ^= lsb
            if nbrs:
                n_lsb = nbrs & -nbrs
                m_rem ^= n_lsb
                lb += 1
        if chosen_cnt + lb > best_size:
            return

        v_bit = 1 << v_pick
        nbr_mask = adj_local[v_pick] & rem_mask

        # Branch 1: include v_pick in vertex cover
        dfs(
            rem_mask ^ v_bit,
            chosen_mask | v_bit,
            chosen_cnt + 1,
            chosen_pen + penalties_local[v_pick],
        )

        # Branch 2: exclude v_pick -> must include ALL neighbors of v_pick
        nbr_cnt = nbr_mask.bit_count()
        if chosen_cnt + nbr_cnt <= best_size:
            add_pen = 0.0
            nt = nbr_mask
            while nt:
                lsb = nt & -nt
                add_pen += penalties_local[lsb.bit_length() - 1]
                nt ^= lsb
            dfs(
                rem_mask ^ v_bit ^ nbr_mask,
                chosen_mask | nbr_mask,
                chosen_cnt + nbr_cnt,
                chosen_pen + add_pen,
            )

    dfs((1 << k) - 1, 0, 0, 0.0)
    return [nodes[i] for i in range(k) if (best_mask >> i) & 1]


def _greedy_vertex_cover_component(
    nodes: List[int],
    adj: Dict[int, Set[int]],
    penalties: Sequence[float],
) -> List[int]:
    """Bio-weighted highest-degree greedy vertex cover + redundancy pruning for large components."""
    rem_adj: Dict[int, Set[int]] = {u: set(adj[u]) for u in nodes}
    cover: Set[int] = set()

    while True:
        best_u = -1
        best_key = (-1, -1.0, -1)
        for u, nbrs in rem_adj.items():
            d = len(nbrs)
            if d > 0:
                key = (d, penalties[u], u)
                if key > best_key:
                    best_key = key
                    best_u = u
        if best_u == -1:
            break
        cover.add(best_u)
        for nb in list(rem_adj[best_u]):
            rem_adj[nb].discard(best_u)
        rem_adj[best_u].clear()

    # Prune any redundant vertices (lowest bio-penalty kept first!)
    for u in sorted(cover, key=lambda x: (penalties[x], -x)):
        if all(nb in cover for nb in adj[u]):
            cover.remove(u)

    return sorted(cover)


def solve_minimal_removals(
    barcodes: Sequence[str],
    conflict_edges: Sequence[Tuple[int, int]],
    bio_flagged_indices: Set[int],
    policy: BioPolicy,
    repair_bio: bool = True,
) -> Dict[str, object]:
    """Compute minimal-churn removal set eliminating all bio flags (optional) and conflict edges."""
    t0 = time.perf_counter()
    m = len(barcodes)
    penalties = [bio_penalty(s, policy) for s in barcodes]

    removed: Set[int] = set(bio_flagged_indices) if repair_bio else set()
    removed_reason: Dict[int, List[str]] = {}
    for idx in removed:
        removed_reason[idx] = ["bio_qc"]

    # Track full conflict degree (before bio removal) for reporting
    full_adj: Dict[int, Set[int]] = {}
    for u, v in conflict_edges:
        full_adj.setdefault(u, set()).add(v)
        full_adj.setdefault(v, set()).add(u)

    for idx in removed:
        if idx in full_adj:
            removed_reason[idx].append("channel_collision")

    # Remaining conflict graph after bio removals
    rem_adj: Dict[int, Set[int]] = {}
    remaining_edges = 0
    for u, v in conflict_edges:
        if u in removed or v in removed:
            continue
        rem_adj.setdefault(u, set()).add(v)
        rem_adj.setdefault(v, set()).add(u)
        remaining_edges += 1

    # Connected components on remaining graph
    visited: Set[int] = set()
    comp_size_hist: Dict[int, int] = {}
    exact_comp_count = 0
    greedy_comp_count = 0
    collision_only_removed: List[int] = []

    for start in sorted(rem_adj.keys()):
        if start in visited:
            continue
        comp: List[int] = []
        q = deque([start])
        visited.add(start)
        while q:
            cur = q.popleft()
            comp.append(cur)
            for nb in rem_adj[cur]:
                if nb not in visited:
                    visited.add(nb)
                    q.append(nb)

        csize = len(comp)
        comp_size_hist[csize] = comp_size_hist.get(csize, 0) + 1

        if csize == 2:
            a, b = comp[0], comp[1]
            # Drop the one with higher bio penalty (tie-break: higher index)
            drop = a if (penalties[a], a) > (penalties[b], b) else b
            chosen = [drop]
            exact_comp_count += 1
        elif csize <= 22:
            idx_map = {node: i for i, node in enumerate(comp)}
            adj_local = [0] * csize
            for i, node in enumerate(comp):
                mask = 0
                for nb in rem_adj[node]:
                    mask |= 1 << idx_map[nb]
                adj_local[i] = mask
            pen_local = [penalties[node] for node in comp]
            chosen = _exact_min_vertex_cover_component(comp, adj_local, pen_local)
            exact_comp_count += 1
        else:
            chosen = _greedy_vertex_cover_component(comp, rem_adj, penalties)
            greedy_comp_count += 1

        for u in chosen:
            removed.add(u)
            collision_only_removed.append(u)
            removed_reason.setdefault(u, []).append("channel_collision")

    # Sanity-verify vertex cover property on ALL conflict edges
    uncovered = sum(1 for u, v in conflict_edges if u not in removed and v not in removed)
    assert uncovered == 0, f"Internal error: {uncovered} conflict edges remain uncovered!"

    kept_indices = [i for i in range(m) if i not in removed]
    removed_indices = sorted(removed)

    return {
        "total_clean_input": m,
        "kept_count": len(kept_indices),
        "removed_count": len(removed_indices),
        "removed_pct": round(100.0 * len(removed_indices) / m, 4) if m else 0.0,
        "removed_for_bio_only": sum(1 for r in removed_reason.values() if r == ["bio_qc"]),
        "removed_for_bio_and_collision": sum(1 for r in removed_reason.values() if len(r) == 2),
        "removed_for_collision_only": len(collision_only_removed),
        "remaining_conflict_edges_after_bio": remaining_edges,
        "component_size_histogram": dict(sorted(comp_size_hist.items())),
        "exact_vc_components": exact_comp_count,
        "greedy_vc_components": greedy_comp_count,
        "kept_indices": kept_indices,
        "removed_indices": removed_indices,
        "removed_reason": removed_reason,
        "penalties": penalties,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _sample_bio_valid_barcode(
    n: int,
    policy: BioPolicy,
    rng: random.Random,
    max_attempts: int = 500,
) -> Optional[str]:
    """Generate a random length-n ACGT barcode satisfying `policy` with fast run-aware sampling."""
    max_run = policy.max_run
    for _ in range(max_attempts):
        if max_run is not None and max_run <= 3:
            # Construct base-by-base avoiding immediate homopolymer violations
            chars: List[str] = []
            run_len = 0
            prev = ""
            for _pos in range(n):
                if run_len >= max_run:
                    choices = [b for b in INT_TO_BASE if b != prev]
                    ch = choices[rng.randrange(3)]
                else:
                    ch = INT_TO_BASE[rng.randrange(4)]
                if ch == prev:
                    run_len += 1
                else:
                    prev = ch
                    run_len = 1
                chars.append(ch)
            seq = "".join(chars)
        else:
            seq = "".join(INT_TO_BASE[rng.randrange(4)] for _ in range(n))
        if not check_barcode_bio(seq, policy):
            return seq
    return None


def _pair_collides_channel(u: str, v: str, t: int, channel: str) -> bool:
    thresh = 2 * t + 1
    if channel == "hamming":
        return hamming_str(u, v) < thresh
    if channel == "isolated":
        return dp_distances(u, v, t)[0] < thresh
    if channel == "full-read":
        return dp_distances(u, v, t)[1] < thresh
    if channel == "windowed":
        hit, _ = window_overlap_dp(u, v, t)
        return hit
    raise ValueError(f"Unsupported channel: {channel}")


def synthesize_replacements(
    kept_barcodes: Sequence[str],
    n: int,
    num_needed: int,
    t: int = 1,
    target_channel: str = "windowed",
    policy: Optional[BioPolicy] = None,
    avoid_barcodes: Optional[Set[str]] = None,
    seed: int = 202611,
    quality_candidates: int = 3,
    max_trials_per_slot: int = 4000,
) -> Dict[str, object]:
    """Synthesize `num_needed` verified safe drop-in replacement barcodes.

    Every returned replacement:
    1. Satisfies `policy` (bio QC).
    2. Is distinct from `kept_barcodes`, `avoid_barcodes`, and all other replacements.
    3. Has ZERO collisions under `target_channel` (radius `t`) against ALL of `kept_barcodes`
       and ALL previously chosen replacements.
    4. Is independently post-verified after generation.
    """
    if target_channel not in CHANNELS:
        raise ValueError(f"Unsupported target_channel={target_channel!r}")
    if policy is None:
        policy = BioPolicy()
    if num_needed <= 0:
        return {
            "requested": 0,
            "synthesized": 0,
            "shortfall": 0,
            "replacements": [],
            "replacement_details": [],
            "backend": "none",
            "total_candidate_trials": 0,
            "verified_safe": True,
            "verification_detail": {
                "bio_errors": 0,
                "duplicate_errors": 0,
                "collision_errors": 0,
                "checked_replacements": 0,
                "checked_against_total": len(kept_barcodes),
            },
            "elapsed_sec": 0.0,
        }

    t0 = time.perf_counter()
    rng = random.Random(seed)
    avoid: Set[str] = set(avoid_barcodes) if avoid_barcodes else set()
    kept_list = list(kept_barcodes)
    m_kept = len(kept_list)

    # Select exact scalable backend
    replacements: List[str] = []
    trials_total = 0

    if t == 1 and target_channel == "windowed" and m_kept <= 80_000:
        backend = "direct_occupied_B1_set"
        occupied: Set[int] = set()
        for w in kept_list:
            occupied |= window_ball_ints_t1(dna_to_int(w), n)
        used_strs: Set[str] = set(kept_list) | avoid

        for _slot in range(num_needed):
            best_cand: Optional[Tuple[float, str, Set[int]]] = None
            slot_trials = 0
            found_for_slot = 0
            while slot_trials < max_trials_per_slot and found_for_slot < quality_candidates:
                slot_trials += 1
                trials_total += 1
                cand = _sample_bio_valid_barcode(n, policy, rng)
                if cand is None or cand in used_strs:
                    continue
                b1 = window_ball_ints_t1(dna_to_int(cand), n)
                if occupied.isdisjoint(b1):
                    pen = bio_penalty(cand, policy)
                    found_for_slot += 1
                    if best_cand is None or pen < best_cand[0]:
                        best_cand = (pen, cand, b1)
                        if pen <= 0.05:
                            break
            if best_cand is None:
                break
            _, chosen, chosen_b1 = best_cand
            replacements.append(chosen)
            used_strs.add(chosen)
            occupied |= chosen_b1

    elif t == 1 and target_channel == "hamming":
        backend = "exact_H2_symmetry_set"
        active_ints: Set[int] = {dna_to_int(w) for w in kept_list}
        avoid_ints: Set[int] = {dna_to_int(w) for w in avoid if len(w) == n and all(c in "ACGT" for c in w)}
        for _slot in range(num_needed):
            best_cand_h: Optional[Tuple[float, str, int]] = None
            slot_trials = 0
            found_for_slot = 0
            while slot_trials < max_trials_per_slot and found_for_slot < quality_candidates:
                slot_trials += 1
                trials_total += 1
                cand = _sample_bio_valid_barcode(n, policy, rng)
                if cand is None:
                    continue
                ci = dna_to_int(cand)
                if ci in active_ints or ci in avoid_ints:
                    continue
                h2 = hamming_ball_ints_t2(ci, n)
                if active_ints.isdisjoint(h2):
                    pen = bio_penalty(cand, policy)
                    found_for_slot += 1
                    if best_cand_h is None or pen < best_cand_h[0]:
                        best_cand_h = (pen, cand, ci)
                        if pen <= 0.05:
                            break
            if best_cand_h is None:
                break
            _, chosen, chosen_i = best_cand_h
            replacements.append(chosen)
            active_ints.add(chosen_i)

    elif t == 1:
        # Million-scale exact backend for windowed / full-read / isolated!
        # Uses exact B_1(B_1(r)) symmetry theorem:
        #   B_1(r) ∩ B_1(w) != empty  <=>  w in B_1(B_1(r)).
        # And for full-read / isolated, every colliding neighbor w MUST lie in B_1(B_1(r))
        # by Theorem 4 (necessity), so checking only hits = active_ints & two_hop is 100% exact!
        backend = f"exact_B1_two_hop_symmetry({target_channel})"
        active_ints = {dna_to_int(w) for w in kept_list}
        avoid_ints = {dna_to_int(w) for w in avoid if len(w) == n and all(c in "ACGT" for c in w)}
        # Use quality_candidates=1 when generating large batches (>200) against million-scale sets for speed
        q_cands = 1 if (m_kept > 200_000 and num_needed > 200) else quality_candidates

        for _slot in range(num_needed):
            best_cand_m: Optional[Tuple[float, str, int]] = None
            slot_trials = 0
            found_for_slot = 0
            while slot_trials < max_trials_per_slot and found_for_slot < q_cands:
                slot_trials += 1
                trials_total += 1
                cand = _sample_bio_valid_barcode(n, policy, rng)
                if cand is None:
                    continue
                ci = dna_to_int(cand)
                if ci in active_ints or ci in avoid_ints:
                    continue
                two_hop = window_two_hop_ball_ints_t1(ci, n)
                if target_channel == "windowed":
                    ok = active_ints.isdisjoint(two_hop)
                else:
                    hits = active_ints.intersection(two_hop)
                    ok = True
                    for hi in hits:
                        hw = int_to_dna(hi, n)
                        if _pair_collides_channel(cand, hw, 1, target_channel):
                            ok = False
                            break
                if ok:
                    pen = bio_penalty(cand, policy)
                    found_for_slot += 1
                    if best_cand_m is None or pen < best_cand_m[0]:
                        best_cand_m = (pen, cand, ci)
                        if pen <= 0.05:
                            break
            if best_cand_m is None:
                break
            _, chosen, chosen_i = best_cand_m
            replacements.append(chosen)
            active_ints.add(chosen_i)

    else:
        # General t >= 2 exact pairwise check via Theorem B/D/E
        backend = f"exact_general_t{t}_dp({target_channel})"
        active_strs = list(kept_list)
        used_strs = set(kept_list) | avoid
        for _slot in range(num_needed):
            best_cand_g: Optional[Tuple[float, str]] = None
            slot_trials = 0
            found_for_slot = 0
            while slot_trials < max_trials_per_slot and found_for_slot < quality_candidates:
                slot_trials += 1
                trials_total += 1
                cand = _sample_bio_valid_barcode(n, policy, rng)
                if cand is None or cand in used_strs:
                    continue
                ok = True
                for w in active_strs:
                    if _pair_collides_channel(cand, w, t, target_channel):
                        ok = False
                        break
                if ok:
                    pen = bio_penalty(cand, policy)
                    found_for_slot += 1
                    if best_cand_g is None or pen < best_cand_g[0]:
                        best_cand_g = (pen, cand)
                        if pen <= 0.05:
                            break
            if best_cand_g is None:
                break
            _, chosen = best_cand_g
            replacements.append(chosen)
            active_strs.append(chosen)
            used_strs.add(chosen)

    # Independent post-verification of EVERY synthesized replacement
    verify_ok, verify_detail = verify_replacements_independent(
        kept_barcodes=kept_list,
        replacements=replacements,
        n=n,
        t=t,
        target_channel=target_channel,
        policy=policy,
    )

    elapsed = time.perf_counter() - t0
    return {
        "requested": num_needed,
        "synthesized": len(replacements),
        "shortfall": num_needed - len(replacements),
        "replacements": replacements,
        "replacement_details": [
            {
                "barcode": r,
                "gc": round(gc_fraction(r), 4),
                "max_run": max_homopolymer_run(r),
                "bio_penalty": bio_penalty(r, policy),
                "verified_safe": verify_ok,
            }
            for r in replacements
        ],
        "backend": backend,
        "total_candidate_trials": trials_total,
        "verified_safe": verify_ok,
        "verification_detail": verify_detail,
        "elapsed_sec": round(elapsed, 3),
    }


def verify_replacements_independent(
    kept_barcodes: Sequence[str],
    replacements: Sequence[str],
    n: int,
    t: int,
    target_channel: str,
    policy: BioPolicy,
) -> Tuple[bool, Dict[str, object]]:
    """Independently re-check every replacement for bio-policy, uniqueness, and 0 collisions."""
    bio_errors = 0
    for r in replacements:
        if len(r) != n or check_barcode_bio(r, policy):
            bio_errors += 1

    kept_set = set(kept_barcodes)
    rep_set = set(replacements)
    dup_errors = (len(replacements) - len(rep_set)) + len(kept_set & rep_set)

    coll_errors = 0
    if t == 1:
        all_other_ints = {dna_to_int(w) for w in kept_barcodes}
        rep_ints = [dna_to_int(r) for r in replacements]
        all_combined = all_other_ints | set(rep_ints)
        for r, ri in zip(replacements, rep_ints):
            if target_channel == "hamming":
                nbrs = hamming_ball_ints_t2(ri, n)
                hits = (all_combined & nbrs) - {ri}
                if hits:
                    coll_errors += len(hits)
            else:
                nbrs = window_two_hop_ball_ints_t1(ri, n)
                hits = (all_combined & nbrs) - {ri}
                if target_channel == "windowed":
                    coll_errors += len(hits)
                else:
                    for hi in hits:
                        if _pair_collides_channel(r, int_to_dna(hi, n), 1, target_channel):
                            coll_errors += 1
    else:
        combined = list(kept_barcodes) + list(replacements)
        offset = len(kept_barcodes)
        for idx_r, r in enumerate(replacements):
            for idx_w, w in enumerate(combined):
                if idx_w == offset + idx_r:
                    continue
                if _pair_collides_channel(r, w, t, target_channel):
                    coll_errors += 1
                    break

    ok = bio_errors == 0 and dup_errors == 0 and coll_errors == 0
    return ok, {
        "bio_errors": bio_errors,
        "duplicate_errors": dup_errors,
        "collision_errors": coll_errors,
        "checked_replacements": len(replacements),
        "checked_against_total": len(kept_barcodes) + len(replacements),
    }
