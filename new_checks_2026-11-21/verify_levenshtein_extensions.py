"""Verification and computation suite for general-t Levenshtein extensions on
homopolymer-constrained codes S_q(n, h) (Open Problem (iii) of slcodes.tex).

Pure Python 3.12 standard library only. Import-safe (all execution under
``if __name__ == "__main__":``).

Covers:
1. Exhaustive verification of the Safe Distance-3 t-Deletion Ball Lower Bound:
     |D_t(x) cap S_q(n - t, h)| >= binom(r_safe(x) - 2*(t - 1), t)
   (direct map injectivity & membership in S_q(n - t, h), falsification ladder
   for distance d = 2 showing exact minimal h >= 2 counterexamples while d = 2
   holds at h = 1, plus safe t-deletion upper bound and elementary h >= 2 bound).
2. Exhaustive verification of constrained t-insertion degree bounds:
   - Greedy leftmost embedding bijection for I_t(y),
   - m_h(y) >= m_h(x) - t stability for safe t-deletions,
   - Explicit finite-n safe-vertex degree upper bound on |I_t(y) cap S_q(n, h)|,
   - Explicit merged-vertex O(n^{t-1}) degree upper bound on |I_t(y) cap S_q(n, h)|.
3. Exact small-n t = 2 constrained LPs nu*_2(S_q(n, h)) vs nu*_{2,safe}(S_q(n, h))
   via S_q x Z_2 symmetry reduction and pure-Python simplex (cross-checked
   against unreduced LP), corroborating lim n^2 nu*_2 / |S| = 2 (C*_{q,h})^2.
4. Certified finite-n Cramer bounds for t = 2, 3 and Parry substitution mean
   mu_sub(q, h), constrained GV constants (t-deletion and t-edit), and exact
   local triangle sparsity tables for G_2(S_q(n, h)).
5. Verification and constrained coset audit of Nguyen-Cai-Siegel (2024)
   Differential VT (D-VT) codes on S_q(n, h) for q in {3, 4}.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

# Reuse proven pure-stdlib primitives from verify_constrained_bounds.py
from verify_constrained_bounds import (
    canonical_orbit_rep,
    count_S_q_n_h,
    count_max_runs,
    generate_S_q_n_h,
    max_run_length,
    num_runs,
    optimize_nonasymptotic_cramer,
    parry_quantities,
    runs_of,
    safe_deletion_count,
    solve_lp_weighted,
    t_deletion_ball,
)


# ---------------------------------------------------------------------------
# Helpers for safe runs, distance-d subsets, and t-insertion balls
# ---------------------------------------------------------------------------

def safe_run_indices(s: Sequence[int], h: int) -> List[int]:
    """Return sorted 0-based indices of safe runs of s in S_q(n, h)."""
    rs = runs_of(s)
    r = len(rs)
    safe: List[int] = []
    for i in range(r):
        if 1 <= i <= r - 2 and rs[i][1] == 1 and rs[i - 1][0] == rs[i + 1][0]:
            if rs[i - 1][1] + rs[i + 1][1] > h:
                continue
        safe.append(i)
    return safe


def delete_from_run_indices(
    rs: Sequence[Tuple[int, int]], chosen: Sequence[int]
) -> Tuple[int, ...]:
    """Delete 1 symbol from each run index in `chosen`."""
    chosen_set = set(chosen)
    out: List[int] = []
    for idx, (sym, length) in enumerate(rs):
        new_len = length - (1 if idx in chosen_set else 0)
        if new_len > 0:
            out.extend([sym] * new_len)
    return tuple(out)


def dist_d_subsets(indices: Sequence[int], t: int, d: int) -> List[Tuple[int, ...]]:
    """Generate all t-element subsets of sorted `indices` with pairwise diff >= d."""
    m = len(indices)
    out: List[Tuple[int, ...]] = []
    buf: List[int] = []

    def dfs(start: int, last_val: Optional[int]) -> None:
        if len(buf) == t:
            out.append(tuple(buf))
            return
        rem = t - len(buf)
        for pos in range(start, m - rem + 1):
            val = indices[pos]
            if last_val is None or val - last_val >= d:
                buf.append(val)
                dfs(pos + 1, val)
                buf.pop()

    dfs(0, None)
    return out


def unconstrained_insertion_ball_size(q: int, n: int, t: int) -> int:
    """Exact Levenshtein formula |I_t(y)| for y of length n - t."""
    return sum(math.comb(n, j) * ((q - 1) ** j) for j in range(t + 1))


def safe_t_insertion_upper_bound(q: int, n: int, h: int, t: int, mh_y: int) -> float:
    """Explicit finite-n upper bound on |I_t(y) cap S_q(n, h)| for y in S_q(n-t, h).

    Uses greedy leftmost embedding decomposition:
      - Non-simple tuples: |I_t(y)| - binom(n - t, t) * (q - 1)^t
      - Clustered simple tuples (gap <= h): <= (t - 1) * h * binom(n - t, t - 1) * (q - 1)^t
      - Well-separated simple tuples: <= ((q - 1)*(n - t) - max(0, mh_y - 1))^t / t!
    """
    n_slots = n - t
    total_I = unconstrained_insertion_ball_size(q, n, t)
    simple_unconstrained = math.comb(n_slots, t) * ((q - 1) ** t) if n_slots >= t else 0
    n_multi = total_I - simple_unconstrained
    if t >= 2 and n_slots >= t - 1:
        n_clustered = (t - 1) * h * math.comb(n_slots, t - 1) * ((q - 1) ** t)
    else:
        n_clustered = 0
    mh_int_lb = max(0, mh_y - 1)
    eff_sum = max(0, (q - 1) * n_slots - mh_int_lb)
    well_sep = (eff_sum ** t) / math.factorial(t)
    return well_sep + n_multi + n_clustered


def merged_t_insertion_upper_bound(q: int, n: int, t: int, max_run_y: int) -> int:
    """Explicit upper bound on |I_t(y) cap S_q(n, h)| for merged y with a run of
    length max_run_y > h: <= (max_run_y - 1) * (q - 1) * |I_{t-1}(y')|."""
    return (max_run_y - 1) * (q - 1) * unconstrained_insertion_ball_size(q, n, t - 1)


def edit_distance_leq(a: Tuple[int, ...], b: Tuple[int, ...], max_d: int) -> bool:
    """Return True iff Levenshtein edit distance d_L(a, b) <= max_d (banded DP)."""
    n = len(a)
    m = len(b)
    if abs(n - m) > max_d:
        return False
    INF = max_d + 1
    prev = list(range(m + 1))
    for i in range(1, n + 1):
        curr = [INF] * (m + 1)
        lo = max(1, i - max_d)
        hi = min(m, i + max_d)
        if i <= max_d:
            curr[0] = i
        ai = a[i - 1]
        row_min = curr[0]
        for j in range(lo, hi + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j - 1] + cost
            if prev[j] + 1 < v:
                v = prev[j] + 1
            if curr[j - 1] + 1 < v:
                v = curr[j - 1] + 1
            curr[j] = v
            if v < row_min:
                row_min = v
        if row_min > max_d:
            return False
        prev = curr
    return prev[m] <= max_d


# ---------------------------------------------------------------------------
# 1. Exhaustive verification of Safe Distance-3 t-Deletion Ball Lower Bound
# ---------------------------------------------------------------------------

def verify_safe_t_deletion_bounds() -> Dict:
    regimes = [
        (2, 1, 10, [1, 2, 3, 4]),
        (2, 2, 10, [1, 2, 3, 4]),
        (2, 3, 10, [1, 2, 3, 4]),
        (3, 1, 7, [1, 2, 3]),
        (3, 2, 7, [1, 2, 3]),
        (3, 3, 7, [1, 2, 3]),
        (4, 1, 6, [1, 2, 3]),
        (4, 2, 6, [1, 2, 3]),
        (4, 3, 6, [1, 2, 3]),
    ]

    summary_rows: List[Dict] = []
    d2_map_counterexamples: List[Dict] = []
    d2_numeric_counterexamples: List[Dict] = []
    d3_total_strings_checked = 0
    d3_injectivity_failures = 0
    d3_membership_failures = 0
    d3_numeric_failures = 0
    h1_d2_failures = 0
    elem_h_ge_2_failures = 0
    upper_bound_failures = 0

    for q, h, max_n, ts in regimes:
        for n in range(1, max_n + 1):
            S = generate_S_q_n_h(q, n, h)
            for t in ts:
                if t > n:
                    continue
                d3_min_slack = None
                d2_map_escapes = 0
                d2_map_collisions = 0
                d2_num_viol = 0
                for x in S:
                    d3_total_strings_checked += 1
                    rs = runs_of(x)
                    r_val = len(rs)
                    s_idx = safe_run_indices(x, h)
                    r_safe = len(s_idx)

                    # Exact safe t-deletion ball
                    ball_t = t_deletion_ball(x, t)
                    safe_ball_t = {y for y in ball_t if max_run_length(y) <= h}
                    safe_sz = len(safe_ball_t)

                    # Check distance-3 map injectivity & membership
                    subs_d3 = dist_d_subsets(s_idx, t, 3)
                    seen_d3: Set[Tuple[int, ...]] = set()
                    for A in subs_d3:
                        yA = delete_from_run_indices(rs, A)
                        if max_run_length(yA) > h:
                            d3_membership_failures += 1
                        if yA in seen_d3:
                            d3_injectivity_failures += 1
                        seen_d3.add(yA)
                    lb_d3 = math.comb(r_safe - 2 * (t - 1), t) if r_safe - 2 * (t - 1) >= t else 0
                    assert len(subs_d3) >= lb_d3
                    if safe_sz < lb_d3:
                        d3_numeric_failures += 1
                    slack = safe_sz - lb_d3
                    if d3_min_slack is None or slack < d3_min_slack:
                        d3_min_slack = slack

                    # Elementary h >= 2 bound
                    if h >= 2:
                        r_elem = math.ceil(n / (h + 2))
                        lb_elem = (
                            math.comb(r_elem - 2 * (t - 1), t)
                            if r_elem - 2 * (t - 1) >= t
                            else 0
                        )
                        if safe_sz < lb_elem:
                            elem_h_ge_2_failures += 1

                    # Safe t-deletion upper bound
                    ub_main = math.comb(r_safe, t) if r_safe >= t else 0
                    ub_cl = (
                        3 * (t - 1) * math.comb(r_val + t - 2, t - 1)
                        if t >= 2
                        else 0
                    )
                    if safe_sz > ub_main + ub_cl:
                        upper_bound_failures += 1

                    # Falsification ladder for distance d = 2
                    if t >= 2:
                        subs_d2 = dist_d_subsets(s_idx, t, 2)
                        seen_d2: Set[Tuple[int, ...]] = set()
                        for A in subs_d2:
                            yA = delete_from_run_indices(rs, A)
                            if yA in seen_d2:
                                d2_map_collisions += 1
                            seen_d2.add(yA)
                            if max_run_length(yA) > h:
                                d2_map_escapes += 1
                                if h == 1:
                                    h1_d2_failures += 1
                                if len(d2_map_counterexamples) < 6 and not any(
                                    c["q"] == q and c["h"] == h and c["t"] == t
                                    for c in d2_map_counterexamples
                                ):
                                    d2_map_counterexamples.append(
                                        {
                                            "q": q,
                                            "h": h,
                                            "n": n,
                                            "t": t,
                                            "x": "".join(map(str, x)),
                                            "safe_run_indices_1based": [i + 1 for i in s_idx],
                                            "chosen_runs_1based": [i + 1 for i in A],
                                            "y_A": "".join(map(str, yA)),
                                            "max_run_yA": max_run_length(yA),
                                        }
                                    )
                        lb_d2 = math.comb(r_safe - (t - 1), t) if r_safe - (t - 1) >= t else 0
                        if safe_sz < lb_d2:
                            d2_num_viol += 1
                            if len(d2_numeric_counterexamples) < 6 and not any(
                                c["q"] == q and c["h"] == h and c["t"] == t
                                for c in d2_numeric_counterexamples
                            ):
                                d2_numeric_counterexamples.append(
                                    {
                                        "q": q,
                                        "h": h,
                                        "n": n,
                                        "t": t,
                                        "x": "".join(map(str, x)),
                                        "r_safe": r_safe,
                                        "safe_ball_size": safe_sz,
                                        "binom_d2": lb_d2,
                                        "binom_d3": lb_d3,
                                    }
                                )
                assert d2_map_collisions == 0, f"Unexpected d=2 injectivity failure at q={q},h={h},n={n},t={t}"
                if n == max_n:
                    summary_rows.append(
                        {
                            "q": q,
                            "h": h,
                            "n": n,
                            "t": t,
                            "num_strings": len(S),
                            "d3_min_slack": d3_min_slack,
                            "d2_map_escapes": d2_map_escapes,
                            "d2_numeric_violations": d2_num_viol,
                        }
                    )

    assert d3_injectivity_failures == 0
    assert d3_membership_failures == 0
    assert d3_numeric_failures == 0
    assert h1_d2_failures == 0
    assert elem_h_ge_2_failures == 0
    assert upper_bound_failures == 0

    return {
        "status": "PASS",
        "total_string_t_checks": d3_total_strings_checked,
        "d3_injectivity_failures": d3_injectivity_failures,
        "d3_membership_failures": d3_membership_failures,
        "d3_numeric_failures": d3_numeric_failures,
        "h1_d2_failures": h1_d2_failures,
        "elem_h_ge_2_failures": elem_h_ge_2_failures,
        "safe_t_del_upper_bound_failures": upper_bound_failures,
        "d2_map_escapes_minimal_witnesses": d2_map_counterexamples,
        "d2_numeric_ineq_minimal_witnesses": d2_numeric_counterexamples,
        "max_n_summary_rows": summary_rows,
    }


# ---------------------------------------------------------------------------
# 2. Exhaustive verification of constrained t-insertion degrees & m_h stability
# ---------------------------------------------------------------------------

def verify_t_insertion_degrees_and_mh() -> Dict:
    regimes = [
        (2, 2, 10, [2, 3]),
        (2, 3, 10, [2, 3]),
        (3, 1, 7, [2, 3]),
        (3, 2, 7, [2, 3]),
        (3, 3, 7, [2]),
        (4, 1, 6, [2]),
        (4, 2, 6, [2]),
        (4, 3, 6, [2]),
    ]
    mh_violations = 0
    safe_deg_violations = 0
    merged_deg_violations = 0
    total_pairs_mh = 0
    total_safe_verts = 0
    total_merged_verts = 0
    rows: List[Dict] = []

    for q, h, max_n, ts in regimes:
        for t in ts:
            for n in range(t + 1, max_n + 1):
                S = generate_S_q_n_h(q, n, h)
                # Build exact constrained degrees deg_{S_q(n,h)}(y)
                deg_all: Dict[Tuple[int, ...], int] = Counter()
                for x in S:
                    mh_x = count_max_runs(x, h)
                    for y in t_deletion_ball(x, t):
                        deg_all[y] += 1
                        if max_run_length(y) <= h:
                            total_pairs_mh += 1
                            if count_max_runs(y, h) < mh_x - t:
                                mh_violations += 1

                max_safe_deg = 0
                max_safe_ratio = 0.0
                max_merged_deg = 0
                max_merged_bound_ratio = 0.0
                n_safe_v = 0
                n_merged_v = 0

                for y, deg in deg_all.items():
                    mr = max_run_length(y)
                    if mr <= h:
                        n_safe_v += 1
                        total_safe_verts += 1
                        mh_y = count_max_runs(y, h)
                        ub = safe_t_insertion_upper_bound(q, n, h, t, mh_y)
                        if deg > ub + 1e-9:
                            safe_deg_violations += 1
                        if deg > max_safe_deg:
                            max_safe_deg = deg
                        if ub > 0 and deg / ub > max_safe_ratio:
                            max_safe_ratio = deg / ub
                    else:
                        n_merged_v += 1
                        total_merged_verts += 1
                        ub_m = merged_t_insertion_upper_bound(q, n, t, mr)
                        if deg > ub_m:
                            merged_deg_violations += 1
                        if deg > max_merged_deg:
                            max_merged_deg = deg
                        if ub_m > 0 and deg / ub_m > max_merged_bound_ratio:
                            max_merged_bound_ratio = deg / ub_m

                if n == max_n:
                    rows.append(
                        {
                            "q": q,
                            "h": h,
                            "n": n,
                            "t": t,
                            "num_safe_verts": n_safe_v,
                            "num_merged_verts": n_merged_v,
                            "max_safe_deg": max_safe_deg,
                            "max_merged_deg": max_merged_deg,
                            "max_safe_deg_over_ub": round(max_safe_ratio, 6),
                            "max_merged_deg_over_ub": round(max_merged_bound_ratio, 6),
                        }
                    )

    assert mh_violations == 0
    assert safe_deg_violations == 0
    assert merged_deg_violations == 0

    return {
        "status": "PASS",
        "mh_stability_pairs_checked": total_pairs_mh,
        "mh_stability_violations": mh_violations,
        "safe_vertices_checked": total_safe_verts,
        "safe_deg_ub_violations": safe_deg_violations,
        "merged_vertices_checked": total_merged_verts,
        "merged_deg_ub_violations": merged_deg_violations,
        "max_n_summary_rows": rows,
    }


# ---------------------------------------------------------------------------
# 3. Exact small-n t = 2 constrained LPs nu*_2 vs nu*_{2, safe}
# ---------------------------------------------------------------------------

def compute_exact_t_lp(
    q: int, n: int, h: int, t: int, verify_unreduced: bool = False
) -> Dict:
    """Compute exact nu*_t(S_q(n,h)) vs nu*_{t,safe}(S_q(n,h)) using S_q x Z_2
    orbit symmetry reduction and pure-Python simplex."""
    S = generate_S_q_n_h(q, n, h)
    x_orbit_id: Dict[Tuple[int, ...], int] = {}
    x_orbit_sizes: List[int] = []
    x_to_oid: List[int] = []
    for x in S:
        rep = canonical_orbit_rep(x)
        oid = x_orbit_id.get(rep)
        if oid is None:
            oid = len(x_orbit_sizes)
            x_orbit_id[rep] = oid
            x_orbit_sizes.append(0)
        x_orbit_sizes[oid] += 1
        x_to_oid.append(oid)

    v_orbit_id_all: Dict[Tuple[int, ...], int] = {}
    v_orbit_members_all: List[Set[Tuple[int, ...]]] = []
    inc_all: List[Dict[int, int]] = []

    v_orbit_id_safe: Dict[Tuple[int, ...], int] = {}
    v_orbit_members_safe: List[Set[Tuple[int, ...]]] = []
    inc_safe: List[Dict[int, int]] = []

    for x, oid in zip(S, x_to_oid):
        for y in t_deletion_ball(x, t):
            yrep = canonical_orbit_rep(y)
            vid = v_orbit_id_all.get(yrep)
            if vid is None:
                vid = len(v_orbit_members_all)
                v_orbit_id_all[yrep] = vid
                v_orbit_members_all.append(set())
                inc_all.append({})
            v_orbit_members_all[vid].add(y)
            inc_all[vid][oid] = inc_all[vid].get(oid, 0) + 1

            if max_run_length(y) <= h:
                svid = v_orbit_id_safe.get(yrep)
                if svid is None:
                    svid = len(v_orbit_members_safe)
                    v_orbit_id_safe[yrep] = svid
                    v_orbit_members_safe.append(set())
                    inc_safe.append({})
                v_orbit_members_safe[svid].add(y)
                inc_safe[svid][oid] = inc_safe[svid].get(oid, 0) + 1

    cons_all = [
        [(oid, cnt / len(v_orbit_members_all[vid])) for oid, cnt in row.items()]
        for vid, row in enumerate(inc_all)
    ]
    cons_safe = [
        [(oid, cnt / len(v_orbit_members_safe[svid])) for oid, cnt in row.items()]
        for svid, row in enumerate(inc_safe)
    ]

    obj_weights = [float(sz) for sz in x_orbit_sizes]
    nu_all = solve_lp_weighted(cons_all, obj_weights)
    nu_safe = solve_lp_weighted(cons_safe, obj_weights)

    if verify_unreduced:
        all_v: Dict[Tuple[int, ...], int] = {}
        full_cons: List[List[Tuple[int, float]]] = []
        for j, x in enumerate(S):
            for y in t_deletion_ball(x, t):
                vid = all_v.get(y)
                if vid is None:
                    vid = len(all_v)
                    all_v[y] = vid
                    full_cons.append([])
                full_cons[vid].append((j, 1.0))
        nu_unred = solve_lp_weighted(full_cons, [1.0] * len(S))
        assert abs(nu_all - nu_unred) < 1e-8, f"Unreduced mismatch: {nu_all} vs {nu_unred}"

    pq = parry_quantities(q, h)
    limit_const = math.factorial(t) * (pq["C_star"] ** t)
    size_S = len(S)
    return {
        "q": q,
        "h": h,
        "n": n,
        "t": t,
        "size_S": size_S,
        "x_orbits": len(x_orbit_sizes),
        "v_orbits_all": len(v_orbit_members_all),
        "v_orbits_safe": len(v_orbit_members_safe),
        "nu_star_all": round(nu_all, 6),
        "nu_star_safe": round(nu_safe, 6),
        "safe_over_all_ratio": round(nu_safe / nu_all, 6),
        "nt_nu_over_S": round((n ** t) * nu_all / size_S, 6),
        "limit_t_fact_Cstar_t": round(limit_const, 6),
        "ratio_to_limit": round(((n ** t) * nu_all / size_S) / limit_const, 6),
    }


def run_small_n_t2_lps() -> Dict:
    cases = [
        # (q, h, n, verify_unreduced)
        (2, 2, 5, True),
        (2, 2, 6, True),
        (2, 2, 7, True),
        (2, 2, 8, False),
        (2, 2, 9, False),
        (2, 2, 10, False),
        (2, 2, 11, False),
        (2, 2, 12, False),
        (2, 3, 6, True),
        (2, 3, 7, False),
        (2, 3, 8, False),
        (2, 3, 9, False),
        (2, 3, 10, False),
        (3, 1, 5, True),
        (3, 1, 6, False),
        (3, 1, 7, False),
        (3, 1, 8, False),
        (3, 1, 9, False),
        (3, 2, 5, True),
        (3, 2, 6, False),
        (3, 2, 7, False),
        (4, 1, 5, True),
        (4, 1, 6, False),
        (4, 1, 7, False),
        (4, 2, 5, False),
        (4, 2, 6, False),
    ]
    rows = []
    for q, h, n, v_unred in cases:
        rows.append(compute_exact_t_lp(q, n, h, 2, verify_unreduced=v_unred))
    return {"status": "PASS", "num_cases": len(rows), "t2_lp_table": rows}


# ---------------------------------------------------------------------------
# 4. Parry substitution mean mu_sub(q, h), GV constants, and local sparsity
# ---------------------------------------------------------------------------

def parry_substitution_mean(q: int, h: int) -> Dict[str, float]:
    """Exact Parry mean mu_sub(q, h) of safe 1-substitutions per symbol in S_q(n, h)."""
    pq = parry_quantities(q, h)
    lam = pq["lambda"]
    p_h = pq["p_h"]
    pi = [(q - 1) * (lam ** (-r)) for r in range(1, h + 1)]
    assert abs(sum(pi) - 1.0) < 1e-12
    mean_run_len = sum(r * pi[r - 1] for r in range(1, h + 1))
    p_1 = 1.0 / mean_run_len
    prob_sum_ge_h = sum(
        pi[r - 1] * pi[s - 1]
        for r in range(1, h + 1)
        for s in range(1, h + 1)
        if r + s >= h
    )
    u_run = 2.0 * pi[h - 1] + (pi[0] / (q - 1)) * (prob_sum_ge_h - 2.0 * pi[h - 1])
    mu_sub = (q - 1) - p_1 * u_run
    return {
        "q": q,
        "h": h,
        "lambda": lam,
        "p_1": p_1,
        "p_h": p_h,
        "d_bar_0": pq["d_bar_0"],
        "mu_safe": pq["mu_safe"],
        "C_star": pq["C_star"],
        "prob_run_sum_ge_h": prob_sum_ge_h,
        "mu_sub": mu_sub,
    }


def count_safe_1_substitutions(s: Tuple[int, ...], q: int, h: int) -> int:
    """Exact number of Hamming-1 neighbors of s inside S_q(n, h)."""
    n = len(s)
    lst = list(s)
    cnt = 0
    for i in range(n):
        orig = lst[i]
        for b in range(q):
            if b == orig:
                continue
            lst[i] = b
            if max_run_length(lst) <= h:
                cnt += 1
        lst[i] = orig
    return cnt


def exact_total_safe_1_substitutions(q: int, n: int, h: int) -> int:
    """Exact integer sum_{x in S_q(n, h)} N_sub(x) in O(n * h^2) time."""
    if n == 1:
        return q * (q - 1)
    # v_table[m][L] = count of strings in S_q(m, h) ending in run length L (1..h)
    v_table: List[List[int]] = [[0] * (h + 1)]
    v = [0] * (h + 1)
    v[1] = q
    v_table.append(list(v))
    for _ in range(2, n):
        tot = sum(v[1:])
        nv = [0] * (h + 1)
        nv[1] = (q - 1) * tot
        for r in range(2, h + 1):
            nv[r] = v[r - 1]
        v = nv
        v_table.append(list(v))

    total_pairs = 0
    # Boundary positions i = 1 and i = n (identical by reversal)
    boundary = 0
    for R in range(1, h + 1):
        V = (q - 1) + (1 if R < h else 0)
        boundary += v_table[n - 1][R] * V * (V - 1)
    total_pairs += 2 * boundary

    # Interior positions i = 2..n-1 (prefix length m1 = i-1, suffix length m2 = n-i)
    for m1 in range(1, n - 1):
        m2 = n - 1 - m1
        v1 = v_table[m1]
        v2 = v_table[m2]
        for L in range(1, h + 1):
            c1 = v1[L] // q  # per fixed ending symbol
            for R in range(1, h + 1):
                c2 = v2[R] // q  # per fixed starting symbol
                # Same symbol c == d (q choices)
                V_same = (q - 1) + (1 if L + R + 1 <= h else 0)
                # Distinct symbols c != d (q * (q - 1) choices)
                V_diff = (q - 2) + (1 if L < h else 0) + (1 if R < h else 0)
                total_pairs += c1 * c2 * (
                    q * V_same * (V_same - 1) + q * (q - 1) * V_diff * (V_diff - 1)
                )
    return total_pairs


def verify_gv_constants_and_mu_sub() -> Dict:
    pairs = [(2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2), (4, 3)]
    parry_rows = []
    for q, h in pairs:
        info = parry_substitution_mean(q, h)
        # Empirical brute-force check at small n, cross-checked identically with DP
        n_emp = 10 if q == 2 else (7 if q == 3 else 6)
        S = generate_S_q_n_h(q, n_emp, h)
        bf_sum = sum(count_safe_1_substitutions(x, q, h) for x in S)
        dp_sum_small = exact_total_safe_1_substitutions(q, n_emp, h)
        assert bf_sum == dp_sum_small, f"DP vs BF mismatch at q={q}, h={h}, n={n_emp}"
        avg_sub_small = bf_sum / (len(S) * n_emp)

        # Exact DP evaluation at n = 200 to verify convergence to mu_sub_theory
        n_large = 200
        dp_sum_200 = exact_total_safe_1_substitutions(q, n_large, h)
        size_200 = count_S_q_n_h(q, n_large, h)
        avg_sub_200 = dp_sum_200 / (size_200 * n_large)
        assert abs(avg_sub_200 - info["mu_sub"]) < 0.015, (
            f"mu_sub convergence check failed at q={q}, h={h}: {avg_sub_200} vs {info['mu_sub']}"
        )

        # Compute exact GV constants for t = 1, 2, 3
        lam = info["lambda"]
        d0 = info["d_bar_0"]
        mu_s = info["mu_safe"]
        mu_sub = info["mu_sub"]
        gv_by_t = {}
        for t in [1, 2, 3]:
            c_del_gv = ((math.factorial(t) ** 2) * (lam ** t)) / (d0 ** (2 * t))
            k_edit = sum(
                ((mu_s * d0) ** d)
                / ((math.factorial(d) ** 2) * math.factorial(2 * t - 2 * d))
                * (mu_sub ** (2 * t - 2 * d))
                for d in range(t + 1)
            )
            c_edit_gv = 1.0 / k_edit
            c_lp_ub = math.factorial(t) * (info["C_star"] ** t)
            gv_by_t[f"t={t}"] = {
                "lp_upper_const_t_fact_Cstar_t": round(c_lp_ub, 6),
                "del_gv_lower_const": round(c_del_gv, 6),
                "edit_gv_ball_const_K": round(k_edit, 6),
                "edit_gv_lower_const": round(c_edit_gv, 6),
            }
        # Certified Cramer for c = 0.8 * mu_safe (works for all t >= 1!)
        cram = optimize_nonasymptotic_cramer(q, h, 0.8)
        parry_rows.append(
            {
                "q": q,
                "h": h,
                "lambda": round(lam, 6),
                "p_1": round(info["p_1"], 6),
                "p_h": round(info["p_h"], 6),
                "d_bar_0": round(d0, 6),
                "mu_safe": round(mu_s, 6),
                "mu_sub_theory": round(mu_sub, 6),
                "mu_sub_bf_n": n_emp,
                "mu_sub_bf_val": round(avg_sub_small, 6),
                "mu_sub_exact_dp_n200": round(avg_sub_200, 6),
                "mu_sub_abs_err_n200": round(abs(avg_sub_200 - mu_sub), 6),
                "cramer_80pct_mu_over_lam": round(cram["decay_ratio_mu_over_lam"], 6),
                "cramer_80pct_K": round(cram["K_cert"], 6),
                "bounds_by_t": gv_by_t,
            }
        )
    return {"status": "PASS", "parry_and_gv_table": parry_rows}


def verify_constrained_local_sparsity() -> Dict:
    """Compute exact local triangle sparsity stats for G_2(S_q(n, h)) (t = 1 edit graph)."""
    regimes = [
        (2, 2, [5, 6, 7, 8, 9, 10]),
        (2, 3, [5, 6, 7, 8, 9]),
        (3, 1, [4, 5, 6, 7]),
        (3, 2, [4, 5, 6]),
        (4, 1, [4, 5]),
    ]
    rows = []
    for q, h, ns in regimes:
        for n in ns:
            S = generate_S_q_n_h(q, n, h)
            N = len(S)
            # Build adjacency bitsets via exact 1-edit balls? Better: d_L(u,v) <= 2
            # iff E_1(u) cap E_1(v) != empty! Wait: d_L(u,v) <= 2 iff there exists
            # intermediate z (len n-1, n, or n+1) with d_L(u,z)<=1 and d_L(v,z)<=1!
            # Using 1-edit balls is O(N * q * n) instead of O(N^2 * n^2)!
            buckets: Dict[Tuple[int, ...], List[int]] = {}
            for idx, x in enumerate(S):
                # E_1(x): x itself, 1-deletions, 1-substitutions, 1-insertions
                e1: Set[Tuple[int, ...]] = {x}
                for i in range(n):
                    e1.add(x[:i] + x[i + 1 :])
                    for b in range(q):
                        if b != x[i]:
                            e1.add(x[:i] + (b,) + x[i + 1 :])
                for i in range(n + 1):
                    for b in range(q):
                        e1.add(x[:i] + (b,) + x[i:])
                for z in e1:
                    buckets.setdefault(z, []).append(idx)

            adj = [0] * N
            for members in buckets.values():
                if len(members) <= 1:
                    continue
                mask = 0
                for u in members:
                    mask |= 1 << u
                for u in members:
                    adj[u] |= mask ^ (1 << u)

            # Spot-check against direct banded DP for small N <= 100
            if N <= 100:
                for i in range(N):
                    for j in range(i + 1, N):
                        has_edge = bool((adj[i] >> j) & 1)
                        assert has_edge == edit_distance_leq(S[i], S[j], 2)

            degs = [m.bit_count() for m in adj]
            delta_max = max(degs)
            avg_deg = sum(degs) / N
            # Count triangles: for each vertex u, unordered edges inside N(u)
            # equals (1/2) * sum_{v in N(u)} |N(u) cap N(v)|
            total_t_ordered = 0
            max_codeg = 0
            for u in range(N):
                nu = adj[u]
                tmp = nu
                while tmp:
                    lsb = tmp & -tmp
                    v = lsb.bit_length() - 1
                    c = (nu & adj[v]).bit_count()
                    total_t_ordered += c
                    if c > max_codeg:
                        max_codeg = c
                    tmp ^= lsb
            avg_edges_in_Nu = (total_t_ordered / 2.0) / N
            rows.append(
                {
                    "q": q,
                    "h": h,
                    "n": n,
                    "N": N,
                    "delta_max": delta_max,
                    "avg_deg": round(avg_deg, 4),
                    "max_codeg": max_codeg,
                    "avg_edges_in_Nu": round(avg_edges_in_Nu, 4),
                    "avg_edges_over_delta_sq": round(
                        avg_edges_in_Nu / (delta_max * delta_max), 6
                    )
                    if delta_max > 0
                    else 0.0,
                    "max_codeg_over_delta": round(max_codeg / delta_max, 6)
                    if delta_max > 0
                    else 0.0,
                }
            )
    return {"status": "PASS", "constrained_edit_graph_sparsity": rows}


# ---------------------------------------------------------------------------
# 5. Audit of Nguyen-Cai-Siegel (2024) Differential VT (D-VT) codes on S_q(n,h)
# ---------------------------------------------------------------------------

def dvt_syndrome(x: Tuple[int, ...], q: int) -> int:
    """Differential VT syndrome (Nguyen, Cai, Siegel 2024):
    y_k = (x_k - x_{k+1}) mod q (1 <= k <= n, x_{n+1} = 0),
    Syn(x) = sum_{k=1}^n k * y_k mod (q * n)."""
    n = len(x)
    s = 0
    for k in range(n):
        nxt = x[k + 1] if k + 1 < n else 0
        yk = (x[k] - nxt) % q
        s += (k + 1) * yk
    return s % (q * n)


def audit_dvt_on_constrained() -> Dict:
    # Step 1: Verify D-VT single-deletion correctness exhaustively on Sigma_q^n
    correctness_checks = []
    for q, max_n in [(3, 6), (4, 5)]:
        for n in range(2, max_n + 1):
            cosets: Dict[int, List[Tuple[int, ...]]] = {}
            for x in itertools.product(range(q), repeat=n):
                cosets.setdefault(dvt_syndrome(x, q), []).append(x)
            collisions = 0
            for s, words in cosets.items():
                seen: Set[Tuple[int, ...]] = set()
                for x in words:
                    for y in t_deletion_ball(x, 1):
                        if y in seen:
                            collisions += 1
                        seen.add(y)
            assert collisions == 0, f"D-VT collision at q={q}, n={n}"
            sizes = [len(cosets.get(s, [])) for s in range(q * n)]
            correctness_checks.append(
                {
                    "q": q,
                    "n": n,
                    "num_cosets": q * n,
                    "min_coset": min(sizes),
                    "max_coset": max(sizes),
                    "avg_coset": round((q ** n) / (q * n), 4),
                    "collisions": collisions,
                }
            )

    # Step 2: Exact D-VT coset size distribution restricted to S_q(n, h)
    # Use DP over (pos, last_sym, run_len, partial_syn_prefix) -> count!
    # Notice: y_k depends on x_k and x_{k+1}, and at the end y_n = x_n.
    # For k = 1..n-1, transition x_k -> x_{k+1} contributes k * ((x_k - x_{k+1}) mod q).
    # At the end, x_n contributes n * x_n.
    constrained_rows = []
    for q, h, ns in [
        (3, 1, [4, 6, 8, 10, 12]),
        (3, 2, [4, 6, 8, 10, 12]),
        (4, 1, [4, 6, 8, 10, 12]),
        (4, 2, [4, 6, 8, 10, 12]),
        (4, 3, [4, 6, 8, 10, 12]),
    ]:
        for n in ns:
            mod = q * n
            # dp[(last_sym, run_len)] = list of length mod
            dp: Dict[Tuple[int, int], List[int]] = {}
            for sym in range(q):
                arr = [0] * mod
                arr[0] = 1
                dp[(sym, 1)] = arr
            for k in range(1, n):  # transition from x_k (1-based) to x_{k+1}
                new_dp: Dict[Tuple[int, int], List[int]] = {}
                for (last_sym, rlen), arr in dp.items():
                    for nxt in range(q):
                        if nxt == last_sym:
                            if rlen >= h:
                                continue
                            nr = rlen + 1
                        else:
                            nr = 1
                        delta = (k * ((last_sym - nxt) % q)) % mod
                        tgt = new_dp.get((nxt, nr))
                        if tgt is None:
                            tgt = [0] * mod
                            new_dp[(nxt, nr)] = tgt
                        if delta == 0:
                            for idx in range(mod):
                                tgt[idx] += arr[idx]
                        else:
                            for idx in range(mod):
                                tgt[(idx + delta) % mod] += arr[idx]
                dp = new_dp
            # Final term n * (x_n mod q)
            totals = [0] * mod
            for (last_sym, _), arr in dp.items():
                delta = (n * last_sym) % mod
                for idx in range(mod):
                    totals[(idx + delta) % mod] += arr[idx]

            size_S = sum(totals)
            assert size_S == count_S_q_n_h(q, n, h)
            # Cross-check DP against brute force at n == 4
            if n == 4:
                bf = Counter(dvt_syndrome(x, q) for x in generate_S_q_n_h(q, n, h))
                for s in range(mod):
                    assert totals[s] == bf[s]

            avg = size_S / mod
            mx = max(totals)
            mn = min(totals)
            constrained_rows.append(
                {
                    "q": q,
                    "h": h,
                    "n": n,
                    "size_S": size_S,
                    "num_cosets_qn": mod,
                    "avg": round(avg, 4),
                    "max": mx,
                    "min": mn,
                    "max_over_avg": round(mx / avg, 6),
                    "min_over_avg": round(mn / avg, 6),
                }
            )
    return {
        "status": "PASS",
        "unconstrained_correctness": correctness_checks,
        "constrained_dvt_cosets": constrained_rows,
    }


def run_all_checks() -> Dict:
    t0 = time.perf_counter()
    res: Dict = {}
    res["safe_t_deletion_bounds"] = verify_safe_t_deletion_bounds()
    res["t_insertion_degrees_and_mh"] = verify_t_insertion_degrees_and_mh()
    res["small_n_t2_constrained_lps"] = run_small_n_t2_lps()
    res["parry_mu_sub_and_gv_bounds"] = verify_gv_constants_and_mu_sub()
    res["constrained_local_sparsity"] = verify_constrained_local_sparsity()
    res["dvt_constrained_audit"] = audit_dvt_on_constrained()
    res["elapsed_seconds"] = round(time.perf_counter() - t0, 3)
    return res


if __name__ == "__main__":
    results = run_all_checks()
    out_path = Path(__file__).with_name("result_levenshtein_extensions.json")
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"ALL CHECKS PASSED in {results['elapsed_seconds']}s -> {out_path}")
    print(
        "d=3 checks:",
        results["safe_t_deletion_bounds"]["total_string_t_checks"],
        "d=2 map counterexamples:",
        len(results["safe_t_deletion_bounds"]["d2_map_escapes_minimal_witnesses"]),
        "d=2 numeric counterexamples:",
        len(results["safe_t_deletion_bounds"]["d2_numeric_ineq_minimal_witnesses"]),
    )
    print(
        "t-ins checks: mh_pairs=",
        results["t_insertion_degrees_and_mh"]["mh_stability_pairs_checked"],
        "safe_v=",
        results["t_insertion_degrees_and_mh"]["safe_vertices_checked"],
        "merged_v=",
        results["t_insertion_degrees_and_mh"]["merged_vertices_checked"],
    )
    print(
        "t=2 LPs computed:",
        results["small_n_t2_constrained_lps"]["num_cases"],
    )
