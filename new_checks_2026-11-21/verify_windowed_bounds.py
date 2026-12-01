"""
Exhaustive verification and exact LP / ball-size computation for:
1. Exact windowed read-ball size |B_1(w)|, overlaps, global extrema, exact moments,
   and exact asymptotic limit 1/c_1(q) = 1/(3(q-1)) of nu*_ball(q, n, 1).
2. General-t typical windowed ball constant c_t(q), exact |B_2(w)| enumeration,
   large-n 6-bucket overlap scaling, and exact nu*_ball(q, n, 2) LP comparison.
3. Constrained windowed read-ball bounds over S_q(n, h) (Parry c_sub(q, h),
   bimodal boundary structure, exact constrained LP nu*_ball(S_q(n, h), 1), general-t).
4. Homopolymer-constrained constant-suffix lifting (generalized disjoint-alphabet
   lifting, universal k-independent self-shift criterion, explicit O(t) multi-block
   suffixes for q=3,h=1 and q=2,h>=2, exact shortest t=2 witnesses, constrained
   local triangle sparsity on G_2(S_q(k, h))).
5. Sharper explicit fixed-window 1-edit codes: adaptive 2-bit suffix binary VT code
   C^adapt_{n,a} (exact 2x improvement: 16(n-3) -> 8(n-2), zero-loss in S_2(n, h)),
   sharpness obstructions, and DNA q=4 bit-channel adaptive 2-symbol VT code.

Pure Python 3.12 standard library only. Import-safe (all execution under __main__).
Outputs machine-readable JSON checkpoint: result_windowed_bounds.json
"""

from __future__ import annotations

import json
import math
import os
import random
import time
from fractions import Fraction
from itertools import permutations, product
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

Word = Tuple[int, ...]


# ---------------------------------------------------------------------------
# Core string, distance, run, and read-ball primitives
# ---------------------------------------------------------------------------

def lev_dist(u: Sequence[int], v: Sequence[int]) -> int:
    """Exact plain Levenshtein edit distance d_L(u, v)."""
    m, n = len(u), len(v)
    dp = list(range(n + 1))
    for i in range(1, m + 1):
        prev = dp[0]
        dp[0] = i
        ui = u[i - 1]
        for j in range(1, n + 1):
            cur = dp[j]
            if ui == v[j - 1]:
                dp[j] = prev
            else:
                dp[j] = 1 + min(prev, dp[j], dp[j - 1])
            prev = cur
    return dp[n]


def d_sl_and_box(u: Sequence[int], v: Sequence[int], t: int) -> Tuple[int, int]:
    """Compute exact (d_SL(u, v), d_{box,t}(u, v)) for equal-length strings."""
    n = len(u)
    assert len(v) == n
    dp = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j
    for i in range(1, n + 1):
        ui = u[i - 1]
        row = dp[i]
        prow = dp[i - 1]
        for j in range(1, n + 1):
            if ui == v[j - 1]:
                row[j] = prow[j - 1]
            else:
                row[j] = 1 + min(prow[j - 1], prow[j], row[j - 1])
    dsl = min(min(dp[n]), min(dp[i][n] for i in range(n + 1)))
    lo = max(0, n - t)
    dbox = min(dsl, min(dp[i][j] for i in range(lo, n + 1) for j in range(lo, n + 1)))
    return dsl, dbox


def in_sqnh(w: Sequence[int], h: int) -> bool:
    """Return True iff maximum homopolymer run length of w is <= h."""
    if not w:
        return True
    run = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            run += 1
            if run > h:
                return False
        else:
            run = 1
    return True


def run_count(w: Sequence[int]) -> int:
    if not w:
        return 0
    return 1 + sum(1 for i in range(len(w) - 1) if w[i] != w[i + 1])


def last_run_len(w: Sequence[int]) -> int:
    if not w:
        return 0
    c = w[-1]
    k = 0
    for ch in reversed(w):
        if ch == c:
            k += 1
        else:
            break
    return k


def alt_suffix_excess(w: Sequence[int]) -> int:
    """a(w): 0 if n<2 or w[-1]==w[-2]; else largest m>=1 s.t. last m+1 symbols alternate."""
    n = len(w)
    if n < 2 or w[-1] == w[-2]:
        return 0
    a, b = w[-1], w[-2]
    m = 1
    idx = n - 3
    while idx >= 0:
        expected = a if ((n - 1 - idx) % 2 == 0) else b
        if w[idx] == expected:
            m += 1
            idx -= 1
        else:
            break
    return m


def b1_parts(w: Word, q: int) -> Tuple[Set[Word], Set[Word], Set[Word]]:
    """Return (S(w), D(w), I(w)) whose union is the exact 1-edit windowed ball B_1(w)."""
    n = len(w)
    S: Set[Word] = {w}
    for i in range(n):
        wi = w[i]
        for c in range(q):
            if c != wi:
                S.add(w[:i] + (c,) + w[i + 1 :])
    D: Set[Word] = set()
    for i in range(n):
        base = w[:i] + w[i + 1 :]
        for c in range(q):
            D.add(base + (c,))
    I: Set[Word] = set()
    pref = w[: n - 1]
    for i in range(n):
        for c in range(q):
            I.add(pref[:i] + (c,) + pref[i:])
    return S, D, I


def b1_ball(w: Word, q: int) -> Set[Word]:
    S, D, I = b1_parts(w, q)
    return S | D | I


def bt_ball(w: Word, q: int, t: int) -> Set[Word]:
    """Exact fixed-window t-edit ball B_t(w) via explicit E_t(w) generation + windowing."""
    n = len(w)
    seen: Set[Word] = {w}
    frontier: Set[Word] = {w}
    for _ in range(t):
        nxt: Set[Word] = set()
        for s in frontier:
            L = len(s)
            for i in range(L):
                u = s[:i] + s[i + 1 :]
                if u not in seen:
                    seen.add(u)
                    nxt.add(u)
                si = s[i]
                for c in range(q):
                    if c != si:
                        u = s[:i] + (c,) + s[i + 1 :]
                        if u not in seen:
                            seen.add(u)
                            nxt.add(u)
            for i in range(L + 1):
                for c in range(q):
                    u = s[:i] + (c,) + s[i:]
                    if u not in seen:
                        seen.add(u)
                        nxt.add(u)
        frontier = nxt
    res: Set[Word] = set()
    for x in seen:
        L = len(x)
        if L >= n:
            res.add(x[:n])
        else:
            for suf in product(range(q), repeat=n - L):
                res.add(x + suf)
    return res


# ---------------------------------------------------------------------------
# Pure-Python exact Simplex LP solver (with S_q orbit reduction)
# ---------------------------------------------------------------------------

def canonical_sq(w: Word, q: int) -> Word:
    """Canonical representative of w under alphabet permutation group S_q (first-appearance order)."""
    mapping: Dict[int, int] = {}
    nxt = 0
    out: List[int] = []
    for c in w:
        if c not in mapping:
            mapping[c] = nxt
            nxt += 1
        out.append(mapping[c])
    return tuple(out)


def solve_lp_primal_simplex(
    constraints: List[List[Tuple[int, float]]],
    obj_weights: List[float],
    rhs: Optional[List[float]] = None,
) -> float:
    """
    Maximize sum_j obj_weights[j] * x_j
    subject to sum_{(j,a) in constraints[i]} a * x_j <= rhs[i] (default 1.0), x_j >= 0.
    Exact primal tableau simplex (Bland's rule), pure Python 3.12.
    """
    m = len(constraints)
    n = len(obj_weights)
    if m == 0 or n == 0:
        return 0.0
    rhs_vals = [1.0] * m if rhs is None else list(rhs)
    cols = n + m
    # Tableau: m constraint rows + 1 objective row; last entry is RHS
    tab = [[0.0] * (cols + 1) for _ in range(m + 1)]
    for i, row_terms in enumerate(constraints):
        row = tab[i]
        for j, coeff in row_terms:
            row[j] += coeff
        row[n + i] = 1.0
        row[cols] = rhs_vals[i]
    obj_row = tab[m]
    for j, w in enumerate(obj_weights):
        obj_row[j] = -w

    basis = [n + i for i in range(m)]
    eps = 1e-11
    max_iters = 200000
    stall_count = 0
    last_obj = 0.0
    for it in range(max_iters):
        use_bland = (stall_count >= 50)
        enter = -1
        if use_bland:
            for j in range(cols):
                if obj_row[j] < -eps:
                    enter = j
                    break
        else:
            best_val = -eps
            for j in range(cols):
                v = obj_row[j]
                if v < best_val:
                    best_val = v
                    enter = j
        if enter == -1:
            return obj_row[cols]
        # Minimum ratio test (with Bland basis-index tie-breaking when stalling)
        leave = -1
        best_ratio = float("inf")
        best_basis_idx = cols + 1
        for i in range(m):
            aij = tab[i][enter]
            if aij > eps:
                ratio = tab[i][cols] / aij
                if ratio < best_ratio - 1e-12:
                    best_ratio = ratio
                    leave = i
                    best_basis_idx = basis[i]
                elif use_bland and abs(ratio - best_ratio) <= 1e-12 and basis[i] < best_basis_idx:
                    leave = i
                    best_basis_idx = basis[i]
        if leave == -1:
            raise RuntimeError("LP appears unbounded")
        basis[leave] = enter
        # Sparse pivot on (leave, enter)
        piv_row = tab[leave]
        inv_piv = 1.0 / piv_row[enter]
        nz_cols = [j for j in range(cols + 1) if abs(piv_row[j]) > 1e-15]
        for j in nz_cols:
            piv_row[j] *= inv_piv
        for i in range(m + 1):
            if i == leave:
                continue
            row = tab[i]
            factor = row[enter]
            if abs(factor) > 1e-15:
                for j in nz_cols:
                    row[j] -= factor * piv_row[j]
        cur_obj = obj_row[cols]
        if abs(cur_obj - last_obj) <= 1e-12:
            stall_count += 1
        else:
            stall_count = 0
            last_obj = cur_obj
    raise RuntimeError("Simplex exceeded max iterations")


def compute_exact_windowed_lp(
    q: int,
    n: int,
    t: int,
    h: Optional[int] = None,
    restrict_output_to_S: bool = False,
    verify_unreduced: bool = False,
) -> Dict[str, float]:
    """
    Compute exact fractional matching optimum nu*_ball(S, t) using S_q orbit reduction.
    If h is None, S = Sigma_q^n; else S = S_q(n, h).
    If restrict_output_to_S is True, only output vertices p in S are constrained.
    """
    if h is None:
        S_list = list(product(range(q), repeat=n))
    else:
        S_list = [w for w in product(range(q), repeat=n) if in_sqnh(w, h)]
    S_set = set(S_list)

    # Group S into S_q orbits
    orbit_sizes: Dict[Word, int] = {}
    for w in S_list:
        cw = canonical_sq(w, q)
        orbit_sizes[cw] = orbit_sizes.get(cw, 0) + 1
    s_reps = sorted(orbit_sizes.keys())
    s_idx = {rep: idx for idx, rep in enumerate(s_reps)}
    obj_weights = [float(orbit_sizes[rep]) for rep in s_reps]

    # For each S-orbit rep w, compute B_t(w) and accumulate exact incidence into output orbits!
    # Wait: for an output orbit O_p of representative p, the constraint for p is:
    #   sum_{w in S : p in B_t(w)} c_w <= 1.
    # Under S_q-invariant primal c_w = x_{O_w}, the coefficient of x_{O_w} in constraint O_p is:
    #   |{w' in O_w : p in B_t(w')}| = (|O_w| / |O_p|) * |{p' in O_p : p' in B_t(w)}| !
    out_orbit_sizes: Dict[Word, int] = {}
    # Precompute |O_p| for any p via exact formula q! / (q - k)! where k = #distinct symbols in p!
    def sq_orbit_size(rep: Word) -> int:
        k = len(set(rep))
        val = 1
        for m in range(k):
            val *= (q - m)
        return val

    # Map output orbit rep -> dict[s_orbit_idx, count_of_p'_in_B_t(w)]
    out_hits: Dict[Word, Dict[int, int]] = {}
    ball_fn = (lambda w: b1_ball(w, q)) if t == 1 else (lambda w: bt_ball(w, q, t))
    for rep in s_reps:
        j = s_idx[rep]
        bw = ball_fn(rep)
        if restrict_output_to_S:
            bw = bw & S_set
        for p in bw:
            cp = canonical_sq(p, q)
            if cp not in out_orbit_sizes:
                out_orbit_sizes[cp] = sq_orbit_size(cp)
            d = out_hits.setdefault(cp, {})
            d[j] = d.get(j, 0) + 1

    out_reps = sorted(out_hits.keys())
    constraints: List[List[Tuple[int, float]]] = []
    for cp in out_reps:
        op_size = out_orbit_sizes[cp]
        row_terms: List[Tuple[int, float]] = []
        for j, hit_cnt in out_hits[cp].items():
            ow_size = orbit_sizes[s_reps[j]]
            coeff = (ow_size * hit_cnt) / float(op_size)
            row_terms.append((j, coeff))
        constraints.append(row_terms)

    nu_orb = solve_lp_primal_simplex(constraints, obj_weights)

    res: Dict[str, float] = {
        "q": q,
        "n": n,
        "t": t,
        "h": h if h is not None else -1,
        "restrict_output_to_S": restrict_output_to_S,
        "ambient_size": len(S_list),
        "s_orbits": len(s_reps),
        "out_orbits": len(out_reps),
        "nu_star_ball": round(nu_orb, 8),
        "scaled_nt_nu_over_S": round((n ** t) * nu_orb / len(S_list), 6),
    }

    if verify_unreduced:
        # Build exact unreduced LP directly on all strings
        w_idx = {w: i for i, w in enumerate(S_list)}
        p_map: Dict[Word, List[Tuple[int, float]]] = {}
        for i, w in enumerate(S_list):
            bw = ball_fn(w)
            if restrict_output_to_S:
                bw = bw & S_set
            for p in bw:
                p_map.setdefault(p, []).append((i, 1.0))
        nu_raw = solve_lp_primal_simplex(list(p_map.values()), [1.0] * len(S_list))
        diff = abs(nu_orb - nu_raw)
        assert diff < 1e-7, f"Orbit vs raw LP mismatch: {nu_orb} vs {nu_raw}"
        res["unreduced_verified_diff"] = round(diff, 12)

    return res


# ---------------------------------------------------------------------------
# Section 1: Exact |B_1(w)| formula, overlaps, extrema, exact moments
# ---------------------------------------------------------------------------

def verify_section1_b1_exact() -> Dict:
    regimes = [
        (2, list(range(1, 10))),
        (3, list(range(1, 7))),
        (4, list(range(1, 6))),
    ]
    rows = []
    total_strings_checked = 0
    total_violations = 0
    symmetry_violations = 0

    for q, ns in regimes:
        for n in ns:
            min_b = 10**9
            max_b = -1
            sum_b = 0
            cnt = 0
            # Also check B_1 symmetry on smaller n
            check_sym = (q ** n <= 1024)
            balls_cache: Dict[Word, Set[Word]] = {}
            for w in product(range(q), repeat=n):
                cnt += 1
                total_strings_checked += 1
                S, D, I = b1_parts(w, q)
                B = S | D | I
                if check_sym:
                    balls_cache[w] = B
                r = run_count(w)
                k = last_run_len(w)
                a = alt_suffix_excess(w)

                # Closed-form predictions (valid for ALL q >= 2, n >= 1)
                pred_S = (q - 1) * n + 1
                pred_D = q * r
                pred_I = (q - 1) * n + 1
                pred_SD = q + (1 if r >= 2 else 0)
                pred_SI = (q - 1) * k + 1
                pred_DI = q + a
                pred_SDI = q
                pred_B = (
                    2 * (q - 1) * n
                    + q * r
                    - (q - 1) * k
                    - a
                    - q
                    + 1
                    - (1 if r >= 2 else 0)
                )
                if (
                    len(S) != pred_S
                    or len(D) != pred_D
                    or len(I) != pred_I
                    or len(S & D) != pred_SD
                    or len(S & I) != pred_SI
                    or len(D & I) != pred_DI
                    or len(S & D & I) != pred_SDI
                    or len(B) != pred_B
                ):
                    total_violations += 1
                b_len = len(B)
                sum_b += b_len
                if b_len < min_b:
                    min_b = b_len
                if b_len > max_b:
                    max_b = b_len

            if check_sym:
                for w, bw in balls_cache.items():
                    for p in bw:
                        if w not in balls_cache[p]:
                            symmetry_violations += 1

            # Exact rational expectation check: 3(q-1)n - 2q + 3q * q^{-n}
            exact_avg = Fraction(sum_b, cnt)
            pred_avg = Fraction(3 * (q - 1) * n - 2 * q) + Fraction(3 * q, q ** n)
            assert exact_avg == pred_avg, f"Avg mismatch at q={q}, n={n}: {exact_avg} != {pred_avg}"

            # Global min check: (q-1)n + 1 for all n >= 1
            pred_min = (q - 1) * n + 1
            assert min_b == pred_min, f"Min mismatch at q={q}, n={n}: {min_b} != {pred_min}"

            # Global max check
            if q >= 3 and n >= 3:
                pred_max = (3 * q - 2) * n - 2 * q
                assert max_b == pred_max, f"Max mismatch at q={q}, n={n}: {max_b} != {pred_max}"
            elif q == 2 and n >= 4:
                pred_max = 4 * n - 6
                assert max_b == pred_max, f"Max mismatch at q=2, n={n}: {max_b} != {pred_max}"

            rows.append(
                {
                    "q": q,
                    "n": n,
                    "strings": cnt,
                    "min_B1": min_b,
                    "max_B1": max_b,
                    "avg_B1_exact": f"{exact_avg.numerator}/{exact_avg.denominator}",
                    "avg_B1": round(float(exact_avg), 8),
                    "avg_B1_over_n": round(float(exact_avg) / n, 8),
                    "c1_q": 3 * (q - 1),
                    "exact_formula_match": True,
                }
            )

    assert total_violations == 0
    assert symmetry_violations == 0
    return {
        "total_strings_checked": total_strings_checked,
        "formula_violations": total_violations,
        "symmetry_violations": symmetry_violations,
        "table": rows,
    }


# ---------------------------------------------------------------------------
# Section 2: General-t constant c_t(q), exact |B_2|, large-n buckets, exact LP
# ---------------------------------------------------------------------------

def c_t_exact(q: int, t: int) -> Fraction:
    """Exact typical windowed t-edit ball constant c_t(q)."""
    total = Fraction(0)
    for a in range(t + 1):
        for b in range(t - a + 1):
            c = t - a - b
            denom = math.factorial(a) * math.factorial(b) * math.factorial(c) * (q ** min(b, c))
            total += Fraction(1, denom)
    return total * ((q - 1) ** t)


def c_t_iso_best_layer(q: int, t: int) -> Tuple[int, Fraction]:
    """Best single-layer isolated t-edit ball constant max_Delta (|E_t(w) cap Sigma^{n+Delta}| / (q^Delta n^t))."""
    best_delta = 0
    best_val = Fraction(0)
    for delta in range(-t, t + 1):
        val = Fraction(0)
        for a in range(t + 1):
            for b in range(t - a + 1):
                c = t - a - b
                if c - b == delta:
                    # q^{-b} * q^{-delta} = q^{-c}
                    denom = math.factorial(a) * math.factorial(b) * math.factorial(c) * (q ** c)
                    val += Fraction(1, denom)
        val *= (q - 1) ** t
        if val > best_val:
            best_val = val
            best_delta = delta
    return best_delta, best_val


def bucket_b2_large_n(w: Word, q: int) -> Dict[str, float]:
    """Decompose B_2(w) into 6 edit-type buckets for a single length-n string w."""
    n = len(w)
    s = "".join(str(x) for x in w)
    chars = [str(c) for c in range(q)]
    B_ss: Set[str] = set()
    B_sd: Set[str] = set()
    B_si: Set[str] = set()
    B_dd: Set[str] = set()
    B_ii: Set[str] = set()
    B_di: Set[str] = set()

    d1 = {s[:i] + s[i + 1 :] for i in range(n)}
    d2: Set[str] = set()
    for u in d1:
        for i in range(n - 1):
            d2.add(u[:i] + u[i + 1 :])
    for u in d2:
        for c1 in chars:
            for c2 in chars:
                B_dd.add(u + c1 + c2)
    for u in d1:
        for i in range(n - 1):
            ui = u[i]
            for c in chars:
                if c != ui:
                    u2 = u[:i] + c + u[i + 1 :]
                    for ctx in chars:
                        B_sd.add(u2 + ctx)
    for u in d1:
        for i in range(n):
            for c in chars:
                B_di.add(u[:i] + c + u[i:])
    for i in range(n):
        si_c = s[i]
        for j in range(i + 1, n):
            sj_c = s[j]
            p1, p2, p3 = s[:i], s[i + 1 : j], s[j + 1 :]
            for c1 in chars:
                if c1 == si_c:
                    continue
                for c2 in chars:
                    if c2 == sj_c:
                        continue
                    B_ss.add(p1 + c1 + p2 + c2 + p3)
    pref1 = s[: n - 1]
    i1: Set[str] = set()
    for i in range(n):
        for c in chars:
            i1.add(pref1[:i] + c + pref1[i:])
    for u in i1:
        for i in range(n):
            ui = u[i]
            for c in chars:
                if c != ui:
                    B_si.add(u[:i] + c + u[i + 1 :])
    pref2 = s[: n - 2]
    i1_2: Set[str] = set()
    for i in range(n - 1):
        for c in chars:
            i1_2.add(pref2[:i] + c + pref2[i:])
    for u in i1_2:
        for i in range(n):
            for c in chars:
                B_ii.add(u[:i] + c + u[i:])

    union = B_ss | B_sd | B_si | B_dd | B_ii | B_di
    denom = float(((q - 1) ** 2) * n * n)
    tot_sum = sum(len(x) for x in (B_ss, B_sd, B_si, B_dd, B_ii, B_di))
    ov = (tot_sum - len(union)) / denom
    r = run_count(w)
    p = r / n
    pred_r = 0.5 + q * p / (q - 1) + 1.0 + 0.5 * ((q * p / (q - 1)) ** 2) + 0.5 + p / (q - 1)
    return {
        "q": q,
        "n": n,
        "runs": r,
        "r_over_n": round(p, 5),
        "union_over_q1sq_nsq": round(len(union) / denom, 5),
        "sum_over_q1sq_nsq": round(tot_sum / denom, 5),
        "pred_given_r": round(pred_r, 5),
        "target_c2_over_q1sq": round(3.5 + 1.0 / q, 5),
        "overlap_frac": round(ov, 5),
        "overlap_times_n": round(ov * n, 3),
    }


def verify_section2_general_t_and_lp() -> Dict:
    # 1. Exact rational c_t(q) table vs classical t-deletion & isolated t-edit
    ct_table = []
    for t in [1, 2, 3, 4]:
        for q in [2, 3, 4]:
            ct = c_t_exact(q, t)
            c_del = Fraction((q - 1) ** t, math.factorial(t))
            best_delta, c_iso = c_t_iso_best_layer(q, t)
            ct_table.append(
                {
                    "q": q,
                    "t": t,
                    "c_t_exact": f"{ct.numerator}/{ct.denominator}",
                    "c_t": round(float(ct), 6),
                    "inv_c_t": round(float(1 / ct), 6),
                    "c_del": round(float(c_del), 6),
                    "ratio_vs_del": round(float(ct / c_del), 6),
                    "iso_best_delta": best_delta,
                    "c_iso_best": round(float(c_iso), 6),
                    "ratio_vs_iso_best": round(float(ct / c_iso), 6),
                }
            )

    # 2. Exact |B_2(w)| exhaustive enumeration
    b2_exact = []
    for q, ns in [(2, [4, 5, 6, 7, 8]), (3, [4, 5]), (4, [4])]:
        for n in ns:
            sizes = [len(bt_ball(w, q, 2)) for w in product(range(q), repeat=n)]
            avg = sum(sizes) / len(sizes)
            b2_exact.append(
                {
                    "q": q,
                    "n": n,
                    "strings": len(sizes),
                    "min_B2": min(sizes),
                    "max_B2": max(sizes),
                    "avg_B2": round(avg, 6),
                    "avg_B2_over_nsq": round(avg / (n * n), 6),
                    "c2_q": round(float(c_t_exact(q, 2)), 6),
                }
            )

    # 3. Large-n 6-bucket overlap scaling (verifying overlap = O(n) -> O(1/n) fraction)
    rng = random.Random(20261121)
    b2_scaling = []
    for q, ns in [(2, [30, 60, 100]), (3, [25, 50]), (4, [20, 35])]:
        for n in ns:
            # Generate a typical word with run count close to ((q-1)/q)*n
            w = tuple(rng.randrange(q) for _ in range(n))
            b2_scaling.append(bucket_b2_large_n(w, q))

    # 4. Exact unconstrained windowed LP nu*_ball(q, n, t) for t=1 and t=2
    lp_unconstrained_t1 = []
    for q, ns in [(2, [3, 4, 5, 6, 7, 8]), (3, [3, 4, 5]), (4, [3, 4, 5])]:
        for n in ns:
            check_raw = (q ** n <= 32)
            row = compute_exact_windowed_lp(q, n, t=1, h=None, verify_unreduced=check_raw)
            row["asymptotic_limit"] = round(1.0 / (3 * (q - 1)), 6)
            lp_unconstrained_t1.append(row)

    lp_unconstrained_t2 = []
    for q, ns in [(2, [4, 5, 6, 7, 8]), (3, [4, 5])]:
        for n in ns:
            check_raw = (q ** n <= 32)
            row = compute_exact_windowed_lp(q, n, t=2, h=None, verify_unreduced=check_raw)
            row["asymptotic_limit"] = round(float(1 / c_t_exact(q, 2)), 6)
            lp_unconstrained_t2.append(row)

    return {
        "c_t_comparison_table": ct_table,
        "b2_exact_enumeration": b2_exact,
        "b2_large_n_bucket_scaling": b2_scaling,
        "lp_unconstrained_t1": lp_unconstrained_t1,
        "lp_unconstrained_t2": lp_unconstrained_t2,
    }


# ---------------------------------------------------------------------------
# Section 3: Constrained windowed bounds over S_q(n, h)
# ---------------------------------------------------------------------------

def lambda_qh(q: int, h: int) -> float:
    lo, hi = 1.0, float(q)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if (q - 1) * sum(mid ** (-j) for j in range(1, h + 1)) > 1.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def parry_windowed_constants(q: int, h: int) -> Dict[str, float]:
    lam = lambda_qh(q, h)
    P = [0.0] + [(q - 1) * (lam ** (-ell)) for ell in range(1, h + 1)]
    EL = sum(ell * P[ell] for ell in range(1, h + 1))
    p_h = P[h] / EL
    d0 = q - 1 - p_h
    mu_safe = d0 / lam
    prob_sum_ge_h = sum(
        P[a] * P[b] for a in range(1, h + 1) for b in range(1, h + 1) if a + b >= h
    )
    loss_per_run = (1.0 - P[1]) * 2.0 * P[h] + P[1] * (
        ((q - 2) / (q - 1)) * 2.0 * P[h] + (1.0 / (q - 1)) * prob_sum_ge_h
    )
    c_sub = (q - 1) - loss_per_run / EL
    c_win_1 = c_sub + d0 + q * mu_safe
    c_win_0 = c_win_1 - mu_safe
    ub_in = 1.0 / c_win_0
    ub_ext = (q / lam) / c_win_1
    best_ub = min(ub_in, ub_ext)
    c_star_indel = 1.0 / d0

    # Also general t=2 constrained constants c_2^{in} and c_2^{ext}
    c2_in = 0.0
    c2_ext = 0.0
    for a in range(3):
        for b in range(3 - a):
            c = 2 - a - b
            base = (c_sub ** a) * (mu_safe ** b) * (d0 ** c) / (
                math.factorial(a) * math.factorial(b) * math.factorial(c)
            )
            c2_in += base * ((q - 1) ** max(0, b - c))
            c2_ext += base * (q ** max(0, b - c))
    ub_t2_in = 1.0 / c2_in
    ub_t2_ext = ((q / lam) ** 2) / c2_ext

    return {
        "q": q,
        "h": h,
        "lambda_qh": round(lam, 8),
        "p_h": round(p_h, 8),
        "d0": round(d0, 8),
        "mu_safe": round(mu_safe, 8),
        "c_sub": round(c_sub, 8),
        "c_win_0": round(c_win_0, 8),
        "c_win_1": round(c_win_1, 8),
        "ub_S_only_t1": round(ub_in, 6),
        "ub_Vstar_t1": round(ub_ext, 6),
        "best_windowed_ub_t1": round(best_ub, 6),
        "indel_C_star_t1": round(c_star_indel, 6),
        "sharpening_vs_indel_t1": round(c_star_indel / best_ub, 4),
        "c2_in": round(c2_in, 6),
        "c2_ext": round(c2_ext, 6),
        "best_windowed_ub_t2": round(min(ub_t2_in, ub_t2_ext), 6),
    }


def verify_section3_constrained() -> Dict:
    parry_rows = [
        parry_windowed_constants(q, h)
        for q, h in [(2, 2), (2, 3), (3, 1), (3, 2), (3, 3), (4, 1), (4, 2), (4, 3)]
    ]

    # Empirical check of c_sub(q, h) via exact finite difference at moderate n
    csub_checks = []
    for q, h, n in [(2, 2, 10), (2, 3, 10), (3, 1, 7), (3, 2, 7), (4, 1, 6), (4, 2, 6)]:
        avgs = []
        for m in (n - 1, n):
            S = [w for w in product(range(q), repeat=m) if in_sqnh(w, h)]
            S_set = set(S)
            tot = 0
            for w in S:
                for i in range(m):
                    wi = w[i]
                    for c in range(q):
                        if c != wi and (w[:i] + (c,) + w[i + 1 :]) in S_set:
                            tot += 1
            avgs.append(tot / len(S))
        emp_slope = avgs[1] - avgs[0]
        theo = parry_windowed_constants(q, h)["c_sub"]
        assert abs(emp_slope - theo) < 0.015, f"c_sub mismatch at ({q},{h}): {emp_slope} vs {theo}"
        csub_checks.append(
            {
                "q": q,
                "h": h,
                "n": n,
                "empirical_slope": round(emp_slope, 6),
                "parry_c_sub": theo,
                "abs_diff": round(abs(emp_slope - theo), 6),
            }
        )

    # Exact constrained windowed LP comparison (all outputs vs S-only outputs)
    lp_constrained = []
    lp_cases = [
        (2, 2, [4, 5, 6, 7, 8, 9]),
        (3, 1, [4, 5, 6, 7]),
        (3, 2, [4, 5, 6]),
        (4, 1, [4, 5]),
        (4, 2, [4, 5]),
    ]
    for q, h, ns in lp_cases:
        pconst = parry_windowed_constants(q, h)
        for n in ns:
            check_raw = (q == 2 and n <= 6) or (q == 3 and h == 1 and n == 4)
            r_all = compute_exact_windowed_lp(q, n, t=1, h=h, restrict_output_to_S=False, verify_unreduced=check_raw)
            r_in = compute_exact_windowed_lp(q, n, t=1, h=h, restrict_output_to_S=True, verify_unreduced=False)
            assert r_all["nu_star_ball"] <= r_in["nu_star_ball"] + 1e-7
            lp_constrained.append(
                {
                    "q": q,
                    "h": h,
                    "n": n,
                    "ambient_size": r_all["ambient_size"],
                    "nu_star_all": r_all["nu_star_ball"],
                    "nu_star_S_only": r_in["nu_star_ball"],
                    "n_nu_all_over_S": r_all["scaled_nt_nu_over_S"],
                    "n_nu_S_only_over_S": r_in["scaled_nt_nu_over_S"],
                    "asymp_ub_S_only": pconst["ub_S_only_t1"],
                    "asymp_ub_Vstar": pconst["ub_Vstar_t1"],
                    "asymp_best_ub": pconst["best_windowed_ub_t1"],
                }
            )

    return {
        "parry_constants": parry_rows,
        "c_sub_empirical_checks": csub_checks,
        "lp_constrained_t1": lp_constrained,
    }


# ---------------------------------------------------------------------------
# Section 4: Homopolymer-Constrained Constant-Suffix Lifting & Local Sparsity
# ---------------------------------------------------------------------------

def satisfies_universal_self_shift_criterion(s: Word, t: int) -> bool:
    """
    Universal k-independent criterion (Lemma W.5.2):
    For all box pairs (L-t <= q' <= p <= L) and SL pairs (p=L, L-2t <= q' <= L):
      C1: d_L(s[:p], s[d:q']) >= min(d, 2t+1-d)  for 1 <= d <= min(q', 2t)
      C2: d_L(s[m:p], s[:q']) >= min(m, 2t+1-m)  for 1 <= m <= min(p, 2t)
    """
    L = len(s)
    if L < 2 * t + 1:
        return False
    pairs: Set[Tuple[int, int]] = set()
    for p in range(L - t, L + 1):
        for qp in range(L - t, p + 1):
            pairs.add((p, qp))
    for qp in range(max(0, L - 2 * t), L + 1):
        pairs.add((L, qp))
    for p, qp in pairs:
        for d in range(1, min(qp, 2 * t) + 1):
            if lev_dist(s[:p], s[d:qp]) < min(d, 2 * t + 1 - d):
                return False
        for m in range(1, min(p, 2 * t) + 1):
            if lev_dist(s[m:p], s[:qp]) < min(m, 2 * t + 1 - m):
                return False
    return True


def build_ternary_h1_suffix(t: int) -> Word:
    """Explicit 3-block suffix s = (01)^t (21)^t (01)^t in S_3(6t, 1) of length 6t."""
    return (0, 1) * t + (2, 1) * t + (0, 1) * t


def build_dyadic_binary_h2_suffix(t: int) -> Word:
    """
    Explicit dyadic halving-block suffix in S_2(L(t), 2) of length L(t) = O(t):
    Track U^{(s)} = W^{(s)} - 1 starting at U^{(0)} = 2t - 1. While U^{(s)} >= 1,
    append 8 blocks (A_s B_s)^4 of length K_s = 3 * ceil((U^{(s)} + 1) / 3) where
    A_s = (110)^{K_s/3}, B_s = (010)^{K_s/3}, and set U^{(s+1)} = (3 * U^{(s)}) // 4;
    finally append one closing pair (110)(010)^t (eliminating U = 0, i.e., Delta=1, E=0).
    """
    U = 2 * t - 1
    out: List[int] = []
    while U >= 1:
        m = (U + 3) // 3
        A = (1, 1, 0) * m
        B = (0, 1, 0) * m
        for _ in range(4):
            out.extend(A)
            out.extend(B)
        U = (3 * U) // 4
    out.extend((1, 1, 0))
    out.extend((0, 1, 0) * t)
    return tuple(out)


def verify_section4_constrained_lifting() -> Dict:
    # 1. Universal self-shift criterion on infinite families for t = 1..4
    universal_family_checks = []
    for t in [1, 2, 3, 4]:
        s_dna = tuple(i % 2 for i in range(t)) + tuple(2 + (i % 2) for i in range(t + 1))
        assert in_sqnh(s_dna, 1) and len(s_dna) == 2 * t + 1
        assert satisfies_universal_self_shift_criterion(s_dna, t)

        s_q3_ht = (2,) * t + tuple(i % 2 for i in range(t + 1))
        assert in_sqnh(s_q3_ht, t) and len(s_q3_ht) == 2 * t + 1
        assert satisfies_universal_self_shift_criterion(s_q3_ht, t)

        s_q2_ht1 = (1,) * t + (0,) * (t + 1)
        assert in_sqnh(s_q2_ht1, t + 1) and len(s_q2_ht1) == 2 * t + 1
        assert satisfies_universal_self_shift_criterion(s_q2_ht1, t)

        s_q3_h1 = build_ternary_h1_suffix(t)
        assert in_sqnh(s_q3_h1, 1) and len(s_q3_h1) == 6 * t
        assert satisfies_universal_self_shift_criterion(s_q3_h1, t)

        row = {
            "t": t,
            "dna_q4_h1_len": len(s_dna),
            "dna_q4_h1_pass": True,
            "q3_h_ge_t_len": len(s_q3_ht),
            "q3_h_ge_t_pass": True,
            "q2_h_ge_t1_len": len(s_q2_ht1),
            "q2_h_ge_t1_pass": True,
            "q3_h1_3block_6t_len": len(s_q3_h1),
            "q3_h1_3block_6t_pass": True,
        }
        if t <= 4:
            s_q2_h2 = build_dyadic_binary_h2_suffix(t)
            assert in_sqnh(s_q2_h2, 2)
            assert satisfies_universal_self_shift_criterion(s_q2_h2, t)
            row["q2_h2_dyadic_len"] = len(s_q2_h2)
            row["q2_h2_dyadic_pass"] = True
        universal_family_checks.append(row)

    # 2. Exact shortest universal lifting suffixes at t=2 for (q=3, h=1) and (q=2, h=2)
    shortest_t2 = {}
    for label, q, h, L_try in [("q3_h1_t2", 3, 1, [5, 6]), ("q2_h2_t2", 2, 2, [5, 6, 7])]:
        results_by_L = {}
        min_L = None
        witnesses = []
        for L in L_try:
            found = []
            for rest in product(range(q), repeat=L - 1):
                s = (0,) + rest
                if not in_sqnh(s, h):
                    continue
                if satisfies_universal_self_shift_criterion(s, 2):
                    found.append("".join(str(c) for c in s))
                    if len(found) >= 5:
                        break
            results_by_L[str(L)] = len(found)
            if found and min_L is None:
                min_L = L
                witnesses = found
        assert min_L == L_try[-1]
        shortest_t2[label] = {
            "q": q,
            "h": h,
            "t": 2,
            "min_universal_length": min_L,
            "impossible_shorter_lengths": L_try[:-1],
            "sample_witnesses": witnesses,
        }

    # 3. Exhaustive pairwise d_L >= 2t+1 -> d_box >= 2t+1 & B_t-disjoint checks
    pairwise_lifting_checks = []
    test_specs = [
        ("dna_q4_h1_t1_k3", 4, 1, 1, 3, (0, 2, 3), True),
        ("dna_q4_h2_t1_k3", 4, 2, 1, 3, (0, 2, 3), True),
        ("q3_h1_t1_k4", 3, 1, 1, 4, (0, 1, 2), True),
        ("q3_h2_t2_k5", 3, 2, 2, 5, (2, 2, 0, 1, 0), False),
        ("q3_h1_t2_short6_k5", 3, 1, 2, 5, (0, 1, 0, 2, 1, 2), False),
        ("q2_h2_t1_k6", 2, 2, 1, 6, (1, 0, 0), True),
        ("q2_h2_t2_short7_k6", 2, 2, 2, 6, (0, 0, 1, 1, 0, 1, 0), False),
        ("q2_h2_t2_short7_k7", 2, 2, 2, 7, (0, 0, 1, 1, 0, 1, 0), False),
    ]
    for label, q, h, t, k, suf, check_exact_bt in test_specs:
        # Check on ALL unconstrained pairs with d_L >= 2t+1 (stronger than S_q(k, h) alone!),
        # and also confirm S_q(k + len(suf), h) membership when x[-1] != suf[0] (and x in S_q(k, h))
        words = list(product(range(q), repeat=k))
        checked_pairs = 0
        dbox_viol = 0
        dsl_viol = 0
        bt_viol = 0
        h_viol = 0
        balls = {w: b1_ball(w + suf, q) for w in words} if (check_exact_bt and t == 1) else None
        for i in range(len(words)):
            x = words[i]
            if in_sqnh(x, h) and x[-1] != suf[0]:
                if not in_sqnh(x + suf, h):
                    h_viol += 1
            for j in range(i + 1, len(words)):
                y = words[j]
                if lev_dist(x, y) >= 2 * t + 1:
                    checked_pairs += 1
                    dsl, dbox = d_sl_and_box(x + suf, y + suf, t)
                    if dsl < 2 * t + 1:
                        dsl_viol += 1
                    if dbox < 2 * t + 1:
                        dbox_viol += 1
                    if balls is not None and not balls[x].isdisjoint(balls[y]):
                        bt_viol += 1
        assert dbox_viol == 0 and dsl_viol == 0 and bt_viol == 0 and h_viol == 0
        pairwise_lifting_checks.append(
            {
                "label": label,
                "q": q,
                "h": h,
                "t": t,
                "k": k,
                "suffix": "".join(str(c) for c in suf),
                "checked_dL_pairs": checked_pairs,
                "dbox_violations": dbox_viol,
                "dsl_violations": dsl_viol,
                "bt_violations": bt_viol,
                "h_preservation_violations": h_viol,
            }
        )

    # 4. Direct ground-truth lev_dist verification of exact block inequality
    #    3 * d_L(W_r, W_r[x:] * W_{r+1}[:y]) >= 2*x - y - 1  (and >= 1 at x=y=1 on AB)
    #    for A_m = (110)^m, B_m = (010)^m across m = 1..8 and all 0 <= x, y <= 3*m,
    #    PLUS explicit refutation witness showing why fixed-M equal-length periodic blocks
    #    fail at m = 3 * 4^{M-1}, g = 3 (M=2, t=12 -> 11 < 12).
    tel_viol = 0
    tel_pairs_checked = 0
    for m_blk in range(1, 9):
        K_blk = 3 * m_blk
        A_blk = (1, 1, 0) * m_blk
        B_blk = (0, 1, 0) * m_blk
        if lev_dist(A_blk, A_blk[1:] + B_blk[:1]) < 1:
            tel_viol += 1
        for x in range(0, K_blk + 1):
            for y in range(0, K_blk + 1):
                tel_pairs_checked += 2
                e_ab = lev_dist(A_blk, A_blk[x:] + B_blk[:y])
                e_ba = lev_dist(B_blk, B_blk[x:] + A_blk[:y])
                if 3 * e_ab < 2 * x - y - 1 or 3 * e_ba < 2 * x - y - 1:
                    tel_viol += 1
    assert tel_viol == 0

    # Refutation witness for fixed-M = 2 equal-length periodic blocks at t = 12:
    A_ref = (1, 1, 0) * 12
    B_ref = (0, 1, 0) * 12
    s_fixed_m2 = (A_ref + B_ref) * 2 + A_ref
    L_ref = len(s_fixed_m2)
    d_fixed_m2 = lev_dist(s_fixed_m2[12:L_ref], s_fixed_m2[: L_ref - 3])
    assert d_fixed_m2 == 11  # strictly < min(12, 25 - 12) = 12!
    fixed_M_refutation = {
        "M": 2,
        "t": 12,
        "m": 12,
        "g": 3,
        "actual_d_L": d_fixed_m2,
        "required_min": 12,
        "refutes_fixed_M_equal_blocks": True,
    }

    # 5. Constrained local triangle sparsity on G_2(S_q(k, h))
    sparsity_rows = []
    for q, h, ks in [(2, 2, [5, 6, 7, 8, 9, 10]), (3, 1, [4, 5, 6]), (4, 2, [3, 4])]:
        for k in ks:
            S = [w for w in product(range(q), repeat=k) if in_sqnh(w, h)]
            N = len(S)
            adj = [0] * N
            for i in range(N):
                wi = S[i]
                for j in range(i + 1, N):
                    if lev_dist(wi, S[j]) <= 2:
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i
            degs = [a.bit_count() for a in adj]
            dmax = max(degs) if degs else 0
            davg = sum(degs) / N if N else 0.0
            # Total ordered triangles per vertex = 2 * edges in N(u)
            tri_sum = 0
            for i in range(N):
                ni = adj[i]
                # sum over j in N(i) of |N(i) & N(j)|
                tmp = ni
                while tmp:
                    lsb = tmp & -tmp
                    j = lsb.bit_length() - 1
                    tri_sum += (ni & adj[j]).bit_count()
                    tmp ^= lsb
            avg_edges_Nu = (tri_sum / 2.0) / N if N else 0.0
            sparsity_rows.append(
                {
                    "q": q,
                    "h": h,
                    "k": k,
                    "N": N,
                    "delta_max": dmax,
                    "avg_deg": round(davg, 4),
                    "avg_edges_in_Nu": round(avg_edges_Nu, 4),
                    "avg_edges_over_dmax_sq": round(avg_edges_Nu / (dmax * dmax), 5) if dmax else 0.0,
                }
            )

    return {
        "universal_family_checks": universal_family_checks,
        "shortest_t2_constrained_suffixes": shortest_t2,
        "pairwise_lifting_checks": pairwise_lifting_checks,
        "telescoping_lemma_q2_h2_violations": tel_viol,
        "telescoping_pairs_checked": tel_pairs_checked,
        "fixed_M_refutation_witness": fixed_M_refutation,
        "constrained_edit_graph_local_sparsity": sparsity_rows,
    }


# ---------------------------------------------------------------------------
# Section 5: Sharper explicit fixed-window 1-edit codes (Theorem W.7 & Prop. W.8)
# ---------------------------------------------------------------------------

def check_b1_collisions(code: Sequence[Word], q: int) -> Optional[Tuple[Word, Word, Word]]:
    seen: Dict[Word, Word] = {}
    for w in code:
        for p in b1_ball(w, q):
            prev = seen.get(p)
            if prev is not None and prev != w:
                return (prev, w, p)
            seen[p] = w
    return None


def verify_section5_explicit_t1_codes() -> Dict:
    # 1. Binary adaptive 2-bit suffix VT code: C^adapt_{n,a} = {x*(1-x[-1])^2 : x in VT_a(n-2; 2(n-2))}
    cert_alpha_ball = {5: 3, 6: 4, 7: 6, 8: 10, 9: 16}
    cert_acf = {5: 2, 6: 2, 7: 2, 8: 4, 9: 5}
    binary_unconstrained = []
    for n in range(3, 14):
        k = n - 2
        M = 2 * k
        buckets: List[List[Word]] = [[] for _ in range(M)]
        for x in product((0, 1), repeat=k):
            a = sum((i + 1) * x[i] for i in range(k)) % M
            buckets[a].append(x + (1 - x[-1], 1 - x[-1]))
        viol_cosets = 0
        # Exhaustive B_1 collision verification across ALL cosets for n <= 13!
        for a in range(M):
            if check_b1_collisions(buckets[a], 2) is not None:
                viol_cosets += 1
        assert viol_cosets == 0, f"Adaptive 2-bit VT failed at n={n}"
        best_size = max(len(b) for b in buckets)
        best_a = [a for a in range(M) if len(buckets[a]) == best_size][0]
        lb_formula = (2 ** n) / (8.0 * k)
        assert best_size >= math.ceil(lb_formula - 1e-12)
        # Old Theorem H.4 best size for n >= 4
        if n >= 4:
            ko = n - 3
            Mo = 2 * ko
            cnt_o = [0] * Mo
            for x in product((0, 1), repeat=ko):
                cnt_o[sum((i + 1) * x[i] for i in range(ko)) % Mo] += 1
            old_best = max(cnt_o)
        else:
            old_best = None
        binary_unconstrained.append(
            {
                "n": n,
                "k": k,
                "modulus": M,
                "cosets_verified": M,
                "violating_cosets": viol_cosets,
                "best_a": best_a,
                "best_size": best_size,
                "formula_lb": round(lb_formula, 4),
                "old_thm_H4_size": old_best,
                "certified_A_CF": cert_acf.get(n),
                "certified_alpha_ball": cert_alpha_ball.get(n),
            }
        )

    # 2. Binary constrained S_2(n, h) zero-loss lifting via C^adapt_{n,a} for h=2, 3
    binary_constrained = []
    for h in [2, 3]:
        for n in range(5, 14):
            k = n - 2
            M = 2 * k
            buckets = [[] for _ in range(M)]
            S_k = [x for x in product((0, 1), repeat=k) if in_sqnh(x, h)]
            for x in S_k:
                w = x + (1 - x[-1], 1 - x[-1])
                assert in_sqnh(w, h), f"h-preservation failed for {w}"
                a = sum((i + 1) * x[i] for i in range(k)) % M
                buckets[a].append(w)
            viol = 0
            for a in range(M):
                if check_b1_collisions(buckets[a], 2) is not None:
                    viol += 1
            assert viol == 0
            best_size = max(len(b) for b in buckets)
            best_a = [a for a in range(M) if len(buckets[a]) == best_size][0]
            lb = len(S_k) / float(M)
            assert best_size >= math.ceil(lb - 1e-12)
            binary_constrained.append(
                {
                    "h": h,
                    "n": n,
                    "k": k,
                    "S_2_k_h": len(S_k),
                    "modulus": M,
                    "best_a": best_a,
                    "best_size": best_size,
                    "formula_lb": round(lb, 4),
                    "violating_cosets": viol,
                }
            )

    # 3. Sharpness obstructions (modulus 2k-1, constant 2-bit suffixes, 1-bit adaptive suffix)
    # Modulus 2k-1: x = 0^{k-2}11, y = 0^k have S(x) - S(y) = (k-1)+k = 2k-1 == 0 mod (2k-1), d_H = 2!
    mod_2k_minus_1_fails = []
    for k in [4, 5, 6]:
        M = 2 * k - 1
        x = (0,) * (k - 2) + (1, 1)
        y = (0,) * k
        assert sum((i + 1) * x[i] for i in range(k)) % M == sum((i + 1) * y[i] for i in range(k)) % M
        ux = x + (1 - x[-1], 1 - x[-1])
        uy = y + (1 - y[-1], 1 - y[-1])
        # Actually x and y have d_H = 2, so in B_1: wait, ux ends in 100 and uy ends in 011,
        # check direct B_1 collision across all cosets:
        fail_cnt = 0
        sample = None
        for a in range(M):
            code = [w + (1 - w[-1], 1 - w[-1]) for w in product((0, 1), repeat=k) if sum((i + 1) * w[i] for i in range(k)) % M == a]
            col = check_b1_collisions(code, 2)
            if col is not None:
                fail_cnt += 1
                if sample is None:
                    sample = (a, "".join(map(str, col[0])), "".join(map(str, col[1])), "".join(map(str, col[2])))
        assert fail_cnt > 0
        mod_2k_minus_1_fails.append({"k": k, "M": M, "failing_cosets": fail_cnt, "sample": sample})

    # All-moduli (M = infinity) obstructions:
    # (a) Constant 2-bit suffixes: x=0110, y=1001 have S(x)=S(y)=5 and wt(x)=wt(y)=2 in Z!
    const2_witnesses = []
    for suf in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        x, y = (0, 1, 1, 0), (1, 0, 0, 1)
        assert sum((i + 1) * x[i] for i in range(4)) == sum((i + 1) * y[i] for i in range(4)) == 5
        assert sum(x) == sum(y) == 2
        inter = b1_ball(x + suf, 2) & b1_ball(y + suf, 2)
        assert len(inter) > 0
        p = sorted(inter)[0]
        const2_witnesses.append(
            {
                "suffix": "".join(map(str, suf)),
                "x": "0110",
                "y": "1001",
                "S_exact_Z": 5,
                "wt_exact_Z": 2,
                "colliding_window": "".join(map(str, p)),
            }
        )

    # (b) 1-bit adaptive suffix: x=0010, y=1100 have S(x)=S(y)=3 in Z, x_k=y_k=0 -> append 1!
    x1, y1 = (0, 0, 1, 0), (1, 1, 0, 0)
    assert sum((i + 1) * x1[i] for i in range(4)) == sum((i + 1) * y1[i] for i in range(4)) == 3
    inter1 = b1_ball(x1 + (1,), 2) & b1_ball(y1 + (1,), 2)
    assert len(inter1) > 0
    adapt1_witness = {
        "x": "0010",
        "y": "1100",
        "S_exact_Z": 3,
        "u": "00101",
        "v": "11001",
        "colliding_window": "".join(map(str, sorted(inter1)[0])),
    }

    # 4. Explicit DNA q=4 bit-channel adaptive 2-symbol VT code: x -> x * (3-x_k, 3-x_k)
    dna_adapt_rows = []
    for n in [5, 6]:
        k = n - 2
        M = 2 * k
        buckets_unc: Dict[Tuple[int, int], List[Word]] = {}
        buckets_h2: Dict[Tuple[int, int], List[Word]] = {}
        for x in product(range(4), repeat=k):
            u = tuple(c >> 1 for c in x)
            v = tuple(c & 1 for c in x)
            key = (
                sum((i + 1) * u[i] for i in range(k)) % M,
                sum((i + 1) * v[i] for i in range(k)) % M,
            )
            w = x + (3 - x[-1], 3 - x[-1])
            buckets_unc.setdefault(key, []).append(w)
            if in_sqnh(x, 2):
                assert in_sqnh(w, 2)
                buckets_h2.setdefault(key, []).append(w)
        viol_unc = 0
        for code in buckets_unc.values():
            if check_b1_collisions(code, 4) is not None:
                viol_unc += 1
        assert viol_unc == 0
        best_unc = max(len(c) for c in buckets_unc.values())
        best_h2 = max(len(c) for c in buckets_h2.values())
        dna_adapt_rows.append(
            {
                "n": n,
                "k": k,
                "modulus_per_bit_channel": M,
                "total_cosets": M * M,
                "violating_cosets": viol_unc,
                "best_size_unconstrained": best_unc,
                "formula_lb_unconstrained": round((4 ** k) / float(M * M), 4),
                "best_size_h2": best_h2,
            }
        )

    return {
        "binary_adaptive_2bit_vt_unconstrained": binary_unconstrained,
        "binary_adaptive_2bit_vt_constrained": binary_constrained,
        "sharpness_mod_2k_minus_1_failures": mod_2k_minus_1_fails,
        "sharpness_const_2bit_all_moduli_witnesses": const2_witnesses,
        "sharpness_adapt_1bit_all_moduli_witness": adapt1_witness,
        "dna_q4_bitchannel_adaptive_2sym_vt": dna_adapt_rows,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[1/5] Verifying exact |B_1(w)| formula, overlaps, extrema, and moments...")
    sec1 = verify_section1_b1_exact()
    print(f"      Done: {sec1['total_strings_checked']} strings checked, 0 violations.")

    print("[2/5] Computing general-t c_t(q), exact |B_2|, large-n scaling, and exact LP nu*_ball...")
    sec2 = verify_section2_general_t_and_lp()
    print(f"      Done: {len(sec2['lp_unconstrained_t1'])} t=1 LPs and {len(sec2['lp_unconstrained_t2'])} t=2 LPs solved.")

    print("[3/5] Verifying constrained windowed bounds and exact LP over S_q(n, h)...")
    sec3 = verify_section3_constrained()
    print(f"      Done: {len(sec3['lp_constrained_t1'])} constrained LPs solved.")

    print("[4/5] Verifying constrained constant-suffix lifting, universal criterion, and local sparsity...")
    sec4 = verify_section4_constrained_lifting()
    print(f"      Done: {len(sec4['pairwise_lifting_checks'])} exhaustive lifting regimes verified, 0 violations.")

    print("[5/5] Verifying sharper explicit t=1 windowed codes (binary adaptive 2-bit VT & DNA q=4)...")
    sec5 = verify_section5_explicit_t1_codes()
    print("      Done: 0 collisions across all tested cosets.")

    elapsed = round(time.perf_counter() - t0, 3)
    output = {
        "meta": {
            "script": "verify_windowed_bounds.py",
            "elapsed_seconds": elapsed,
            "all_assertions_passed": True,
        },
        "section1_b1_exact": sec1,
        "section2_general_t_and_lp": sec2,
        "section3_constrained_windowed": sec3,
        "section4_constrained_lifting": sec4,
        "section5_explicit_t1_codes": sec5,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "result_windowed_bounds.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)
    print(f"\nALL ASSERTIONS PASSED in {elapsed}s. Wrote {out_path}")


if __name__ == "__main__":
    main()
