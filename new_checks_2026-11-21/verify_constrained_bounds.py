"""Verification and computation suite for constrained indel capacity bounds
(Section 4) and LP dominance (Section 5) of the slcodes project.

Pure Python 3.12 standard library only. Import-safe (all execution under
``if __name__ == "__main__":``).

Covers:
1. Exhaustive verification of Lemmas 1--3 (ball size, run count, run merge)
   and the exact recurrence for |S_q(n, h)|.
2. Rigorous numerical and structural audit of the bug in Corollary 1 (cor:theta):
   strict spectral gap lambda_{q,2h} > lambda_{q,h} and exponential divergence
   of Theorem 2 / Theorem 3 for all q >= 2, h >= 1 (plus the (q,h)=(2,1)
   edge case where max |C| = 1 != Theta(|S_2(n,1)|/n)).
3. Exhaustive verification of new theorems fixing and sharpening Theorem 2:
   - Non-asymptotic safe-deletion lemma for h >= 2: r_safe(x) >= ceil(n/(h+2))
     (tight witness family included).
   - Exact binomial distribution of r_safe(x) for h = 1, q >= 3.
   - Exact constrained insertion-ball identity:
       |I_1(y) cap S_q(n, h)| = (q - 1)*n + 1 - m_h(y).
   - Exact tilted transfer matrix T(theta) for r_safe(x), Parry stationary
     quantities (p_h, d_bar_0, mu_safe, C*_{q,h} = 1/d_bar_0), and certified
     non-asymptotic finite-n Cramer/Perron-Frobenius constants.
4. Exact small-n LP values nu*(S_q(n, h)) vs nu*_safe(S_q(n, h)) via pure-Python
   revised/tableau simplex, comparing merging vs non-merging dual weights.
5. General-t (t >= 2) run-merge lemma, injective safe t-deletion lower bounds
   (h >= 2 via runs of length >= 2; h = 1, q >= 3 via 0-delimited blocks),
   and GC-content composition-shift verification.
"""

from __future__ import annotations

import itertools
import json
import math
from collections import Counter
from pathlib import Path
from typing import Dict, List, Sequence, Set, Tuple


# ---------------------------------------------------------------------------
# Basic string, run, and deletion utilities
# ---------------------------------------------------------------------------

def runs_of(s: Sequence[int]) -> List[Tuple[int, int]]:
    """Return list of (symbol, length) runs of string s."""
    if not s:
        return []
    out: List[Tuple[int, int]] = []
    cur = s[0]
    length = 1
    for ch in s[1:]:
        if ch == cur:
            length += 1
        else:
            out.append((cur, length))
            cur = ch
            length = 1
    out.append((cur, length))
    return out


def max_run_length(s: Sequence[int]) -> int:
    """Return maximal homopolymer run length of s (0 for empty string)."""
    if not s:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(s)):
        if s[i] == s[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def num_runs(s: Sequence[int]) -> int:
    """Return r(s), the number of runs in s."""
    if not s:
        return 0
    r = 1
    for i in range(1, len(s)):
        if s[i] != s[i - 1]:
            r += 1
    return r


def count_max_runs(s: Sequence[int], h: int) -> int:
    """Return m_h(s), the number of runs of s with length exactly h."""
    return sum(1 for _, length in runs_of(s) if length == h)


def count_ge2_runs(s: Sequence[int]) -> int:
    """Return |S_{>=2}(s)|, the number of runs of s with length >= 2."""
    return sum(1 for _, length in runs_of(s) if length >= 2)


def count_zero_delimited_ge2_blocks(s: Sequence[int]) -> int:
    """For h=1, q>=3: count maximal nonzero blocks in s of length >= 2."""
    count = 0
    cur_len = 0
    for ch in s:
        if ch == 0:
            if cur_len >= 2:
                count += 1
            cur_len = 0
        else:
            cur_len += 1
    if cur_len >= 2:
        count += 1
    return count


def single_deletion_ball(s: Tuple[int, ...]) -> Set[Tuple[int, ...]]:
    """Return D_1(s) as a set of (n-1)-tuples."""
    n = len(s)
    return {s[:i] + s[i + 1 :] for i in range(n)}


def t_deletion_ball(s: Tuple[int, ...], t: int) -> Set[Tuple[int, ...]]:
    """Return D_t(s) as a set of (n-t)-tuples."""
    n = len(s)
    if t == 0:
        return {s}
    if t > n:
        return set()
    if t == 1:
        return single_deletion_ball(s)
    out: Set[Tuple[int, ...]] = set()
    for keep in itertools.combinations(range(n), n - t):
        out.add(tuple(s[i] for i in keep))
    return out


def safe_deletion_count(s: Tuple[int, ...], h: int) -> int:
    """Return r_safe(s) = |D_1(s) cap S_q(n-1, h)| for s in S_q(n, h)."""
    rs = runs_of(s)
    r = len(rs)
    merging = 0
    for i in range(1, r - 1):
        if rs[i][1] == 1 and rs[i - 1][0] == rs[i + 1][0]:
            if rs[i - 1][1] + rs[i + 1][1] > h:
                merging += 1
    return r - merging


def generate_S_q_n_h(q: int, n: int, h: int) -> List[Tuple[int, ...]]:
    """Generate all strings in S_q(n, h) directly by DFS."""
    if n == 0:
        return [()]
    res: List[Tuple[int, ...]] = []
    buf = [0] * n

    def dfs(pos: int, last_sym: int, run_len: int) -> None:
        if pos == n:
            res.append(tuple(buf))
            return
        for sym in range(q):
            if sym == last_sym:
                if run_len < h:
                    buf[pos] = sym
                    dfs(pos + 1, sym, run_len + 1)
            else:
                buf[pos] = sym
                dfs(pos + 1, sym, 1)

    for sym in range(q):
        buf[0] = sym
        dfs(1, sym, 1)
    return res


# ---------------------------------------------------------------------------
# Exact recurrence, transfer matrix M_{q,h}, and spectral radius lambda_{q,h}
# ---------------------------------------------------------------------------

def count_S_q_n_h(q: int, n: int, h: int) -> int:
    """Exact integer count |S_q(n, h)| using the run-length transfer matrix."""
    if n == 0:
        return 1
    if n < 0 or h < 1 or q < 1:
        return 0
    # v[r] = number of strings ending in a run of length r+1 (0 <= r < h)
    v = [0] * h
    v[0] = q
    for _ in range(n - 1):
        total = sum(v)
        new_v = [0] * h
        new_v[0] = (q - 1) * total
        for r in range(1, h):
            new_v[r] = v[r - 1]
        v = new_v
    return sum(v)


def count_S_q_n_h_via_f_recurrence(q: int, n: int, h: int) -> int:
    """Verify the slcodes.tex recurrence |S_q(n,h)| = q * f(n) in exact rationals."""
    from fractions import Fraction

    if n == 0:
        return 1
    f: Dict[int, Fraction] = {0: Fraction(1, q - 1)}
    for k in range(1, n + 1):
        f[k] = (q - 1) * sum(f.get(k - j, Fraction(0)) for j in range(1, h + 1))
    val = q * f[n]
    assert val.denominator == 1
    return val.numerator


def spectral_radius_lambda(q: int, h: int, tol: float = 1e-15) -> float:
    """Compute unique positive root lambda_{q,h} of (q-1) * sum_{j=1}^h lam^{-j} = 1."""
    if h == 1:
        return float(q - 1)
    # g(lam) = (q-1) * sum_{j=1}^h lam^{-j} is strictly decreasing on (0, inf).
    # At lam = q-1, g(q-1) = 1 + (q-1)*sum_{j=2}^h (q-1)^{-j} > 1.
    # At lam = q, g(q) = (q-1) * (1 - q^{-h}) / (q - 1) = 1 - q^{-h} < 1.
    lo = float(q - 1)
    hi = float(q)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        # Use geometric sum: (q-1) * (1 - mid^{-h}) / (mid - 1)
        g = (q - 1) * (1.0 - mid ** (-h)) / (mid - 1.0)
        if g > 1.0:
            lo = mid
        else:
            hi = mid
        if hi - lo <= tol * max(1.0, mid):
            break
    return 0.5 * (lo + hi)


def parry_quantities(q: int, h: int) -> Dict[str, float]:
    """Compute exact Parry stationary quantities for S_q(n, h)."""
    lam = spectral_radius_lambda(q, h)
    # p_h = 1 / sum_{m=1}^h m * lam^{h - m}
    denom_sum = sum(m * (lam ** (h - m)) for m in range(1, h + 1))
    p_h = 1.0 / denom_sum
    # Also compute full stationary distribution p_r = u_r v_r / sum u_k v_k
    # where v_r = lam^{-(r-1)}, u_r = (q-1) * sum_{j=1}^{h-r+1} lam^{-j}
    uv = []
    for r in range(1, h + 1):
        v_r = lam ** (-(r - 1))
        u_r = (q - 1) * sum(lam ** (-j) for j in range(1, h - r + 2))
        uv.append(u_r * v_r)
    Z = sum(uv)
    p_dist = [x / Z for x in uv]
    assert abs(p_dist[h - 1] - p_h) < 1e-13
    d_bar_0 = (q - 1) - p_h
    mu_safe = d_bar_0 / lam
    c_star = (1.0 / d_bar_0) if d_bar_0 > 0 else float("inf")
    p_ge2 = p_dist[1] if h >= 2 else 0.0  # visits to state 2 = count of runs of length >= 2
    return {
        "lambda": lam,
        "p_h": p_h,
        "p_ge2_run_freq": p_ge2,
        "d_bar_0": d_bar_0,
        "mu_safe": mu_safe,
        "C_star": c_star,
        "tenengolts_const": 1.0 / q,
        "C_star_over_tenengolts": c_star * q if math.isfinite(c_star) else float("inf"),
        "elem_safe_const_h_ge_2": ((h + 2) / lam) if h >= 2 else float("inf"),
    }


# ---------------------------------------------------------------------------
# Exact tilted transfer matrix T(theta) for r_safe(x)
# ---------------------------------------------------------------------------

def build_safe_automaton_states(h: int) -> Tuple[List[Tuple], Dict[Tuple, int]]:
    """Build recurrent states for the exact r_safe(x) automaton.

    States (all recurrent for (q,h) != (2,1)):
      - ('S', c) for c in 2..h: current run length c >= 2, no pending merge
      - ('O', p) for p in 1..h: current run length 1, prev run length p, no pending merge
      - ('M', c, d) for c >= 1, d >= 1, c + d <= h: current run length c,
        prev run length 1, run before prev has same symbol & length d (pending merge).
    Note: ('O', 0) is the transient t=1 start state.
    """
    states: List[Tuple] = []
    for c in range(2, h + 1):
        states.append(("S", c))
    for p in range(1, h + 1):
        states.append(("O", p))
    for c in range(1, h):
        for d in range(1, h - c + 1):
            states.append(("M", c, d))
    idx = {st: i for i, st in enumerate(states)}
    return states, idx


def build_tilted_matrix(
    q: int, h: int, theta: float
) -> Tuple[List[Tuple], List[List[float]], List[float]]:
    """Build recurrent tilted transfer matrix T(theta) and step-2 vector w_2(theta).

    Entry T[v][u] is the sum of multiplicity * exp(-theta * delta) for transitions u -> v.
    For n >= 2, Z_n(theta) = sum_{x in S_q(n,h)} exp(-theta * r_safe(x))
                           = 1^T @ T(theta)^(n-2) @ w_2(theta).
    """
    states, idx = build_safe_automaton_states(h)
    m = len(states)
    T = [[0.0] * m for _ in range(m)]

    def add_edge(u_state: Tuple, v_state: Tuple, mult: int, delta: int) -> None:
        if mult == 0:
            return
        T[idx[v_state]][idx[u_state]] += mult * math.exp(-theta * delta)

    for st in states:
        kind = st[0]
        if kind == "S":
            c = st[1]
            if c < h:
                add_edge(st, ("S", c + 1), 1, 0)
            add_edge(st, ("O", c), q - 1, 1)
        elif kind == "O":
            p = st[1]
            if h >= 2:
                add_edge(st, ("S", 2), 1, 0)
            # Different symbol: (q-2) non-matching, 1 matching a_{k-1}
            add_edge(st, ("O", 1), q - 2, 1)
            if 1 + p > h:
                # Immediate merge: +1 new run, -1 merge => delta = 0
                add_edge(st, ("O", 1), 1, 0)
            else:
                add_edge(st, ("M", 1, p), 1, 1)
        elif kind == "M":
            c, d = st[1], st[2]
            # Same symbol (always allowed since c + d <= h => c <= h - 1)
            if (c + 1) + d > h:
                add_edge(st, ("S", c + 1), 1, -1)
            else:
                add_edge(st, ("M", c + 1, d), 1, 0)
            # Different symbol
            if c >= 2:
                add_edge(st, ("O", c), q - 1, 1)
            else:
                # c == 1 and previous run had length 1 (and h >= 2)
                add_edge(st, ("O", 1), q - 2, 1)
                add_edge(st, ("M", 1, 1), 1, 1)

    # Step 1 -> Step 2 vector from transient state ('O', 0) with initial weight q * exp(-theta):
    w2 = [0.0] * m
    init_wt = q * math.exp(-theta)
    if h >= 2:
        # Same symbol -> ('S', 2), delta = 0
        w2[idx[("S", 2)]] += init_wt * 1.0
    # Different symbol (q - 1 choices) -> ('O', 1), delta = +1
    w2[idx[("O", 1)]] += init_wt * (q - 1) * math.exp(-theta)
    return states, T, w2


def mat_vec(M: List[List[float]], v: List[float]) -> List[float]:
    return [sum(row[j] * v[j] for j in range(len(v))) for row in M]


def mat_transpose_vec(M: List[List[float]], v: List[float]) -> List[float]:
    m = len(M)
    return [sum(M[i][j] * v[i] for i in range(m)) for j in range(m)]


def mat_mul_bool(A: List[List[bool]], B: List[List[bool]]) -> List[List[bool]]:
    m = len(A)
    out = [[False] * m for _ in range(m)]
    for i in range(m):
        for k in range(m):
            if A[i][k]:
                for j in range(m):
                    if B[k][j]:
                        out[i][j] = True
    return out


def check_primitive(T: List[List[float]]) -> Tuple[bool, int]:
    """Check if nonnegative square matrix T is primitive; return (is_prim, min_k)."""
    m = len(T)
    if m == 1:
        return (T[0][0] > 0.0, 1)
    B = [[T[i][j] > 0.0 for j in range(m)] for i in range(m)]
    P = [row[:] for row in B]
    # Wielandt bound: primitive iff some power <= m^2 - 2m + 2 is all-positive
    limit = m * m - 2 * m + 2
    for k in range(1, limit + 1):
        if all(all(row) for row in P):
            return (True, k)
        P = mat_mul_bool(P, B)
    return (False, -1)


def perron_left_eigenvector(
    T: List[List[float]], iters: int = 2000, tol: float = 1e-14
) -> Tuple[float, List[float]]:
    """Compute Perron eigenvalue rho and positive left eigenvector v (min(v) = 1)
    via power iteration on T^T, plus rigorous Collatz-Wielandt upper bound rho_upper."""
    m = len(T)
    v = [1.0] * m
    rho = 1.0
    for _ in range(iters):
        w = mat_transpose_vec(T, v)
        norm = max(w)
        if norm == 0.0:
            return 0.0, v
        v_new = [x / norm for x in w]
        # Check Collatz-Wielandt ratio bounds: min(w_j/v_j) <= rho <= max(w_j/v_j)
        ratios = [w[j] / v[j] for j in range(m) if v[j] > 0]
        lo, hi = min(ratios), max(ratios)
        rho = hi
        v = v_new
        if hi - lo <= tol * hi:
            break
    # Normalize so min_i v_i = 1.0
    vmin = min(v)
    v = [x / vmin for x in v]
    # Rigorous Collatz-Wielandt upper bound: rho_cert = max_j (v^T T)_j / v_j
    w = mat_transpose_vec(T, v)
    rho_cert = max(w[j] / v[j] for j in range(m))
    return rho_cert, v


def evaluate_Z_n(q: int, h: int, n: int, theta: float) -> float:
    """Compute exact Z_n(theta) = sum_{x in S_q(n,h)} exp(-theta * r_safe(x))."""
    if n == 1:
        return q * math.exp(-theta)
    _, T, w = build_tilted_matrix(q, h, theta)
    for _ in range(n - 2):
        w = mat_vec(T, w)
    return sum(w)


def optimize_nonasymptotic_cramer(
    q: int, h: int, c_fraction_of_mu: float = 0.8
) -> Dict[str, float]:
    """Compute certified non-asymptotic parameters (c, theta*, rho_cert, mu_cert, K_cert)
    such that for ALL n >= 2:
        |B_n(c)| = |{x in S_q(n,h) : r_safe(x) <= c * n}| <= K_cert * (mu_cert)^n
    with mu_cert < lambda_{q,h} strictly.
    """
    pq = parry_quantities(q, h)
    lam = pq["lambda"]
    mu_safe = pq["mu_safe"]
    c = c_fraction_of_mu * mu_safe

    def obj(theta: float) -> Tuple[float, float, List[float]]:
        _, T, w2 = build_tilted_matrix(q, h, theta)
        rho_cert, v = perron_left_eigenvector(T)
        mu_cert = math.exp(theta * c) * rho_cert
        return mu_cert, rho_cert, v

    # Golden-section search on theta in [0.001, 4.0]
    a, b = 0.001, 4.0
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    x1 = b - gr * (b - a)
    x2 = a + gr * (b - a)
    f1 = obj(x1)[0]
    f2 = obj(x2)[0]
    for _ in range(60):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - gr * (b - a)
            f1 = obj(x1)[0]
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + gr * (b - a)
            f2 = obj(x2)[0]
    theta_star = 0.5 * (a + b)
    _, T, w2 = build_tilted_matrix(q, h, theta_star)
    rho_cert, v = perron_left_eigenvector(T)
    # Independently verify certification inequalities:
    # (1) min(v) >= 1 - 1e-12, (2) (v^T T)_j <= rho_cert * v_j for all j
    assert min(v) >= 1.0 - 1e-12
    vT = mat_transpose_vec(T, v)
    rho_cert = max(vT[j] / v[j] for j in range(len(v))) * (1.0 + 1e-14)
    mu_cert = math.exp(theta_star * c) * rho_cert
    vw2 = sum(v[i] * w2[i] for i in range(len(v)))
    K_cert = vw2 / (rho_cert * rho_cert)
    assert mu_cert < lam, f"Failed mu_cert < lam at q={q}, h={h}"
    return {
        "c_fraction_of_mu": c_fraction_of_mu,
        "c": c,
        "leading_const_1_over_lam_c": 1.0 / (lam * c),
        "theta_star": theta_star,
        "rho_cert": rho_cert,
        "mu_cert": mu_cert,
        "lambda": lam,
        "decay_ratio_mu_over_lam": mu_cert / lam,
        "K_cert": K_cert,
    }


# ---------------------------------------------------------------------------
# Pure-Python exact Simplex solver for small-n fractional matching LP nu*(S)
# ---------------------------------------------------------------------------

def solve_lp_weighted(
    constraints: List[List[Tuple[int, float]]],
    obj_weights: List[float],
) -> float:
    """Solve max sum_j obj_weights[j] * c_j  s.t.  sum_j A_{ij} c_j <= 1, c >= 0
    using primal tableau simplex. Pure Python 3.12."""
    m = len(constraints)
    n = len(obj_weights)
    total_cols = n + m
    tab = [[0.0] * (total_cols + 1) for _ in range(m + 1)]
    for i, row in enumerate(constraints):
        trow = tab[i]
        for j, val in row:
            trow[j] = val
        trow[n + i] = 1.0
        trow[total_cols] = 1.0
    for j, w in enumerate(obj_weights):
        tab[m][j] = -w

    eps = 1e-11
    while True:
        obj_row = tab[m]
        enter = -1
        best_val = -eps
        for j in range(total_cols):
            if obj_row[j] < best_val:
                best_val = obj_row[j]
                enter = j
        if enter == -1:
            break
        leave = -1
        best_ratio = float("inf")
        for i in range(m):
            a = tab[i][enter]
            if a > eps:
                ratio = tab[i][total_cols] / a
                if ratio < best_ratio - 1e-13:
                    best_ratio = ratio
                    leave = i
        if leave == -1:
            raise RuntimeError("LP unbounded")
        piv = tab[leave][enter]
        piv_row = tab[leave]
        inv_piv = 1.0 / piv
        nz_cols = [j for j in range(total_cols + 1) if abs(piv_row[j]) > 1e-15]
        for j in nz_cols:
            piv_row[j] *= inv_piv
        for i in range(m + 1):
            if i == leave:
                continue
            factor = tab[i][enter]
            if abs(factor) > 1e-15:
                row_i = tab[i]
                for j in nz_cols:
                    row_i[j] -= factor * piv_row[j]
    return tab[m][total_cols]


def canonical_orbit_rep(s: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical representative of string s under S_q (alphabet relabeling) x reversal."""
    def relabel(seq: Tuple[int, ...]) -> Tuple[int, ...]:
        mapping: Dict[int, int] = {}
        nxt = 0
        out = []
        for ch in seq:
            v = mapping.get(ch)
            if v is None:
                v = nxt
                mapping[ch] = v
                nxt += 1
            out.append(v)
        return tuple(out)

    r1 = relabel(s)
    r2 = relabel(s[::-1])
    return r1 if r1 <= r2 else r2


def compute_exact_lp_comparison(
    q: int, n: int, h: int, verify_unreduced: bool = False
) -> Dict[str, float]:
    """Compute exact nu*(S_q(n,h)) (all deletions) vs nu*_safe(S_q(n,h))
    (only safe deletions in S_q(n-1,h)) via exact S_q x Z_2 symmetry reduction."""
    S = generate_S_q_n_h(q, n, h)
    # Group x in S into orbits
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

    # For each y-orbit, pick its canonical representative y_rep and count
    # incidence matrix A[vid][oid] = |{x in O_oid : y_rep in D_1(x)}|
    # Equivalently, sum over all (x, y) with y in D_1(x) and divide by |V_vid|.
    v_orbit_id_all: Dict[Tuple[int, ...], int] = {}
    v_orbit_members_all: List[Set[Tuple[int, ...]]] = []
    inc_all: List[Dict[int, int]] = []

    v_orbit_id_safe: Dict[Tuple[int, ...], int] = {}
    v_orbit_members_safe: List[Set[Tuple[int, ...]]] = []
    inc_safe: List[Dict[int, int]] = []

    for x, oid in zip(S, x_to_oid):
        ball = single_deletion_ball(x)
        for y in ball:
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

    constraints_all: List[List[Tuple[int, float]]] = []
    for vid, row_dict in enumerate(inc_all):
        vsize = len(v_orbit_members_all[vid])
        constraints_all.append([(oid, cnt / vsize) for oid, cnt in row_dict.items()])

    constraints_safe: List[List[Tuple[int, float]]] = []
    for svid, row_dict in enumerate(inc_safe):
        vsize = len(v_orbit_members_safe[svid])
        constraints_safe.append([(oid, cnt / vsize) for oid, cnt in row_dict.items()])

    obj_weights = [float(sz) for sz in x_orbit_sizes]
    nu_all = solve_lp_weighted(constraints_all, obj_weights)
    nu_safe = solve_lp_weighted(constraints_safe, obj_weights)

    if verify_unreduced:
        # Cross-check symmetry-reduced LP against full unreduced LP
        all_v: Dict[Tuple[int, ...], int] = {}
        full_cons: List[List[Tuple[int, float]]] = []
        for j, x in enumerate(S):
            for y in single_deletion_ball(x):
                vid = all_v.get(y)
                if vid is None:
                    vid = len(all_v)
                    all_v[y] = vid
                    full_cons.append([])
                full_cons[vid].append((j, 1.0))
        nu_unred = solve_lp_weighted(full_cons, [1.0] * len(S))
        assert abs(nu_all - nu_unred) < 1e-8, f"Symmetry reduction mismatch: {nu_all} vs {nu_unred}"

    num_verts_all = sum(len(s) for s in v_orbit_members_all)
    num_verts_safe = sum(len(s) for s in v_orbit_members_safe)
    pq = parry_quantities(q, h)
    size_S = len(S)
    size_S_prev = count_S_q_n_h(q, n - 1, h)
    size_S_prev_2h = count_S_q_n_h(q, n - 1, 2 * h)
    old_thm2 = size_S_prev_2h / math.ceil(n / h)
    elem_safe_bound = (
        size_S_prev / math.ceil(n / (h + 2)) if h >= 2 else float("inf")
    )
    asymp_approx = pq["C_star"] * size_S / n
    tenengolts_lb = size_S / (q * n)
    return {
        "q": q,
        "n": n,
        "h": h,
        "size_S": size_S,
        "x_orbits": len(x_orbit_sizes),
        "v_orbits_all": len(v_orbit_members_all),
        "v_orbits_safe": len(v_orbit_members_safe),
        "num_verts_all": num_verts_all,
        "num_verts_safe": num_verts_safe,
        "nu_star_all": round(nu_all, 6),
        "nu_star_safe": round(nu_safe, 6),
        "merging_gain_ratio": round(nu_safe / nu_all, 6),
        "old_thm2_bound": round(old_thm2, 6),
        "elem_safe_bound": round(elem_safe_bound, 6)
        if math.isfinite(elem_safe_bound)
        else None,
        "asymp_Cstar_S_over_n": round(asymp_approx, 6),
        "tenengolts_lb": round(tenengolts_lb, 6),
        "n_nu_over_S": round(n * nu_all / size_S, 6),
        "C_star_limit": round(pq["C_star"], 6),
    }


# ---------------------------------------------------------------------------
# Main verification suite
# ---------------------------------------------------------------------------

def run_all_checks() -> Dict:
    results: Dict = {}

    # 1. Exhaustive verification of Lemmas 1--3 and recurrence (replaces missing verify.py)
    lem1_checks = []
    for q, max_n in [(2, 10), (3, 7), (4, 7)]:
        for n in range(1, max_n + 1):
            total = 0
            failures = 0
            for s in itertools.product(range(q), repeat=n):
                total += 1
                if len(single_deletion_ball(s)) != num_runs(s):
                    failures += 1
            assert failures == 0
            lem1_checks.append({"q": q, "n": n, "tested": total, "failures": failures})

    lem23_rec_checks = []
    for q, max_n in [(2, 10), (3, 7), (4, 8)]:
        for h in [1, 2, 3]:
            for n in range(1, max_n + 1):
                S = generate_S_q_n_h(q, n, h)
                cnt_tm = count_S_q_n_h(q, n, h)
                cnt_f = count_S_q_n_h_via_f_recurrence(q, n, h)
                assert len(S) == cnt_tm == cnt_f
                min_runs = min(num_runs(x) for x in S)
                assert min_runs >= math.ceil(n / h)
                max_del_run = 0
                for x in S:
                    for y in single_deletion_ball(x):
                        mr = max_run_length(y)
                        if mr > max_del_run:
                            max_del_run = mr
                assert max_del_run <= 2 * h
                attains_2h = (max_del_run == 2 * h) if n >= 2 * h + 1 else None
                if n >= 2 * h + 1:
                    assert attains_2h is True
                lem23_rec_checks.append(
                    {
                        "q": q,
                        "h": h,
                        "n": n,
                        "size_S": len(S),
                        "min_runs": min_runs,
                        "ceil_n_over_h": math.ceil(n / h),
                        "max_del_run": max_del_run,
                        "attains_2h": attains_2h,
                    }
                )
    results["lemmas_1_to_3_and_recurrence"] = {
        "status": "PASS",
        "lemma1_all_zero_failures": True,
        "lemma1_max_regimes": {"q=2": 10, "q=3": 7, "q=4": 7},
        "lemmas2_3_recurrence_max_regimes": {"q=2": 10, "q=3": 7, "q=4": 8, "h": [1, 2, 3]},
        "lemma1_checks_count": len(lem1_checks),
        "lemmas2_3_checks_count": len(lem23_rec_checks),
        "q4_n8_summary": [
            row for row in lem23_rec_checks if row["q"] == 4 and row["n"] == 8
        ],
    }

    # 2. Audit of Corollary 1 bug: lambda_{q,2h} > lambda_{q,h} and exponential gap
    cor1_audit = {}
    for q in [2, 3, 4]:
        for h in [1, 2, 3]:
            lam_h = spectral_radius_lambda(q, h)
            lam_2h = spectral_radius_lambda(q, 2 * h)
            assert lam_2h > lam_h
            ratio_per_step = lam_2h / lam_h
            table_rows = []
            for n in [5, 10, 15, 20, 25, 30]:
                s_nh = count_S_q_n_h(q, n, h)
                s_n1_2h = count_S_q_n_h(q, n - 1, 2 * h)
                s_n1_h = count_S_q_n_h(q, n - 1, h)
                exact_ambient_ratio = s_n1_2h / s_nh
                old_ub_over_lb = (q * h) * exact_ambient_ratio
                table_rows.append(
                    {
                        "n": n,
                        "S_n_h": s_nh,
                        "S_n1_2h": s_n1_2h,
                        "S_n1_h": s_n1_h,
                        "ratio_S_n1_2h_over_S_n_h": round(exact_ambient_ratio, 6),
                        "old_thm2_over_thm3_ratio": round(old_ub_over_lb, 6),
                    }
                )
            cor1_audit[f"q={q},h={h}"] = {
                "lambda_q_h": round(lam_h, 12),
                "lambda_q_2h": round(lam_2h, 12),
                "ratio_lambda_2h_over_h": round(ratio_per_step, 12),
                "n_table": table_rows,
            }
    # Verify (q, h) = (2, 1) exact degeneracy: |S_2(n,1)| = 2, max|C| = 1 for all n >= 1
    q2_h1_edge = []
    for n in range(1, 13):
        S = generate_S_q_n_h(2, n, 1)
        assert len(S) == 2
        b0 = single_deletion_ball(S[0])
        b1 = single_deletion_ball(S[1])
        inter = b0 & b1
        assert len(inter) > 0
        q2_h1_edge.append({"n": n, "size_S": 2, "balls_intersect": True, "max_code_size": 1})
    results["corollary1_bug_audit"] = {
        "strict_gap_verified_all": True,
        "cases": cor1_audit,
        "q2_h1_edge_case": {
            "status": "VERIFIED(n=1..12)+PROVED(all n>=1)",
            "explanation": "|S_2(n,1)| = 2, D_1(0101...) cap D_1(1010...) != empty => max|C| = 1 != Theta(2/n)",
            "samples": q2_h1_edge[:5],
        },
    }

    # 3. Verification of NEW t=1 lemmas:
    #    (a) r_safe(x) >= ceil(n/(h+2)) for h >= 2 + tightness witness
    #    (b) exact binomial law for h = 1
    #    (c) exact insertion ball |I_1(y) cap S_q(n,h)| = (q-1)n + 1 - m_h(y)
    #    (d) tilted transfer matrix T(theta) exact match + primitivity + Parry + Cramer
    safe_lb_checks = []
    for q, max_n in [(2, 12), (3, 7), (4, 8)]:
        for h in [2, 3]:
            for n in range(1, max_n + 1):
                S = generate_S_q_n_h(q, n, h)
                min_rsafe = min(safe_deletion_count(x, h) for x in S)
                bound = math.ceil(n / (h + 2))
                assert min_rsafe >= bound, f"Failed at q={q},h={h},n={n}: {min_rsafe} < {bound}"
                # Also cross-check safe_deletion_count against brute force for n <= 7
                if (q == 2 and n <= 10) or (q >= 3 and n <= 6):
                    for x in S:
                        bf = sum(1 for y in single_deletion_ball(x) if max_run_length(y) <= h)
                        assert bf == safe_deletion_count(x, h)
                safe_lb_checks.append(
                    {
                        "q": q,
                        "h": h,
                        "n": n,
                        "min_r_safe": min_rsafe,
                        "ceil_n_over_h_plus_2": bound,
                        "tight": min_rsafe == bound,
                    }
                )
    # Tightness witness family for h >= 2: alternating blocks (0^h 1 0) and (1^h 0 1) ending in 0^h or 1^h
    tightness_witnesses = []
    for h in [2, 3, 4]:
        for k in [1, 2, 3, 4]:
            # Construct k full blocks of length (h+2) plus final 0^h / 1^h of length h
            seq: List[int] = []
            for j in range(k):
                a, b = (0, 1) if j % 2 == 0 else (1, 0)
                seq.extend([a] * h + [b, a])
            last_sym = 0 if k % 2 == 0 else 1
            seq.extend([last_sym] * h)
            x = tuple(seq)
            n = len(x)
            assert max_run_length(x) == h
            rs = safe_deletion_count(x, h)
            bound = math.ceil(n / (h + 2))
            assert rs == bound == k + 1, f"Witness mismatch h={h},k={k}: rs={rs}, bound={bound}"
            tightness_witnesses.append(
                {
                    "h": h,
                    "k": k,
                    "n": n,
                    "r_safe": rs,
                    "ceil_n_over_h_plus_2": bound,
                }
            )

    # (b) Exact binomial law for h = 1
    h1_binom_checks = []
    for q, max_n in [(2, 10), (3, 8), (4, 8)]:
        for n in range(2, max_n + 1):
            S = generate_S_q_n_h(q, n, 1)
            hist = Counter(safe_deletion_count(x, 1) for x in S)
            for k in range(0, n - 1):
                expected = q * (q - 1) * math.comb(n - 2, k) * ((q - 2) ** k)
                assert hist.get(k + 2, 0) == expected
            h1_binom_checks.append({"q": q, "n": n, "size_S": len(S), "exact_match": True})

    # (c) Exact constrained insertion-ball formula |I_1(y) cap S_q(n,h)| = (q-1)n + 1 - m_h(y)
    #     AND exact merged-vertex degree |I_1(y) cap S_q(n,h)| = (q-1)*(2h - ell + 1)
    ins_ball_checks = []
    for q, max_n in [(2, 10), (3, 7), (4, 7)]:
        for h in [1, 2, 3]:
            for n in range(2, max_n + 1):
                S_n = generate_S_q_n_h(q, n, h)
                S_prev = generate_S_q_n_h(q, n - 1, h)
                deg_all: Dict[Tuple[int, ...], int] = {}
                for x in S_n:
                    for y in single_deletion_ball(x):
                        deg_all[y] = deg_all.get(y, 0) + 1
                for y in S_prev:
                    d = deg_all.get(y, 0)
                    expected = (q - 1) * n + 1 - count_max_runs(y, h)
                    assert d == expected, f"Ins-ball mismatch q={q},h={h},n={n},y={y}: {d} != {expected}"
                merged_checked = 0
                for y, d in deg_all.items():
                    mr = max_run_length(y)
                    if mr > h:
                        long_runs = [length for _, length in runs_of(y) if length > h]
                        assert len(long_runs) == 1
                        ell = long_runs[0]
                        assert h + 1 <= ell <= 2 * h
                        expected_m = (q - 1) * (2 * h - ell + 1)
                        assert d == expected_m, (
                            f"Merged-deg mismatch q={q},h={h},n={n},y={y}: {d} != {expected_m}"
                        )
                        merged_checked += 1
                ins_ball_checks.append(
                    {
                        "q": q,
                        "h": h,
                        "n": n,
                        "tested_safe_y": len(S_prev),
                        "tested_merged_y": merged_checked,
                        "exact_match": True,
                    }
                )

    # (d) Tilted transfer matrix exact check, primitivity, Parry constants, Cramer bounds
    tm_exact_checks = []
    for q, max_n in [(2, 11), (3, 7), (4, 7)]:
        for h in [1, 2, 3]:
            if q == 2 and h == 1:
                continue
            for n in range(2, max_n + 1):
                S = generate_S_q_n_h(q, n, h)
                for theta in [0.0, 0.5, 1.0]:
                    bf_Z = sum(math.exp(-theta * safe_deletion_count(x, h)) for x in S)
                    tm_Z = evaluate_Z_n(q, h, n, theta)
                    rel_err = abs(bf_Z - tm_Z) / max(1.0, bf_Z)
                    assert rel_err < 1e-12, f"TM mismatch q={q},h={h},n={n},th={theta}: {rel_err}"
            tm_exact_checks.append(
                {"q": q, "h": h, "max_n_checked": max_n, "thetas": [0.0, 0.5, 1.0], "exact_match": True}
            )

    parry_and_cramer = {}
    for q in [2, 3, 4]:
        for h in [1, 2, 3]:
            if q == 2 and h == 1:
                continue
            pq = parry_quantities(q, h)
            states, T0, _ = build_tilted_matrix(q, h, 0.0)
            is_prim, min_k = check_primitive(T0)
            assert is_prim, f"Not primitive at q={q}, h={h}"
            rho0, _ = perron_left_eigenvector(T0)
            assert abs(rho0 - pq["lambda"]) < 1e-11
            # Cross-check mu_safe via -d/dtheta log rho(theta) at theta=0
            eps = 1e-6
            _, Tp, _ = build_tilted_matrix(q, h, eps)
            _, Tm, _ = build_tilted_matrix(q, h, -eps)
            rhop, _ = perron_left_eigenvector(Tp)
            rhom, _ = perron_left_eigenvector(Tm)
            mu_num = -(math.log(rhop) - math.log(rhom)) / (2.0 * eps)
            assert abs(mu_num - pq["mu_safe"]) < 1e-6, (
                f"Parry derivative mismatch q={q},h={h}: {mu_num} vs {pq['mu_safe']}"
            )
            cramer_80 = optimize_nonasymptotic_cramer(q, h, c_fraction_of_mu=0.8)
            cramer_95 = optimize_nonasymptotic_cramer(q, h, c_fraction_of_mu=0.95)
            parry_and_cramer[f"q={q},h={h}"] = {
                "automaton_recurrent_states": len(states),
                "primitive": is_prim,
                "primitivity_index_k": min_k,
                "parry": {k: round(v, 10) if math.isfinite(v) else None for k, v in pq.items()},
                "mu_safe_derivative_check": round(mu_num, 10),
                "cramer_c_80pct": {k: round(v, 10) for k, v in cramer_80.items()},
                "cramer_c_95pct": {k: round(v, 10) for k, v in cramer_95.items()},
            }

    results["new_t1_theorems"] = {
        "safe_lb_h_ge_2_all_passed": True,
        "safe_lb_checks_count": len(safe_lb_checks),
        "safe_lb_tightness_witnesses": tightness_witnesses,
        "h1_exact_binomial_all_passed": True,
        "h1_binomial_checks_count": len(h1_binom_checks),
        "exact_insertion_ball_all_passed": True,
        "insertion_ball_checks_count": len(ins_ball_checks),
        "tilted_tm_exact_checks": tm_exact_checks,
        "parry_and_cramer": parry_and_cramer,
    }

    # 4. Exact small-n LP comparison: nu*(S) vs nu*_safe(S) vs analytic bounds
    lp_comparisons = []
    lp_cases = [
        (2, 2, 3), (2, 2, 4), (2, 2, 5), (2, 2, 6), (2, 2, 7), (2, 2, 8), (2, 2, 9), (2, 2, 10), (2, 2, 11),
        (2, 3, 4), (2, 3, 5), (2, 3, 6), (2, 3, 7), (2, 3, 8), (2, 3, 9),
        (3, 1, 3), (3, 1, 4), (3, 1, 5), (3, 1, 6), (3, 1, 7), (3, 1, 8),
        (3, 2, 3), (3, 2, 4), (3, 2, 5), (3, 2, 6),
        (4, 1, 3), (4, 1, 4), (4, 1, 5), (4, 1, 6),
        (4, 2, 3), (4, 2, 4), (4, 2, 5), (4, 2, 6),
    ]
    for q, h, n in lp_cases:
        sz = count_S_q_n_h(q, n, h)
        if sz <= 4000:
            lp_comparisons.append(
                compute_exact_lp_comparison(q, n, h, verify_unreduced=(sz <= 60))
            )
    results["exact_lp_comparisons"] = lp_comparisons

    # 5. General-t (t >= 2) run-merge, injective safe t-deletion bounds, and GC window
    t_merge_checks = []
    for q, h, max_n, t_list in [
        (2, 1, 9, [2, 3]),
        (2, 2, 9, [2, 3]),
        (3, 1, 6, [2]),
        (3, 2, 6, [2]),
    ]:
        for t in t_list:
            for n in range(t + 1, max_n + 1):
                S = generate_S_q_n_h(q, n, h)
                max_run_seen = 0
                for x in S:
                    ball = t_deletion_ball(x, t)
                    safe_cnt = 0
                    for y in ball:
                        mr = max_run_length(y)
                        if mr > max_run_seen:
                            max_run_seen = mr
                        if mr <= h:
                            safe_cnt += 1
                    # Verify injective safe t-deletion lower bounds:
                    if h >= 2:
                        ge2 = count_ge2_runs(x)
                        assert safe_cnt >= math.comb(ge2, t)
                    elif h == 1 and q >= 3:
                        m0 = count_zero_delimited_ge2_blocks(x)
                        assert safe_cnt >= math.comb(m0, t)
                assert max_run_seen <= (t + 1) * h
                attains = (max_run_seen == (t + 1) * h) if n >= (t + 1) * h + t else None
                if n >= (t + 1) * h + t:
                    assert attains is True
                t_merge_checks.append(
                    {
                        "q": q,
                        "h": h,
                        "t": t,
                        "n": n,
                        "size_S": len(S),
                        "max_run_seen": max_run_seen,
                        "bound_t_plus_1_h": (t + 1) * h,
                        "attains_bound": attains,
                    }
                )

    # Direct witness verification for t = 1..5, h = 1..3: x = (0^h 1)^t 0^h
    t_witnesses = []
    for h in [1, 2, 3]:
        for t in [1, 2, 3, 4, 5]:
            x = tuple(([0] * h + [1]) * t + [0] * h)
            assert max_run_length(x) == h
            # Delete the t copies of 1
            y = tuple(ch for ch in x if ch == 0)
            assert len(y) == len(x) - t == (t + 1) * h
            assert max_run_length(y) == (t + 1) * h
            t_witnesses.append({"h": h, "t": t, "n": len(x), "deleted_run_len": len(y)})

    # GC-content composition-shift verification at q=4, h=2, n=6, t=1,2
    # Symbols 0,1 = A,T; symbols 2,3 = G,C.
    gc_checks = []
    S4_6_2 = generate_S_q_n_h(4, 6, 2)
    for g_min, g_max in [(2, 4), (3, 3), (4, 5)]:
        S_gc = [x for x in S4_6_2 if g_min <= sum(1 for c in x if c >= 2) <= g_max]
        for t in [1, 2]:
            min_gc_out = 100
            max_gc_out = -1
            min_safe_t1 = 100
            for x in S_gc:
                ball = t_deletion_ball(x, t)
                safe_gc_cnt = 0
                for y in ball:
                    gc_y = sum(1 for c in y if c >= 2)
                    if gc_y < min_gc_out:
                        min_gc_out = gc_y
                    if gc_y > max_gc_out:
                        max_gc_out = gc_y
                    if t == 1 and max_run_length(y) <= 2 and (g_min - 1) <= gc_y <= g_max:
                        safe_gc_cnt += 1
                if t == 1 and safe_gc_cnt < min_safe_t1:
                    min_safe_t1 = safe_gc_cnt
            assert min_gc_out >= max(0, g_min - t)
            assert max_gc_out <= min(6 - t, g_max)
            if t == 1:
                assert min_safe_t1 >= math.ceil(6 / (2 + 2))
            gc_checks.append(
                {
                    "q": 4,
                    "n": 6,
                    "h": 2,
                    "gc_window": [g_min, g_max],
                    "t": t,
                    "size_S_gc": len(S_gc),
                    "out_gc_range": [min_gc_out, max_gc_out],
                    "expected_bounds": [max(0, g_min - t), min(6 - t, g_max)],
                    "min_safe_t1_deletions": min_safe_t1 if t == 1 else None,
                }
            )

    results["t_ge_2_and_gc_extensions"] = {
        "t_merge_and_safe_lb_all_passed": True,
        "t_merge_checks_count": len(t_merge_checks),
        "t_merge_highlights": [r for r in t_merge_checks if r["attains_bound"] is True],
        "t_witnesses": t_witnesses,
        "gc_composition_shift_checks": gc_checks,
    }

    return results


if __name__ == "__main__":
    res = run_all_checks()
    out_path = Path(__file__).resolve().parent / "result_constrained_bounds.json"
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"All checks PASSED. Saved JSON checkpoint to {out_path}")
    print("\n--- Corollary 1 Bug Audit (n=30) ---")
    for k, v in res["corollary1_bug_audit"]["cases"].items():
        n30 = [r for r in v["n_table"] if r["n"] == 30][0]
        print(
            f"  {k}: lam_h={v['lambda_q_h']:.6f}, lam_2h={v['lambda_q_2h']:.6f}, "
            f"ratio={v['ratio_lambda_2h_over_h']:.6f}, old_UB/LB(n=30)={n30['old_thm2_over_thm3_ratio']:.2f}x"
        )
    print("\n--- Parry & Optimal LP Leading Constants ---")
    for k, v in res["new_t1_theorems"]["parry_and_cramer"].items():
        p = v["parry"]
        c80 = v["cramer_c_80pct"]
        print(
            f"  {k}: lam={p['lambda']:.6f}, p_h={p['p_h']:.6f}, d_bar_0={p['d_bar_0']:.6f}, "
            f"mu_safe={p['mu_safe']:.6f}, C*={p['C_star']:.6f} (vs Ten={p['tenengolts_const']:.4f}, "
            f"ratio={p['C_star_over_tenengolts']:.3f}x), Cramer80 mu/lam={c80['decay_ratio_mu_over_lam']:.6f}"
        )
    print("\n--- Exact LP Comparisons (nu*_all vs nu*_safe vs C*) ---")
    for row in res["exact_lp_comparisons"]:
        print(
            f"  q={row['q']},h={row['h']},n={row['n']}: |S|={row['size_S']}, "
            f"nu*={row['nu_star_all']:.3f}, nu*_safe={row['nu_star_safe']:.3f} "
            f"(ratio={row['merging_gain_ratio']:.4f}), n*nu*/|S|={row['n_nu_over_S']:.4f} -> C*={row['C_star_limit']:.4f}"
        )
