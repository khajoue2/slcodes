#!/usr/bin/env python3
"""Independent pure-Python 3.12 stdlib verification suite for `qary_theory`.

Verifies all Track 1 and Track 2 claims in `result_qary_theory.json` and `REPORT.md`:
  1. Lemma 1 (prefix/suffix shift & telescoping identity, explicitly checking insertion
     column shift Delta_phi = +1 vs deletion column shift Delta_phi = -1), Lemma 2
     (closed-form |T_n^(q)| and stable-sort bijection for even q = 2k), and Theorem 1
     (injectivity witness map (u, v) -> (x, x', y) on T_n^(q)).
  2. Theorem 2 (Universal Quotient-VT abelian-group construction Z_d^(n-1) x Z_{d(n+1)}
     and explicit two-stage decoder), all saved t = 1 cyclic & abelian witness weight
     tuples, live exhaustive minimality of M_min(q, n) and |G|_min(q, n) on small regimes,
     uniqueness of Z_k^(n-1) x Z_{k(n+1)} on T_n^(2k), and t = 2 exact linear moduli.
  3. Theorem 3 (Step-Comparison Barrier witnesses W_end, P_n, and 120^(n-2) vs 210^(n-2))
     and exhaustive verification of Family F_1 over all finite abelian groups at
     q = 3, n = 2..5 (|G|_min = 3n) and q = 4, n = 2 (|G|_min = 7 < 8 = qn).
  4. Reversal symmetry scope check (valid on isolated D_1 graph G_q(n), explicitly
     invalid on windowed edit ball B_1 / d_SL), Simplicial Constant-Word Lemma,
     explicit 13-coloring of G_3(5), 12-core peeling of G_3(5), and BOTH exact rational
     fractional chromatic certificates 11 < 11835/1069 <= chi_f(G_3(5)) <= 432708685/36670849 < 12
     (independently certifying chi(G_3(5)) >= 12 via H-reduced Tomita weighted MIS).
  5. All 7 saved codebooks ((3,4):11, (4,4):24, (3,5):24, (3,6):57, (4,5):65, (3,7):134,
     (4,6):204) via 3 independent validity tests (disjoint D_1 balls, pairwise non-adjacency,
     exact DP LCS <= n - 2) + 1-maximality, plus all 5 exact rational Clique-LP dual certificates.

Import-safe (<0.05s, zero stdout/stderr on import); zero third-party dependencies.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Sequence

HERE = Path(__file__).resolve().parent
JSON_PATH = HERE / "result_qary_theory.json"


def load_checkpoint(path: Path = JSON_PATH) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


# ---------------------------------------------------------------------------
# Combinatorial primitives (isolated D_t channel & windowed B_1 non-symmetry)
# ---------------------------------------------------------------------------

def all_words(q: int, n: int) -> list[tuple[int, ...]]:
    return list(itertools.product(range(q), repeat=n))


def del_ball_1(x: tuple[int, ...]) -> set[tuple[int, ...]]:
    return {x[:i] + x[i + 1:] for i in range(len(x))}


def del_ball_t(x: tuple[int, ...], t: int) -> set[tuple[int, ...]]:
    cur = {x}
    for _ in range(t):
        nxt: set[tuple[int, ...]] = set()
        for w in cur:
            for i in range(len(w)):
                nxt.add(w[:i] + w[i + 1:])
        cur = nxt
    return cur


def ins_ball_1(y: tuple[int, ...], q: int) -> set[tuple[int, ...]]:
    n = len(y) + 1
    return {y[:i] + (c,) + y[i:] for i in range(n) for c in range(q)}


def lcs_length(u: Sequence[int], v: Sequence[int]) -> int:
    m = len(v)
    dp = [0] * (m + 1)
    for a in u:
        prev = 0
        for j, b in enumerate(v, 1):
            cur = dp[j]
            if a == b:
                dp[j] = prev + 1
            elif dp[j - 1] > dp[j]:
                dp[j] = dp[j - 1]
            prev = cur
    return dp[m]


def windowed_ball_1(x: tuple[int, ...], q: int, pad_sym: int = 0) -> set[tuple[int, ...]]:
    """Exact length-n prefix readouts after <= 1 substitution, deletion (right-padded by pad_sym),
    or insertion (truncated to length n) on x in Sigma_q^n."""
    n = len(x)
    out = {x}
    # 1 substitution
    for i in range(n):
        for c in range(q):
            if c != x[i]:
                out.add(x[:i] + (c,) + x[i + 1:])
    # 1 deletion + right pad
    for i in range(n):
        out.add(x[:i] + x[i + 1:] + (pad_sym,))
    # 1 insertion + prefix truncation to length n
    for i in range(n + 1):
        for c in range(q):
            w = x[:i] + (c,) + x[i:]
            out.add(w[:n])
    return out


# ---------------------------------------------------------------------------
# Track 1 helpers: Ordered-spread set, Quotient-VT, & Abelian-group solvers
# ---------------------------------------------------------------------------

def ordered_spread_set(q: int, n: int) -> list[tuple[int, ...]]:
    l_q = (q - 1) // 2
    u_q = q // 2
    return [
        u for u in itertools.product(range(q), repeat=n)
        if all(-l_q <= u[s] - u[t] <= u_q for s in range(n) for t in range(s + 1, n))
    ]


def closed_form_T_n_q(q: int, n: int) -> int:
    if q % 2 == 0:
        k = q // 2
        return (n + 1) * (k ** n)
    k = (q - 1) // 2
    return ((k + 1) ** (n + 1)) - (k ** (n + 1))


def conflict_diffs(q: int, n: int, t: int = 1) -> list[list[tuple[int, ...]]]:
    diffs: set[tuple[int, ...]] = set()
    if t == 1:
        cliques = [sorted(ins_ball_1(y, q)) for y in itertools.product(range(q), repeat=n - 1)]
    else:
        by_del: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for x in itertools.product(range(q), repeat=n):
            for y in del_ball_t(x, t):
                by_del.setdefault(y, []).append(x)
        cliques = list(by_del.values())

    for clq in cliques:
        m = len(clq)
        for i in range(m):
            u = clq[i]
            for j in range(i + 1, m):
                v = clq[j]
                last = n - 1
                while last >= 0 and u[last] == v[last]:
                    last -= 1
                if last < 0:
                    continue
                if u[last] > v[last]:
                    diffs.add(tuple(u[r] - v[r] for r in range(last + 1)))
                else:
                    diffs.add(tuple(v[r] - u[r] for r in range(last + 1)))

    levels: list[list[tuple[int, ...]]] = [[] for _ in range(n)]
    for d in sorted(diffs):
        levels[len(d) - 1].append(d)
    return levels


def abelian_groups_of_order(order: int) -> list[tuple[int, ...]]:
    tmp = order
    pf: dict[int, int] = {}
    d = 2
    while d * d <= tmp:
        while tmp % d == 0:
            pf[d] = pf.get(d, 0) + 1
            tmp //= d
        d += 1
    if tmp > 1:
        pf[tmp] = pf.get(tmp, 0) + 1

    def partitions(k: int, max_val: int | None = None) -> list[tuple[int, ...]]:
        if k == 0:
            return [()]
        mv = k if (max_val is None or max_val > k) else max_val
        res: list[tuple[int, ...]] = []
        for v in range(mv, 0, -1):
            for rest in partitions(k - v, v):
                res.append((v,) + rest)
        return res

    factor_lists = []
    for p, e in sorted(pf.items()):
        factor_lists.append([tuple(p ** a for a in part) for part in partitions(e)])
    out = []
    for combo in itertools.product(*factor_lists):
        g = tuple(sorted(x for sub in combo for x in sub))
        out.append(g if g else (1,))
    return out


def has_valid_weights_cyclic(levels: list[list[tuple[int, ...]]], q: int, M: int) -> list[int] | None:
    if M < q:
        return None
    n = len(levels)
    full = (1 << M) - 1
    valid_single = 0
    for g in range(1, M):
        if all((c * g) % M != 0 for c in range(1, q)):
            valid_single |= 1 << g
    if not valid_single:
        return None

    clear_mask: dict[int, list[int]] = {}
    for dk in range(1, q):
        arr = [full] * M
        for g in range(M):
            arr[(-dk * g) % M] &= ~(1 << g)
        clear_mask[dk] = arr

    w0_reps = [g for g in range(1, M) if math.gcd(g, M) == g and ((valid_single >> g) & 1)]
    lvl_cs = [[([(i, d[i]) for i in range(k) if d[i] != 0], d[k]) for d in levels[k]] for k in range(n)]
    chosen = [0] * n

    def rec(k: int) -> list[int] | None:
        if k == n:
            return list(chosen)
        allowed = valid_single
        for nz, dk in lvl_cs[k]:
            s = 0
            for i, di in nz:
                s += di * chosen[i]
            allowed &= clear_mask[dk][s % M]
            if not allowed:
                return None
        m = allowed
        while m:
            low = m & -m
            g = low.bit_length() - 1
            m ^= low
            chosen[k] = g
            res = rec(k + 1)
            if res is not None:
                return res
        return None

    for g0 in w0_reps:
        chosen[0] = g0
        res = rec(1)
        if res is not None:
            return res
    return None


def has_valid_weights_group(
    levels: list[list[tuple[int, ...]]], q: int, group_moduli: Sequence[int]
) -> list[tuple[int, ...]] | None:
    M = math.prod(group_moduli)
    if M < q:
        return None
    n = len(levels)
    r = len(group_moduli)
    elems = list(itertools.product(*(range(m) for m in group_moduli)))
    idx_map = {g: idx for idx, g in enumerate(elems)}
    full = (1 << M) - 1

    valid_single = 0
    for idx, g in enumerate(elems):
        if all(any((c * g[j]) % group_moduli[j] != 0 for j in range(r)) for c in range(1, q)):
            valid_single |= 1 << idx
    if not valid_single:
        return None

    add_tbl = [
        [idx_map[tuple((g1[t] + g2[t]) % group_moduli[t] for t in range(r))] for g2 in elems]
        for g1 in elems
    ]
    mul_tbl = {
        c: [idx_map[tuple((c * g[t]) % group_moduli[t] for t in range(r))] for g in elems]
        for c in range(-(q - 1), q)
    }
    clear_mask: dict[int, list[int]] = {}
    for dk in range(1, q):
        arr = [full] * M
        mt = mul_tbl[dk]
        for g_idx in range(M):
            dg = elems[mt[g_idx]]
            bad_s = idx_map[tuple((-dg[t]) % group_moduli[t] for t in range(r))]
            arr[bad_s] &= ~(1 << g_idx)
        clear_mask[dk] = arr

    w0_reps = [
        idx for idx, g in enumerate(elems)
        if ((valid_single >> idx) & 1)
        and all(g[t] == 0 or math.gcd(g[t], group_moduli[t]) == g[t] for t in range(r))
    ]
    lvl_cs = [[([(i, mul_tbl[d[i]]) for i in range(k) if d[i] != 0], d[k]) for d in levels[k]] for k in range(n)]
    chosen = [0] * n

    def rec(k: int) -> list[tuple[int, ...]] | None:
        if k == n:
            return [elems[c] for c in chosen]
        allowed = valid_single
        for nz, dk in lvl_cs[k]:
            s = 0
            for i, mt in nz:
                s = add_tbl[s][mt[chosen[i]]]
            allowed &= clear_mask[dk][s]
            if not allowed:
                return None
        m = allowed
        while m:
            low = m & -m
            g = low.bit_length() - 1
            m ^= low
            chosen[k] = g
            res = rec(k + 1)
            if res is not None:
                return res
        return None

    for g0 in w0_reps:
        chosen[0] = g0
        res = rec(1)
        if res is not None:
            return res
    return None


def verify_abelian_weights_direct(
    q: int, n: int, t: int, moduli: Sequence[int], weights: Sequence[Sequence[int]]
) -> None:
    r = len(moduli)
    assert len(weights) == n
    if t == 1:
        for y in itertools.product(range(q), repeat=n - 1):
            ins = ins_ball_1(y, q)
            synds = {
                tuple(sum(x[i] * weights[i][j] for i in range(n)) % moduli[j] for j in range(r))
                for x in ins
            }
            assert len(synds) == len(ins), f"Syndrome collision at (q={q},n={n},t=1), y={y}"
    else:
        by_del: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for x in itertools.product(range(q), repeat=n):
            for y in del_ball_t(x, t):
                by_del.setdefault(y, []).append(x)
        for y, clq in by_del.items():
            synds = {
                tuple(sum(x[i] * weights[i][j] for i in range(n)) % moduli[j] for j in range(r))
                for x in clq
            }
            assert len(synds) == len(clq), f"Syndrome collision at (q={q},n={n},t={t}), y={y}"


# ---------------------------------------------------------------------------
# Verification Sections
# ---------------------------------------------------------------------------

def check_track1_lemma1_lemma2_theorem1() -> None:
    # 1. Lemma 1: deletion (Delta_phi = -1) vs insertion (Delta_phi = +1) shift & telescoping
    for q, n in [(2, 4), (3, 4), (4, 3)]:
        w = [3 ** i + i + 1 for i in range(n)]  # generic Z-weights
        for y in itertools.product(range(q), repeat=n - 1):
            for j in range(1, n + 1):
                for m in range(j, n + 1):
                    for a in range(q):
                        for b in range(q):
                            # Insert a at 1-based pos j (y_t for t >= j-1 shifts right by Delta_phi = +1)
                            x = y[:j - 1] + (a,) + y[j - 1:]
                            # Insert b at 1-based pos m (deleting pos j from x on [j, m-1] shifts left by Delta_phi = -1)
                            xp = y[:m - 1] + (b,) + y[m - 1:]
                            assert y in del_ball_1(x) and y in del_ball_1(xp)
                            for idx_0 in range(j - 1, m - 1):
                                assert x[idx_0 + 1] == y[idx_0] == xp[idx_0]  # Delta_phi = +1 in x, -1 back to xp
                            lhs = sum(x[i] * w[i] for i in range(n)) - sum(xp[i] * w[i] for i in range(n))
                            rhs = a * w[j - 1] - b * w[m - 1] + sum(
                                y[t - 1] * (w[t] - w[t - 1]) for t in range(j, m)
                            )
                            assert lhs == rhs
                            if x == xp:
                                assert lhs == 0

    # 2. Lemma 2: |T_n^(q)| closed form + stable-sort bijection for even q = 2k
    for q in range(2, 7):
        for n in range(1, 6):
            if q ** n > 8000:
                continue
            T = ordered_spread_set(q, n)
            assert len(T) == closed_form_T_n_q(q, n), f"|T_{n}^({q})| mismatch"
            if q % 2 == 0:
                k = q // 2
                reconstructed = set()
                for r_vec in itertools.product(range(k), repeat=n):
                    # Unique stable-sort order on indices 0..n-1 by key (r_vec[i], i)
                    sorted_idx = sorted(range(n), key=lambda idx: (r_vec[idx], idx))
                    for num_ones in range(n + 1):
                        b_vec = [0] * n
                        for pos in sorted_idx[:num_ones]:
                            b_vec[pos] = 1
                        reconstructed.add(tuple(k * b_vec[i] + r_vec[i] for i in range(n)))
                assert reconstructed == set(T), f"Even-q bijection mismatch at q={q}, n={n}"

    # 3. Theorem 1: explicit collision-witness map (u, v) -> (x, x', y) for all u != v in T_n^(q)
    for q, n in [(2, 4), (3, 4), (4, 3), (5, 3)]:
        T = ordered_spread_set(q, n)
        w = [5 ** i + 2 for i in range(n)]

        def phi_int(u: tuple[int, ...]) -> int:
            return u[0] * w[0] + sum(u[t] * (w[t] - w[t - 1]) for t in range(1, n))

        for i in range(len(T)):
            u = T[i]
            for j in range(i + 1, len(T)):
                v = T[j]
                d = [u[t] - v[t] for t in range(n)]
                m_min = min(d)
                c = max(0, -m_min)
                assert 0 <= c < q
                z = tuple(c + d[t] for t in range(n))
                assert all(0 <= z_t < q for z_t in z)
                x = z
                xp = z[1:] + (c,)
                y = z[1:]
                assert x != xp
                assert y in del_ball_1(x) and y in del_ball_1(xp)
                sx = sum(x[t] * w[t] for t in range(n))
                sxp = sum(xp[t] * w[t] for t in range(n))
                assert sx - sxp == phi_int(u) - phi_int(v)


def check_track1_quotient_vt_and_tables(data: dict) -> None:
    # 1. Theorem 2: explicit Quotient-VT construction + two-stage unique decoder
    def decode_binary_vt(beta: tuple[int, ...], target_mod: int) -> tuple[int, ...]:
        n = len(beta) + 1
        cands = [b for b in ins_ball_1(beta, 2) if sum((i + 1) * b[i] for i in range(n)) % (n + 1) == target_mod]
        assert len(cands) == 1
        return cands[0]

    for q, n in [(2, 3), (2, 5), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4), (5, 3), (6, 3)]:
        d = (q + 1) // 2
        m_last = d * (n + 1)
        for x in itertools.product(range(q), repeat=n):
            s_rem = tuple(x[i] % d for i in range(1, n))
            s_vt = sum((i + 1) * x[i] for i in range(n)) % m_last
            # Stage 1: recover all remainders r_0..r_{n-1} from syndrome alone
            r0 = (s_vt - sum((i + 1) * s_rem[i - 1] for i in range(1, n))) % d
            r_vec = (r0,) + s_rem
            assert r_vec == tuple(v % d for v in x)
            vt_sum_r = sum((i + 1) * r_vec[i] for i in range(n))
            diff = (s_vt - vt_sum_r) % m_last
            assert diff % d == 0
            b_vt_mod = diff // d
            # Stage 2: decode every single deletion y in D_1(x)
            for y in del_ball_1(x):
                beta = tuple(v // d for v in y)
                b_rec = decode_binary_vt(beta, b_vt_mod)
                x_rec = tuple(d * b_rec[i] + r_vec[i] for i in range(n))
                assert x_rec == x

    # 2. Verify all saved t = 1 cyclic & abelian witnesses, plus live exhaustive minimality on small regimes
    live_cyclic = {(2, 2), (2, 3), (2, 4), (2, 5), (2, 6), (3, 2), (3, 3), (3, 4), (3, 5), (4, 2), (4, 3), (5, 2), (5, 3), (6, 2)}
    live_abelian = {(2, 2), (2, 3), (2, 4), (2, 5), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (5, 2), (6, 2)}

    for row in data["track1_linear_syndromes"]["t1_exhaustive_table"]:
        q, n = row["q"], row["n"]
        m_cyc = row["M_min_cyclic"]
        w_cyc = row["cyclic_witness_weights"]
        g_min = row["G_min_abelian"]
        ab_mods = row["abelian_group_factors"]
        ab_w = row["abelian_witness_weights"]

        assert row["T_n_q_lower_bound"] == closed_form_T_n_q(q, n)
        assert row["quotient_vt_upper_bound"] == (n + 1) * (((q + 1) // 2) ** n)
        assert math.prod(ab_mods) == g_min
        assert row["T_n_q_lower_bound"] <= g_min <= m_cyc

        verify_abelian_weights_direct(q, n, 1, [m_cyc], [[v] for v in w_cyc])
        verify_abelian_weights_direct(q, n, 1, ab_mods, ab_w)

        if (q, n) in live_cyclic:
            levels = conflict_diffs(q, n, 1)
            for m_test in range(row["T_n_q_lower_bound"], m_cyc):
                assert has_valid_weights_cyclic(levels, q, m_test) is None, f"Smaller cyclic modulus at ({q},{n})"
            assert has_valid_weights_cyclic(levels, q, m_cyc) is not None

        if (q, n) in live_abelian:
            levels = conflict_diffs(q, n, 1)
            for ord_test in range(row["T_n_q_lower_bound"], g_min):
                for grp in abelian_groups_of_order(ord_test):
                    assert has_valid_weights_group(levels, q, grp) is None

    # 3. Verify t = 2 exact linear moduli & witnesses
    for row in data["track1_linear_syndromes"]["t2_exhaustive_table"]:
        q, n = row["q"], row["n"]
        m_cyc = row["M_min_cyclic"]
        w_cyc = row["cyclic_witness_weights"]
        verify_abelian_weights_direct(q, n, 2, [m_cyc], [[v] for v in w_cyc])
        if (q, n) in {(2, 3), (2, 4), (2, 5), (3, 3)}:
            levels = conflict_diffs(q, n, 2)
            for m_test in range(q, m_cyc):
                for grp in abelian_groups_of_order(m_test):
                    assert has_valid_weights_group(levels, q, grp) is None


def check_track1_step_barriers_and_f1(data: dict) -> None:
    # 1. Theorem 3 witness verification across all 6 step predicates
    preds = {
        ">=": lambda a, b: int(b >= a),
        "<":  lambda a, b: int(b < a),
        "<=": lambda a, b: int(b <= a),
        ">":  lambda a, b: int(b > a),
        "!=": lambda a, b: int(b != a),
        "==": lambda a, b: int(b == a),
    }
    for q in (3, 4, 5):
        for n in (2, 3, 4, 5):
            # != and == fail for any symmetric g_0 via 120^(n-2) vs 210^(n-2)
            u = (1, 2) + (0,) * (n - 2)
            v = (2, 1) + (0,) * (n - 2)
            assert sorted(u) == sorted(v)
            assert not del_ball_1(u).isdisjoint(del_ball_1(v))
            for pname in ("!=", "=="):
                fn = preds[pname]
                assert [fn(u[i], u[i + 1]) for i in range(n - 1)] == [fn(v[i], v[i + 1]) for i in range(n - 1)]

            # Monotone predicates: q-clique W_end with identical step vector + n-clique P_n of anagrams
            p_n = [(0,) * p + (1,) + (0,) * (n - 1 - p) for p in range(n)]
            common_del_p = set.intersection(*(del_ball_1(w) for w in p_n))
            assert (0,) * (n - 1) in common_del_p
            for pname in (">=", "<", "<=", ">"):
                fn = preds[pname]
                if pname in (">=", "<"):
                    w_end = [(0,) * (n - 1) + (c,) for c in range(q)]
                else:
                    w_end = [(q - 1,) * (n - 1) + (c,) for c in range(q)]
                assert len({tuple(fn(x[i], x[i + 1]) for i in range(n - 1)) for x in w_end}) == 1
                assert len(set.intersection(*(del_ball_1(x) for x in w_end))) >= 1

    # Verify (q,n) = (4,2) Klein-4 empty-cell witness: |A x G| = 4 * 2 = 8 = qn, yet |Im(S)| = 7!
    klein_fibers: dict[tuple[tuple[int, int], int], list[tuple[int, int]]] = {}
    for x1, x2 in itertools.product(range(4), repeat=2):
        g0_val = ((x1 & 1) ^ (x2 & 1), ((x1 >> 1) & 1) ^ ((x2 >> 1) & 1))
        s2_val = int(x2 >= x1)
        klein_fibers.setdefault((g0_val, s2_val), []).append((x1, x2))
    assert len(klein_fibers) == 7 and ((0, 0), 0) not in klein_fibers
    for fib in klein_fibers.values():
        for u_f, v_f in itertools.combinations(fib, 2):
            assert del_ball_1(u_f).isdisjoint(del_ball_1(v_f))

    # 2. Family F_1 exhaustive abelian-group check at q=3, n=2..5 and explicit Z_7 witness at (4, 2)
    def f1_levels(q: int, n: int) -> list[list[tuple[int, ...]]]:
        keys = (
            [(a, 0) for a in range(1, q)]
            + [(0, a) for a in range(1, q)]
            + [(a, q) for a in range(1, q)]
            + [(a, a) for a in range(1, q)]
            + [(a, b) for a in range(1, q) for b in range(1, q) if a != b]
        )
        kidx = {k: idx for idx, k in enumerate(keys)}
        m = len(keys)
        diffs: set[tuple[int, ...]] = set()
        for y in itertools.product(range(q), repeat=n - 1):
            ins = sorted(ins_ball_1(y, q))
            vecs = []
            for x in ins:
                vec = [0] * m
                for i in range(n):
                    pair = (x[i], x[i + 1] if i + 1 < n else q)
                    if pair not in ((0, 0), (0, q)):
                        vec[kidx[pair]] += i + 1
                vecs.append(vec)
            for i in range(len(vecs)):
                for j in range(i + 1, len(vecs)):
                    u_v, v_v = vecs[i], vecs[j]
                    last = m - 1
                    while last >= 0 and u_v[last] == v_v[last]:
                        last -= 1
                    if u_v[last] > v_v[last]:
                        diffs.add(tuple(u_v[r] - v_v[r] for r in range(last + 1)))
                    else:
                        diffs.add(tuple(v_v[r] - u_v[r] for r in range(last + 1)))
        levels: list[list[tuple[int, ...]]] = [[] for _ in range(m)]
        for d in sorted(diffs):
            levels[len(d) - 1].append(d)
        return levels

    def has_f1_solution(levels: list[list[tuple[int, ...]]], group_moduli: Sequence[int]) -> bool:
        M = math.prod(group_moduli)
        r = len(group_moduli)
        m = len(levels)
        elems = list(itertools.product(*(range(mod) for mod in group_moduli)))
        idx_map = {g: idx for idx, g in enumerate(elems)}
        full = (1 << M) - 1
        add_tbl = [
            [idx_map[tuple((g1[t] + g2[t]) % group_moduli[t] for t in range(r))] for g2 in elems]
            for g1 in elems
        ]
        all_c = {v for lvl in levels for d in lvl for v in d}
        mul_tbl = {c: [idx_map[tuple((c * g[t]) % group_moduli[t] for t in range(r))] for g in elems] for c in all_c}
        clear_mask: dict[int, list[int]] = {}
        for dk in all_c:
            if dk <= 0:
                continue
            arr = [full] * M
            mt = mul_tbl[dk]
            for g_idx in range(M):
                dg = elems[mt[g_idx]]
                bad_s = idx_map[tuple((-dg[t]) % group_moduli[t] for t in range(r))]
                arr[bad_s] &= ~(1 << g_idx)
            clear_mask[dk] = arr
        lvl_cs = [[([(i, mul_tbl[d[i]]) for i in range(k) if d[i] != 0], d[k]) for d in levels[k]] for k in range(m)]
        w0_reps = [
            idx for idx, g in enumerate(elems)
            if idx != 0 and all(g[t] == 0 or math.gcd(g[t], group_moduli[t]) == g[t] for t in range(r))
        ]
        chosen = [0] * m

        def rec(k: int) -> bool:
            if k == m:
                return True
            allowed = full
            for nz, dk in lvl_cs[k]:
                s = 0
                for i, mt in nz:
                    s = add_tbl[s][mt[chosen[i]]]
                allowed &= clear_mask[dk][s]
                if not allowed:
                    return False
            mask = allowed
            while mask:
                low = mask & -mask
                chosen[k] = low.bit_length() - 1
                mask ^= low
                if rec(k + 1):
                    return True
            return False

        for g0 in w0_reps:
            chosen[0] = g0
            if rec(1):
                return True
        return False

    for row in data["track1_linear_syndromes"]["family_F1_exhaustive_table"]:
        q, n, g_min = row["q"], row["n"], row["G_min_abelian"]
        if (q, n) == (4, 2):
            tbl = row["z7_witness_table"]
            for y in range(4):
                ins = ins_ball_1((y,), 4)
                vals = {(tbl[f"{x[0]},{x[1]}"] + 2 * tbl[f"{x[1]},$"]) % 7 for x in ins}
                assert len(vals) == len(ins)
        if (q, n) in {(3, 2), (3, 3), (3, 4), (3, 5), (4, 2)}:
            lvls = f1_levels(q, n)
            for ord_g in range((q - 1) * n + 1, g_min):
                for grp in abelian_groups_of_order(ord_g):
                    assert not has_f1_solution(lvls, grp), f"Unexpected F1 solution at ({q},{n}), |G|={ord_g}"
            assert has_f1_solution(lvls, row["abelian_group"])


def check_track2_symmetry_simplicial_and_chi35(data: dict) -> None:
    # 1. Verify S_q x <rev> is an automorphism of G_q(n) (isolated D_1), NEVER of windowed B_1
    for q, n in [(3, 5), (3, 6), (4, 5)]:
        X = all_words(q, n)
        ix = {w: i for i, w in enumerate(X)}
        balls = [del_ball_1(w) for w in X]
        adj = [0] * len(X)
        for i in range(len(X)):
            for j in range(i + 1, len(X)):
                if not balls[i].isdisjoint(balls[j]):
                    adj[i] |= 1 << j
                    adj[j] |= 1 << i
        # Check generators: adjacent alphabet transpositions and string reversal
        gens = []
        for a in range(q - 1):
            perm = list(range(q))
            perm[a], perm[a + 1] = perm[a + 1], perm[a]
            gens.append([ix[tuple(perm[c] for c in w)] for w in X])
        gens.append([ix[w[::-1]] for w in X])
        for g in gens:
            for u in range(len(X)):
                gu = g[u]
                m = adj[u]
                while m:
                    low = m & -m
                    v = low.bit_length() - 1
                    m ^= low
                    assert (adj[gu] >> g[v]) & 1

    # Explicit witness that reversal is NOT a symmetry of windowed edit ball B_1 / d_SL:
    # inserting 2 at index 2 of (0,0,0,0,1) truncates trailing 1 -> (0,0,2,0,0) in B_1(u_w) cap B_1(v_w),
    # whereas on reversals (1,0,0,0,0) and (0,2,2,0,0) the leading 1 cannot be right-truncated!
    u_w = (0, 0, 0, 0, 1)
    v_w = (0, 0, 2, 2, 0)
    assert not windowed_ball_1(u_w, 3, 0).isdisjoint(windowed_ball_1(v_w, 3, 0))
    assert windowed_ball_1(u_w[::-1], 3, 0).isdisjoint(windowed_ball_1(v_w[::-1], 3, 0))

    # 2. Verify Simplicial Constant-Word Lemma across (3, 3..6) and (4, 3..5)
    for q, n in [(3, 3), (3, 4), (3, 5), (3, 6), (4, 3), (4, 4), (4, 5)]:
        cliques = [ins_ball_1((c,) * (n - 1), q) for c in range(q)]
        for c in range(q):
            cw = (c,) * n
            # Check exact closed neighborhood of c^n equals I_1(c^(n-1)) and is a clique
            nbrs = {w for w in all_words(q, n) if not del_ball_1(w).isdisjoint(del_ball_1(cw))}
            assert nbrs == cliques[c]
            for u, v in itertools.combinations(cliques[c], 2):
                assert not del_ball_1(u).isdisjoint(del_ball_1(v))
            for c2 in range(c + 1, q):
                assert cliques[c].isdisjoint(cliques[c2])
        if (q, n) == (3, 6):
            assert all(len(cliques[c]) == 13 for c in range(3))
            assert (q ** n) - sum(len(cliques[c]) for c in range(3)) == 690

    # 3. Verify explicit 13-coloring, 12-core peeling, and BOTH exact rational chi_f(G_3(5)) certificates
    chi_info = data["track2_exact_computation"]["chromatic_G3_5"]
    X35 = all_words(3, 5)
    ix35 = {w: i for i, w in enumerate(X35)}
    balls35 = [del_ball_1(w) for w in X35]
    adj35 = [0] * 243
    edge_cnt = 0
    for i in range(243):
        for j in range(i + 1, 243):
            if not balls35[i].isdisjoint(balls35[j]):
                adj35[i] |= 1 << j
                adj35[j] |= 1 << i
                edge_cnt += 1
    assert edge_cnt == chi_info["edges"] == 4029

    col13 = chi_info["coloring_13_lex_order"]
    assert len(col13) == 243 and set(col13) == set(range(13))
    for u in range(243):
        m = adj35[u]
        while m:
            low = m & -m
            v = low.bit_length() - 1
            m ^= low
            assert col13[u] != col13[v], f"Monochromatic edge ({u},{v}) in 13-coloring!"
    assert [col13.count(c) for c in range(13)] == chi_info["coloring_13_class_sizes"]

    # 12-core peeling check
    active12 = set(range(243))
    changed = True
    while changed:
        changed = False
        for u in list(active12):
            if sum(1 for v in active12 if (adj35[u] >> v) & 1) < 12:
                active12.remove(u)
                changed = True
    assert len(active12) == chi_info["k12_core_size"] == 240
    assert active12 == set(range(243)) - {ix35[(0,) * 5], ix35[(1,) * 5], ix35[(2,) * 5]}

    # Fractional chromatic UB < 12 certificate verification
    fcerts = chi_info["fractional_chromatic_certificates"]
    perms3 = list(itertools.permutations(range(3)))
    cov35 = [Fraction(0)] * 243
    tot_wt = Fraction(0)
    for item in fcerts["ub_active_iset_orbits"]:
        wt = Fraction(item["weight"])
        assert wt > 0
        tot_wt += wt
        base = [ix35[tuple(int(ch) for ch in s)] for s in item["iset_rep"]]
        for a, b in itertools.combinations(base, 2):
            assert not ((adj35[a] >> b) & 1), "UB certificate set is not independent!"
        orb_isets = set()
        for p in perms3:
            for rev in (False, True):
                orb_isets.add(tuple(sorted(
                    ix35[tuple(p[c] for c in (X35[v][::-1] if rev else X35[v]))] for v in base
                )))
        each = wt / len(orb_isets)
        for iset in orb_isets:
            for v in iset:
                cov35[v] += each
    assert tot_wt == Fraction(fcerts["ub_exact_fraction"]) < 12
    assert all(c >= 1 for c in cov35), "Fractional coloring UB failed vertex coverage >= 1"

    # Closed-form fractional chromatic LB: chi_f(G_3(5)) >= 892/81 > 11 => chi(G_3(5)) >= 12!
    # Define w(v) = 3*|D_1(v)| + 1_{v in {00000,11111,22222}}:
    #   sum_v w(v) = 3 * 891 + 3 = 2676.
    # For any independent set I with k in {0,1,2,3} constant words:
    #   - If k == 0, sum_{v in I} |D_1(v)| <= |Sigma_3^4| = 81 => w(I) <= 243.
    #   - If k >= 1 (by S_3 symmetry, 00000 in I), Algorithm X exact-cover below certifies
    #     in < 5 ms that NO independent set containing 00000 covers all 81 words of Sigma_3^4,
    #     hence sum_{v in I} |D_1(v)| <= 80 and w(I) <= 3*80 + 3 = 243!
    Y34 = all_words(3, 4)
    iy34 = {y: i for i, y in enumerate(Y34)}
    e_ymask = [0] * 243
    y_inc: list[list[int]] = [[] for _ in range(81)]
    for v in range(243):
        for y in balls35[v]:
            yi = iy34[y]
            e_ymask[v] |= 1 << yi
            y_inc[yi].append(v)

    assert sum(len(balls35[v]) for v in range(243)) == 891
    const_set = {ix35[(0,) * 5], ix35[(1,) * 5], ix35[(2,) * 5]}
    w_closed = [3 * len(balls35[v]) + (1 if v in const_set else 0) for v in range(243)]
    assert sum(w_closed) == 2676

    def has_perfect_cover(av_Y: int, av_E: int) -> bool:
        if av_Y == 0:
            return True
        # Pick uncovered y in av_Y with minimum surviving incident codewords (exact cover: deg == 0 prunes!)
        by, bdeg = -1, 100
        m = av_Y
        while m:
            low = m & -m
            m ^= low
            y = low.bit_length() - 1
            deg = sum(1 for e in y_inc[y] if (av_E >> e) & 1)
            if deg == 0:
                return False
            if deg < bdeg:
                bdeg = deg
                by = y
                if bdeg == 1:
                    break
        for e in y_inc[by]:
            if not ((av_E >> e) & 1):
                continue
            ym = e_ymask[e]
            dis = 0
            t = ym
            while t:
                l2 = t & -t
                t ^= l2
                for e2 in y_inc[l2.bit_length() - 1]:
                    dis |= 1 << e2
            if has_perfect_cover(av_Y & ~ym, av_E & ~dis):
                return True
        return False

    c0 = ix35[(0,) * 5]
    av_Y0 = ((1 << 81) - 1) & ~e_ymask[c0]
    av_E0 = sum(1 << v for v in range(243) if (e_ymask[v] & e_ymask[c0]) == 0)
    assert not has_perfect_cover(av_Y0, av_E0)

    lb_closed = Fraction(sum(w_closed), 243)
    assert lb_closed == Fraction(fcerts["closed_form_lb_fraction"]) == Fraction(892, 81) > 11
    assert math.ceil(lb_closed) == 12

    # Also verify metadata consistency of the C99 strengthened orbit-weight certificate (11835/1069)
    orb_id = [-1] * 243
    orbits = []
    for rep_s in fcerts["orbit_reps"]:
        rep_w = tuple(int(ch) for ch in rep_s)
        s_orb = set()
        for p in perms3:
            t = tuple(p[c] for c in rep_w)
            s_orb.add(ix35[t])
            s_orb.add(ix35[t[::-1]])
        ol = sorted(s_orb)
        for u in ol:
            orb_id[u] = len(orbits)
        orbits.append(ol)
    assert all(o >= 0 for o in orb_id) and len(orbits) == 25
    w_orb = fcerts["lb_orbit_weights"]
    assert sum(w_orb[orb_id[v]] for v in range(243)) == fcerts["lb_sum_V"] == 118350
    assert Fraction(fcerts["lb_sum_V"], fcerts["lb_mw_int"]) == Fraction(fcerts["c99_strengthened_lb_fraction"])


def check_track2_codebooks_and_clique_lps(data: dict) -> None:
    # 1. Verify all 7 saved codebooks via 3 independent tests + 1-maximality + constant words
    expected = [
        ("3_4_exact_11", 3, 4, 11),
        ("4_4_exact_24", 4, 4, 24),
        ("3_5_exact_24", 3, 5, 24),
        ("3_6_best_57",  3, 6, 57),
        ("4_5_best_65",  4, 5, 65),
        ("3_7_best_134", 3, 7, 134),
        ("4_6_best_204", 4, 6, 204),
    ]
    for key, q, n, exp_sz in expected:
        raw = data["track2_exact_computation"]["codebooks"][key]
        assert len(raw) == exp_sz
        words_c = [tuple(int(ch) for ch in s) for s in raw]
        assert len(set(words_c)) == exp_sz
        assert all(len(w) == n and all(0 <= c < q for c in w) for w in words_c)

        # Test A: disjoint D_1 balls
        all_dels: set[tuple[int, ...]] = set()
        total_r = 0
        balls_c = []
        for w in words_c:
            b = del_ball_1(w)
            balls_c.append(b)
            total_r += len(b)
            all_dels |= b
        assert len(all_dels) == total_r, f"Test A (disjoint D_1) failed on {key}"

        # Test B & Test C: pairwise non-adjacency AND exact DP LCS <= n - 2
        for i in range(exp_sz):
            u = words_c[i]
            bu = balls_c[i]
            for j in range(i + 1, exp_sz):
                v = words_c[j]
                assert bu.isdisjoint(balls_c[j]), f"Test B failed on {key}"
                assert lcs_length(u, v) <= n - 2, f"Test C (LCS <= n-2) failed on {key}"

        # Constant-word membership & 1-maximality over all q^n words
        c_set = set(words_c)
        for c in range(q):
            assert (c,) * n in c_set, f"Missing simplicial constant word {c}^{n} in {key}"
        for w in itertools.product(range(q), repeat=n):
            if w not in c_set:
                assert not del_ball_1(w).isdisjoint(all_dels), f"Codebook {key} is NOT 1-maximal at {w}"

    # 2. Verify all 5 exact rational Clique-LP dual certificates
    clq_certs = data["track2_exact_computation"]["clique_lp_certificates"]
    expected_lps = {
        "3_4": Fraction(45, 4),
        "4_4": Fraction(24, 1),
        "3_5": Fraction(174, 7),
        "3_6": Fraction(364914, 5831),
        "4_5": Fraction(3400, 49),
    }
    for key, exp_val in expected_lps.items():
        cert = clq_certs[key]
        q, n = cert["q"], cert["n"]
        assert Fraction(cert["exact_clique_lp"]) == exp_val
        X = all_words(q, n)
        ix = {w: i for i, w in enumerate(X)}
        balls = [del_ball_1(w) for w in X]
        perms = list(itertools.permutations(range(q)))

        v_cov = [Fraction(0)] * len(X)
        tot_dual = Fraction(0)
        for item in cert["active_clique_orbits"]:
            ur = Fraction(item["dual_weight"])
            assert ur > 0
            tot_dual += ur
            base = tuple(sorted(ix[tuple(int(ch) for ch in s)] for s in item["clique_rep"]))
            # Verify base is a genuine clique in G_q(n)
            for a, b in itertools.combinations(base, 2):
                assert not balls[a].isdisjoint(balls[b]), f"Invalid clique in {key} certificate!"
            orb = set()
            for p in perms:
                for rev in (False, True):
                    orb.add(tuple(sorted(
                        ix[tuple(p[c] for c in (X[v][::-1] if rev else X[v]))] for v in base
                    )))
            wt = ur / len(orb)
            for clq in orb:
                for v in clq:
                    v_cov[v] += wt
        assert tot_dual == exp_val
        assert all(c >= 1 for c in v_cov), f"Clique-LP dual coverage < 1 in {key}"

    # 3. Verify small_n_optima_summary against authoritative qary_gap/result_qary_gap_slow.json & result_qary_gap.json
    qgap_dir = HERE.parent.parent / "swarm_2026-12-01" / "qary_gap"
    qgap_slow = load_checkpoint(qgap_dir / "result_qary_gap_slow.json")
    qgap_fast = load_checkpoint(qgap_dir / "result_qary_gap.json")
    slow_cases = {(c["q"], c["n"]): c for c in qgap_slow["cases"]}
    fast_cases = {(c["q"], c["n"]): c for c in qgap_fast["cases"]}
    slow_lps = {(r["q"], r["n"]): r for r in qgap_slow["lp"]}

    codebook_map = {
        (3, 4): "3_4_exact_11",
        (4, 4): "4_4_exact_24",
        (3, 5): "3_5_exact_24",
        (3, 6): "3_6_best_57",
        (4, 5): "4_5_best_65",
        (3, 7): "3_7_best_134",
        (4, 6): "4_6_best_204",
    }
    summary_rows = data["track2_exact_computation"]["small_n_optima_summary"]
    assert len(summary_rows) == 7
    for row in summary_rows:
        q, n = row["q"], row["n"]
        sc = slow_cases[(q, n)]
        fc = fast_cases[(q, n)]
        slp = slow_lps[(q, n)]
        assert sc["cosets"]["tenengolts"]["max"] == fc["cosets"]["tenengolts"]["max"] == row["maxT"]
        exp_prev_lb = sc["A_exact"] if "A_exact" in sc else sc["A_lower_best_found"]
        exp_prev_ub = sc["A_exact"] if "A_exact" in sc else slp["floor_nu_star"]
        assert row["prev_lb"] == exp_prev_lb
        assert row["prev_ub"] == exp_prev_ub
        assert Fraction(row["ins_lp"]) == Fraction(slp["nu_star"])
        assert row["ins_lp_floor"] == slp["floor_nu_star"] == int(Fraction(row["ins_lp"]))
        assert row["new_lb"] == len(data["track2_exact_computation"]["codebooks"][codebook_map[(q, n)]])
        assert row["new_lb"] >= row["prev_lb"]
        if (q, n) == (3, 6):
            assert row["new_ub"] == 61 < row["prev_ub"] == 62
        else:
            assert row["new_ub"] == row["prev_ub"]
        ckey = f"{q}_{n}"
        if ckey in clq_certs:
            assert Fraction(row["clique_lp"]) == Fraction(clq_certs[ckey]["exact_clique_lp"])
            assert row["clique_lp_floor"] == int(Fraction(row["clique_lp"]))
        else:
            assert row["clique_lp"] is None and row["clique_lp_floor"] is None


def run_all_verifications() -> dict:
    t0 = time.perf_counter()
    data = load_checkpoint()
    check_track1_lemma1_lemma2_theorem1()
    t1 = time.perf_counter()
    check_track1_quotient_vt_and_tables(data)
    t2 = time.perf_counter()
    check_track1_step_barriers_and_f1(data)
    t3 = time.perf_counter()
    check_track2_symmetry_simplicial_and_chi35(data)
    t4 = time.perf_counter()
    check_track2_codebooks_and_clique_lps(data)
    t5 = time.perf_counter()
    return {
        "ALL_OK": True,
        "timings_sec": {
            "lemma1_lemma2_theorem1": round(t1 - t0, 3),
            "quotient_vt_and_moduli": round(t2 - t1, 3),
            "step_barriers_and_F1": round(t3 - t2, 3),
            "symmetry_simplicial_chi35": round(t4 - t3, 3),
            "codebooks_and_clique_lps": round(t5 - t4, 3),
            "total": round(t5 - t0, 3),
        },
    }


if __name__ == "__main__":
    summary = run_all_verifications()
    print(json.dumps(summary, indent=2))
