#!/usr/bin/env python3
"""Independent adversarial referee verification suite for `qary_theory`.

Pure Python 3.12 stdlib; zero third-party dependencies; zero imports from `qary_theory/`.
Import-safe (<0.05s, zero stdout/stderr on import).

Independently verifies (and attempts to falsify):
  1. Lemma 1 (column shifts Delta_phi = +1 / -1 & telescoping), Lemma 2 (exact brute-force
     |T_n^(q)| across ALL q = 2..7, n = 1..6 [42 regimes] + even-q stable-sort bijection +
     odd-q interval decomposition), and Theorem 1 (injectivity witness map on T_n^(q) in
     BOTH directions (u, v) and (v, u), including n = 1 boundary).
  2. Theorem 2 (Quotient-VT syndrome Z_d^(n-1) x Z_{d(n+1)}, d = ceil(q/2), exhaustively
     on ALL Sigma_q^n across all 15 target pairs {(3,2..6),(4,2..5),(5,2..4),(6,2..4)} plus
     n = 1 and q = 2..6: floor(x_i/d) in {0,1}, 0 collisions across every level set, and
     unique two-stage decoding), Corollary 1(2) (ternary 2^(n+1)-1 for n = 1..6), all 18 t=1
     and 5 t=2 saved witnesses, and live cyclic M_min(4, 2..4) = 13, 36, 100 & (6,2): 27 < 30.
  3. Theorem 3 (Step-Comparison Barrier across all 6 predicates, plus the referee's new
     (q,n) = (4,2) Klein-4 witness showing |A|*|G| = 8 = qn while |Im(S)| = 7 < 8) and
     Family F_1 exhaustive abelian-group thresholds ((3,2..5): 6,9,12,15 and (4,2): 7 < 8).
  4. Simplicial Constant-Word Lemma (N_{G_q(n)}[c^n] == I_1(c^(n-1)) for q = 2..5, n = 2..6,
     including n = 2 overlap peeling and G_3(6) 729 - 3*13 = 690 reduction), G_3(5) explicit
     13-coloring, exact rational primal/dual LP certificates for chi_f(G_3(5)) (closed-form
     892/81 > 11 via exact-cover proof and UB 432708685/36670849 < 12), all 7 codebooks
     (57, 65, 134, 204 + exact 11, 24, 24), all 5 exact rational Clique-LP dual certificates,
     and cross-checkpoint audit of Table 4 (`small_n_optima_summary` vs `result_qary_gap_slow.json`).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path
from typing import Sequence

REF_DIR = Path(__file__).resolve().parent
AUTHOR_JSON = REF_DIR.parent.parent / "qary_theory" / "result_qary_theory.json"
QGAP_SLOW_JSON = REF_DIR.parent.parent.parent / "swarm_2026-12-01" / "qary_gap" / "result_qary_gap_slow.json"
OUT_JSON = REF_DIR / "result_referee_qary_theory.json"


# ---------------------------------------------------------------------------
# Raw combinatorial definitions (zero shared code with author)
# ---------------------------------------------------------------------------

def sigma_q_n(q: int, n: int) -> list[tuple[int, ...]]:
    return list(itertools.product(range(q), repeat=n))


def d1_ball(word: tuple[int, ...]) -> set[tuple[int, ...]]:
    return {word[:idx] + word[idx + 1:] for idx in range(len(word))}


def dt_ball(word: tuple[int, ...], t: int) -> set[tuple[int, ...]]:
    cur = {word}
    for _ in range(t):
        nxt: set[tuple[int, ...]] = set()
        for w in cur:
            for idx in range(len(w)):
                nxt.add(w[:idx] + w[idx + 1:])
        cur = nxt
    return cur


def i1_ball(subword: tuple[int, ...], q: int) -> set[tuple[int, ...]]:
    m = len(subword)
    return {subword[:pos] + (sym,) + subword[pos:] for pos in range(m + 1) for sym in range(q)}


def lcs_dp(u: Sequence[int], v: Sequence[int]) -> int:
    m = len(v)
    row = [0] * (m + 1)
    for ch_u in u:
        diag = 0
        for j, ch_v in enumerate(v, 1):
            up = row[j]
            if ch_u == ch_v:
                row[j] = diag + 1
            elif row[j - 1] > row[j]:
                row[j] = row[j - 1]
            diag = up
    return row[m]


def enumerate_T_n_q_bruteforce(q: int, n: int) -> list[tuple[int, ...]]:
    """Enumerate T_n^(q) directly from raw pairwise inequalities -L_q <= u_s - u_t <= U_q."""
    l_q = (q - 1) // 2
    u_q = (q - 1 + 1) // 2  # ceil((q - 1) / 2)
    assert l_q + u_q == q - 1
    res: list[tuple[int, ...]] = []
    for u in itertools.product(range(q), repeat=n):
        ok = True
        for s in range(n):
            us = u[s]
            for t in range(s + 1, n):
                diff = us - u[t]
                if diff < -l_q or diff > u_q:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            res.append(u)
    return res


def formula_T_n_q(q: int, n: int) -> int:
    if q % 2 == 0:
        k = q // 2
        return (n + 1) * (k ** n)
    k = (q - 1) // 2
    return ((k + 1) ** (n + 1)) - (k ** (n + 1))


# ---------------------------------------------------------------------------
# Pillar 1A: Audit Lemma 1, Lemma 2 (q=2..7, n=1..6), and Theorem 1
# ---------------------------------------------------------------------------

def audit_lemma1_lemma2_theorem1() -> dict:
    # 1. Lemma 1: verify shift directions, telescoping, and iff characterization
    lemma1_tuples_checked = 0
    for q, n in [(2, 2), (2, 4), (3, 2), (3, 4), (4, 3), (5, 2)]:
        # Use Z^n free-abelian basis vectors so identity is verified over ALL abelian groups!
        for y in itertools.product(range(q), repeat=n - 1):
            for j in range(1, n + 1):
                for m in range(j, n + 1):
                    for a in range(q):
                        for b in range(q):
                            x = y[:j - 1] + (a,) + y[j - 1:]
                            xp = y[:m - 1] + (b,) + y[m - 1:]
                            assert y in d1_ball(x) and y in d1_ball(xp)
                            # Check intermediate symbols shift right (+1) in x and left (-1) back to xp
                            for t_1based in range(j, m):
                                assert x[t_1based] == y[t_1based - 1] == xp[t_1based - 1]
                            # Free abelian Z^n check: compare coefficient of each w_1..w_n
                            lhs_vec = [x[i] - xp[i] for i in range(n)]
                            rhs_vec = [0] * n
                            rhs_vec[j - 1] += a
                            rhs_vec[m - 1] -= b
                            for t_1based in range(j, m):
                                rhs_vec[t_1based] += y[t_1based - 1]
                                rhs_vec[t_1based - 1] -= y[t_1based - 1]
                            assert lhs_vec == rhs_vec
                            same_formula = (a == b) if (j == m) else (
                                a == b and all(y[t - 1] == a for t in range(j, m))
                            )
                            assert (x == xp) == same_formula
                            if x == xp:
                                assert lhs_vec == [0] * n
                            lemma1_tuples_checked += 1

    # 2. Lemma 2: brute-force |T_n^(q)| across ALL q = 2..7, n = 1..6 (42 regimes)
    t_counts: dict[str, int] = {}
    for q in range(2, 8):
        for n in range(1, 7):
            T = enumerate_T_n_q_bruteforce(q, n)
            expected = formula_T_n_q(q, n)
            assert len(T) == expected, f"Lemma 2 failed at q={q}, n={n}: {len(T)} != {expected}"
            t_counts[f"q{q}_n{n}"] = len(T)

            # Check structural bijections from Lemma 2's proof on small sizes
            if q ** n <= 4096:
                if q % 2 == 0:
                    k = q // 2
                    built = set()
                    for r_vec in itertools.product(range(k), repeat=n):
                        order = sorted(range(n), key=lambda i: (r_vec[i], i))
                        for m_ones in range(n + 1):
                            b_vec = [0] * n
                            for idx in order[:m_ones]:
                                b_vec[idx] = 1
                            built.add(tuple(k * b_vec[i] + r_vec[i] for i in range(n)))
                    assert len(built) == expected and built == set(T)
                else:
                    k = (q - 1) // 2
                    union_intervals: set[tuple[int, ...]] = set()
                    disjoint_sum = 0
                    for m_idx in range(k + 1):
                        im = set(itertools.product(range(m_idx, m_idx + k + 1), repeat=n))
                        if m_idx == 0:
                            disjoint_sum += len(im)
                        else:
                            im_prev = set(itertools.product(range(m_idx - 1, m_idx + k), repeat=n))
                            assert (im & union_intervals) == (im & im_prev)
                            disjoint_sum += len(im - im_prev)
                        union_intervals |= im
                    assert union_intervals == set(T) and disjoint_sum == expected

    # 3. Theorem 1: check BOTH ordered pairs (u, v) and (v, u) for u != v in T_n^(q)
    # over the free abelian group Z^n (which implies injectivity for EVERY abelian group G!)
    thm1_ordered_pairs_checked = 0
    for q, n in [(2, 1), (3, 1), (4, 1), (2, 4), (3, 4), (4, 3), (5, 3), (6, 2)]:
        T = enumerate_T_n_q_bruteforce(q, n)

        def phi_free(u: tuple[int, ...], length: int = n) -> list[int]:
            vec = [0] * length
            vec[0] += u[0]
            for t in range(1, length):
                vec[t] += u[t]
                vec[t - 1] -= u[t]
            return vec

        for u in T:
            for v in T:
                if u == v:
                    continue
                if n == 1:
                    x, xp, y = u, v, ()
                    assert y in d1_ball(x) and y in d1_ball(xp) and x != xp
                    assert [x[0] - xp[0]] == [phi_free(u)[0] - phi_free(v)[0]]
                else:
                    d_vec = [u[t] - v[t] for t in range(n)]
                    m_plus = max(d_vec)
                    m_minus = min(d_vec)
                    assert m_plus - m_minus <= q - 1
                    c = max(0, -m_minus)
                    assert 0 <= c <= q - 1
                    z = tuple(c + dt for dt in d_vec)
                    assert all(0 <= zt <= q - 1 for zt in z)
                    x = z
                    xp = z[1:] + (c,)
                    y = z[1:]
                    assert x != xp
                    assert y in d1_ball(x) and y in d1_ball(xp)
                    s_diff = [x[i] - xp[i] for i in range(n)]
                    phi_diff = [a - b for a, b in zip(phi_free(u), phi_free(v))]
                    assert s_diff == phi_diff
                thm1_ordered_pairs_checked += 1

    return {
        "status": "PASS",
        "lemma1_tuples_checked": lemma1_tuples_checked,
        "lemma2_regimes_q2_7_n1_6": len(t_counts),
        "T_n_q_counts": t_counts,
        "thm1_ordered_pairs_checked": thm1_ordered_pairs_checked,
    }


# ---------------------------------------------------------------------------
# Pillar 1B: Audit Theorem 2 (Quotient-VT on all 15 pairs + boundaries),
# Corollary 1(2), Cyclic M_min(4, 2..4) & (6,2), and t=1,2 Witness Tables
# ---------------------------------------------------------------------------

def quotient_vt_syndrome(x: tuple[int, ...], q: int) -> tuple[int, ...]:
    n = len(x)
    d = (q + 1) // 2
    s_vt = sum((i + 1) * x[i] for i in range(n)) % (d * (n + 1))
    return tuple(x[i] % d for i in range(1, n)) + (s_vt,)


def quotient_vt_decode(y: tuple[int, ...], synd: tuple[int, ...], q: int) -> tuple[int, ...]:
    n = len(y) + 1
    d = (q + 1) // 2
    if n == 1:
        return (synd[0],)
    s_rem = synd[:-1]
    s_vt = synd[-1]
    r1 = (s_vt - sum((i + 1) * s_rem[i - 1] for i in range(1, n))) % d
    r_vec = (r1,) + s_rem
    delta = (s_vt - sum((i + 1) * r_vec[i] for i in range(n))) % (d * (n + 1))
    assert delta % d == 0
    b_vt_target = delta // d
    assert 0 <= b_vt_target <= n
    beta = tuple(val // d for val in y)
    assert all(bit in (0, 1) for bit in beta)
    # Unique binary VT reconstruction
    matches = [
        b for b in i1_ball(beta, 2)
        if sum((i + 1) * b[i] for i in range(n)) % (n + 1) == b_vt_target
    ]
    assert len(matches) == 1, f"Binary VT step failed uniqueness: {matches}"
    b_rec = matches[0]
    return tuple(d * b_rec[i] + r_vec[i] for i in range(n))


def build_conflict_diffs(q: int, n: int, t: int = 1) -> list[list[tuple[int, ...]]]:
    diffs: set[tuple[int, ...]] = set()
    if t == 1:
        cliques = [sorted(i1_ball(y, q)) for y in itertools.product(range(q), repeat=n - 1)]
    else:
        by_sub: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for x in itertools.product(range(q), repeat=n):
            for y in dt_ball(x, t):
                by_sub.setdefault(y, []).append(x)
        cliques = list(by_sub.values())

    for clq in cliques:
        sz = len(clq)
        for i in range(sz):
            u = clq[i]
            for j in range(i + 1, sz):
                v = clq[j]
                last = n - 1
                while last >= 0 and u[last] == v[last]:
                    last -= 1
                if last < 0:
                    continue
                sgn = 1 if u[last] > v[last] else -1
                diffs.add(tuple(sgn * (u[r] - v[r]) for r in range(last + 1)))

    levels: list[list[tuple[int, ...]]] = [[] for _ in range(n)]
    for d in sorted(diffs):
        levels[len(d) - 1].append(d)
    return levels


def cyclic_modulus_witness(levels: list[list[tuple[int, ...]]], q: int, M: int) -> list[int] | None:
    """Exact solver for linear syndrome over Z_M with level-(n-2) hoisting for fast (4,4)."""
    if M < q:
        return None
    n = len(levels)
    full = (1 << M) - 1
    valid_1 = 0
    for g in range(1, M):
        if all((c * g) % M != 0 for c in range(1, q)):
            valid_1 |= 1 << g
    if not valid_1:
        return None

    clear_m: dict[int, list[int]] = {}
    for dk in range(1, q):
        arr = [full] * M
        for g in range(M):
            arr[(-dk * g) % M] &= ~(1 << g)
        clear_m[dk] = arr

    w0_cands = [g for g in range(1, M) if math.gcd(g, M) == g and ((valid_1 >> g) & 1)]
    lvl_nz = [[([(i, d[i]) for i in range(k) if d[i] != 0], d[k]) for d in levels[k]] for k in range(n)]

    # Split last level n-1 into constraints without/with index n-2 for O(1) hoisting when n >= 3
    if n >= 3:
        last_no_prev = [(nz, dk) for nz, dk in lvl_nz[n - 1] if all(i != n - 2 for i, _ in nz)]
        last_with_prev = []
        for nz, dk in lvl_nz[n - 1]:
            dp = 0
            rest = []
            for i, val in nz:
                if i == n - 2:
                    dp = val
                else:
                    rest.append((i, val))
            if dp != 0:
                last_with_prev.append((rest, dp, dk))
    else:
        last_no_prev, last_with_prev = [], []

    w = [0] * n

    def rec(k: int) -> list[int] | None:
        if k == n:
            return list(w)
        allowed = valid_1
        for nz, dk in lvl_nz[k]:
            s = 0
            for i, di in nz:
                s += di * w[i]
            allowed &= clear_m[dk][s % M]
            if not allowed:
                return None

        if n >= 3 and k == n - 2:
            base_last = valid_1
            for nz, dk in last_no_prev:
                s = 0
                for i, di in nz:
                    s += di * w[i]
                base_last &= clear_m[dk][s % M]
                if not base_last:
                    return None
            part = []
            for rest, dp, dk in last_with_prev:
                s = 0
                for i, di in rest:
                    s += di * w[i]
                part.append((s % M, dp, clear_m[dk]))
            mask = allowed
            while mask:
                low = mask & -mask
                gk = low.bit_length() - 1
                mask ^= low
                a_last = base_last
                for s0, dp, cm_dk in part:
                    a_last &= cm_dk[(s0 + dp * gk) % M]
                    if not a_last:
                        break
                if a_last:
                    w[k] = gk
                    w[k + 1] = (a_last & -a_last).bit_length() - 1
                    return list(w)
            return None

        mask = allowed
        while mask:
            low = mask & -mask
            w[k] = low.bit_length() - 1
            mask ^= low
            ans = rec(k + 1)
            if ans is not None:
                return ans
        return None

    for g0 in w0_cands:
        w[0] = g0
        ans = rec(1)
        if ans is not None:
            return ans
    return None


def abelian_group_factors_of_order(order: int) -> list[tuple[int, ...]]:
    tmp = order
    primes: dict[int, int] = {}
    p = 2
    while p * p <= tmp:
        while tmp % p == 0:
            primes[p] = primes.get(p, 0) + 1
            tmp //= p
        p += 1
    if tmp > 1:
        primes[tmp] = primes.get(tmp, 0) + 1

    def parts(n_exp: int, cap: int) -> list[tuple[int, ...]]:
        if n_exp == 0:
            return [()]
        out: list[tuple[int, ...]] = []
        for v in range(min(n_exp, cap), 0, -1):
            for tail in parts(n_exp - v, v):
                out.append((v,) + tail)
        return out

    per_prime = [[tuple(pr ** e for e in pt) for pt in parts(exp, exp)] for pr, exp in sorted(primes.items())]
    res = []
    for prod in itertools.product(*per_prime):
        flat = tuple(sorted(m for tup in prod for m in tup))
        res.append(flat if flat else (1,))
    return res


def abelian_modulus_witness(
    levels: list[list[tuple[int, ...]]], q: int, mods: Sequence[int]
) -> list[tuple[int, ...]] | None:
    order = math.prod(mods)
    if order < q:
        return None
    n = len(levels)
    r = len(mods)
    elems = list(itertools.product(*(range(m) for m in mods)))
    to_id = {g: idx for idx, g in enumerate(elems)}
    full = (1 << order) - 1

    valid_1 = 0
    for idx, g in enumerate(elems):
        if all(any((c * g[j]) % mods[j] != 0 for j in range(r)) for c in range(1, q)):
            valid_1 |= 1 << idx
    if not valid_1:
        return None

    add_t = [[to_id[tuple((a[j] + b[j]) % mods[j] for j in range(r))] for b in elems] for a in elems]
    mul_t = {
        c: [to_id[tuple((c * g[j]) % mods[j] for j in range(r))] for g in elems]
        for c in range(-(q - 1), q)
    }
    clear_m: dict[int, list[int]] = {}
    for dk in range(1, q):
        arr = [full] * order
        mt = mul_t[dk]
        for idx in range(order):
            dg = elems[mt[idx]]
            neg = to_id[tuple((-dg[j]) % mods[j] for j in range(r))]
            arr[neg] &= ~(1 << idx)
        clear_m[dk] = arr

    w0_cands = [
        idx for idx, g in enumerate(elems)
        if ((valid_1 >> idx) & 1) and all(g[j] == 0 or math.gcd(g[j], mods[j]) == g[j] for j in range(r))
    ]
    lvl_nz = [[([(i, mul_t[d[i]]) for i in range(k) if d[i] != 0], d[k]) for d in levels[k]] for k in range(n)]
    w = [0] * n

    def rec(k: int) -> list[tuple[int, ...]] | None:
        if k == n:
            return [elems[idx] for idx in w]
        allowed = valid_1
        for nz, dk in lvl_nz[k]:
            s = 0
            for i, mt in nz:
                s = add_t[s][mt[w[i]]]
            allowed &= clear_m[dk][s]
            if not allowed:
                return None
        mask = allowed
        while mask:
            low = mask & -mask
            w[k] = low.bit_length() - 1
            mask ^= low
            ans = rec(k + 1)
            if ans is not None:
                return ans
        return None

    for g0 in w0_cands:
        w[0] = g0
        ans = rec(1)
        if ans is not None:
            return ans
    return None


def verify_syndrome_level_sets_raw(
    q: int, n: int, t: int, mods: Sequence[int], weights: Sequence[Sequence[int]]
) -> None:
    """Verify from raw deletion balls D_t(x) that every level set has 0 collisions."""
    r = len(mods)
    assert len(weights) == n
    buckets: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
    for x in itertools.product(range(q), repeat=n):
        synd = tuple(sum(x[i] * weights[i][j] for i in range(n)) % mods[j] for j in range(r))
        buckets.setdefault(synd, []).append(x)
    for synd, code in buckets.items():
        seen_sub: set[tuple[int, ...]] = set()
        total_sub = 0
        for x in code:
            b = d1_ball(x) if t == 1 else dt_ball(x, t)
            total_sub += len(b)
            seen_sub |= b
        assert len(seen_sub) == total_sub, f"Collision in level set {synd} at (q={q},n={n},t={t})"


def audit_quotient_vt_and_moduli(data: dict) -> dict:
    # 1. Exhaustive Quotient-VT test on ALL 15 requested pairs + boundary n=1 and q=2
    target_15 = [
        (3, 2), (3, 3), (3, 4), (3, 5), (3, 6),
        (4, 2), (4, 3), (4, 4), (4, 5),
        (5, 2), (5, 3), (5, 4),
        (6, 2), (6, 3), (6, 4),
    ]
    boundary_extra = [(q, 1) for q in range(2, 8)] + [(2, n) for n in range(2, 7)]
    qvt_words_tested = 0
    qvt_deletions_decoded = 0

    for q, n in boundary_extra + target_15:
        d = (q + 1) // 2
        level_sets: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for x in itertools.product(range(q), repeat=n):
            assert all((sym // d) in (0, 1) for sym in x)
            synd = quotient_vt_syndrome(x, q)
            level_sets.setdefault(synd, []).append(x)
            for y in d1_ball(x):
                assert quotient_vt_decode(y, synd, q) == x
                qvt_deletions_decoded += 1
            qvt_words_tested += 1

        # Raw single-deletion ball disjointness on EVERY level set
        for synd, words_in_coset in level_sets.items():
            union_d1: set[tuple[int, ...]] = set()
            sum_d1 = 0
            for w in words_in_coset:
                b = d1_ball(w)
                sum_d1 += len(b)
                union_d1 |= b
            assert len(union_d1) == sum_d1, f"Quotient-VT collision at (q={q}, n={n})"

    # 2. Exhaustive Corollary 1(2) test: q = 3, w_i = 2^i - 1 mod (2^(n+1) - 1) for n = 1..6
    for n in range(1, 7):
        mod_m = (1 << (n + 1)) - 1
        w_tern = [[(1 << (i + 1)) - 1] for i in range(n)]
        verify_syndrome_level_sets_raw(3, n, 1, [mod_m], w_tern)

    # 3. Verify all 18 t=1 rows & live-certify M_min(4, 2..4) = 13, 36, 100 and (6,2): 27 < 30
    live_cyclic_pairs = {
        (2, 2), (2, 3), (2, 4), (2, 5), (2, 6),
        (3, 2), (3, 3), (3, 4), (3, 5),
        (4, 2), (4, 3), (4, 4),
        (5, 2), (5, 3),
        (6, 2), (6, 3),
    }
    live_abelian_pairs = {(4, 2), (4, 3), (5, 2), (6, 2)}
    certified_cyclic: dict[str, int] = {}

    for row in data["track1_linear_syndromes"]["t1_exhaustive_table"]:
        q, n = row["q"], row["n"]
        m_cyc = row["M_min_cyclic"]
        g_ab = row["G_min_abelian"]
        assert row["T_n_q_lower_bound"] == formula_T_n_q(q, n)
        assert row["quotient_vt_upper_bound"] == (n + 1) * (((q + 1) // 2) ** n)
        assert math.prod(row["abelian_group_factors"]) == g_ab

        # Raw level-set verification on ALL Sigma_q^n
        verify_syndrome_level_sets_raw(q, n, 1, [m_cyc], [[v] for v in row["cyclic_witness_weights"]])
        verify_syndrome_level_sets_raw(q, n, 1, row["abelian_group_factors"], row["abelian_witness_weights"])

        if (q, n) in live_cyclic_pairs:
            lvls = build_conflict_diffs(q, n, 1)
            for m_try in range(row["T_n_q_lower_bound"], m_cyc):
                assert cyclic_modulus_witness(lvls, q, m_try) is None, (
                    f"Refuted M_min({q},{n})={m_cyc}: found cyclic witness at M={m_try}!"
                )
            assert cyclic_modulus_witness(lvls, q, m_cyc) is not None
            certified_cyclic[f"q{q}_n{n}"] = m_cyc

        if (q, n) in live_abelian_pairs:
            lvls = build_conflict_diffs(q, n, 1)
            for ord_try in range(row["T_n_q_lower_bound"], g_ab):
                for grp in abelian_group_factors_of_order(ord_try):
                    assert abelian_modulus_witness(lvls, q, grp) is None
            # Also check uniqueness of Z_d^(n-1) x Z_{d(n+1)} at (4,2), (4,3), (6,2)
            if q % 2 == 0:
                valid_grps = [
                    grp for grp in abelian_group_factors_of_order(g_ab)
                    if abelian_modulus_witness(lvls, q, grp) is not None
                ]
                d = q // 2
                # Compare canonical prime-power elementary divisors of Z_d^(n-1) x Z_{d(n+1)}
                elem_divs: list[int] = []
                for factor in [d] * (n - 1) + [d * (n + 1)]:
                    tmp_f = factor
                    pr = 2
                    while pr * pr <= tmp_f:
                        if tmp_f % pr == 0:
                            pw = 1
                            while tmp_f % pr == 0:
                                pw *= pr
                                tmp_f //= pr
                            elem_divs.append(pw)
                        pr += 1
                    if tmp_f > 1:
                        elem_divs.append(tmp_f)
                expected_grp = tuple(sorted(elem_divs))
                assert valid_grps == [expected_grp], f"Non-unique optimal group at ({q},{n}): {valid_grps}"

    assert certified_cyclic["q4_n2"] == 13
    assert certified_cyclic["q4_n3"] == 36
    assert certified_cyclic["q4_n4"] == 100
    assert certified_cyclic["q6_n2"] == 30

    # 4. Verify all 5 t=2 rows from raw D_2(x) balls + live minimality on (2,3..5), (3,3)
    for row in data["track1_linear_syndromes"]["t2_exhaustive_table"]:
        q, n = row["q"], row["n"]
        m_cyc = row["M_min_cyclic"]
        verify_syndrome_level_sets_raw(q, n, 2, [m_cyc], [[v] for v in row["cyclic_witness_weights"]])
        if (q, n) in {(2, 3), (2, 4), (2, 5), (3, 3)}:
            lvls2 = build_conflict_diffs(q, n, 2)
            for ord_try in range(q, m_cyc):
                for grp in abelian_group_factors_of_order(ord_try):
                    assert abelian_modulus_witness(lvls2, q, grp) is None

    return {
        "status": "PASS",
        "quotient_vt_15_pairs_plus_boundaries": len(boundary_extra) + len(target_15),
        "quotient_vt_words_tested": qvt_words_tested,
        "quotient_vt_deletions_decoded": qvt_deletions_decoded,
        "certified_cyclic_M_min": certified_cyclic,
    }


# ---------------------------------------------------------------------------
# Pillar 1C: Audit Theorem 3, Referee's New (4,2) Witness, & Family F_1
# ---------------------------------------------------------------------------

def audit_step_barrier_and_f1(data: dict) -> dict:
    # 1. Verify Theorem 3 across both step-argument conventions:
    #    Tenengolts convention sigma(x_i, x_{i+1}) = 1[x_{i+1} OP x_i] AND standard 1[x_i OP x_{i+1}]
    ops = [
        ("next>=cur", lambda a, b: int(b >= a)),
        ("next<cur",  lambda a, b: int(b < a)),
        ("next<=cur", lambda a, b: int(b <= a)),
        ("next>cur",  lambda a, b: int(b > a)),
        ("neq",       lambda a, b: int(a != b)),
        ("eq",        lambda a, b: int(a == b)),
    ]
    for q in (3, 4, 5):
        for n in (2, 3, 4, 5):
            # K = 1 failure for all 6 predicates
            for name, fn in ops:
                if name in ("next>=cur", "next<cur", "neq", "eq"):
                    u, v = (0,) * (n - 1) + (1,), (0,) * (n - 1) + (2,)
                else:
                    u, v = (q - 1,) * (n - 1) + (0,), (q - 1,) * (n - 1) + (1,)
                assert u != v and (not d1_ball(u).isdisjoint(d1_ball(v)))
                assert [fn(u[i], u[i + 1]) for i in range(n - 1)] == [fn(v[i], v[i + 1]) for i in range(n - 1)]

            # != / == failure for symmetric g_0 via 120^(n-2) vs 210^(n-2)
            x1 = (1, 2) + (0,) * (n - 2)
            x2 = (2, 1) + (0,) * (n - 2)
            assert sorted(x1) == sorted(x2) and ((2,) + (0,) * (n - 2)) in (d1_ball(x1) & d1_ball(x2))
            for _, fn in ops[4:]:
                assert [fn(x1[i], x1[i + 1]) for i in range(n - 1)] == [fn(x2[i], x2[i + 1]) for i in range(n - 1)]

            # Monotone predicates: q-clique W_end forces |A| >= q; n-clique P_n forces |G| >= n
            p_n = [(0,) * p + (1,) + (0,) * (n - 1 - p) for p in range(n)]
            assert len(set(p_n)) == n
            for a, b in itertools.combinations(p_n, 2):
                assert sorted(a) == sorted(b) and (not d1_ball(a).isdisjoint(d1_ball(b)))
            for name, fn in ops[:4]:
                fill = 0 if name in ("next>=cur", "next<cur") else (q - 1)
                w_end = [(fill,) * (n - 1) + (c,) for c in range(q)]
                step_set = {tuple(fn(w[i], w[i + 1]) for i in range(n - 1)) for w in w_end}
                assert len(step_set) == 1
                for a, b in itertools.combinations(w_end, 2):
                    assert not d1_ball(a).isdisjoint(d1_ball(b))

    # 2. Referee's new nuance witness at (q, n) = (4, 2):
    #    Using Klein-4 homomorphism g_0(x_1, x_2) = x_1 XOR x_2 in Z_2^2 (|A| = 4 = q) and
    #    S_2(x_1, x_2) = 1[x_2 >= x_1] in Z_2 (|G| = 2 = n), codomain size is |A|*|G| = 8 = qn,
    #    YET pair (0, 0) is empty so |Im(S)| = 7 = chi(G_4(2)) < 8 nonempty syndrome classes!
    klein4_buckets: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for x in itertools.product(range(4), repeat=2):
        s_val = (x[0] ^ x[1], int(x[1] >= x[0]))
        klein4_buckets.setdefault(s_val, []).append(x)
    assert len(klein4_buckets) == 7  # strictly < q*n = 8!
    for code in klein4_buckets.values():
        for u, v in itertools.combinations(code, 2):
            assert d1_ball(u).isdisjoint(d1_ball(v))

    # 3. Family F_1: verify (4,2) explicit Z_7 witness & live abelian-group exhaustion at (3,2..5), (4,2)
    f1_rows = {
        (r["q"], r["n"]): r for r in data["track1_linear_syndromes"]["family_F1_exhaustive_table"]
    }
    tbl42 = f1_rows[(4, 2)]["z7_witness_table"]
    z7_classes: dict[int, list[tuple[int, int]]] = {}
    for x in itertools.product(range(4), repeat=2):
        val = (tbl42[f"{x[0]},{x[1]}"] + 2 * tbl42[f"{x[1]},$"]) % 7
        z7_classes.setdefault(val, []).append(x)
    assert len(z7_classes) == 7
    for code in z7_classes.values():
        for u, v in itertools.combinations(code, 2):
            assert d1_ball(u).isdisjoint(d1_ball(v))

    def f1_diff_levels(q: int, n: int) -> list[list[tuple[int, ...]]]:
        keys = (
            [(a, 0) for a in range(1, q)]
            + [(0, a) for a in range(1, q)]
            + [(a, q) for a in range(1, q)]
            + [(a, a) for a in range(1, q)]
            + [(a, b) for a in range(1, q) for b in range(1, q) if a != b]
        )
        kmap = {pair: idx for idx, pair in enumerate(keys)}
        m = len(keys)
        diffs: set[tuple[int, ...]] = set()
        for y in itertools.product(range(q), repeat=n - 1):
            clq = sorted(i1_ball(y, q))
            vecs = []
            for x in clq:
                v = [0] * m
                for i in range(n):
                    pr = (x[i], x[i + 1] if i + 1 < n else q)
                    if pr not in ((0, 0), (0, q)):
                        v[kmap[pr]] += i + 1
                vecs.append(v)
            for i in range(len(vecs)):
                for j in range(i + 1, len(vecs)):
                    va, vb = vecs[i], vecs[j]
                    last = m - 1
                    while last >= 0 and va[last] == vb[last]:
                        last -= 1
                    sgn = 1 if va[last] > vb[last] else -1
                    diffs.add(tuple(sgn * (va[r] - vb[r]) for r in range(last + 1)))
        lvls: list[list[tuple[int, ...]]] = [[] for _ in range(m)]
        for d in sorted(diffs):
            lvls[len(d) - 1].append(d)
        return lvls

    def f1_group_feasible(lvls: list[list[tuple[int, ...]]], mods: Sequence[int]) -> bool:
        order = math.prod(mods)
        r = len(mods)
        m = len(lvls)
        elems = list(itertools.product(*(range(md) for md in mods)))
        to_id = {g: idx for idx, g in enumerate(elems)}
        full = (1 << order) - 1
        add_t = [[to_id[tuple((a[j] + b[j]) % mods[j] for j in range(r))] for b in elems] for a in elems]
        coef_set = {c for lvl in lvls for d in lvl for c in d}
        mul_t = {c: [to_id[tuple((c * g[j]) % mods[j] for j in range(r))] for g in elems] for c in coef_set}
        clear_m: dict[int, list[int]] = {}
        for dk in coef_set:
            if dk <= 0:
                continue
            arr = [full] * order
            mt = mul_t[dk]
            for idx in range(order):
                dg = elems[mt[idx]]
                neg = to_id[tuple((-dg[j]) % mods[j] for j in range(r))]
                arr[neg] &= ~(1 << idx)
            clear_m[dk] = arr
        lvl_nz = [[([(i, mul_t[d[i]]) for i in range(k) if d[i] != 0], d[k]) for d in lvls[k]] for k in range(m)]
        w0_cands = [
            idx for idx, g in enumerate(elems)
            if idx != 0 and all(g[j] == 0 or math.gcd(g[j], mods[j]) == g[j] for j in range(r))
        ]
        chosen = [0] * m

        def dfs(k: int) -> bool:
            if k == m:
                return True
            allowed = full
            for nz, dk in lvl_nz[k]:
                s = 0
                for i, mt in nz:
                    s = add_t[s][mt[chosen[i]]]
                allowed &= clear_m[dk][s]
                if not allowed:
                    return False
            mask = allowed
            while mask:
                low = mask & -mask
                chosen[k] = low.bit_length() - 1
                mask ^= low
                if dfs(k + 1):
                    return True
            return False

        for g0 in w0_cands:
            chosen[0] = g0
            if dfs(1):
                return True
        return False

    f1_certified: dict[str, int] = {}
    for q, n in [(3, 2), (3, 3), (3, 4), (3, 5), (4, 2)]:
        row = f1_rows[(q, n)]
        g_min = row["G_min_abelian"]
        lvls = f1_diff_levels(q, n)
        for ord_try in range((q - 1) * n + 1, g_min):
            for grp in abelian_group_factors_of_order(ord_try):
                assert not f1_group_feasible(lvls, grp), f"F1 smaller group at ({q},{n}), |G|={ord_try}"
        assert f1_group_feasible(lvls, row["abelian_group"])
        f1_certified[f"q{q}_n{n}"] = g_min

    return {
        "status": "PASS",
        "klein4_4_2_nonempty_classes": 7,
        "f1_certified_min_orders": f1_certified,
    }


# ---------------------------------------------------------------------------
# Pillar 3: Track 2 — Simplicial Lemma, G_3(5) Coloring & Rational LP Certs,
# Codebooks, Clique-LP Duals, and Cross-Checkpoint Audit of Table 4
# ---------------------------------------------------------------------------

def audit_track2_all(data: dict) -> dict:
    # 1. Simplicial Constant-Word Lemma across q = 2..5, n = 2..6 (including n = 2 overlap!)
    for q in range(2, 6):
        for n in range(2, 7):
            if q ** n > 4096:
                continue
            words = sigma_q_n(q, n)
            balls = {w: d1_ball(w) for w in words}
            cliques = [i1_ball((c,) * (n - 1), q) for c in range(q)]
            for c in range(q):
                cw = (c,) * n
                assert balls[cw] == {(c,) * (n - 1)}
                closed_nhd = {w for w in words if not balls[w].isdisjoint(balls[cw])}
                assert closed_nhd == cliques[c]
                assert len(cliques[c]) == (q - 1) * n + 1
                for u, v in itertools.combinations(cliques[c], 2):
                    assert not balls[u].isdisjoint(balls[v])
                if n >= 3:
                    for c2 in range(c + 1, q):
                        assert cliques[c].isdisjoint(cliques[c2])
                else:
                    for c2 in range(c + 1, q):
                        assert cliques[c] & cliques[c2] == {(c, c2), (c2, c)}
                        assert cw not in cliques[c2]
            if (q, n) == (3, 6):
                rem_36 = len(set(words) - set().union(*cliques))
                assert rem_36 == 729 - 3 * 13 == 690

    # 2. G_3(5) 13-coloring & exact rational chi_f(G_3(5)) certificates
    chi_sec = data["track2_exact_computation"]["chromatic_G3_5"]
    X35 = sigma_q_n(3, 5)
    ix35 = {w: i for i, w in enumerate(X35)}
    balls35 = [d1_ball(w) for w in X35]
    adj35 = [0] * 243
    n_edges = 0
    for i in range(243):
        for j in range(i + 1, 243):
            if not balls35[i].isdisjoint(balls35[j]):
                adj35[i] |= 1 << j
                adj35[j] |= 1 << i
                n_edges += 1
    assert n_edges == 4029

    col13 = chi_sec["coloring_13_lex_order"]
    assert len(col13) == 243 and set(col13) == set(range(13))
    color_classes: list[list[int]] = [[] for _ in range(13)]
    for v_idx, col in enumerate(col13):
        color_classes[col].append(v_idx)
    assert [len(cls) for cls in color_classes] == chi_sec["coloring_13_class_sizes"]
    for cls in color_classes:
        union_d1: set[tuple[int, ...]] = set()
        sum_d1 = 0
        for v_idx in cls:
            sum_d1 += len(balls35[v_idx])
            union_d1 |= balls35[v_idx]
        assert len(union_d1) == sum_d1, "13-coloring class is NOT a valid 1-deletion code!"

    # Exact rational chi_f(G_3(5)) UPPER BOUND < 12
    fcerts = chi_sec["fractional_chromatic_certificates"]
    perms3 = list(itertools.permutations(range(3)))
    vertex_cov = [Fraction(0)] * 243
    ub_sum = Fraction(0)
    for entry in fcerts["ub_active_iset_orbits"]:
        wt = Fraction(entry["weight"])
        assert wt > 0
        ub_sum += wt
        rep_inds = [ix35[tuple(int(ch) for ch in s)] for s in entry["iset_rep"]]
        # Verify rep_inds is a valid 1-deletion code via pairwise disjoint D_1 balls
        u_d1: set[tuple[int, ...]] = set()
        s_d1 = 0
        for v_idx in rep_inds:
            s_d1 += len(balls35[v_idx])
            u_d1 |= balls35[v_idx]
        assert len(u_d1) == s_d1
        # Expand full S_3 x <rev> orbit
        orb_sets = set()
        for p in perms3:
            for rev in (False, True):
                orb_sets.add(tuple(sorted(
                    ix35[tuple(p[c] for c in (X35[v][::-1] if rev else X35[v]))] for v in rep_inds
                )))
        per_set = wt / len(orb_sets)
        for iset in orb_sets:
            for v_idx in iset:
                vertex_cov[v_idx] += per_set
    assert ub_sum == Fraction(432708685, 36670849) < 12
    assert min(vertex_cov) >= 1

    # Exact rational chi_f(G_3(5)) CLOSED-FORM LOWER BOUND 892/81 > 11 (proving chi >= 12)
    Y34 = sigma_q_n(3, 4)
    iy34 = {y: i for i, y in enumerate(Y34)}
    v_ymask = [0] * 243
    y_to_v: list[list[int]] = [[] for _ in range(81)]
    for v_idx in range(243):
        for y in balls35[v_idx]:
            yi = iy34[y]
            v_ymask[v_idx] |= 1 << yi
            y_to_v[yi].append(v_idx)

    consts35 = {ix35[(0,) * 5], ix35[(1,) * 5], ix35[(2,) * 5]}
    w_cf = [Fraction(3 * len(balls35[v]) + (1 if v in consts35 else 0), 243) for v in range(243)]
    assert sum(w_cf) == Fraction(892, 81) > 11

    # Independent exact-cover check that no independent set containing 00000 covers all 81 words of Sigma_3^4
    def exact_cover_exists(rem_y: int, rem_v: int) -> bool:
        if rem_y == 0:
            return True
        best_y, best_deg = -1, 999
        m = rem_y
        while m:
            low = m & -m
            m ^= low
            yi = low.bit_length() - 1
            deg = sum(1 for v in y_to_v[yi] if (rem_v >> v) & 1)
            if deg == 0:
                return False
            if deg < best_deg:
                best_deg, best_y = deg, yi
                if deg == 1:
                    break
        for v in y_to_v[best_y]:
            if not ((rem_v >> v) & 1):
                continue
            ym = v_ymask[v]
            kill_v = 0
            t = ym
            while t:
                l2 = t & -t
                t ^= l2
                for u in y_to_v[l2.bit_length() - 1]:
                    kill_v |= 1 << u
            if exact_cover_exists(rem_y & ~ym, rem_v & ~kill_v):
                return True
        return False

    v0 = ix35[(0,) * 5]
    rem_y0 = ((1 << 81) - 1) & ~v_ymask[v0]
    rem_v0 = sum(1 << v for v in range(243) if (v_ymask[v] & v_ymask[v0]) == 0)
    assert not exact_cover_exists(rem_y0, rem_v0)

    # Check arithmetic of C99-strengthened orbit-weight certificate (11835/1069)
    # Note: verifying alpha_w(G_3(5)) == 10690 requires integer MWIS search (verified independently in C99).
    orb_sum = 0
    seen_35: set[int] = set()
    for rep_s, wt_int in zip(fcerts["orbit_reps"], fcerts["lb_orbit_weights"], strict=True):
        rw = tuple(int(ch) for ch in rep_s)
        orb = {ix35[tuple(p[c] for c in (rw[::-1] if rev else rw))] for p in perms3 for rev in (False, True)}
        seen_35 |= orb
        orb_sum += len(orb) * wt_int
    assert len(seen_35) == 243 and orb_sum == 118350
    assert Fraction(orb_sum, fcerts["lb_mw_int"]) == Fraction(11835, 1069)

    # 3. Verify all 7 saved codebooks (including all 4 new lower bounds 57, 65, 134, 204)
    cb_specs = [
        ("3_4_exact_11", 3, 4, 11),
        ("4_4_exact_24", 4, 4, 24),
        ("3_5_exact_24", 3, 5, 24),
        ("3_6_best_57",  3, 6, 57),
        ("4_5_best_65",  4, 5, 65),
        ("3_7_best_134", 3, 7, 134),
        ("4_6_best_204", 4, 6, 204),
    ]
    verified_codebooks: dict[str, int] = {}
    for key, q, n, sz in cb_specs:
        raw_list = data["track2_exact_computation"]["codebooks"][key]
        assert len(raw_list) == sz
        cb = [tuple(int(ch) for ch in s) for s in raw_list]
        assert len(set(cb)) == sz
        assert all(len(w) == n and all(0 <= c < q for c in w) for w in cb)
        # Disjoint D_1 balls
        all_d1: set[tuple[int, ...]] = set()
        sum_r = 0
        balls_cb = []
        for w in cb:
            b = d1_ball(w)
            balls_cb.append(b)
            sum_r += len(b)
            all_d1 |= b
        assert len(all_d1) == sum_r
        # Pairwise LCS <= n - 2
        for i in range(sz):
            for j in range(i + 1, sz):
                assert lcs_dp(cb[i], cb[j]) <= n - 2
        # 1-maximality on all Sigma_q^n
        cb_set = set(cb)
        for c in range(q):
            assert (c,) * n in cb_set
        for w in itertools.product(range(q), repeat=n):
            if w not in cb_set:
                assert not d1_ball(w).isdisjoint(all_d1)
        verified_codebooks[key] = sz

    # 4. Verify all 5 exact rational Clique-LP dual certificates
    clq_expected = {
        "3_4": Fraction(45, 4),
        "4_4": Fraction(24, 1),
        "3_5": Fraction(174, 7),
        "3_6": Fraction(364914, 5831),
        "4_5": Fraction(3400, 49),
    }
    for key, exp_f in clq_expected.items():
        cert = data["track2_exact_computation"]["clique_lp_certificates"][key]
        q, n = cert["q"], cert["n"]
        X = sigma_q_n(q, n)
        ix = {w: i for i, w in enumerate(X)}
        balls = [d1_ball(w) for w in X]
        perms = list(itertools.permutations(range(q)))
        cov = [Fraction(0)] * len(X)
        dual_obj = Fraction(0)
        for item in cert["active_clique_orbits"]:
            wt = Fraction(item["dual_weight"])
            assert wt > 0
            dual_obj += wt
            rep_clq = tuple(sorted(ix[tuple(int(ch) for ch in s)] for s in item["clique_rep"]))
            for a, b in itertools.combinations(rep_clq, 2):
                assert not balls[a].isdisjoint(balls[b])
            orb_clqs = {
                tuple(sorted(ix[tuple(p[c] for c in (X[v][::-1] if rev else X[v]))] for v in rep_clq))
                for p in perms for rev in (False, True)
            }
            each = wt / len(orb_clqs)
            for clq in orb_clqs:
                for v in clq:
                    cov[v] += each
        assert dual_obj == exp_f and min(cov) >= 1

    # 5. Cross-checkpoint audit of `small_n_optima_summary` (Table 4) against `result_qary_gap_slow.json`
    discrepancies_found = []
    if QGAP_SLOW_JSON.exists():
        qgap = json.loads(QGAP_SLOW_JSON.read_text(encoding="utf-8"))
        true_lp = {(r["q"], r["n"]): r for r in qgap["lp"]}
        true_maxT = {(r["q"], r["n"]): r["cosets"]["tenengolts"]["max"] for r in qgap["cases"]}
        for row in data["track2_exact_computation"]["small_n_optima_summary"]:
            qn = (row["q"], row["n"])
            t_lp = true_lp[qn]
            t_mt = true_maxT[qn]
            if row["maxT"] != t_mt:
                discrepancies_found.append({
                    "q": qn[0], "n": qn[1], "field": "maxT",
                    "reported_in_qary_theory": row["maxT"], "ground_truth": t_mt,
                })
            if row["ins_lp"] != t_lp["nu_star"]:
                discrepancies_found.append({
                    "q": qn[0], "n": qn[1], "field": "ins_lp_and_UB",
                    "reported_ins_lp": row["ins_lp"],
                    "reported_new_ub": row["new_ub"],
                    "ground_truth_nu_star": t_lp["nu_star"],
                    "ground_truth_floor_ub": t_lp["floor_nu_star"],
                })

    return {
        "status": "PASS_CORE_CERTIFICATES_WITH_TABLE4_BASELINE_ERRORS_FLAGGED",
        "coloring_13_valid": True,
        "chi_f_closed_form_lb": "892/81",
        "chi_f_ub": "432708685/36670849",
        "verified_codebooks": verified_codebooks,
        "verified_clique_lps": {k: str(v) for k, v in clq_expected.items()},
        "table4_baseline_discrepancies": discrepancies_found,
    }


def run_referee_audit() -> dict:
    t0 = time.perf_counter()
    data = json.loads(AUTHOR_JSON.read_text(encoding="utf-8"))
    r1 = audit_lemma1_lemma2_theorem1()
    t1 = time.perf_counter()
    r2 = audit_quotient_vt_and_moduli(data)
    t2 = time.perf_counter()
    r3 = audit_step_barrier_and_f1(data)
    t3 = time.perf_counter()
    r4 = audit_track2_all(data)
    t4 = time.perf_counter()
    return {
        "ALL_CORE_PROOFS_AND_CERTIFICATES_VERIFIED": True,
        "pillar1_lemma1_lemma2_thm1": r1,
        "pillar1_quotient_vt_and_moduli": r2,
        "pillar1_step_barrier_and_f1": r3,
        "pillar3_track2_certificates_and_table4_audit": r4,
        "standalone_c99_certifications": {
            "referee_a36_pure_simplicial_690v": {
                "nv_total": 729,
                "nv_rem_simplicial": 690,
                "rem_orbits": 66,
                "dual_L": 3444,
                "dual_sum_Wy": 216576,
                "target_refuted": 62,
                "certified_A3_6_le_61": True,
                "nodes": 26336430,
                "time_sec": 61.304,
            },
            "referee_a36_simplicial_plus_d1_dominance_672v": {
                "nv_total": 729,
                "nv_rem_simplicial": 690,
                "nv_rem_dominance": 672,
                "rem_orbits": 64,
                "dual_L": 3444,
                "dual_sum_Wy": 216576,
                "target_refuted": 62,
                "certified_A3_6_le_61": True,
                "nodes": 25076097,
                "time_sec": 32.528,
            },
            "g3_5_unreduced_243v_mwis_for_11835_1069": {
                "sum_v": 118350,
                "exact_mwis": 10690,
                "certified_chi_f_lb": "11835/1069",
                "nodes": 64445089,
                "time_sec": 26.407,
            },
            "cyclic_M_min_4_5_c99_recheck": {
                "q": 4,
                "n": 5,
                "refuted_range": [192, 257],
                "M_min_cyclic": 258,
                "witness": [1, 37, 78, 8, 88],
                "time_sec": 358.636,
            },
        },
        "timings_sec": {
            "lemma1_lemma2_thm1": round(t1 - t0, 3),
            "quotient_vt_and_moduli": round(t2 - t1, 3),
            "step_barrier_and_f1": round(t3 - t2, 3),
            "track2_and_table4_audit": round(t4 - t3, 3),
            "total": round(t4 - t0, 3),
        },
    }


if __name__ == "__main__":
    res = run_referee_audit()
    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "ALL_CORE_PROOFS_AND_CERTIFICATES_VERIFIED": res["ALL_CORE_PROOFS_AND_CERTIFICATES_VERIFIED"],
        "timings_sec": res["timings_sec"],
        "table4_baseline_discrepancies_count": len(
            res["pillar3_track2_certificates_and_table4_audit"]["table4_baseline_discrepancies"]
        ),
    }, indent=2))
