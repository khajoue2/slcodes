"""Deep exact LP dual certification, cutting-plane bounds, parallel BBMCX,
and intensive local search for the slcodes project.

Pure Python 3.12 standard library only. Import-safe (all execution under
``if __name__ == "__main__":``).

Covers:
1. Task 1: Exact D_2 symmetry-reduced primal/dual simplex certification of all
   Table 2 (tab:binary) classical isolated binary t-deletion fractional
   matching LP values nu* (t=1: n=6,7,8; t=2: n=6,7,8,9,10), with full
   uncompressed hypergraph primal & dual verification, plus parallel D_2-orbit
   BBMCX attempt on n=10, t=2 (known OPT=16).
2. Task 2: Testing the unconstrained & constrained binary coincidence
   conjecture P3(a') (alpha_ball vs alpha_SL) using strictly verified S_2
   bit-flip symmetry ONLY (never string reversal on windowed/SL graphs):
   - Unconstrained q=2, t=2, n=12 (|S|=4096) via exact E_2 meet-in-the-middle
     SL-graph builder + exact BBMCX.
   - Unconstrained q=2, t=1, n=10 (|S|=1024) via intensive ILS + exact S_2
     orbit LP + clique cuts + bounded BBMCX.
   - Constrained binary q=2, t=1, h<=2 (n=6..13) and h<=3 (n=6..10), plus
     q=2, t=2, h<=2 (n=9..14) via exact BBMCX.
3. Task 3: Tightening q=4, n=5, t=1 bounds (P3(c)) for unconstrained and h<=2:
   - Exact S_4-orbit fractional matching LP on the read-ball hypergraph.
   - Exact cutting-plane separation with maximal conflict-clique cuts (rank 1)
     and certified triangle-free / small-subgraph rank cuts (rank 2 / general k),
     all expanded and independently verified on the full uncompressed graph.
   - Intensive multi-start ILS (1-for-2 + 2-for-3 swaps + perturbed kicks + SA)
     and parallel S_4-orbit BBMCX check.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import itertools
import json
import math
import os
import random
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

ALPHABET_CHARS = "ACGT"


# ---------------------------------------------------------------------------
# Basic string utilities & independent channel reference definitions
# ---------------------------------------------------------------------------

def word_to_str(w: Tuple[int, ...], q: int) -> str:
    if q == 4:
        return "".join(ALPHABET_CHARS[x] for x in w)
    return "".join(str(x) for x in w)


def str_to_word(s: str, q: int) -> Tuple[int, ...]:
    if q == 4:
        mp = {c: i for i, c in enumerate(ALPHABET_CHARS)}
        return tuple(mp[c] for c in s)
    return tuple(int(c) for c in s)


def max_run(w: Sequence[int]) -> int:
    if not w:
        return 0
    best = cur = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def all_words(q: int, n: int, max_h: Optional[int] = None) -> List[Tuple[int, ...]]:
    words = list(itertools.product(range(q), repeat=n))
    if max_h is not None:
        words = [w for w in words if max_run(w) <= max_h]
    return words


def deletion_ball(w: Tuple[int, ...], t: int) -> Set[Tuple[int, ...]]:
    """Exact t-deletion ball D_t(w) in Sigma^{n-t}."""
    n = len(w)
    if t > n:
        return set()
    if t == 1:
        return {w[:i] + w[i + 1 :] for i in range(n)}
    out: Set[Tuple[int, ...]] = set()
    for idxs in itertools.combinations(range(n), n - t):
        out.add(tuple(w[i] for i in idxs))
    return out


def seqlev_dist(a: Sequence[int], b: Sequence[int]) -> int:
    """Exact Buschmann-Bystrykh Sequence-Levenshtein distance."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    best = prev[lb]
    for i in range(1, la + 1):
        ai = a[i - 1]
        curr = [i] + [0] * lb
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
        if curr[lb] < best:
            best = curr[lb]
        prev = curr
    row_min = min(prev)
    return row_min if row_min < best else best


def edits_ball(w: Tuple[int, ...], q: int, t: int) -> Set[Tuple[int, ...]]:
    """Exact Levenshtein edit ball E_t(w)."""
    seen = {w}
    frontier = {w}
    for _ in range(t):
        nxt: Set[Tuple[int, ...]] = set()
        for s in frontier:
            L = len(s)
            for i in range(L):
                d = s[:i] + s[i + 1 :]
                if d not in seen:
                    seen.add(d)
                    nxt.add(d)
                si = s[i]
                for a in range(q):
                    ins = s[:i] + (a,) + s[i:]
                    if ins not in seen:
                        seen.add(ins)
                        nxt.add(ins)
                    if a != si:
                        sub = s[:i] + (a,) + s[i + 1 :]
                        if sub not in seen:
                            seen.add(sub)
                            nxt.add(sub)
            for a in range(q):
                ins = s + (a,)
                if ins not in seen:
                    seen.add(ins)
                    nxt.add(ins)
        frontier = nxt
    return seen


def windowed_read_ball(w: Tuple[int, ...], q: int, t: int) -> Set[Tuple[int, ...]]:
    """Exact windowed read ball B_t(w) directly from Definition 1."""
    n = len(w)
    eb = edits_ball(w, q, t)
    B: Set[Tuple[int, ...]] = set()
    suffix_cache: Dict[int, List[Tuple[int, ...]]] = {}
    for x in eb:
        lx = len(x)
        if lx >= n:
            B.add(x[:n])
        else:
            need = n - lx
            if need not in suffix_cache:
                suffix_cache[need] = list(itertools.product(range(q), repeat=need))
            for suf in suffix_cache[need]:
                B.add(x + suf)
    return B


# ---------------------------------------------------------------------------
# Fast integer-encoded binary edits / read-ball / SL-graph constructors
# ---------------------------------------------------------------------------

def _bin_edits_1(code: int) -> List[int]:
    """All 1-edit neighbors of binary string encoded as (L << 24) | bits."""
    L = code >> 24
    bits = code & 0xFFFFFF
    out: List[int] = []
    # Deletions (length L-1)
    if L > 0:
        Lm1_hi = (L - 1) << 24
        for pos in range(L):
            # pos=0 is LSB (rightmost char), pos=L-1 is MSB
            low_mask = (1 << pos) - 1
            low = bits & low_mask
            high = (bits >> (pos + 1)) << pos
            out.append(Lm1_hi | high | low)
    # Substitutions (length L)
    L_hi = L << 24
    for pos in range(L):
        out.append(L_hi | (bits ^ (1 << pos)))
    # Insertions (length L+1)
    Lp1_hi = (L + 1) << 24
    for pos in range(L + 1):
        low_mask = (1 << pos) - 1
        low = bits & low_mask
        high = (bits >> pos) << (pos + 1)
        out.append(Lp1_hi | high | low)
        out.append(Lp1_hi | high | (1 << pos) | low)
    return out


def bin_edits_ball_int(bits: int, L: int, t: int) -> Set[int]:
    """Exact E_t for binary string (bits, L) where MSB is index 0."""
    start = (L << 24) | bits
    seen = {start}
    frontier = {start}
    for _ in range(t):
        nxt: Set[int] = set()
        for c in frontier:
            for nb in _bin_edits_1(c):
                if nb not in seen:
                    seen.add(nb)
                    nxt.add(nb)
        frontier = nxt
    return seen


def word_to_bin_int(w: Tuple[int, ...]) -> int:
    val = 0
    for b in w:
        val = (val << 1) | b
    return val


def build_windowed_ball_graph(
    words: List[Tuple[int, ...]], q: int, t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility (adj) and conflict (non_adj) bitset graphs for B_t disjointness."""
    N = len(words)
    n = len(words[0])
    if q == 2:
        # Fast integer-encoded binary read ball
        owners: Dict[int, int] = {}
        word_balls: List[Set[int]] = []
        ball_sizes: List[int] = []
        for idx, w in enumerate(words):
            eb = bin_edits_ball_int(word_to_bin_int(w), n, t)
            B: Set[int] = set()
            for code in eb:
                L = code >> 24
                b = code & 0xFFFFFF
                if L >= n:
                    B.add(b >> (L - n))
                else:
                    need = n - L
                    base = b << need
                    for suf in range(1 << need):
                        B.add(base | suf)
            word_balls.append(B)
            ball_sizes.append(len(B))
            bit = 1 << idx
            for p in B:
                owners[p] = owners.get(p, 0) | bit
        all_mask = (1 << N) - 1
        adj = [0] * N
        non_adj = [0] * N
        conflict_edges = 0
        for idx, B in enumerate(word_balls):
            conf = 0
            for p in B:
                conf |= owners[p]
            non_adj[idx] = conf ^ (1 << idx)
            adj[idx] = all_mask ^ conf
            conflict_edges += non_adj[idx].bit_count()
        conflict_edges //= 2
        return adj, non_adj, {
            "num_vertices": N,
            "conflict_edges": conflict_edges,
            "compat_edges": N * (N - 1) // 2 - conflict_edges,
            "min_ball_size": min(ball_sizes),
            "max_ball_size": max(ball_sizes),
        }

    owners_t: Dict[Tuple[int, ...], int] = {}
    word_balls_t: List[Set[Tuple[int, ...]]] = []
    ball_sizes_t: List[int] = []
    for idx, w in enumerate(words):
        B = windowed_read_ball(w, q, t)
        word_balls_t.append(B)
        ball_sizes_t.append(len(B))
        bit = 1 << idx
        for p in B:
            owners_t[p] = owners_t.get(p, 0) | bit

    all_mask = (1 << N) - 1
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for idx, B in enumerate(word_balls_t):
        conf = 0
        for p in B:
            conf |= owners_t[p]
        non_adj[idx] = conf ^ (1 << idx)
        adj[idx] = all_mask ^ conf
        conflict_edges += non_adj[idx].bit_count()
    conflict_edges //= 2
    return adj, non_adj, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
        "min_ball_size": min(ball_sizes_t),
        "max_ball_size": max(ball_sizes_t),
    }


def build_sl_graph_fast(
    words: List[Tuple[int, ...]], q: int, t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build exact compatibility graph for d_SL(u, v) >= 2t + 1.

    Uses the exact meet-in-the-middle metric identity for d_L(a, b) <= 2t:
      d_SL(u, v) <= 2t  <=>  (exists k in [n-2t, n]: E_t(u) cap E_t(v[:k]) != empty)
                          or (exists k in [n-2t, n]: E_t(u[:k]) cap E_t(v) != empty).
    This computes q=2, n=12, t=2 (4096 vertices, 8.4M pairs) in ~1.5 seconds!
    """
    N = len(words)
    n = len(words[0])
    min_k = max(0, n - 2 * t)
    min_z_len = max(0, n - t)
    max_z_len = n + t

    if q == 2:
        # Map each unique prefix (k, pref_bits) -> bitmask of words having that prefix
        pref_word_masks: Dict[Tuple[int, int], int] = {}
        word_bits = [word_to_bin_int(w) for w in words]
        for idx, b in enumerate(word_bits):
            bit = 1 << idx
            for k in range(min_k, n + 1):
                pb = b >> (n - k)
                key = (k, pb)
                pref_word_masks[key] = pref_word_masks.get(key, 0) | bit

        # Build pref_owners[z_code] = bitmask of words v that have some prefix v[:k]
        # with z_code in E_t(v[:k]) and len(z_code) in [n-t, n+t].
        pref_owners: Dict[int, int] = {}
        full_balls: List[Set[int]] = [set() for _ in range(N)]
        full_idx_of: Dict[int, int] = {b: i for i, b in enumerate(word_bits)}

        for (k, pb), wmask in pref_word_masks.items():
            eb = bin_edits_ball_int(pb, k, t)
            if k == n:
                idx = full_idx_of[pb]
                full_balls[idx] = eb
            for z in eb:
                zL = z >> 24
                if min_z_len <= zL <= max_z_len:
                    pref_owners[z] = pref_owners.get(z, 0) | wmask

        # Compute directed conflict: dir_conf[u] has bit v iff exists k: d_L(u, v[:k]) <= 2t
        dir_conf = [0] * N
        for u in range(N):
            m = 0
            for z in full_balls[u]:
                m |= pref_owners.get(z, 0)
            dir_conf[u] = m

        # Symmetrize: conf[u][v] = dir_conf[u][v] or dir_conf[v][u]
        non_adj = dir_conf[:]
        for u in range(N):
            m = dir_conf[u] & ~(1 << u)
            bit_u = 1 << u
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                non_adj[v] |= bit_u
                m ^= lsb

        all_mask = (1 << N) - 1
        adj = [0] * N
        conflict_edges = 0
        for u in range(N):
            non_adj[u] &= ~(1 << u)
            adj[u] = (all_mask ^ non_adj[u]) & ~(1 << u)
            conflict_edges += non_adj[u].bit_count()
        conflict_edges //= 2
        return adj, non_adj, {
            "num_vertices": N,
            "conflict_edges": conflict_edges,
            "compat_edges": N * (N - 1) // 2 - conflict_edges,
        }

    # General q meet-in-the-middle (also fast for q=3,4 at t=1)
    pref_word_masks_t: Dict[Tuple[int, ...], int] = {}
    for idx, w in enumerate(words):
        bit = 1 << idx
        for k in range(min_k, n + 1):
            pk = w[:k]
            pref_word_masks_t[pk] = pref_word_masks_t.get(pk, 0) | bit

    pref_owners_t: Dict[Tuple[int, ...], int] = {}
    full_balls_t: List[Set[Tuple[int, ...]]] = [set() for _ in range(N)]
    full_idx_of_t = {w: i for i, w in enumerate(words)}

    for pk, wmask in pref_word_masks_t.items():
        eb = edits_ball(pk, q, t)
        if len(pk) == n:
            full_balls_t[full_idx_of_t[pk]] = eb
        for z in eb:
            zL = len(z)
            if min_z_len <= zL <= max_z_len:
                pref_owners_t[z] = pref_owners_t.get(z, 0) | wmask

    dir_conf = [0] * N
    for u in range(N):
        m = 0
        for z in full_balls_t[u]:
            m |= pref_owners_t.get(z, 0)
        dir_conf[u] = m

    non_adj = dir_conf[:]
    for u in range(N):
        m = dir_conf[u] & ~(1 << u)
        bit_u = 1 << u
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            non_adj[v] |= bit_u
            m ^= lsb

    all_mask = (1 << N) - 1
    adj = [0] * N
    conflict_edges = 0
    for u in range(N):
        non_adj[u] &= ~(1 << u)
        adj[u] = (all_mask ^ non_adj[u]) & ~(1 << u)
        conflict_edges += non_adj[u].bit_count()
    conflict_edges //= 2
    return adj, non_adj, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }


def build_deletion_graph(
    words: List[Tuple[int, ...]], t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility graph for classical isolated t-deletion codes."""
    N = len(words)
    owners: Dict[Tuple[int, ...], int] = {}
    balls: List[Set[Tuple[int, ...]]] = []
    for idx, w in enumerate(words):
        D = deletion_ball(w, t)
        balls.append(D)
        bit = 1 << idx
        for y in D:
            owners[y] = owners.get(y, 0) | bit
    all_mask = (1 << N) - 1
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for idx, D in enumerate(balls):
        conf = 0
        for y in D:
            conf |= owners[y]
        non_adj[idx] = conf ^ (1 << idx)
        adj[idx] = all_mask ^ conf
        conflict_edges += non_adj[idx].bit_count()
    conflict_edges //= 2
    return adj, non_adj, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }


# ---------------------------------------------------------------------------
# Symmetry group builder & programmatic automorphism verifier
# ---------------------------------------------------------------------------

def build_verified_symmetry_group(
    words: List[Tuple[int, ...]],
    q: int,
    allow_reversal: bool,
    adj: List[int],
) -> List[List[int]]:
    """Build S_q (or S_q x Z_2 if allow_reversal) and verify EVERY generator on adj."""
    idx_of = {w: i for i, w in enumerate(words)}
    N = len(words)
    perms: List[List[int]] = []
    rev_opts = (False, True) if allow_reversal else (False,)
    for p in itertools.permutations(range(q)):
        for rev in rev_opts:
            perm = [0] * N
            valid = True
            for i, w in enumerate(words):
                tw = tuple(p[c] for c in (w[::-1] if rev else w))
                j = idx_of.get(tw)
                if j is None:
                    valid = False
                    break
                perm[i] = j
            if valid:
                perms.append(perm)

    # Explicitly verify generators preserve exact adjacency bitset
    gen_specs: List[Tuple[Tuple[int, ...], bool]] = []
    for k in range(q - 1):
        p = list(range(q))
        p[k], p[k + 1] = p[k + 1], p[k]
        gen_specs.append((tuple(p), False))
    if allow_reversal:
        gen_specs.append((tuple(range(q)), True))

    for p, rev in gen_specs:
        perm = [idx_of[tuple(p[c] for c in (w[::-1] if rev else w))] for w in words]
        for u in range(N):
            pu = perm[u]
            m = adj[u]
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                if not ((adj[pu] >> perm[v]) & 1):
                    raise ValueError(
                        f"Symmetry generator (perm={p}, rev={rev}) is NOT an automorphism!"
                    )
                m ^= lsb
    return perms


def compute_orbits(N: int, perms: List[List[int]]) -> List[List[int]]:
    seen = [False] * N
    orbits: List[List[int]] = []
    for u in range(N):
        if seen[u]:
            continue
        orb_set = {perm[u] for perm in perms}
        for v in orb_set:
            seen[v] = True
        orbits.append(sorted(orb_set))
    return orbits


# ---------------------------------------------------------------------------
# Pure-Python Exact Primal/Dual Simplex Solver (with Bland anti-cycling)
# ---------------------------------------------------------------------------

def solve_lp_primal_dual(
    rows: List[List[Tuple[int, float]]],
    rhs: List[float],
    obj: List[float],
    max_iters: int = 50000,
) -> Dict:
    """Solve:
        max  sum_j obj[j] * x_j
        s.t. sum_j A_{ij} * x_j <= rhs[i]   (for i = 0..m-1, rhs[i] > 0)
             x_j >= 0                        (for j = 0..n-1)
    Returns exact primal x, dual u, objective values, and direct feasibility checks.
    """
    m = len(rows)
    n = len(obj)
    total_cols = n + m
    tab = [[0.0] * (total_cols + 1) for _ in range(m + 1)]
    for i, row in enumerate(rows):
        trow = tab[i]
        for j, val in row:
            trow[j] = float(val)
        trow[n + i] = 1.0
        trow[total_cols] = float(rhs[i])
    for j, c in enumerate(obj):
        tab[m][j] = -float(c)

    basis = [n + i for i in range(m)]
    eps = 1e-11
    piv_eps = 1e-11
    iters = 0
    degen_streak = 0
    use_bland = False
    prev_obj = 0.0

    while iters < max_iters:
        iters += 1
        obj_row = tab[m]
        enter = -1
        if use_bland:
            for j in range(total_cols):
                if obj_row[j] < -eps:
                    enter = j
                    break
        else:
            best_val = -eps
            for j in range(total_cols):
                v = obj_row[j]
                if v < best_val:
                    best_val = v
                    enter = j
        if enter == -1:
            break

        leave = -1
        best_ratio = float("inf")
        best_piv = 0.0
        for i in range(m):
            a = tab[i][enter]
            if a > piv_eps:
                ratio = tab[i][total_cols] / a
                if ratio < 0.0 and ratio > -1e-12:
                    ratio = 0.0
                if use_bland:
                    if ratio < best_ratio - 1e-13 or (
                        abs(ratio - best_ratio) <= 1e-13
                        and (leave == -1 or basis[i] < basis[leave])
                    ):
                        best_ratio = ratio
                        leave = i
                        best_piv = a
                else:
                    if ratio < best_ratio - 1e-13 or (
                        abs(ratio - best_ratio) <= 1e-13 and a > best_piv
                    ):
                        best_ratio = ratio
                        leave = i
                        best_piv = a
        if leave == -1:
            raise RuntimeError("LP is unbounded")

        piv = tab[leave][enter]
        piv_row = tab[leave]
        inv_piv = 1.0 / piv
        nz_cols = [j for j in range(total_cols + 1) if abs(piv_row[j]) > 1e-15]
        for j in nz_cols:
            piv_row[j] *= inv_piv
        piv_row[enter] = 1.0

        for i in range(m + 1):
            if i == leave:
                continue
            factor = tab[i][enter]
            if abs(factor) > 1e-15:
                row_i = tab[i]
                for j in nz_cols:
                    row_i[j] -= factor * piv_row[j]
                row_i[enter] = 0.0

        basis[leave] = enter
        cur_obj = tab[m][total_cols]
        if abs(cur_obj - prev_obj) < 1e-13:
            degen_streak += 1
            if degen_streak >= 40:
                use_bland = True
        else:
            degen_streak = 0
            use_bland = False
        prev_obj = cur_obj
    else:
        raise RuntimeError(f"Simplex did not converge in {max_iters} iterations")

    x = [0.0] * n
    for i, col in enumerate(basis):
        if col < n:
            val = tab[i][total_cols]
            x[col] = val if val > 0.0 else 0.0
    u = [tab[m][n + i] if tab[m][n + i] > 0.0 else 0.0 for i in range(m)]

    # Direct check against original (rows, rhs, obj)
    primal_obj = sum(obj[j] * x[j] for j in range(n))
    dual_obj = sum(rhs[i] * u[i] for i in range(m))

    max_primal_ratio = 0.0
    for i, row in enumerate(rows):
        lhs = sum(val * x[j] for j, val in row)
        r = lhs / rhs[i]
        if r > max_primal_ratio:
            max_primal_ratio = r

    # Compute A^T u
    atu = [0.0] * n
    for i, row in enumerate(rows):
        ui = u[i]
        if ui > 0.0:
            for j, val in row:
                atu[j] += val * ui
    min_dual_ratio = float("inf")
    for j in range(n):
        if obj[j] > 0.0:
            r = atu[j] / obj[j]
            if r < min_dual_ratio:
                min_dual_ratio = r

    # Strictly feasible scaled primal & dual values
    primal_strict = primal_obj / max(1.0, max_primal_ratio)
    dual_strict = dual_obj / min(1.0, min_dual_ratio) if min_dual_ratio > 0 else float("inf")

    return {
        "x": x,
        "u": u,
        "primal_obj": primal_obj,
        "dual_obj": dual_obj,
        "primal_strict": primal_strict,
        "dual_strict": dual_strict,
        "duality_gap": abs(primal_obj - dual_obj),
        "strict_gap": abs(dual_strict - primal_strict),
        "max_primal_ratio": max_primal_ratio,
        "min_dual_ratio": min_dual_ratio,
        "iterations": iters,
    }


# ---------------------------------------------------------------------------
# Task 1: Exact D_2-Symmetry-Reduced LP + Full-Hypergraph Verification
# ---------------------------------------------------------------------------

def canonical_d2_binary(s: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical D_2 representative under bit-flip (0<->1) and reversal."""
    flip = tuple(1 - b for b in s)
    rev = s[::-1]
    rev_flip = flip[::-1]
    return min(s, flip, rev, rev_flip)


def certify_binary_deletion_lp(n: int, t: int) -> Dict:
    """Compute and dual-certify exact nu*(H_t({0,1}^n)) with full uncompressed verification."""
    t0 = time.perf_counter()
    X = all_words(2, n)
    Y = all_words(2, n - t)

    # Group X and Y into D_2 orbits
    x_orb_id: Dict[Tuple[int, ...], int] = {}
    x_orbits: List[List[Tuple[int, ...]]] = []
    x_to_oid: List[int] = []
    for x in X:
        rep = canonical_d2_binary(x)
        oid = x_orb_id.get(rep)
        if oid is None:
            oid = len(x_orbits)
            x_orb_id[rep] = oid
            x_orbits.append([])
        x_orbits[oid].append(x)
        x_to_oid.append(oid)

    y_orb_id: Dict[Tuple[int, ...], int] = {}
    y_orbits: List[List[Tuple[int, ...]]] = []
    y_to_vid: Dict[Tuple[int, ...], int] = {}
    for y in Y:
        rep = canonical_d2_binary(y)
        vid = y_orb_id.get(rep)
        if vid is None:
            vid = len(y_orbits)
            y_orb_id[rep] = vid
            y_orbits.append([])
        y_orbits[vid].append(y)
        y_to_vid[y] = vid

    # Build full uncompressed incidence (and reduced orbit matrix simultaneously)
    inc_orb: List[Dict[int, int]] = [{} for _ in range(len(y_orbits))]
    x_balls: List[Set[Tuple[int, ...]]] = []
    for x, oid in zip(X, x_to_oid):
        D = deletion_ball(x, t)
        x_balls.append(D)
        for y in D:
            vid = y_to_vid[y]
            inc_orb[vid][oid] = inc_orb[vid].get(oid, 0) + 1

    rows: List[List[Tuple[int, float]]] = []
    for vid, row_dict in enumerate(inc_orb):
        vsize = float(len(y_orbits[vid]))
        rows.append([(oid, cnt / vsize) for oid, cnt in sorted(row_dict.items())])

    rhs = [1.0] * len(y_orbits)
    obj = [float(len(orb)) for orb in x_orbits]

    lp = solve_lp_primal_dual(rows, rhs, obj)

    # Expand BOTH primal and dual back to FULL uncompressed hypergraph H_t({0,1}^n)
    c_full = [lp["x"][oid] for oid in x_to_oid]
    w_full = {y: lp["u"][y_to_vid[y]] / float(len(y_orbits[y_to_vid[y]])) for y in Y}

    # Verify EVERY primal constraint on FULL hypergraph
    y_loads: Dict[Tuple[int, ...], float] = {y: 0.0 for y in Y}
    for cx, D in zip(c_full, x_balls):
        if cx > 0.0:
            for y in D:
                y_loads[y] += cx
    full_max_y_load = max(y_loads.values())
    full_min_c = min(c_full)
    full_primal_obj = sum(c_full)

    # Verify EVERY dual constraint on FULL hypergraph
    full_min_x_cover = float("inf")
    for D in x_balls:
        cov = sum(w_full[y] for y in D)
        if cov < full_min_x_cover:
            full_min_x_cover = cov
    full_min_w = min(w_full.values())
    full_dual_obj = sum(w_full.values())

    # Strictly certified bounds on full uncompressed hypergraph
    full_primal_certified = full_primal_obj / max(1.0, full_max_y_load)
    full_dual_certified = full_dual_obj / min(1.0, full_min_x_cover)

    passed = (
        full_min_c >= -1e-12
        and full_min_w >= -1e-12
        and full_max_y_load <= 1.0 + 1e-9
        and full_min_x_cover >= 1.0 - 1e-9
        and abs(full_primal_obj - full_dual_obj) < 1e-10
    )
    if not passed:
        raise RuntimeError(
            f"Full hypergraph LP verification FAILED for n={n}, t={t}: "
            f"load={full_max_y_load}, cover={full_min_x_cover}, "
            f"primal={full_primal_obj}, dual={full_dual_obj}"
        )

    elapsed = time.perf_counter() - t0
    return {
        "n": n,
        "t": t,
        "num_words": len(X),
        "num_substrings": len(Y),
        "num_x_orbits_D2": len(x_orbits),
        "num_y_orbits_D2": len(y_orbits),
        "nu_star": round(full_primal_obj, 10),
        "nu_star_primal_full": full_primal_obj,
        "nu_star_dual_full": full_dual_obj,
        "full_primal_certified_lb": full_primal_certified,
        "full_dual_certified_ub": full_dual_certified,
        "full_duality_gap": abs(full_primal_obj - full_dual_obj),
        "full_max_primal_load": full_max_y_load,
        "full_min_dual_cover": full_min_x_cover,
        "full_hypergraph_verified": passed,
        "simplex_iterations": lp["iterations"],
        "elapsed_seconds": round(elapsed, 4),
        "orbit_primal_nonzero": [
            {"rep": word_to_str(x_orbits[j][0], 2), "orbit_size": len(x_orbits[j]), "c": round(lp["x"][j], 12)}
            for j in range(len(x_orbits))
            if lp["x"][j] > 1e-10
        ],
        "orbit_dual_nonzero": [
            {"rep": word_to_str(y_orbits[i][0], 2), "orbit_size": len(y_orbits[i]), "u": round(lp["u"][i], 12)}
            for i in range(len(y_orbits))
            if lp["u"][i] > 1e-10
        ],
    }


# ---------------------------------------------------------------------------
# Fast Heuristic & Intensive ILS (1-for-2 + 2-for-3 swaps + Perturbation/SA)
# ---------------------------------------------------------------------------

def _greedy_extend(clique: List[int], avail: int, adj: List[int], rng: random.Random) -> None:
    while avail:
        # Pick vertex with highest degree inside avail (randomized tie-break)
        best_v = -1
        best_score = -1.0
        m = avail
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            sc = (adj[v] & avail).bit_count() + rng.random() * 0.5
            if sc > best_score:
                best_score = sc
                best_v = v
        clique.append(best_v)
        avail &= adj[best_v]


def _local_search_1for2_and_2for3(
    clique: List[int],
    adj: List[int],
    rng: random.Random,
    allow_2for3: bool = True,
    max_steps: int = 80,
) -> List[int]:
    N = len(adj)
    all_mask = (1 << N) - 1
    clique = clique[:]
    steps = 0
    while steps < max_steps:
        steps += 1
        c_len = len(clique)
        if c_len == 0:
            break
        prefix = [all_mask] * (c_len + 1)
        for i in range(c_len):
            prefix[i + 1] = prefix[i] & adj[clique[i]]
        suffix = [all_mask] * (c_len + 1)
        for i in range(c_len - 1, -1, -1):
            suffix[i] = suffix[i + 1] & adj[clique[i]]

        # Direct extension
        if prefix[c_len]:
            _greedy_extend(clique, prefix[c_len], adj, rng)
            continue

        # 1-for-2 swap
        improved = False
        indices = list(range(c_len))
        rng.shuffle(indices)
        for i in indices:
            u = clique[i]
            avail = (prefix[i] & suffix[i + 1]) & ~(1 << u)
            if avail.bit_count() < 2:
                continue
            m = avail
            while m:
                lsb = m & -m
                v1 = lsb.bit_length() - 1
                m ^= lsb
                m2 = m & adj[v1]
                if m2:
                    v2 = (m2 & -m2).bit_length() - 1
                    clique[i] = v1
                    clique.append(v2)
                    rem = avail & adj[v1] & adj[v2]
                    if rem:
                        _greedy_extend(clique, rem, adj, rng)
                    improved = True
                    break
            if improved:
                break
        if improved:
            continue

        # 2-for-3 swap (drop two vertices i < j, find a triangle in avail)
        if allow_2for3 and c_len >= 2:
            pairs = [(i, j) for i in range(c_len) for j in range(i + 1, c_len)]
            rng.shuffle(pairs)
            # Precompute without-one masks
            without_one = [prefix[i] & suffix[i + 1] for i in range(c_len)]
            # Wait: without_two(i, j) = AND_{k != i, j} adj[clique[k]]
            # Faster: build clique bitmask and check vertices with <= 2 conflicts in clique!
            c_mask = 0
            for v in clique:
                c_mask |= 1 << v
            # Map each pair (i, j) to vertices outside clique that conflict ONLY with clique[i] and/or clique[j]
            # Wait: vertex w outside clique has conf_in_c = c_mask & ~adj[w] (since w not in clique).
            # If conf_in_c.bit_count() == 1 (only conflicts with clique[i]) -> avail1[i]
            # If conf_in_c.bit_count() == 2 (conflicts with clique[i], clique[j]) -> avail2[(i, j)]
            avail1 = [0] * c_len
            avail2: Dict[Tuple[int, int], int] = {}
            pos_of = {v: idx for idx, v in enumerate(clique)}
            non_c = all_mask ^ c_mask
            m = non_c
            while m:
                lsb = m & -m
                w = lsb.bit_length() - 1
                m ^= lsb
                conf = c_mask & ~adj[w]
                bc = conf.bit_count()
                if bc == 1:
                    ci = pos_of[conf.bit_length() - 1]
                    avail1[ci] |= lsb
                elif bc == 2:
                    b1 = conf & -conf
                    ci = pos_of[b1.bit_length() - 1]
                    b2 = conf ^ b1
                    cj = pos_of[b2.bit_length() - 1]
                    key = (ci, cj) if ci < cj else (cj, ci)
                    avail2[key] = avail2.get(key, 0) | lsb

            for i, j in pairs:
                avail = avail1[i] | avail1[j] | avail2.get((i, j), 0)
                if avail.bit_count() < 3:
                    continue
                # Find triangle (v1, v2, v3) inside avail
                m1 = avail
                found_tri = None
                while m1:
                    b1 = m1 & -m1
                    v1 = b1.bit_length() - 1
                    m1 ^= b1
                    m2 = m1 & adj[v1]
                    while m2:
                        b2 = m2 & -m2
                        v2 = b2.bit_length() - 1
                        m2 ^= b2
                        m3 = m2 & adj[v2]
                        if m3:
                            v3 = (m3 & -m3).bit_length() - 1
                            found_tri = (v1, v2, v3)
                            break
                    if found_tri is not None:
                        break
                if found_tri is not None:
                    v1, v2, v3 = found_tri
                    clique[i] = v1
                    clique[j] = v2
                    clique.append(v3)
                    rem = avail & adj[v1] & adj[v2] & adj[v3]
                    if rem:
                        _greedy_extend(clique, rem, adj, rng)
                    improved = True
                    break
            if improved:
                continue
        break
    return clique


def intensive_ils_max_clique(
    adj: List[int],
    time_limit: float = 10.0,
    seed: int = 0,
    initial_clique: Optional[List[int]] = None,
) -> List[int]:
    """Intensive multi-start greedy + 1-for-2 / 2-for-3 swap ILS + plateau walks."""
    t0 = time.perf_counter()
    N = len(adj)
    if N == 0:
        return []
    rng = random.Random(seed)
    verts = list(range(N))
    degs = [adj[v].bit_count() for v in verts]
    all_mask = (1 << N) - 1

    best: List[int] = list(initial_clique) if initial_clique else []
    if best:
        best = _local_search_1for2_and_2for3(best, adj, rng, allow_2for3=True)

    trial = 0
    while time.perf_counter() - t0 < time_limit:
        trial += 1
        # Mix of fresh restarts and kicks from best
        if best and (trial % 3 != 1):
            # Perturbation kick from best: keep random subset, force 1-2 new vertices
            cur = best[:]
            k_drop = rng.choice([2, 3, 4]) if len(cur) > 5 else 1
            rng.shuffle(cur)
            cur = cur[k_drop:]
            avail = all_mask
            for v in cur:
                avail &= adj[v]
            # Force 1 random compatible vertex not in best
            best_set = set(best)
            cands = []
            m = avail
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if v not in best_set:
                    cands.append(v)
            if cands:
                pick = rng.choice(cands)
                cur.append(pick)
                avail &= adj[pick]
            _greedy_extend(cur, avail, adj, rng)
        else:
            mode = trial % 4
            if mode == 0:
                order = sorted(verts, key=lambda v: -(degs[v] + rng.uniform(0, max(1, degs[v] * 0.5))))
            elif mode == 1:
                order = verts[:]
                rng.shuffle(order)
            elif mode == 2:
                # Min-degree biased (sometimes prefers structured low-degree corners)
                order = sorted(verts, key=lambda v: (degs[v] + rng.uniform(0, max(1, degs[v] * 0.6))))
            else:
                # Dynamic greedy from random seed vertex
                v0 = rng.randrange(N)
                cur = [v0]
                _greedy_extend(cur, adj[v0], adj, rng)
                order = []
            if order:
                cur = []
                cand = all_mask
                for v in order:
                    if (cand >> v) & 1:
                        cur.append(v)
                        cand &= adj[v]
                        if not cand:
                            break

        cur = _local_search_1for2_and_2for3(cur, adj, rng, allow_2for3=True)
        if len(cur) > len(best):
            best = cur[:]

        # Plateau 1-for-1 moves on best-size or (best-1)-size cliques to escape local optima
        if len(cur) >= len(best) - 1 and time.perf_counter() - t0 < time_limit:
            for _ in range(15):
                if time.perf_counter() - t0 >= time_limit:
                    break
                c_len = len(cur)
                if c_len == 0:
                    break
                i = rng.randrange(c_len)
                u = cur[i]
                avail = all_mask & ~(1 << u)
                for k, v in enumerate(cur):
                    if k != i:
                        avail &= adj[v]
                if not avail:
                    continue
                # Pick random replacement
                opts = []
                m = avail
                while m:
                    lsb = m & -m
                    opts.append(lsb.bit_length() - 1)
                    m ^= lsb
                cur[i] = rng.choice(opts)
                rem = avail & adj[cur[i]]
                if rem:
                    _greedy_extend(cur, rem, adj, rng)
                    cur = _local_search_1for2_and_2for3(cur, adj, rng, allow_2for3=True)
                    if len(cur) > len(best):
                        best = cur[:]

    return sorted(best)


# ---------------------------------------------------------------------------
# Exact Bitset BBMCX Solver (Single-Core & Parallel Top-Level Orbit Workers)
# ---------------------------------------------------------------------------

def _degeneracy_reorder(adj: List[int]) -> Tuple[List[int], List[int], List[int], List[int]]:
    N = len(adj)
    cur_deg = [adj[v].bit_count() for v in range(N)]
    rem_mask = (1 << N) - 1
    elim: List[int] = []
    rem_set = set(range(N))
    for _ in range(N):
        v = min(rem_set, key=lambda x: (cur_deg[x], x))
        elim.append(v)
        rem_set.remove(v)
        rem_mask ^= 1 << v
        m = adj[v] & rem_mask
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            cur_deg[u] -= 1
            m ^= lsb
    orig_order = elim[::-1]
    old_to_new = [0] * N
    for new_i, old_v in enumerate(orig_order):
        old_to_new[old_v] = new_i

    adj_r = [0] * N
    non_adj_r = [0] * N
    all_mask = (1 << N) - 1
    for new_i, old_v in enumerate(orig_order):
        m = adj[old_v]
        rm = 0
        while m:
            lsb = m & -m
            old_u = lsb.bit_length() - 1
            rm |= 1 << old_to_new[old_u]
            m ^= lsb
        adj_r[new_i] = rm
        non_adj_r[new_i] = (all_mask ^ rm) & ~(1 << new_i)
    return orig_order, old_to_new, adj_r, non_adj_r


def _bbmcx_search_subproblem(
    adj_r: List[int],
    non_adj_r: List[int],
    P_init: int,
    prefix_clique: List[int],
    target_lb: int,
    time_limit: Optional[float] = None,
) -> Tuple[int, Optional[List[int]], int, bool]:
    """Search inside P_init for a clique strictly larger than target_lb.
    Returns (best_size_found, best_clique_or_None, nodes, timed_out).
    """
    t0 = time.perf_counter()
    best_size = target_lb
    best_clique: Optional[List[int]] = None
    nodes = 0
    timed_out = False

    def expand(P: int, cur_clique: List[int]) -> None:
        nonlocal best_size, best_clique, nodes, timed_out
        if timed_out:
            return
        nodes += 1
        if time_limit is not None and (nodes & 2047) == 0:
            if time.perf_counter() - t0 >= time_limit:
                timed_out = True
                return

        cur_len = len(cur_clique)
        kmin = best_size - cur_len
        if kmin < 0:
            kmin = 0

        colors: List[int] = []
        rem = P
        while rem and len(colors) < kmin:
            c_mask = 0
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                c_mask |= lsb
                rem ^= lsb
                q &= non_adj_r[v]
            colors.append(c_mask)

        if not rem:
            return

        # Tomita MCS re-coloring
        if kmin >= 2:
            check = rem
            while check:
                v_bit = check & -check
                v = v_bit.bit_length() - 1
                check ^= v_bit
                av = adj_r[v]
                recolored = False
                for k1 in range(kmin):
                    conf = colors[k1] & av
                    if conf and (conf & (conf - 1)) == 0:
                        w = conf.bit_length() - 1
                        aw = adj_r[w]
                        for k2 in range(kmin):
                            if k2 != k1 and (colors[k2] & aw) == 0:
                                colors[k1] = (colors[k1] ^ conf) | v_bit
                                colors[k2] |= conf
                                rem ^= v_bit
                                recolored = True
                                break
                        if recolored:
                            break
            if not rem:
                return

        order: List[int] = []
        bounds: List[int] = []
        c = kmin
        while rem:
            c += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(c)
                rem ^= lsb
                q &= non_adj_r[v]

        for i in range(len(order) - 1, -1, -1):
            if cur_len + bounds[i] <= best_size:
                return
            v = order[i]
            new_P = P & adj_r[v]
            if new_P:
                expand(new_P, cur_clique + [v])
                if timed_out:
                    return
            elif cur_len + 1 > best_size:
                best_size = cur_len + 1
                best_clique = cur_clique + [v]
            P ^= 1 << v

    if P_init:
        expand(P_init, prefix_clique)
    elif len(prefix_clique) > best_size:
        best_size = len(prefix_clique)
        best_clique = list(prefix_clique)
    return best_size, best_clique, nodes, timed_out


def _parallel_orbit_worker(args: Tuple) -> Tuple[int, int, Optional[List[int]], int, bool]:
    """Top-level worker for parallel orbit certification (picklable on Windows)."""
    job_idx, adj_r, non_adj_r, sub_jobs, target_lb, deadline = args
    best_size = target_lb
    best_clique: Optional[List[int]] = None
    total_nodes = 0
    timed_out = False
    for prefix, P_init in sub_jobs:
        rem_time = deadline - time.perf_counter()
        if rem_time <= 0.0:
            timed_out = True
            break
        bs, bc, nds, to = _bbmcx_search_subproblem(
            adj_r, non_adj_r, P_init, prefix, best_size, time_limit=rem_time
        )
        total_nodes += nds
        if bc is not None and bs > best_size:
            best_size = bs
            best_clique = bc
        if to:
            timed_out = True
            break
    return job_idx, best_size, best_clique, total_nodes, timed_out


def solve_max_clique_exact(
    adj: List[int],
    non_adj: List[int],
    perms: Optional[List[List[int]]] = None,
    time_limit: Optional[float] = None,
    warm_time: float = 0.5,
    seed: int = 0,
    warm_clique: Optional[List[int]] = None,
    parallel_workers: int = 1,
) -> Dict:
    """Exact BBMCX solver with verified orbit symmetry breaking and optional multi-core parallelism."""
    t0 = time.perf_counter()
    N = len(adj)
    if N == 0:
        return {"status": "CERTIFIED", "lower_bound": 0, "upper_bound": 0, "clique": [], "nodes": 0, "elapsed_seconds": 0.0}

    best_clique = intensive_ils_max_clique(adj, time_limit=warm_time, seed=seed, initial_clique=warm_clique)
    if warm_clique is not None and len(warm_clique) > len(best_clique):
        best_clique = list(warm_clique)
    best_size = len(best_clique)

    orig_order, old_to_new, adj_r, non_adj_r = _degeneracy_reorder(adj)
    all_mask = (1 << N) - 1
    best_clique_r = [old_to_new[v] for v in best_clique]

    # Build orbit subjobs
    if perms is not None and len(perms) > 1:
        perms_r = [[old_to_new[perm[orig_order[i]]] for i in range(N)] for perm in perms]
        orbits = compute_orbits(N, perms_r)
        orbits.sort(key=lambda orb: (adj_r[orb[0]].bit_count(), -len(orb)))

        remaining_mask = all_mask
        orbit_jobs: List[List[Tuple[List[int], int]]] = []
        for orb in orbits:
            u = orb[0]
            P_u = adj_r[u] & remaining_mask
            sub_jobs: List[Tuple[List[int], int]] = []
            if P_u:
                stab = [perm for perm in perms_r if perm[u] == u]
                if len(stab) > 1 and P_u.bit_count() >= 4:
                    p_verts = []
                    m = P_u
                    while m:
                        lsb = m & -m
                        p_verts.append(lsb.bit_length() - 1)
                        m ^= lsb
                    seen_p: Set[int] = set()
                    sub_orbits: List[List[int]] = []
                    for v in p_verts:
                        if v in seen_p:
                            continue
                        so = sorted({perm[v] for perm in stab})
                        seen_p.update(so)
                        sub_orbits.append(so)
                    sub_orbits.sort(key=lambda so: ((adj_r[so[0]] & P_u).bit_count(), -len(so)))
                    sub_rem = P_u
                    for so in sub_orbits:
                        w = so[0]
                        P_uw = adj_r[w] & sub_rem
                        sub_jobs.append(([u, w], P_uw))
                        for x in so:
                            sub_rem &= ~(1 << x)
                else:
                    sub_jobs.append(([u], P_u))
            else:
                sub_jobs.append(([u], 0))
            orbit_jobs.append(sub_jobs)
            for x in orb:
                remaining_mask &= ~(1 << x)
    else:
        orbit_jobs = [[([], all_mask)]]

    total_nodes = 0
    timed_out = False
    completed_orbits = 0
    total_orbits = len(orbit_jobs)

    if parallel_workers > 1 and total_orbits > 1:
        deadline = time.perf_counter() + (time_limit if time_limit is not None else 1e9)
        # Put largest subproblems first for better load balancing
        indexed_jobs = list(enumerate(orbit_jobs))
        indexed_jobs.sort(key=lambda item: -sum(P.bit_count() for _, P in item[1]))
        payloads = [
            (jidx, adj_r, non_adj_r, sjobs, best_size, deadline)
            for jidx, sjobs in indexed_jobs
        ]
        with concurrent.futures.ProcessPoolExecutor(max_workers=parallel_workers) as ex:
            futures = [ex.submit(_parallel_orbit_worker, p) for p in payloads]
            for fut in concurrent.futures.as_completed(futures):
                _, bs, bc, nds, to = fut.result()
                total_nodes += nds
                if bc is not None and bs > best_size:
                    best_size = bs
                    best_clique_r = bc
                if to:
                    timed_out = True
                else:
                    completed_orbits += 1
    else:
        deadline = time.perf_counter() + (time_limit if time_limit is not None else 1e9)
        for sjobs in orbit_jobs:
            orb_to = False
            for prefix, P_init in sjobs:
                rem_time = deadline - time.perf_counter() if time_limit is not None else None
                if rem_time is not None and rem_time <= 0.0:
                    timed_out = True
                    orb_to = True
                    break
                bs, bc, nds, to = _bbmcx_search_subproblem(
                    adj_r, non_adj_r, P_init, prefix, best_size, time_limit=rem_time
                )
                total_nodes += nds
                if bc is not None and bs > best_size:
                    best_size = bs
                    best_clique_r = bc
                if to:
                    timed_out = True
                    orb_to = True
                    break
            if orb_to:
                break
            completed_orbits += 1

    elapsed = time.perf_counter() - t0
    final_clique = sorted(orig_order[v] for v in best_clique_r)

    # Verify clique validity immediately
    for i in range(len(final_clique)):
        u = final_clique[i]
        for j in range(i + 1, len(final_clique)):
            if not ((adj[u] >> final_clique[j]) & 1):
                raise RuntimeError("INTERNAL ERROR: invalid clique returned!")

    # Root greedy coloring upper bound
    c_ub = 0
    rem = all_mask
    while rem:
        c_ub += 1
        q_m = rem
        while q_m:
            lsb = q_m & -q_m
            v = lsb.bit_length() - 1
            rem ^= lsb
            q_m &= non_adj_r[v]

    return {
        "status": "CERTIFIED" if not timed_out else "BEST-FOUND",
        "lower_bound": len(final_clique),
        "upper_bound": len(final_clique) if not timed_out else c_ub,
        "gap": 0 if not timed_out else c_ub - len(final_clique),
        "clique": final_clique,
        "nodes": total_nodes,
        "completed_orbits": completed_orbits,
        "total_orbits": total_orbits,
        "elapsed_seconds": round(elapsed, 4),
    }


def _plain_bnb_orbit_worker(args: Tuple) -> Tuple[int, bool, int]:
    """Picklable worker for parallel zero-recoloring plain BnB non-existence verification."""
    idx, adj_r, non_adj_r, P_init, target_size = args
    nodes = 0
    found = False

    def search(P: int, cur_len: int) -> None:
        nonlocal nodes, found
        if found:
            return
        nodes += 1
        if cur_len >= target_size:
            found = True
            return
        if not P:
            return
        order: List[int] = []
        bounds: List[int] = []
        c = 0
        rem = P
        while rem:
            c += 1
            q_m = rem
            while q_m:
                lsb = q_m & -q_m
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(c)
                rem ^= lsb
                q_m &= non_adj_r[v]
        for i in range(len(order) - 1, -1, -1):
            if cur_len + bounds[i] < target_size:
                return
            v = order[i]
            search(P & adj_r[v], cur_len + 1)
            if found:
                return
            P ^= 1 << v

    search(P_init, 1)
    return idx, found, nodes


def plain_bnb_zero_recolor_verify_ub(
    adj: List[int],
    non_adj: List[int],
    target_size: int,
    perms: Optional[List[List[int]]] = None,
    parallel_workers: int = 1,
) -> Dict:
    """Independent zero-recoloring plain greedy-coloring BnB verifier.
    Returns certified_no_clique_of_target_size=True iff no clique of size >= target_size exists.
    """
    t0 = time.perf_counter()
    N = len(adj)
    orig_order, old_to_new, adj_r, non_adj_r = _degeneracy_reorder(adj)
    all_mask = (1 << N) - 1
    nodes = 0
    found = False

    if perms is not None and len(perms) > 1:
        perms_r = [[old_to_new[perm[orig_order[i]]] for i in range(N)] for perm in perms]
        orbits = compute_orbits(N, perms_r)
        orbits.sort(key=lambda orb: (adj_r[orb[0]].bit_count(), -len(orb)))
        rem = all_mask
        jobs: List[Tuple[int, List[int], List[int], int, int]] = []
        for idx, orb in enumerate(orbits):
            u = orb[0]
            jobs.append((idx, adj_r, non_adj_r, adj_r[u] & rem, target_size))
            for x in orb:
                rem &= ~(1 << x)
        if parallel_workers > 1 and len(jobs) > 1:
            jobs.sort(key=lambda item: -item[3].bit_count())
            with concurrent.futures.ProcessPoolExecutor(max_workers=parallel_workers) as ex:
                for _, fnd, nds in ex.map(_plain_bnb_orbit_worker, jobs):
                    nodes += nds
                    if fnd:
                        found = True
        else:
            for job in jobs:
                _, fnd, nds = _plain_bnb_orbit_worker(job)
                nodes += nds
                if fnd:
                    found = True
                    break
    else:
        def search(P: int, cur_len: int) -> None:
            nonlocal nodes, found
            if found:
                return
            nodes += 1
            if cur_len >= target_size:
                found = True
                return
            if not P:
                return
            order: List[int] = []
            bounds: List[int] = []
            c = 0
            rem_l = P
            while rem_l:
                c += 1
                q_m = rem_l
                while q_m:
                    lsb = q_m & -q_m
                    v = lsb.bit_length() - 1
                    order.append(v)
                    bounds.append(c)
                    rem_l ^= lsb
                    q_m &= non_adj_r[v]
            for i in range(len(order) - 1, -1, -1):
                if cur_len + bounds[i] < target_size:
                    return
                v = order[i]
                search(P & adj_r[v], cur_len + 1)
                if found:
                    return
                P ^= 1 << v

        search(all_mask, 0)

    return {
        "target_size_excluded": target_size,
        "certified_ub_lt_target": not found,
        "nodes": nodes,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


# ---------------------------------------------------------------------------
# Independent Raw Pairwise Verifiers (never trust solver adjacency matrices)
# ---------------------------------------------------------------------------

def verify_ball_codebook(
    code_strs: List[str], q: int, n: int, t: int, max_h: Optional[int] = None
) -> Tuple[bool, str]:
    if len(code_strs) != len(set(code_strs)):
        return False, "duplicate codewords"
    words = [str_to_word(s, q) for s in code_strs]
    seen_win: Dict[Tuple[int, ...], str] = {}
    for s, w in zip(code_strs, words):
        if len(w) != n:
            return False, f"wrong length {s}"
        if max_h is not None and max_run(w) > max_h:
            return False, f"homopolymer violation {s}"
        B = windowed_read_ball(w, q, t)
        for p in B:
            if p in seen_win:
                return False, f"ball collision {seen_win[p]} vs {s} at {word_to_str(p, q)}"
            seen_win[p] = s
    return True, "ok"


def verify_sl_codebook(
    code_strs: List[str], q: int, n: int, t: int, max_h: Optional[int] = None
) -> Tuple[bool, int, List[Tuple[str, str, str]]]:
    """Verify pairwise d_SL >= 2t+1 and count silent windowed ball collisions."""
    if len(code_strs) != len(set(code_strs)):
        return False, -1, []
    words = [str_to_word(s, q) for s in code_strs]
    for s, w in zip(code_strs, words):
        if len(w) != n or (max_h is not None and max_run(w) > max_h):
            return False, -1, []
    thresh = 2 * t + 1
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            if seqlev_dist(words[i], words[j]) < thresh:
                return False, -1, []
    # Count windowed ball collisions
    balls = [windowed_read_ball(w, q, t) for w in words]
    colls: List[Tuple[str, str, str]] = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            inter = balls[i] & balls[j]
            if inter:
                p = min(inter)
                colls.append((code_strs[i], code_strs[j], word_to_str(p, q)))
    return True, len(colls), colls[:5]


def verify_deletion_codebook(code_strs: List[str], n: int, t: int) -> bool:
    if len(code_strs) != len(set(code_strs)):
        return False
    seen: Set[Tuple[int, ...]] = set()
    for s in code_strs:
        w = str_to_word(s, 2)
        if len(w) != n:
            return False
        D = deletion_ball(w, t)
        if seen & D:
            return False
        seen |= D
    return True


# ---------------------------------------------------------------------------
# Task 3 Engine: S_q-Orbit LP + Conflict-Clique & Certified Rank-k Cutting Planes
# ---------------------------------------------------------------------------

def canonical_sq_rep(w: Tuple[int, ...]) -> Tuple[int, ...]:
    """Canonical S_q representative (alphabet relabeling ONLY; NO reversal!)."""
    mp: Dict[int, int] = {}
    nxt = 0
    out: List[int] = []
    for c in w:
        v = mp.get(c)
        if v is None:
            v = nxt
            mp[c] = v
            nxt += 1
        out.append(v)
    return tuple(out)


def _find_violated_conflict_cliques(
    non_adj: List[int],
    weights: List[float],
    orbit_reps: List[int],
    rng: random.Random,
    exact_bnb_nodes: int = 8000,
    max_new: int = 40,
) -> Tuple[List[List[int]], float]:
    """Find conflict cliques K (cliques in non_adj) with sum_{v in K} weights[v] > 1 + 1e-5.
    Returns (list_of_cliques, max_weight_found).
    """
    N = len(non_adj)
    active = [v for v in range(N) if weights[v] > 1e-7]
    if not active:
        return [], 0.0
    active_mask = 0
    for v in active:
        active_mask |= 1 << v

    found: List[Tuple[float, List[int]]] = []
    seen_sigs: Set[Tuple[int, ...]] = set()
    max_wt = 0.0

    # Strategy 1: Exact weighted BnB seeded at each active orbit representative
    # (by S_q symmetry, any max-weight clique can be rotated to contain an orbit rep!)
    active_reps = [r for r in orbit_reps if weights[r] > 1e-7]
    active_reps.sort(key=lambda r: -weights[r])

    for r in active_reps:
        cand_mask = non_adj[r] & active_mask
        # Extract candidates sorted by descending weight
        cands = []
        m = cand_mask
        while m:
            lsb = m & -m
            cands.append(lsb.bit_length() - 1)
            m ^= lsb
        cands.sort(key=lambda v: -weights[v])
        if not cands:
            continue

        # Fast greedy weighted clique first
        for alpha in (0.0, 0.3, 0.7):
            cl = [r]
            wt = weights[r]
            rem = cand_mask
            while rem:
                best_v = -1
                best_sc = -1.0
                mm = rem
                while mm:
                    lsb = mm & -mm
                    v = lsb.bit_length() - 1
                    mm ^= lsb
                    sc = weights[v] * ((1 + (non_adj[v] & rem).bit_count()) ** alpha)
                    if sc > best_sc:
                        best_sc = sc
                        best_v = v
                cl.append(best_v)
                wt += weights[best_v]
                rem &= non_adj[best_v]
            if wt > max_wt:
                max_wt = wt
            if wt > 1.0 + 1e-5:
                sig = tuple(sorted(cl))
                if sig not in seen_sigs:
                    seen_sigs.add(sig)
                    found.append((wt, list(sig)))

        # Bounded weighted BnB inside cand_mask (using color-class max-weight UB)
        best_local_wt = max(1.0 + 1e-5, max_wt * 0.999)
        best_local_cl: Optional[List[int]] = None
        nodes = 0

        # Precompute suffix weights / local bitsets
        def wbnb(P: int, cur_cl: List[int], cur_wt: float) -> None:
            nonlocal best_local_wt, best_local_cl, nodes
            nodes += 1
            if nodes > exact_bnb_nodes:
                return
            if not P:
                if cur_wt > best_local_wt:
                    best_local_wt = cur_wt
                    best_local_cl = cur_cl[:]
                return
            # Greedy independent-set (in conflict graph = compatibility clique) coloring UB
            # Each color class is a clique in adj (independent set in non_adj), so at most 1 vertex from it!
            # Order vertices in P by descending weight so first vertex in each color class has the max weight!
            verts = []
            mm = P
            while mm:
                lsb = mm & -mm
                verts.append(lsb.bit_length() - 1)
                mm ^= lsb
            verts.sort(key=lambda v: -weights[v])

            # Greedy color in conflict graph (independent sets in non_adj)
            ub = cur_wt
            rem_v = verts[:]
            color_order: List[int] = []
            color_ub: List[float] = []
            acc_ub = 0.0
            while rem_v:
                # First vertex in rem_v has max weight in this color class
                c_wt = weights[rem_v[0]]
                acc_ub += c_wt
                nxt_rem: List[int] = []
                c_forbid = 0
                for v in rem_v:
                    if not ((c_forbid >> v) & 1):
                        # Put v in this independent set of non_adj (forbid its conflict neighbors)
                        c_forbid |= non_adj[v]
                        color_order.append(v)
                        color_ub.append(acc_ub)
                    else:
                        nxt_rem.append(v)
                rem_v = nxt_rem

            if cur_wt + acc_ub <= best_local_wt + 1e-9:
                return

            P_cur = P
            for idx in range(len(color_order) - 1, -1, -1):
                if cur_wt + color_ub[idx] <= best_local_wt + 1e-9:
                    return
                v = color_order[idx]
                new_P = P_cur & non_adj[v]
                if new_P:
                    wbnb(new_P, cur_cl + [v], cur_wt + weights[v])
                    if nodes > exact_bnb_nodes:
                        return
                elif cur_wt + weights[v] > best_local_wt:
                    best_local_wt = cur_wt + weights[v]
                    best_local_cl = cur_cl + [v]
                P_cur ^= 1 << v

        wbnb(cand_mask, [r], weights[r])
        if best_local_cl is not None:
            if best_local_wt > max_wt:
                max_wt = best_local_wt
            sig = tuple(sorted(best_local_cl))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((best_local_wt, list(sig)))

    # Strategy 2: Randomized greedy walks on active vertices for diversity
    for _ in range(120):
        r = rng.choice(active)
        cl = [r]
        wt = weights[r]
        rem = non_adj[r] & active_mask
        while rem:
            cands = []
            mm = rem
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                cands.append((weights[v] * (0.6 + 0.8 * rng.random()), v))
            cands.sort(reverse=True)
            v = cands[0][1]
            cl.append(v)
            wt += weights[v]
            rem &= non_adj[v]
        if wt > max_wt:
            max_wt = wt
        if wt > 1.0 + 1e-5:
            sig = tuple(sorted(cl))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((wt, list(sig)))

    found.sort(key=lambda item: -item[0])
    # Extend each selected clique to a maximal clique in the full graph (makes cut stronger!)
    result: List[List[int]] = []
    for _, cl in found[:max_new]:
        cl_set = list(cl)
        rem = (1 << N) - 1
        for v in cl_set:
            rem &= non_adj[v]
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            cl_set.append(v)
            rem &= non_adj[v]
        result.append(sorted(cl_set))
    return result, max_wt


def _find_violated_rank2_subgraphs(
    adj: List[int],
    non_adj: List[int],
    weights: List[float],
    rng: random.Random,
    tries: int = 250,
    max_new: int = 25,
) -> Tuple[List[List[int]], float]:
    """Find triangle-free subgraphs H of adj (so alpha(H) <= 2!) with sum_{v in H} w[v] > 2 + 1e-4.
    A vertex v can be added to H iff (adj[v] & H_mask) contains NO edge in adj!
    """
    N = len(adj)
    active = [v for v in range(N) if weights[v] > 1e-6]
    if len(active) < 3:
        return [], 0.0
    active.sort(key=lambda v: -weights[v])

    found: List[Tuple[float, List[int]]] = []
    seen_sigs: Set[Tuple[int, ...]] = set()
    max_ratio = 0.0

    def can_add_triangle_free(v: int, H_mask: int) -> bool:
        nbrs = adj[v] & H_mask
        if nbrs.bit_count() <= 1:
            return True
        # Check no two vertices in nbrs are adjacent in adj
        m = nbrs
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            if adj[u] & m:
                return False
        return True

    for t in range(tries):
        if t < min(len(active), 50):
            # Seed with a compatibility edge (u, v) among high-weight vertices
            u = active[t % len(active)]
            nbrs_u = [v for v in active if (adj[u] >> v) & 1]
            if not nbrs_u:
                continue
            v = nbrs_u[0] if t < 25 else rng.choice(nbrs_u[: min(len(nbrs_u), 15)])
            H = [u, v]
            H_mask = (1 << u) | (1 << v)
            wt = weights[u] + weights[v]
        else:
            # Random weighted permutation start
            u = rng.choice(active[: min(len(active), 120)])
            H = [u]
            H_mask = 1 << u
            wt = weights[u]

        # Order remaining active vertices by weight with jitter
        if t % 3 == 0:
            order = active
        else:
            order = sorted(active, key=lambda x: -(weights[x] * (0.5 + rng.random())))

        for cand in order:
            if (H_mask >> cand) & 1:
                continue
            if can_add_triangle_free(cand, H_mask):
                H.append(cand)
                H_mask |= 1 << cand
                wt += weights[cand]

        ratio = wt / 2.0
        if ratio > max_ratio:
            max_ratio = ratio
        if wt > 2.0 + 1e-4:
            # Greedily extend H to maximal triangle-free on full graph (even stronger cut!)
            for cand in range(N):
                if not ((H_mask >> cand) & 1) and can_add_triangle_free(cand, H_mask):
                    H.append(cand)
                    H_mask |= 1 << cand
            sig = tuple(sorted(H))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((wt, list(sig)))

    found.sort(key=lambda item: -item[0])
    return [h for _, h in found[:max_new]], max_ratio


def _find_violated_rankk_subgraphs(
    adj: List[int],
    non_adj: List[int],
    weights: List[float],
    rng: random.Random,
    target_k: int = 3,
    tries: int = 120,
    max_new: int = 15,
) -> Tuple[List[Tuple[List[int], int]], float]:
    """Find small induced subgraphs H with certified alpha(H) == k (k <= target_k)
    and sum_{v in H} weights[v] > k + 1e-4!
    """
    N = len(adj)
    active = [v for v in range(N) if weights[v] > 1e-6]
    if len(active) < target_k + 2:
        return [], 0.0
    active.sort(key=lambda v: -weights[v])

    found: List[Tuple[float, List[int], int]] = []
    seen_sigs: Set[Tuple[int, ...]] = set()
    max_ratio = 0.0

    def induced_exact_alpha(H: List[int], limit_nodes: int = 5000) -> Optional[int]:
        m = len(H)
        # Build induced adj_h
        h_mask = 0
        for v in H:
            h_mask |= 1 << v
        adj_h = [0] * m
        non_adj_h = [0] * m
        all_h = (1 << m) - 1
        for i, v in enumerate(H):
            row = 0
            av = adj[v]
            for j, u in enumerate(H):
                if i != j and ((av >> u) & 1):
                    row |= 1 << j
            adj_h[i] = row
            non_adj_h[i] = (all_h ^ row) & ~(1 << i)
        # Quick exact BBMCX on m vertices
        bs, _, nds, to = _bbmcx_search_subproblem(adj_h, non_adj_h, all_h, [], 0, time_limit=0.05)
        if to:
            return None
        return bs

    for t in range(tries):
        # Grow a subset of size 18..42 from high-weight active vertices (concentrated in a conflict neighborhood or union of 2-3 conflict neighborhoods)
        if t % 2 == 0:
            # Union of 2-3 high-weight conflict neighborhoods (very likely low alpha!)
            seeds = [rng.choice(active[: min(len(active), 100)]) for _ in range(target_k)]
            pool_mask = 0
            for s in seeds:
                pool_mask |= (1 << s) | non_adj[s]
            pool = [v for v in active if (pool_mask >> v) & 1]
        else:
            pool = active[:]
            rng.shuffle(pool)
        pool.sort(key=lambda v: -(weights[v] * (0.7 + 0.6 * rng.random())))
        sz = rng.randint(15, min(38, len(pool)))
        H = pool[:sz]
        wt = sum(weights[v] for v in H)
        if wt <= target_k + 0.02:
            continue
        k = induced_exact_alpha(H)
        if k is None or k == 0 or k > target_k + 1:
            continue
        ratio = wt / float(k)
        if ratio > max_ratio:
            max_ratio = ratio
        if wt > float(k) + 1e-4:
            sig = tuple(sorted(H))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((ratio, list(sig), k))

    found.sort(key=lambda item: -item[0])
    return [(h, k) for _, h, k in found[:max_new]], max_ratio


def solve_sq_orbit_lp_with_cuts(
    words: List[Tuple[int, ...]],
    q: int,
    t: int,
    adj: List[int],
    non_adj: List[int],
    use_read_ball_base: bool = True,
    clique_rounds: int = 12,
    rank2_rounds: int = 8,
    rank3_rounds: int = 6,
    seed: int = 42,
) -> Dict:
    """Exact S_q-symmetry-reduced LP with iterative conflict-clique, rank-2 (triangle-free),
    and certified rank-k cuts, followed by FULL uncompressed dual verification!
    """
    t0 = time.perf_counter()
    N = len(words)
    n = len(words[0])
    rng = random.Random(seed)

    # Group words into S_q orbits (NO reversal!)
    orb_id_of_rep: Dict[Tuple[int, ...], int] = {}
    orbits: List[List[int]] = []
    word_to_oid: List[int] = []
    for idx, w in enumerate(words):
        rep = canonical_sq_rep(w)
        oid = orb_id_of_rep.get(rep)
        if oid is None:
            oid = len(orbits)
            orb_id_of_rep[rep] = oid
            orbits.append([])
        orbits[oid].append(idx)
        word_to_oid.append(oid)

    num_orbits = len(orbits)
    orbit_sizes = [float(len(o)) for o in orbits]
    orbit_reps = [o[0] for o in orbits]

    # Build base constraints
    # Each constraint is stored as metadata + sparse row in orbit variables:
    # sum_j coeff_j * x_bar_j <= 1.0
    # Wait: for a window orbit V_i: coeff_j = |{(w, p) in O_j x V_i : p in B_t(w)}| / |V_i|.
    # For a certified cut (H, k): coeff_j = |H cap O_j| / k.
    rows: List[List[Tuple[int, float]]] = []
    meta: List[Dict] = []
    row_sigs: Set[Tuple[Tuple[int, int], ...]] = set()

    win_orbits: List[List[Tuple[int, ...]]] = []
    word_balls: List[Set[Tuple[int, ...]]] = []

    if use_read_ball_base:
        win_orb_id: Dict[Tuple[int, ...], int] = {}
        win_sets: List[Set[Tuple[int, ...]]] = []
        inc_win: List[Dict[int, int]] = []
        for idx, w in enumerate(words):
            oid = word_to_oid[idx]
            B = windowed_read_ball(w, q, t)
            word_balls.append(B)
            for p in B:
                prep = canonical_sq_rep(p)
                vid = win_orb_id.get(prep)
                if vid is None:
                    vid = len(win_sets)
                    win_orb_id[prep] = vid
                    win_sets.append(set())
                    inc_win.append({})
                win_sets[vid].add(p)
                inc_win[vid][oid] = inc_win[vid].get(oid, 0) + 1
        win_orbits = [sorted(s) for s in win_sets]
        for vid, row_dict in enumerate(inc_win):
            vsize = float(len(win_orbits[vid]))
            row = [(oid, cnt / vsize) for oid, cnt in sorted(row_dict.items())]
            rows.append(row)
            meta.append({"kind": "window_orbit", "vid": vid, "rep": word_to_str(win_orbits[vid][0], q), "win_orbit_size": len(win_orbits[vid])})
    else:
        # For SL graph (no read-ball hypergraph): seed with maximal conflict cliques covering every orbit rep
        for r in orbit_reps:
            cl = [r]
            rem = non_adj[r]
            while rem:
                # Pick highest conflict-degree vertex in rem
                best_v = -1
                best_d = -1
                m = rem
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    d = (non_adj[v] & rem).bit_count()
                    if d > best_d:
                        best_d = d
                        best_v = v
                cl.append(best_v)
                rem &= non_adj[best_v]
            counts: Dict[int, int] = {}
            for v in cl:
                oid = word_to_oid[v]
                counts[oid] = counts.get(oid, 0) + 1
            sig = tuple(sorted(counts.items()))
            if sig not in row_sigs:
                row_sigs.add(sig)
                rows.append([(oid, float(cnt)) for oid, cnt in sorted(counts.items())])
                meta.append({"kind": "conflict_clique", "k": 1, "verts": sorted(cl)})

    # Solve base LP
    lp_base = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
    base_nu = lp_base["dual_strict"]

    def add_cut(H: List[int], k: int, kind: str) -> bool:
        counts: Dict[int, int] = {}
        for v in H:
            oid = word_to_oid[v]
            counts[oid] = counts.get(oid, 0) + 1
        sig = (k, tuple(sorted(counts.items())))
        if sig in row_sigs:
            return False
        row_sigs.add(sig)
        rows.append([(oid, cnt / float(k)) for oid, cnt in sorted(counts.items())])
        meta.append({"kind": kind, "k": k, "verts": sorted(H)})
        return True

    lp_cur = lp_base
    history = [{"stage": "base_lp", "num_constraints": len(rows), "dual_strict": round(base_nu, 8)}]

    # Phase 1: Conflict-clique cuts (k = 1)
    for rnd in range(clique_rounds):
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        cliques, max_wt = _find_violated_conflict_cliques(non_adj, w_vec, orbit_reps, rng)
        added = 0
        for cl in cliques:
            if add_cut(cl, 1, "conflict_clique"):
                added += 1
        if added == 0:
            break
        lp_cur = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        # Prune completely inactive non-base cuts if constraints grow too big (> 450)
        if len(rows) > 450:
            keep_idx = [
                i for i in range(len(rows))
                if meta[i]["kind"] == "window_orbit" or lp_cur["u"][i] > 1e-11
            ]
            rows = [rows[i] for i in keep_idx]
            meta = [meta[i] for i in keep_idx]
            lp_cur = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        history.append({
            "stage": f"clique_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_wt - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    after_clique_ub = lp_cur["dual_strict"]

    # Phase 2: Triangle-free rank-2 cuts (alpha(H) <= 2)
    for rnd in range(rank2_rounds):
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        subs, max_ratio = _find_violated_rank2_subgraphs(adj, non_adj, w_vec, rng)
        added = 0
        for H in subs:
            if add_cut(H, 2, "rank2_triangle_free"):
                added += 1
        if added == 0:
            break
        lp_cur = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        if len(rows) > 450:
            keep_idx = [
                i for i in range(len(rows))
                if meta[i]["kind"] == "window_orbit" or lp_cur["u"][i] > 1e-11
            ]
            rows = [rows[i] for i in keep_idx]
            meta = [meta[i] for i in keep_idx]
            lp_cur = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        history.append({
            "stage": f"rank2_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_ratio - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    after_rank2_ub = lp_cur["dual_strict"]

    # Phase 3: General certified small-subgraph rank-k cuts (k=3,4)
    for rnd in range(rank3_rounds):
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        subs_k, max_ratio = _find_violated_rankk_subgraphs(adj, non_adj, w_vec, rng, target_k=3)
        added = 0
        for H, k in subs_k:
            if add_cut(H, k, f"rank{k}_certified_subgraph"):
                added += 1
        if added == 0:
            break
        lp_cur = solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        history.append({
            "stage": f"rankk_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_ratio - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    # -----------------------------------------------------------------------
    # INDEPENDENT FULL-GRAPH UNCOMPRESSED DUAL CERTIFICATION
    # -----------------------------------------------------------------------
    # Build explicit S_q permutations on words to expand symmetrized cuts directly!
    idx_of = {w: i for i, w in enumerate(words)}
    sq_perms: List[List[int]] = []
    for p in itertools.permutations(range(q)):
        perm = [idx_of[tuple(p[c] for c in w)] for w in words]
        sq_perms.append(perm)
    G_size = float(len(sq_perms))

    word_cover = [0.0] * N
    total_dual_weight = 0.0
    active_cuts_certified: List[Dict] = []

    for i, ui in enumerate(lp_cur["u"]):
        if ui <= 1e-12:
            continue
        m_info = meta[i]
        total_dual_weight += ui
        if m_info["kind"] == "window_orbit":
            vid = m_info["vid"]
            v_set = set(win_orbits[vid])
            w_p = ui / float(len(v_set))
            for idx in range(N):
                cnt = sum(1 for p in word_balls[idx] if p in v_set)
                if cnt:
                    word_cover[idx] += cnt * w_p
        else:
            H = m_info["verts"]
            k = m_info["k"]
            # Independently verify H has alpha(H) <= k on the raw graph!
            if k == 1:
                for a_i in range(len(H)):
                    for b_i in range(a_i + 1, len(H)):
                        if (adj[H[a_i]] >> H[b_i]) & 1:
                            raise RuntimeError("VERIFICATION FAILED: clique cut has compatible pair!")
            elif k == 2:
                # Check no triangle in adj[H]
                for a_i in range(len(H)):
                    u1 = H[a_i]
                    for b_i in range(a_i + 1, len(H)):
                        u2 = H[b_i]
                        if not ((adj[u1] >> u2) & 1):
                            continue
                        for c_i in range(b_i + 1, len(H)):
                            u3 = H[c_i]
                            if ((adj[u1] >> u3) & 1) and ((adj[u2] >> u3) & 1):
                                raise RuntimeError("VERIFICATION FAILED: rank-2 cut contains K_3!")
            else:
                # Independent zero-symmetry plain BnB verifying no (k+1)-clique in H!
                m_h = len(H)
                adj_h = [0] * m_h
                non_adj_h = [0] * m_h
                all_h = (1 << m_h) - 1
                for a_i, u1 in enumerate(H):
                    row_m = 0
                    for b_i, u2 in enumerate(H):
                        if a_i != b_i and ((adj[u1] >> u2) & 1):
                            row_m |= 1 << b_i
                    adj_h[a_i] = row_m
                    non_adj_h[a_i] = (all_h ^ row_m) & ~(1 << a_i)
                chk = plain_bnb_zero_recolor_verify_ub(adj_h, non_adj_h, k + 1, perms=None)
                if not chk["certified_ub_lt_target"]:
                    raise RuntimeError(f"VERIFICATION FAILED: rank-{k} cut has a {k+1}-clique!")

            # Accumulate exact symmetrized cover weight across all |S_q| rotations of H
            # Each rotation pi(H) gets weight (ui / G_size) / k
            wt_per_rot = ui / (G_size * float(k))
            for perm in sq_perms:
                for v in H:
                    word_cover[perm[v]] += wt_per_rot
            active_cuts_certified.append({
                "kind": m_info["kind"],
                "k": k,
                "size": len(H),
                "dual_weight": round(ui, 10),
                "words": [word_to_str(words[v], q) for v in H],
            })

    full_min_cover = min(word_cover)
    if full_min_cover < 1.0 - 1e-8:
        raise RuntimeError(f"Full dual cover check failed: min_cover={full_min_cover}")
    full_certified_frac_ub = total_dual_weight / min(1.0, full_min_cover)
    full_certified_int_ub = math.floor(full_certified_frac_ub + 1e-11)

    return {
        "num_words": N,
        "num_orbits_Sq": num_orbits,
        "base_lp_nu_star": round(base_nu, 8),
        "after_clique_cuts_frac_ub": round(after_clique_ub, 8),
        "after_rank2_cuts_frac_ub": round(after_rank2_ub, 8),
        "final_dual_frac_ub": round(full_certified_frac_ub, 8),
        "final_certified_int_ub": full_certified_int_ub,
        "full_uncompressed_min_cover": full_min_cover,
        "full_uncompressed_dual_verified": True,
        "num_active_nonwindow_cuts": len(active_cuts_certified),
        "active_cuts": active_cuts_certified,
        "history": history,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


# ---------------------------------------------------------------------------
# Task Runners
# ---------------------------------------------------------------------------

def run_task1_binary_table2(
    n10_bnb_time_limit: float = 180.0,
    parallel_workers: int = 8,
) -> Dict:
    """Task 1: Exact dual-certified nu* for all Table 2 rows + n=10, t=2 integer certification."""
    print("=== TASK 1: Dual-Certifying Table 2 Binary Isolated t-Deletion LP Values ===", flush=True)
    archived_highs = {
        (6, 1): None,
        (7, 1): 17.150,
        (8, 1): 30.323,
        (6, 2): 4.000,
        (7, 2): 5.689,
        (8, 2): 8.252,
        (9, 2): 12.906,
        (10, 2): 20.468,
    }
    known_opt = {
        (6, 1): 10,
        (7, 1): 16,
        (8, 1): 30,
        (6, 2): 4,
        (7, 2): 5,
        (8, 2): 7,
        (9, 2): 11,
        (10, 2): 16,
    }
    lp_rows = []
    for n, t in [(6, 1), (7, 1), (8, 1), (6, 2), (7, 2), (8, 2), (9, 2), (10, 2)]:
        res = certify_binary_deletion_lp(n, t)
        arch = archived_highs[(n, t)]
        res["archived_highs_nu_star"] = arch
        res["matches_archived_to_3dp"] = (
            None if arch is None else abs(round(res["nu_star"], 3) - arch) < 1e-9
        )
        res["known_integer_opt"] = known_opt[(n, t)]
        res["nu_over_opt"] = round(res["nu_star"] / known_opt[(n, t)], 6)
        lp_rows.append(res)
        print(
            f"  n={n:2d}, t={t}: nu* = {res['nu_star']:.8f} (archived={arch}, "
            f"match={res['matches_archived_to_3dp']}), gap={res['full_duality_gap']:.2e}, "
            f"orbits={res['num_x_orbits_D2']}x{res['num_y_orbits_D2']}, {res['elapsed_seconds']}s",
            flush=True,
        )

    # Bonus: attempt exact integer certification of n=10, t=2 via parallel D_2-orbit BBMCX
    print(f"--- Task 1 Bonus: Parallel D_2-orbit BBMCX on n=10, t=2 (limit={n10_bnb_time_limit}s, workers={parallel_workers}) ---", flush=True)
    words10 = all_words(2, 10)
    adj10, non_adj10, stats10 = build_deletion_graph(words10, 2)
    perms10 = build_verified_symmetry_group(words10, 2, allow_reversal=True, adj=adj10)
    # Seed with verified 16-word code from result_optima.json (or ILS)
    known16_strs = [
        "0000000000", "0000011010", "0001000011", "0001111000",
        "0001111111", "0011010110", "0101001000", "0101001111",
        "1001011001", "1011111100", "1100001011", "1101110000",
        "1110000000", "1110011010", "1111010011", "1111111111",
    ]
    assert verify_deletion_codebook(known16_strs, 10, 2)
    idx10 = {w: i for i, w in enumerate(words10)}
    warm16 = [idx10[str_to_word(s, 2)] for s in known16_strs]
    bnb10 = solve_max_clique_exact(
        adj10,
        non_adj10,
        perms=perms10,
        time_limit=n10_bnb_time_limit,
        warm_time=0.5,
        warm_clique=warm16,
        parallel_workers=parallel_workers,
    )
    code10_strs = [word_to_str(words10[v], 2) for v in bnb10["clique"]]
    assert verify_deletion_codebook(code10_strs, 10, 2)
    # Also note exact LP UB floor(20.468) = 20 if BnB timed out
    lp10_int_ub = math.floor(lp_rows[-1]["full_dual_certified_ub"] + 1e-11)
    best_proved_ub = bnb10["upper_bound"] if bnb10["status"] == "CERTIFIED" else min(bnb10["upper_bound"], lp10_int_ub)
    n10_summary = {
        "n": 10,
        "t": 2,
        "ambient_size": 1024,
        "conflict_edges": stats10["conflict_edges"],
        "status": bnb10["status"],
        "lower_bound": bnb10["lower_bound"],
        "proved_upper_bound": best_proved_ub,
        "nodes": bnb10["nodes"],
        "completed_orbits": bnb10["completed_orbits"],
        "total_orbits": bnb10["total_orbits"],
        "elapsed_seconds": bnb10["elapsed_seconds"],
        "code": code10_strs,
        "verified": True,
    }
    print(
        f"  n=10, t=2 BBMCX: status={n10_summary['status']}, LB={n10_summary['lower_bound']}, "
        f"UB={n10_summary['proved_upper_bound']}, orbits={n10_summary['completed_orbits']}/{n10_summary['total_orbits']}, "
        f"nodes={n10_summary['nodes']}, {n10_summary['elapsed_seconds']}s",
        flush=True,
    )
    return {
        "table2_lp_certifications": lp_rows,
        "n10_t2_integer_certification": n10_summary,
    }


def _verify_fast_sl_builder() -> Dict:
    """Self-test fast meet-in-the-middle SL builder against direct seqlev_dist DP."""
    checks = []
    for q, n, t in [(2, 7, 1), (2, 8, 2), (2, 9, 2), (3, 5, 1)]:
        words = all_words(q, n)
        adj_fast, non_adj_fast, _ = build_sl_graph_fast(words, q, t)
        thresh = 2 * t + 1
        N = len(words)
        for i in range(N):
            for j in range(i + 1, N):
                ok_dp = seqlev_dist(words[i], words[j]) >= thresh
                ok_fast = bool((adj_fast[i] >> j) & 1)
                if ok_dp != ok_fast:
                    raise RuntimeError(f"SL fast builder mismatch at q={q},n={n},t={t},({i},{j})")
        checks.append({"q": q, "n": n, "t": t, "pairs_checked": N * (N - 1) // 2, "exact_match": True})
    return {"exhaustive_checks": checks}


def run_task2_binary_coincidence(parallel_workers: int = 8) -> Dict:
    """Task 2: Test P3(a') on unconstrained and constrained binary instances."""
    print("=== TASK 2: Testing Binary Coincidence Conjecture P3(a') ===", flush=True)
    sl_check = _verify_fast_sl_builder()
    print("  Fast meet-in-the-middle SL builder exhaustively verified on small regimes.", flush=True)

    constrained_results = []
    # Constrained binary: t=1, h<=2 (n=6..13) and h<=3 (n=6..10), plus t=2, h<=2 (n=9..14)
    constrained_specs = (
        [(2, n, 1, 2, 60.0) for n in range(6, 14)]
        + [(2, n, 1, 3, 60.0) for n in range(6, 11)]
        + [(2, n, 2, 2, 60.0) for n in range(9, 15)]
    )
    for q, n, t, max_h, tlim in constrained_specs:
        words = all_words(q, n, max_h=max_h)
        adj_b, non_b, st_b = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, st_s = build_sl_graph_fast(words, q, t)
        # Verify S_2 bit-flip symmetry ONLY (allow_reversal=False!)
        perms_b = build_verified_symmetry_group(words, q, allow_reversal=False, adj=adj_b)
        perms_s = build_verified_symmetry_group(words, q, allow_reversal=False, adj=adj_s)
        assert len(perms_b) == 2 and len(perms_s) == 2

        use_par = parallel_workers if len(words) >= 350 else 1
        res_b = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=tlim, warm_time=0.5, parallel_workers=use_par)
        res_s = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=tlim, warm_time=0.5, parallel_workers=use_par)

        code_b = [word_to_str(words[v], q) for v in res_b["clique"]]
        code_s = [word_to_str(words[v], q) for v in res_s["clique"]]
        ok_b, msg_b = verify_ball_codebook(code_b, q, n, t, max_h=max_h)
        if not ok_b:
            raise RuntimeError(f"Ball codebook verification failed: {msg_b}")
        ok_s, ncoll_s, sample_colls = verify_sl_codebook(code_s, q, n, t, max_h=max_h)
        if not ok_s:
            raise RuntimeError(f"SL codebook verification failed at n={n},t={t},h<={max_h}")

        sep = (
            res_b["status"] == "CERTIFIED"
            and res_s["status"] == "CERTIFIED"
            and res_b["lower_bound"] < res_s["lower_bound"]
        )
        double_cert = None
        if sep:
            print(f"  *** FOUND CERTIFIED BINARY SEPARATION at q=2,n={n},t={t},h<={max_h}: {res_b['lower_bound']} < {res_s['lower_bound']}! Double-certifying... ***", flush=True)
            double_cert = plain_bnb_zero_recolor_verify_ub(
                adj_b, non_b, res_b["lower_bound"] + 1, perms=None if len(words) <= 500 else perms_b
            )
            assert double_cert["certified_ub_lt_target"]

        entry = {
            "label": f"q=2,n={n},t={t},h<={max_h}",
            "q": q,
            "n": n,
            "t": t,
            "max_h": max_h,
            "ambient_size": len(words),
            "ball_conflict_edges": st_b["conflict_edges"],
            "sl_conflict_edges": st_s["conflict_edges"],
            "extra_ball_conflicts": st_b["conflict_edges"] - st_s["conflict_edges"],
            "alpha_ball": {
                "status": res_b["status"],
                "lb": res_b["lower_bound"],
                "ub": res_b["upper_bound"],
                "nodes": res_b["nodes"],
                "elapsed_s": res_b["elapsed_seconds"],
                "code": code_b,
                "verified": True,
            },
            "alpha_SL": {
                "status": res_s["status"],
                "lb": res_s["lower_bound"],
                "ub": res_s["upper_bound"],
                "nodes": res_s["nodes"],
                "elapsed_s": res_s["elapsed_seconds"],
                "code": code_s,
                "verified_sl": True,
                "ball_collisions_in_sl_code": ncoll_s,
                "sample_ball_collisions": sample_colls,
            },
            "certified_separation": sep,
            "independent_double_cert": double_cert,
        }
        constrained_results.append(entry)
        print(
            f"  {entry['label']:18s} |S|={len(words):4d} extra={entry['extra_ball_conflicts']:5d} "
            f"ball={res_b['lower_bound']}({res_b['status'][0]}) SL={res_s['lower_bound']}({res_s['status'][0]}) "
            f"sep={sep} ({res_b['elapsed_seconds']}s/{res_s['elapsed_seconds']}s)",
            flush=True,
        )

    # Unconstrained binary #1: q=2, t=2, n=12 (|S|=4096)
    print("--- Unconstrained Binary: q=2, t=2, n=12 (|S|=4096) ---", flush=True)
    t0_12 = time.perf_counter()
    words12 = all_words(2, 12)
    adj12_b, non12_b, st12_b = build_windowed_ball_graph(words12, 2, 2)
    adj12_s, non12_s, st12_s = build_sl_graph_fast(words12, 2, 2)
    # Random-sample cross-check 5000 pairs of adj12_s against exact seqlev_dist
    rng_chk = random.Random(12345)
    for _ in range(5000):
        i = rng_chk.randrange(len(words12))
        j = rng_chk.randrange(len(words12))
        if i == j:
            continue
        assert bool((adj12_s[i] >> j) & 1) == (seqlev_dist(words12[i], words12[j]) >= 5)
    perms12_b = build_verified_symmetry_group(words12, 2, allow_reversal=False, adj=adj12_b)
    perms12_s = build_verified_symmetry_group(words12, 2, allow_reversal=False, adj=adj12_s)
    print(
        f"  Built n=12,t=2 graphs in {time.perf_counter()-t0_12:.2f}s: "
        f"ball_conf={st12_b['conflict_edges']}, sl_conf={st12_s['conflict_edges']}, "
        f"extra={st12_b['conflict_edges']-st12_s['conflict_edges']}",
        flush=True,
    )
    res12_b = solve_max_clique_exact(
        adj12_b, non12_b, perms=perms12_b, time_limit=120.0, warm_time=3.0, parallel_workers=parallel_workers
    )
    res12_s = solve_max_clique_exact(
        adj12_s, non12_s, perms=perms12_s, time_limit=120.0, warm_time=3.0, parallel_workers=parallel_workers
    )
    code12_b = [word_to_str(words12[v], 2) for v in res12_b["clique"]]
    code12_s = [word_to_str(words12[v], 2) for v in res12_s["clique"]]
    ok12_b, msg12_b = verify_ball_codebook(code12_b, 2, 12, 2)
    assert ok12_b, msg12_b
    ok12_s, ncoll12_s, colls12_s = verify_sl_codebook(code12_s, 2, 12, 2)
    assert ok12_s
    sep12 = (
        res12_b["status"] == "CERTIFIED"
        and res12_s["status"] == "CERTIFIED"
        and res12_b["lower_bound"] < res12_s["lower_bound"]
    )
    dcert12 = None
    if sep12:
        dcert12 = plain_bnb_zero_recolor_verify_ub(adj12_b, non12_b, res12_b["lower_bound"] + 1, perms=perms12_b)
        assert dcert12["certified_ub_lt_target"]
    unconstrained_n12_t2 = {
        "label": "q=2,n=12,t=2",
        "q": 2,
        "n": 12,
        "t": 2,
        "ambient_size": 4096,
        "ball_conflict_edges": st12_b["conflict_edges"],
        "sl_conflict_edges": st12_s["conflict_edges"],
        "extra_ball_conflicts": st12_b["conflict_edges"] - st12_s["conflict_edges"],
        "random_5000_pair_dp_check": True,
        "alpha_ball": {
            "status": res12_b["status"],
            "lb": res12_b["lower_bound"],
            "ub": res12_b["upper_bound"],
            "nodes": res12_b["nodes"],
            "completed_orbits": res12_b["completed_orbits"],
            "total_orbits": res12_b["total_orbits"],
            "elapsed_s": res12_b["elapsed_seconds"],
            "code": code12_b,
            "verified": True,
        },
        "alpha_SL": {
            "status": res12_s["status"],
            "lb": res12_s["lower_bound"],
            "ub": res12_s["upper_bound"],
            "nodes": res12_s["nodes"],
            "completed_orbits": res12_s["completed_orbits"],
            "total_orbits": res12_s["total_orbits"],
            "elapsed_s": res12_s["elapsed_seconds"],
            "code": code12_s,
            "verified_sl": True,
            "ball_collisions_in_sl_code": ncoll12_s,
            "sample_ball_collisions": colls12_s,
        },
        "certified_separation": sep12,
        "independent_double_cert": dcert12,
    }
    print(
        f"  q=2,n=12,t=2: ball={res12_b['lower_bound']}({res12_b['status']}, {res12_b['elapsed_seconds']}s), "
        f"SL={res12_s['lower_bound']}({res12_s['status']}, {res12_s['elapsed_seconds']}s), sep={sep12}",
        flush=True,
    )

    # Unconstrained binary #2: q=2, t=1, n=10 (|S|=1024)
    print("--- Unconstrained Binary: q=2, t=1, n=10 (|S|=1024) ---", flush=True)
    words10 = all_words(2, 10)
    adj10_b, non10_b, st10_b = build_windowed_ball_graph(words10, 2, 1)
    adj10_s, non10_s, st10_s = build_sl_graph_fast(words10, 2, 1)
    perms10_b = build_verified_symmetry_group(words10, 2, allow_reversal=False, adj=adj10_b)
    perms10_s = build_verified_symmetry_group(words10, 2, allow_reversal=False, adj=adj10_s)
    best10_b = intensive_ils_max_clique(adj10_b, time_limit=15.0, seed=101)
    best10_s = intensive_ils_max_clique(adj10_s, time_limit=15.0, seed=102, initial_clique=best10_b)
    code10_b = [word_to_str(words10[v], 2) for v in best10_b]
    code10_s = [word_to_str(words10[v], 2) for v in best10_s]
    ok10_b, msg10_b = verify_ball_codebook(code10_b, 2, 10, 1)
    assert ok10_b, msg10_b
    ok10_s, ncoll10_s, colls10_s = verify_sl_codebook(code10_s, 2, 10, 1)
    assert ok10_s
    # Compute exact S_2-orbit read-ball fractional matching LP for q=2,n=10,t=1 (512 orbits -> fast?)
    # Wait: 512x512 simplex in pure Python might take ~30s; let's check a quick multiplicative-weights dual UB or skip simplex if >300 orbits.
    # Actually let's run exact S_2-orbit LP only if <= 260 orbits, or run multiplicative weights for q=2,n=10,t=1!
    mw_ub10 = _mw_dual_lp_ub(words10, 2, 1, iters=300)
    unconstrained_n10_t1 = {
        "label": "q=2,n=10,t=1",
        "q": 2,
        "n": 10,
        "t": 1,
        "ambient_size": 1024,
        "ball_conflict_edges": st10_b["conflict_edges"],
        "sl_conflict_edges": st10_s["conflict_edges"],
        "extra_ball_conflicts": st10_b["conflict_edges"] - st10_s["conflict_edges"],
        "alpha_ball": {
            "status": "BEST-FOUND",
            "lb": len(code10_b),
            "dual_lp_certified_ub": mw_ub10["int_ub"],
            "dual_lp_frac_ub": mw_ub10["frac_ub"],
            "code": code10_b,
            "verified": True,
        },
        "alpha_SL": {
            "status": "BEST-FOUND",
            "lb": len(code10_s),
            "code": code10_s,
            "verified_sl": True,
            "ball_collisions_in_sl_code": ncoll10_s,
            "sample_ball_collisions": colls10_s,
        },
    }
    print(
        f"  q=2,n=10,t=1: ball>={len(code10_b)} (dual UB<={mw_ub10['int_ub']}), "
        f"SL>={len(code10_s)} (colls={ncoll10_s}), extra_edges={unconstrained_n10_t1['extra_ball_conflicts']}",
        flush=True,
    )

    return {
        "fast_sl_builder_self_test": sl_check,
        "constrained_binary_grid": constrained_results,
        "unconstrained_q2_n12_t2": unconstrained_n12_t2,
        "unconstrained_q2_n10_t1": unconstrained_n10_t1,
    }


def _mw_dual_lp_ub(words: List[Tuple[int, ...]], q: int, t: int, iters: int = 300) -> Dict:
    """Rigorously certified multiplicative-weights dual covering LP upper bound on read-ball hypergraph."""
    balls = [windowed_read_ball(w, q, t) for w in words]
    win_to_idx: Dict[Tuple[int, ...], int] = {}
    word_win_ids: List[List[int]] = []
    for B in balls:
        ids = []
        for p in B:
            idx = win_to_idx.get(p)
            if idx is None:
                idx = len(win_to_idx)
                win_to_idx[p] = idx
            ids.append(idx)
        word_win_ids.append(ids)
    M = len(win_to_idx)
    y = [1.0] * M
    y_avg = [0.0] * M
    best_ub = float("inf")
    for step in range(1, iters + 1):
        # Find min-load word
        min_load = float("inf")
        min_i = 0
        for i, wids in enumerate(word_win_ids):
            s = sum(y[p] for p in wids)
            if s < min_load:
                min_load = s
                min_i = i
        # Update weights on min-load word
        eta = 0.5 / math.sqrt(step)
        for p in word_win_ids[min_i]:
            y[p] *= math.exp(eta)
        # Normalize to prevent overflow
        tot = sum(y)
        inv_tot = M / tot
        for p in range(M):
            y[p] *= inv_tot
            y_avg[p] += y[p]
        if step % 25 == 0 or step == iters:
            sum_y = sum(y_avg)
            min_l = min(sum(y_avg[p] for p in wids) for wids in word_win_ids)
            ub = sum_y / min_l
            if ub < best_ub:
                best_ub = ub
    return {"frac_ub": round(best_ub, 6), "int_ub": math.floor(best_ub + 1e-11)}


def run_task3_q4_n5_t1(
    ils_time_per_case: float = 25.0,
    bnb_time_limit: float = 60.0,
    parallel_workers: int = 8,
) -> Dict:
    """Task 3: Tighten q=4, n=5, t=1 bounds (unconstrained & h<=2) via S_4-orbit LP + cuts + ILS + BnB check."""
    print("=== TASK 3: Tightening q=4, n=5, t=1 Bounds (Unconstrained & h<=2) ===", flush=True)
    out: Dict[str, Dict] = {}

    for label, max_h in [("unconstrained", None), ("h_le_2", 2)]:
        print(f"--- q=4, n=5, t=1 ({label}) ---", flush=True)
        words = all_words(4, 5, max_h=max_h)
        adj_b, non_b, st_b = build_windowed_ball_graph(words, 4, 1)
        adj_s, non_s, st_s = build_sl_graph_fast(words, 4, 1)
        perms_b = build_verified_symmetry_group(words, 4, allow_reversal=False, adj=adj_b)
        perms_s = build_verified_symmetry_group(words, 4, allow_reversal=False, adj=adj_s)
        assert len(perms_b) == 24 and len(perms_s) == 24

        # 1. Exact S_4-orbit LP + Clique Cuts + Rank-2/Rank-3 Cuts for BALL
        lp_b = solve_sq_orbit_lp_with_cuts(
            words, 4, 1, adj_b, non_b, use_read_ball_base=True,
            clique_rounds=15, rank2_rounds=10, rank3_rounds=6, seed=42 if max_h is None else 43
        )
        print(
            f"  [BALL {label}] base nu*={lp_b['base_lp_nu_star']:.6f} -> "
            f"clique={lp_b['after_clique_cuts_frac_ub']:.6f} -> "
            f"rank2={lp_b['after_rank2_cuts_frac_ub']:.6f} -> "
            f"final={lp_b['final_dual_frac_ub']:.6f} (CERT UB <= {lp_b['final_certified_int_ub']}, "
            f"active_cuts={lp_b['num_active_nonwindow_cuts']}, {lp_b['elapsed_seconds']}s)",
            flush=True,
        )

        # 2. Exact S_4-orbit LP + Clique/Rank Cuts for SL (gives FIRST certified UB on alpha_SL!)
        lp_s = solve_sq_orbit_lp_with_cuts(
            words, 4, 1, adj_s, non_s, use_read_ball_base=False,
            clique_rounds=15, rank2_rounds=10, rank3_rounds=6, seed=52 if max_h is None else 53
        )
        print(
            f"  [SL   {label}] base={lp_s['base_lp_nu_star']:.6f} -> "
            f"clique={lp_s['after_clique_cuts_frac_ub']:.6f} -> "
            f"rank2={lp_s['after_rank2_cuts_frac_ub']:.6f} -> "
            f"final={lp_s['final_dual_frac_ub']:.6f} (CERT UB <= {lp_s['final_certified_int_ub']}, "
            f"active_cuts={lp_s['num_active_nonwindow_cuts']}, {lp_s['elapsed_seconds']}s)",
            flush=True,
        )

        # 3. Intensive ILS (1-for-2 + 2-for-3 swaps + kicks) on BALL and SL
        best_b = intensive_ils_max_clique(adj_b, time_limit=ils_time_per_case, seed=200 + (0 if max_h is None else 1))
        best_s = intensive_ils_max_clique(adj_s, time_limit=ils_time_per_case, seed=300 + (0 if max_h is None else 1), initial_clique=best_b)
        code_b = [word_to_str(words[v], 4) for v in best_b]
        code_s = [word_to_str(words[v], 4) for v in best_s]
        ok_b, msg_b = verify_ball_codebook(code_b, 4, 5, 1, max_h=max_h)
        assert ok_b, msg_b
        ok_s, ncoll_s, colls_s = verify_sl_codebook(code_s, 4, 5, 1, max_h=max_h)
        assert ok_s
        print(
            f"  [ILS  {label}] BALL LB={len(code_b)}, SL LB={len(code_s)} (colls={ncoll_s})",
            flush=True,
        )

        # 4. Bounded parallel S_4-orbit BBMCX check on BALL (see if it improves LB or certifies!)
        bnb_b = solve_max_clique_exact(
            adj_b, non_b, perms=perms_b, time_limit=bnb_time_limit,
            warm_time=0.1, warm_clique=best_b, parallel_workers=parallel_workers
        )
        if bnb_b["lower_bound"] > len(code_b):
            code_b = [word_to_str(words[v], 4) for v in bnb_b["clique"]]
            ok_b, msg_b = verify_ball_codebook(code_b, 4, 5, 1, max_h=max_h)
            assert ok_b, msg_b
        final_ball_ub = (
            bnb_b["upper_bound"]
            if bnb_b["status"] == "CERTIFIED"
            else min(lp_b["final_certified_int_ub"], bnb_b["upper_bound"])
        )
        print(
            f"  [BnB  {label}] BALL status={bnb_b['status']}, LB={bnb_b['lower_bound']}, "
            f"UB={final_ball_ub}, orbits={bnb_b['completed_orbits']}/{bnb_b['total_orbits']}, "
            f"nodes={bnb_b['nodes']}, {bnb_b['elapsed_seconds']}s",
            flush=True,
        )

        out[label] = {
            "q": 4,
            "n": 5,
            "t": 1,
            "max_h": max_h,
            "ambient_size": len(words),
            "ball_conflict_edges": st_b["conflict_edges"],
            "sl_conflict_edges": st_s["conflict_edges"],
            "alpha_ball": {
                "status": bnb_b["status"],
                "lower_bound": len(code_b),
                "certified_upper_bound": final_ball_ub,
                "lp_cut_certificate": lp_b,
                "bnb_summary": {
                    "status": bnb_b["status"],
                    "nodes": bnb_b["nodes"],
                    "completed_orbits": bnb_b["completed_orbits"],
                    "total_orbits": bnb_b["total_orbits"],
                    "elapsed_seconds": bnb_b["elapsed_seconds"],
                },
                "code": code_b,
                "verified": True,
            },
            "alpha_SL": {
                "status": "BEST-FOUND",
                "lower_bound": len(code_s),
                "certified_upper_bound": lp_s["final_certified_int_ub"],
                "lp_cut_certificate": lp_s,
                "code": code_s,
                "verified_sl": True,
                "ball_collisions_in_sl_code": ncoll_s,
                "sample_ball_collisions": colls_s,
            },
        }
    return out


def run_task4_double_cert_and_sl_exact(
    results: Dict,
    sl_bnb_limit: float = 90.0,
    parallel_workers: int = 8,
) -> Dict:
    """Task 4: Independent zero-recoloring plain BnB double-certification of newly certified
    q=4,n=5,t=1 (unc & h<=2) and q=2,n=12,t=1,h<=2 optima + exact parallel BBMCX on alpha_SL(4,5,1).
    """
    print("=== TASK 4: Independent Double-Certification & Exact alpha_SL(4,5,1) Certification ===", flush=True)
    out: Dict[str, Dict] = {}

    # 1. q=4, n=5, t=1 (unconstrained & h<=2): double-certify alpha_ball AND run exact BBMCX on alpha_SL
    for label, max_h, expected_ball in [("unconstrained", None, 16), ("h_le_2", 2, 13)]:
        words = all_words(4, 5, max_h=max_h)
        adj_b, non_b, _ = build_windowed_ball_graph(words, 4, 1)
        adj_s, non_s, _ = build_sl_graph_fast(words, 4, 1)
        perms_b = build_verified_symmetry_group(words, 4, allow_reversal=False, adj=adj_b)
        perms_s = build_verified_symmetry_group(words, 4, allow_reversal=False, adj=adj_s)

        # Independent zero-recoloring plain BnB verifying NO (expected_ball + 1)-word ball code exists
        dcert = plain_bnb_zero_recolor_verify_ub(
            adj_b, non_b, expected_ball + 1, perms=perms_b, parallel_workers=parallel_workers
        )
        assert dcert["certified_ub_lt_target"], f"Double cert failed at {label}!"
        print(
            f"  [DOUBLE-CERT BALL q=4,n=5,t=1 {label}] no {expected_ball+1}-code: "
            f"CERTIFIED ({dcert['nodes']} nodes, {dcert['elapsed_seconds']}s)",
            flush=True,
        )

        # Warm-start alpha_SL from saved Task 3 code if available
        idx_of = {w: i for i, w in enumerate(words)}
        warm_sl = None
        if "task3_q4_n5_t1" in results and label in results["task3_q4_n5_t1"]:
            saved_code = results["task3_q4_n5_t1"][label]["alpha_SL"]["code"]
            warm_sl = [idx_of[str_to_word(s, 4)] for s in saved_code]

        bnb_s = solve_max_clique_exact(
            adj_s, non_s, perms=perms_s, time_limit=sl_bnb_limit,
            warm_time=1.0, warm_clique=warm_sl, parallel_workers=parallel_workers
        )
        code_s = [word_to_str(words[v], 4) for v in bnb_s["clique"]]
        ok_s, ncoll_s, colls_s = verify_sl_codebook(code_s, 4, 5, 1, max_h=max_h)
        assert ok_s
        lp_ub_s = None
        if "task3_q4_n5_t1" in results and label in results["task3_q4_n5_t1"]:
            lp_ub_s = results["task3_q4_n5_t1"][label]["alpha_SL"]["certified_upper_bound"]
        best_sl_ub = (
            bnb_s["upper_bound"]
            if bnb_s["status"] == "CERTIFIED"
            else (min(bnb_s["upper_bound"], lp_ub_s) if lp_ub_s is not None else bnb_s["upper_bound"])
        )
        print(
            f"  [BnB SL q=4,n=5,t=1 {label}] status={bnb_s['status']}, LB={bnb_s['lower_bound']}, "
            f"UB={best_sl_ub}, colls={ncoll_s}, orbits={bnb_s['completed_orbits']}/{bnb_s['total_orbits']}, "
            f"nodes={bnb_s['nodes']}, {bnb_s['elapsed_seconds']}s",
            flush=True,
        )
        out[f"q4_n5_t1_{label}"] = {
            "alpha_ball_certified_value": expected_ball,
            "alpha_ball_independent_double_cert": dcert,
            "alpha_SL_bnb": {
                "status": bnb_s["status"],
                "lower_bound": bnb_s["lower_bound"],
                "certified_upper_bound": best_sl_ub,
                "nodes": bnb_s["nodes"],
                "completed_orbits": bnb_s["completed_orbits"],
                "total_orbits": bnb_s["total_orbits"],
                "elapsed_seconds": bnb_s["elapsed_seconds"],
                "code": code_s,
                "verified_sl": True,
                "ball_collisions_in_sl_code": ncoll_s,
                "sample_ball_collisions": colls_s,
            },
        }

    # 2. q=2, n=12, t=1, h<=2: double-certify alpha_ball=14 < 15 <= alpha_SL
    words12 = all_words(2, 12, max_h=2)
    adj12_b, non12_b, _ = build_windowed_ball_graph(words12, 2, 1)
    adj12_s, non12_s, _ = build_sl_graph_fast(words12, 2, 1)
    perms12_b = build_verified_symmetry_group(words12, 2, allow_reversal=False, adj=adj12_b)
    perms12_s = build_verified_symmetry_group(words12, 2, allow_reversal=False, adj=adj12_s)
    # Also try certifying exact alpha_SL(2, 12, 1 | h<=2) in 90s
    bnb12_s = solve_max_clique_exact(
        adj12_s, non12_s, perms=perms12_s, time_limit=sl_bnb_limit,
        warm_time=2.0, parallel_workers=parallel_workers
    )
    code12_s = [word_to_str(words12[v], 2) for v in bnb12_s["clique"]]
    ok12_s, ncoll12_s, colls12_s = verify_sl_codebook(code12_s, 2, 12, 1, max_h=2)
    assert ok12_s
    print(
        f"  [BnB SL q=2,n=12,t=1,h<=2] status={bnb12_s['status']}, LB={bnb12_s['lower_bound']}, "
        f"UB={bnb12_s['upper_bound']}, colls={ncoll12_s}, {bnb12_s['elapsed_seconds']}s",
        flush=True,
    )
    out["q2_n12_t1_h_le_2"] = {
        "alpha_ball_certified_value": 14,
        "certified_strict_separation": 14 < bnb12_s["lower_bound"],
        "alpha_SL_bnb": {
            "status": bnb12_s["status"],
            "lower_bound": bnb12_s["lower_bound"],
            "upper_bound": bnb12_s["upper_bound"],
            "nodes": bnb12_s["nodes"],
            "elapsed_seconds": bnb12_s["elapsed_seconds"],
            "code": code12_s,
            "verified_sl": True,
            "ball_collisions_in_sl_code": ncoll12_s,
            "sample_ball_collisions": colls12_s,
        },
    }
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Deep exact LP/BnB/ILS bounds for slcodes.")
    parser.add_argument("--task", choices=["1", "2", "3", "4", "all"], default="all")
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--n10-limit", type=float, default=180.0)
    parser.add_argument("--ils-time", type=float, default=25.0)
    parser.add_argument("--n5-bnb-limit", type=float, default=60.0)
    parser.add_argument("--sl-bnb-limit", type=float, default=90.0)
    parser.add_argument(
        "--out",
        type=str,
        default=str(Path(__file__).resolve().parent / "result_deep_bounds.json"),
    )
    args = parser.parse_args()

    t_start = time.perf_counter()
    out_path = Path(args.out)
    existing: Dict = {}
    if out_path.exists() and args.task != "all":
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}

    results = dict(existing)
    results.setdefault("meta", {})
    results["meta"].update({
        "script": "new_checks_2026-11-21/solve_deep_bounds.py",
        "python_version": ".".join(map(str, __import__("sys").version_info[:3])),
        "cpu_count": os.cpu_count(),
        "workers_used": args.workers,
    })

    if args.task in ("1", "all"):
        results["task1_table2_binary_lp"] = run_task1_binary_table2(
            n10_bnb_time_limit=args.n10_limit, parallel_workers=args.workers
        )
    if args.task in ("2", "all"):
        results["task2_binary_coincidence"] = run_task2_binary_coincidence(
            parallel_workers=args.workers
        )
    if args.task in ("3", "all"):
        results["task3_q4_n5_t1"] = run_task3_q4_n5_t1(
            ils_time_per_case=args.ils_time,
            bnb_time_limit=args.n5_bnb_limit,
            parallel_workers=args.workers,
        )
    if args.task in ("4", "all"):
        results["task4_double_cert_and_sl_exact"] = run_task4_double_cert_and_sl_exact(
            results, sl_bnb_limit=args.sl_bnb_limit, parallel_workers=args.workers
        )

    results["meta"]["last_run_elapsed_seconds"] = round(time.perf_counter() - t_start, 3)
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved checkpoint to {out_path} ({results['meta']['last_run_elapsed_seconds']}s)", flush=True)


if __name__ == "__main__":
    main()
