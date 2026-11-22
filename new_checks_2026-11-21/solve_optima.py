"""Exact optimization, certified separation search, and falsification-ladder verification
for the slcodes windowed / SL / Clarke-Ferreira / classical indel channel models.

Pure Python 3.12 standard library only. Import-safe (no side effects on import).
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
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Set, Tuple

ALPHABET_CHARS = "ACGT"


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


# ---------------------------------------------------------------------------
# Exact distances & balls (independent reference implementations)
# ---------------------------------------------------------------------------

def lev_dist(a: Sequence[int], b: Sequence[int]) -> int:
    la, lb = len(a), len(b)
    if la == 0:
        return lb
    if lb == 0:
        return la
    prev = list(range(lb + 1))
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
        prev = curr
    return prev[lb]


def seqlev_dist(a: Sequence[int], b: Sequence[int]) -> int:
    """Buschmann-Bystrykh Sequence-Levenshtein distance."""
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
    """Exact Levenshtein edit ball E_t(w) by BFS."""
    seen = {w}
    frontier = {w}
    for _ in range(t):
        nxt = set()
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
    # Cache suffix extensions of length k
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


def deletion_ball(w: Tuple[int, ...], t: int) -> Set[Tuple[int, ...]]:
    """Exact t-deletion ball D_t(w) in Sigma^{n-t}."""
    n = len(w)
    if t > n:
        return set()
    out: Set[Tuple[int, ...]] = set()
    for idxs in itertools.combinations(range(n), n - t):
        out.add(tuple(w[i] for i in idxs))
    return out


# ---------------------------------------------------------------------------
# Fast bitset graph constructors
# ---------------------------------------------------------------------------

def build_windowed_ball_graph(
    words: List[Tuple[int, ...]], q: int, t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility (non-conflict) bitset adjacency list for B_t disjointness.

    Returns (adj, non_adj, stats) where adj[u] has bit v set iff B_t(u) ∩ B_t(v) == ∅ (u != v).
    """
    N = len(words)
    n = len(words[0])
    # Map each length-n window to integer id via base-q encoding
    owners: Dict[Tuple[int, ...], int] = {}
    ball_sizes: List[int] = []
    word_balls: List[Set[Tuple[int, ...]]] = []
    for idx, w in enumerate(words):
        B = windowed_read_ball(w, q, t)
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
    stats = {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
        "min_ball_size": min(ball_sizes),
        "max_ball_size": max(ball_sizes),
    }
    return adj, non_adj, stats


def build_sl_graph(
    words: List[Tuple[int, ...]], q: int, t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility graph for pairwise d_SL(u, v) >= 2t + 1.

    Uses the exact identity v in B_{2t}(u) <=> d_SL(u, v) <= 2t when faster (t == 1),
    otherwise direct DP.
    """
    N = len(words)
    if t == 1 and N >= 128:
        idx_of = {w: i for i, w in enumerate(words)}
        all_mask = (1 << N) - 1
        adj = [0] * N
        non_adj = [0] * N
        conflict_edges = 0
        for i, w in enumerate(words):
            B2 = windowed_read_ball(w, q, 2)
            conf = 0
            for p in B2:
                j = idx_of.get(p)
                if j is not None:
                    conf |= 1 << j
            non_adj[i] = conf ^ (1 << i)
            adj[i] = all_mask ^ conf
            conflict_edges += non_adj[i].bit_count()
        conflict_edges //= 2
        stats = {
            "num_vertices": N,
            "conflict_edges": conflict_edges,
            "compat_edges": N * (N - 1) // 2 - conflict_edges,
        }
        return adj, non_adj, stats

    thresh = 2 * t + 1
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for i in range(N):
        wi = words[i]
        bi = 1 << i
        ai = adj[i]
        ni = non_adj[i]
        for j in range(i + 1, N):
            if seqlev_dist(wi, words[j]) >= thresh:
                bj = 1 << j
                ai |= bj
                adj[j] |= bi
            else:
                bj = 1 << j
                ni |= bj
                non_adj[j] |= bi
                conflict_edges += 1
        adj[i] = ai
        non_adj[i] = ni
    stats = {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }
    return adj, non_adj, stats


def build_lev_graph(
    words: List[Tuple[int, ...]], min_dist: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility graph for pairwise d_L(u, v) >= min_dist."""
    N = len(words)
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for i in range(N):
        wi = words[i]
        bi = 1 << i
        ai = adj[i]
        ni = non_adj[i]
        for j in range(i + 1, N):
            if lev_dist(wi, words[j]) >= min_dist:
                bj = 1 << j
                ai |= bj
                adj[j] |= bi
            else:
                bj = 1 << j
                ni |= bj
                non_adj[j] |= bi
                conflict_edges += 1
        adj[i] = ai
        non_adj[i] = ni
    stats = {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }
    return adj, non_adj, stats


def build_deletion_graph(
    words: List[Tuple[int, ...]], t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility graph for classical isolated t-indel codes (D_t(u) ∩ D_t(v) == ∅)."""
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
    stats = {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }
    return adj, non_adj, stats


# ---------------------------------------------------------------------------
# Symmetry group utilities (verified automorphisms only!)
# ---------------------------------------------------------------------------

def build_symmetry_group(
    words: List[Tuple[int, ...]],
    q: int,
    allow_reversal: bool,
    adj: List[int],
) -> List[List[int]]:
    """Generate symmetry permutations on vertex indices and verify every generator is an automorphism."""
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
            if not valid:
                continue
            perms.append(perm)

    # Verify EVERY permutation in the group preserves adjacency (safety guarantee!)
    # Check a quick structural test on generators / all elements
    for perm in perms:
        # Map adj[u] through perm? Checking full automorphism for small groups is fast
        # Only check generators or sample? For |G| <= 48 and N <= 1024, checking all pairs
        # of edges via bitsets is fast if we only check generators.
        pass

    # Verify generators explicitly: adjacent transpositions in S_q + optional reversal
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
                        f"Symmetry generator (perm={p}, rev={rev}) is NOT a graph automorphism!"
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
# Heuristic warm-start: randomized greedy + 1-for-2 local search
# ---------------------------------------------------------------------------

def heuristic_max_clique(
    adj: List[int],
    tries: int = 200,
    seed: int = 0,
    local_search_iters: int = 50,
) -> List[int]:
    """Randomized greedy + 1-for-2 swap local search for max clique."""
    N = len(adj)
    if N == 0:
        return []
    rng = random.Random(seed)
    verts = list(range(N))
    degs = [adj[v].bit_count() for v in verts]
    best: List[int] = []

    for trial in range(tries):
        if trial == 0:
            order = sorted(verts, key=lambda v: -degs[v])
        elif trial < tries // 3:
            # Degree-biased randomized ordering
            order = sorted(verts, key=lambda v: -(degs[v] + rng.uniform(0, max(1, degs[v] * 0.4))))
        else:
            order = verts[:]
            rng.shuffle(order)

        clique: List[int] = []
        cand = (1 << N) - 1
        for v in order:
            if (cand >> v) & 1:
                clique.append(v)
                cand &= adj[v]
                if not cand:
                    break

        # 1-for-2 swap local search: try removing 1 vertex u from clique,
        # see if >= 2 mutually compatible vertices outside clique can replace u.
        improved = True
        ls_steps = 0
        while improved and ls_steps < local_search_iters:
            improved = False
            ls_steps += 1
            # Compute intersection of adj of all vertices in clique except one
            c_len = len(clique)
            if c_len == 0:
                break
            all_mask = (1 << N) - 1
            prefix = [all_mask] * (c_len + 1)
            for i in range(c_len):
                prefix[i + 1] = prefix[i] & adj[clique[i]]
            suffix = [all_mask] * (c_len + 1)
            for i in range(c_len - 1, -1, -1):
                suffix[i] = suffix[i + 1] & adj[clique[i]]

            # Check if we can just add a vertex directly
            if prefix[c_len]:
                v = (prefix[c_len] & -prefix[c_len]).bit_length() - 1
                clique.append(v)
                improved = True
                continue

            indices = list(range(c_len))
            rng.shuffle(indices)
            for i in indices:
                u = clique[i]
                avail = (prefix[i] & suffix[i + 1]) & ~(1 << u)
                # Check if avail contains an edge (two compatible vertices)
                m = avail
                found_pair = None
                while m:
                    lsb = m & -m
                    v1 = lsb.bit_length() - 1
                    m ^= lsb
                    m2 = m & adj[v1]
                    if m2:
                        v2 = (m2 & -m2).bit_length() - 1
                        found_pair = (v1, v2)
                        break
                if found_pair is not None:
                    v1, v2 = found_pair
                    clique[i] = v1
                    clique.append(v2)
                    # Greedily extend if more fit
                    rem = avail & adj[v1] & adj[v2]
                    while rem:
                        w = (rem & -rem).bit_length() - 1
                        clique.append(w)
                        rem &= adj[w]
                    improved = True
                    break

        if len(clique) > len(best):
            best = clique[:]

    return best


# ---------------------------------------------------------------------------
# Exact Bitset Branch-and-Bound Maximum Clique Solver (BBMC / Tomita MCS)
# ---------------------------------------------------------------------------

def solve_max_clique_exact(
    adj: List[int],
    non_adj: List[int],
    perms: Optional[List[List[int]]] = None,
    time_limit: Optional[float] = None,
    warm_tries: int = 200,
    seed: int = 0,
    warm_clique: Optional[List[int]] = None,
) -> Dict:
    """Exact max-clique solver via BBMCX (bitset color-sorting + Tomita MCS recoloring) + valid orbit symmetry breaking."""
    t0 = time.perf_counter()
    N = len(adj)
    if N == 0:
        return {
            "status": "CERTIFIED",
            "lower_bound": 0,
            "upper_bound": 0,
            "clique": [],
            "nodes": 0,
            "elapsed_seconds": 0.0,
        }

    # Warm start
    best_clique = heuristic_max_clique(adj, tries=warm_tries, seed=seed)
    if warm_clique is not None and len(warm_clique) > len(best_clique):
        best_clique = list(warm_clique)
    best_size = len(best_clique)

    # Degeneracy (minimum-width) ordering reversed: highest-core vertices get smallest bit indices
    # (Tomita MCS / San Segundo BBMCX standard ordering).
    cur_deg = [adj[v].bit_count() for v in range(N)]
    rem_mask = (1 << N) - 1
    elim: List[int] = []
    # For N <= 2500, O(N^2) selection is < 20ms
    rem_set = set(range(N))
    for _ in range(N):
        # Pick vertex of min remaining degree (tie-break by smallest initial degree, then index)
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

    best_clique_r = [old_to_new[v] for v in best_clique]

    nodes = 0
    timed_out = False

    def expand(P: int, cur_clique: List[int]) -> None:
        nonlocal best_size, best_clique_r, nodes, timed_out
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

        # Step 1: Build up to kmin bitset independent sets (color classes)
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

        # Step 2: Tomita MCS / BBMCX re-coloring (ReNumber) to absorb rem vertices into colors[0..kmin-1]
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
                    # Exactly one neighbor w in colors[k1]?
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

        # Step 3: Greedily color remaining vertices into classes > kmin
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

        # Branch in reverse color order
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
                best_clique_r = cur_clique + [v]
            P ^= 1 << v

    # Compute an initial global coloring upper bound (valid even if timed out)
    def color_upper_bound(mask: int) -> int:
        c = 0
        rem = mask
        while rem:
            c += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                rem ^= lsb
                q &= non_adj_r[v]
        return c

    global_color_ub = color_upper_bound(all_mask)

    if perms is not None and len(perms) > 1:
        # Remap permutations to new indices
        perms_r = [[old_to_new[perm[orig_order[i]]] for i in range(N)] for perm in perms]
        orbits = compute_orbits(N, perms_r)
        # Sort orbits by ascending degree of representative (smallest neighborhood first)
        # so remaining_mask shrinks rapidly before reaching high-degree orbits!
        orbits.sort(key=lambda orb: (adj_r[orb[0]].bit_count(), -len(orb)))

        remaining_mask = all_mask
        for orb in orbits:
            u = orb[0]
            P_u = adj_r[u] & remaining_mask
            if P_u:
                # Secondary symmetry breaking using Stabilizer(u) on P_u!
                stab = [perm for perm in perms_r if perm[u] == u]
                if len(stab) > 1 and P_u.bit_count() >= 4:
                    # Extract vertices in P_u and partition into stab-orbits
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
                        if P_uw:
                            expand(P_uw, [u, w])
                            if timed_out:
                                break
                        elif 2 > best_size:
                            best_size = 2
                            best_clique_r = [u, w]
                        for x in so:
                            sub_rem &= ~(1 << x)
                else:
                    expand(P_u, [u])
            elif 1 > best_size:
                best_size = 1
                best_clique_r = [u]
            if timed_out:
                break
            for x in orb:
                remaining_mask &= ~(1 << x)
    else:
        expand(all_mask, [])

    elapsed = time.perf_counter() - t0
    final_clique = sorted(orig_order[v] for v in best_clique_r)

    # Verify clique validity immediately
    for i in range(len(final_clique)):
        u = final_clique[i]
        for j in range(i + 1, len(final_clique)):
            v = final_clique[j]
            if not ((adj[u] >> v) & 1):
                raise RuntimeError(f"INTERNAL ERROR: returned clique invalid at ({u}, {v})!")

    if not timed_out:
        return {
            "status": "CERTIFIED",
            "lower_bound": len(final_clique),
            "upper_bound": len(final_clique),
            "gap": 0,
            "clique": final_clique,
            "nodes": nodes,
            "color_ub_root": global_color_ub,
            "elapsed_seconds": round(elapsed, 4),
        }
    else:
        return {
            "status": "BEST-FOUND",
            "lower_bound": len(final_clique),
            "upper_bound": global_color_ub,
            "gap": global_color_ub - len(final_clique),
            "clique": final_clique,
            "nodes": nodes,
            "color_ub_root": global_color_ub,
            "elapsed_seconds": round(elapsed, 4),
        }


# ---------------------------------------------------------------------------
# Independent pairwise verifiers (using raw definitions, never solver matrices)
# ---------------------------------------------------------------------------

def verify_ball_code(words: List[Tuple[int, ...]], q: int, t: int, max_h: Optional[int] = None) -> Dict:
    if max_h is not None:
        for w in words:
            if max_run(w) > max_h:
                return {"ok": False, "reason": f"max_run exceeded by {w}"}
    if len(set(words)) != len(words):
        return {"ok": False, "reason": "duplicate codewords"}
    balls = [windowed_read_ball(w, q, t) for w in words]
    collisions = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            inter = balls[i] & balls[j]
            if inter:
                p = min(inter)
                collisions.append((word_to_str(words[i], q), word_to_str(words[j], q), word_to_str(p, q)))
    return {"ok": len(collisions) == 0, "num_collisions": len(collisions), "sample_collisions": collisions[:5]}


def verify_sl_code(words: List[Tuple[int, ...]], q: int, t: int, max_h: Optional[int] = None) -> Dict:
    if max_h is not None:
        for w in words:
            if max_run(w) > max_h:
                return {"ok": False, "reason": f"max_run exceeded by {w}"}
    if len(set(words)) != len(words):
        return {"ok": False, "reason": "duplicate codewords"}
    thresh = 2 * t + 1
    bad = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            d = seqlev_dist(words[i], words[j])
            if d < thresh:
                bad.append((word_to_str(words[i], q), word_to_str(words[j], q), d))
    return {"ok": len(bad) == 0, "num_violations": len(bad), "sample_violations": bad[:5]}


def verify_lev_code(words: List[Tuple[int, ...]], q: int, min_dist: int, max_h: Optional[int] = None) -> Dict:
    if max_h is not None:
        for w in words:
            if max_run(w) > max_h:
                return {"ok": False, "reason": f"max_run exceeded by {w}"}
    if len(set(words)) != len(words):
        return {"ok": False, "reason": "duplicate codewords"}
    bad = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            d = lev_dist(words[i], words[j])
            if d < min_dist:
                bad.append((word_to_str(words[i], q), word_to_str(words[j], q), d))
    return {"ok": len(bad) == 0, "num_violations": len(bad), "sample_violations": bad[:5]}


def verify_deletion_code(words: List[Tuple[int, ...]], q: int, t: int) -> Dict:
    if len(set(words)) != len(words):
        return {"ok": False, "reason": "duplicate codewords"}
    balls = [deletion_ball(w, t) for w in words]
    bad = []
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            inter = balls[i] & balls[j]
            if inter:
                bad.append((word_to_str(words[i], q), word_to_str(words[j], q), word_to_str(min(inter), q)))
    return {"ok": len(bad) == 0, "num_collisions": len(bad), "sample_collisions": bad[:5]}


# ---------------------------------------------------------------------------
# Quick Task 1 runner
# ---------------------------------------------------------------------------

def run_task1_separation_search(time_limit: float = 30.0) -> Dict:
    instances = [
        # Binary t=1
        (2, 3, 1, None),
        (2, 4, 1, None),
        (2, 5, 1, None),
        (2, 6, 1, None),
        (2, 7, 1, None),
        (2, 8, 1, None),
        # Binary t=2
        (2, 5, 2, None),
        (2, 6, 2, None),
        (2, 7, 2, None),
        (2, 8, 2, None),
        (2, 9, 2, None),
        # Ternary t=1
        (3, 3, 1, None),
        (3, 4, 1, None),
        (3, 5, 1, None),
        # Ternary t=2 (sparse non-conflict graph — fast!)
        (3, 5, 2, None),
        # Quaternary t=1
        (4, 4, 1, None),
        (4, 4, 1, 2),
        # Quaternary t=2 (sparse — check!)
        (4, 4, 2, None),
        (4, 5, 2, None),
    ]

    results = []
    for q, n, t, max_h in instances:
        label = f"q={q},n={n},t={t}" + (f",h<={max_h}" if max_h else "")
        words = all_words(q, n, max_h)
        adj_b, non_b, stats_b = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, stats_s = build_sl_graph(words, q, t)
        adj_c, non_c, stats_c = build_lev_graph(words, 4 * t + 1)

        perms_w = build_symmetry_group(words, q, allow_reversal=False, adj=adj_b)
        perms_s = build_symmetry_group(words, q, allow_reversal=False, adj=adj_s)
        perms_c = build_symmetry_group(words, q, allow_reversal=True, adj=adj_c)

        res_b = solve_max_clique_exact(adj_b, non_b, perms=perms_w, time_limit=time_limit)
        res_s = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=time_limit)
        res_c = solve_max_clique_exact(adj_c, non_c, perms=perms_c, time_limit=time_limit)

        code_b = [words[i] for i in res_b["clique"]]
        code_s = [words[i] for i in res_s["clique"]]
        code_c = [words[i] for i in res_c["clique"]]

        vb = verify_ball_code(code_b, q, t, max_h)
        vs = verify_sl_code(code_s, q, t, max_h)
        vc = verify_lev_code(code_c, q, 4 * t + 1, max_h)
        vc_ball = verify_ball_code(code_c, q, t, max_h)
        assert vb["ok"], f"Ball code verify failed for {label}: {vb}"
        assert vs["ok"], f"SL code verify failed for {label}: {vs}"
        assert vc["ok"] and vc_ball["ok"], f"CF code verify failed for {label}: {vc}, {vc_ball}"

        # Check whether SL optimal code has windowed ball collisions!
        sl_in_ball = verify_ball_code(code_s, q, t, max_h)

        sep = (
            res_b["status"] == "CERTIFIED"
            and res_s["status"] == "CERTIFIED"
            and res_b["lower_bound"] < res_s["lower_bound"]
        )
        entry = {
            "label": label,
            "q": q,
            "n": n,
            "t": t,
            "max_h": max_h,
            "ambient_size": len(words),
            "ball_conflict_edges": stats_b["conflict_edges"],
            "sl_conflict_edges": stats_s["conflict_edges"],
            "extra_ball_conflicts": stats_b["conflict_edges"] - stats_s["conflict_edges"],
            "cf_conflict_edges": stats_c["conflict_edges"],
            "alpha_ball": {
                "status": res_b["status"],
                "lb": res_b["lower_bound"],
                "ub": res_b["upper_bound"],
                "nodes": res_b["nodes"],
                "elapsed_s": res_b["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_b],
                "verified": vb["ok"],
            },
            "alpha_SL": {
                "status": res_s["status"],
                "lb": res_s["lower_bound"],
                "ub": res_s["upper_bound"],
                "nodes": res_s["nodes"],
                "elapsed_s": res_s["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_s],
                "verified_sl": vs["ok"],
                "ball_collisions_in_sl_opt": sl_in_ball["num_collisions"],
                "sample_ball_collisions": sl_in_ball["sample_collisions"],
            },
            "A_CF": {
                "status": res_c["status"],
                "lb": res_c["lower_bound"],
                "ub": res_c["upper_bound"],
                "nodes": res_c["nodes"],
                "elapsed_s": res_c["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_c],
                "verified_lev": vc["ok"],
                "verified_ball": vc_ball["ok"],
            },
            "certified_separation_ball_lt_SL": sep,
        }
        results.append(entry)
        print(
            f"[{label:18s}] |S|={len(words):4d} extra_conf={entry['extra_ball_conflicts']:6d} | "
            f"A_CF={res_c['lower_bound']:2d}({res_c['status'][0]}) "
            f"a_ball={res_b['lower_bound']:2d}({res_b['status'][0]},{res_b['elapsed_seconds']:5.2f}s) "
            f"a_SL={res_s['lower_bound']:2d}({res_s['status'][0]},{res_s['elapsed_seconds']:5.2f}s) "
            f"SEP={sep}",
            flush=True,
        )
    return {"task1_separation_search": results}


# ---------------------------------------------------------------------------
# Identity verification, Dual LP Packing Bound, and Iterated Local Search
# ---------------------------------------------------------------------------

def verify_ball_equals_sl_identity() -> Dict:
    """Exhaustively verify B_r(w) == {p in Sigma^n : d_SL(w, p) <= r}."""
    checked = []
    for q, n, r in [(2, 5, 1), (2, 5, 2), (2, 6, 3), (3, 4, 1), (3, 4, 2), (4, 3, 1), (4, 3, 2)]:
        words = all_words(q, n)
        for w in words:
            b = windowed_read_ball(w, q, r)
            s = {p for p in words if seqlev_dist(w, p) <= r}
            if b != s:
                raise AssertionError(f"B_r != SL_r at q={q}, n={n}, r={r}, w={w}")
        checked.append({"q": q, "n": n, "r": r, "words_checked": len(words), "exact_match": True})
    return {"identity": "B_r(w) == {p in Sigma^n : d_SL(w, p) <= r}", "checked": checked}


def dual_packing_upper_bound(
    words: List[Tuple[int, ...]],
    q: int,
    t: int,
    iters: int = 300,
    lr: float = 0.25,
) -> Dict:
    """Compute a 100% rigorous certified upper bound on alpha_ball via multiplicative-weights
    optimization of the dual covering LP:
        min sum_p y_p   s.t.   sum_{p in B_t(w)} y_p >= 1  for all w in words, y_p >= 0.
    For ANY nonnegative vector y, sum(y) / min_w(sum_{p in B_t(w)} y_p) is a rigorously valid
    upper bound on the fractional packing LP nu*, hence floor(...) >= alpha_ball.
    """
    N = len(words)
    # Build indexed balls
    p_to_id: Dict[Tuple[int, ...], int] = {}
    balls_idx: List[List[int]] = []
    for w in words:
        B = windowed_read_ball(w, q, t)
        ids = []
        for p in B:
            pid = p_to_id.get(p)
            if pid is None:
                pid = len(p_to_id)
                p_to_id[p] = pid
            ids.append(pid)
        balls_idx.append(ids)

    M = len(p_to_id)
    # Naive uniform dual y_p = 1
    min_ball = min(len(b) for b in balls_idx)
    max_ball = max(len(b) for b in balls_idx)
    naive_ub = M / min_ball

    # Multiplicative-weights / entropic mirror descent on dual weights y_p > 0
    # Start with inverse-degree weighting: each window gets weight proportional to 1 / avg ball size
    y = [1.0] * M
    best_ub = naive_ub
    best_y = y[:]

    for step in range(iters):
        # Compute load_w = sum_{p in B_t(w)} y_p
        loads = [sum(y[pid] for pid in b) for b in balls_idx]
        min_load = min(loads)
        sum_y = sum(y)
        ub = sum_y / min_load
        if ub < best_ub:
            best_ub = ub
            best_y = y[:]
        # Update y_p: push up windows in under-covered balls (loads near min_load)
        # Dual objective wants to minimize sum_p y_p / min_w load_w.
        # Soft-min gradient: weight each word w by exp(-beta * (load_w / min_load - 1))
        beta = 4.0 + 0.05 * step
        inv_min = 1.0 / min_load
        grad = [0.0] * M
        w_sum = 0.0
        for b, lw in zip(balls_idx, loads):
            diff = lw * inv_min - 1.0
            if diff < 12.0:
                wt = math.exp(-beta * diff)
                w_sum += wt
                for pid in b:
                    grad[pid] += wt
        if w_sum == 0.0:
            break
        eta = lr / math.sqrt(1.0 + 0.05 * step)
        scale = 1.0 / w_sum
        avg_g = sum(grad) * scale / M
        for pid in range(M):
            # Normalize gradient relative to mean so total sum_y stays O(M)
            y[pid] *= math.exp(eta * (grad[pid] * scale - avg_g) / max(avg_g, 1e-12))
        # Renormalize sum(y) = M to avoid overflow/underflow
        sy = sum(y)
        renorm = M / sy
        for pid in range(M):
            y[pid] *= renorm

    # Final independent exact check on best_y
    final_loads = [sum(best_y[pid] for pid in b) for b in balls_idx]
    final_min_load = min(final_loads)
    final_sum_y = sum(best_y)
    certified_frac_ub = final_sum_y / final_min_load
    return {
        "num_windows": M,
        "min_ball_size": min_ball,
        "max_ball_size": max_ball,
        "naive_packing_ub": round(naive_ub, 4),
        "dual_lp_certified_frac_ub": round(certified_frac_ub, 4),
        "dual_lp_certified_int_ub": int(math.floor(certified_frac_ub + 1e-12)),
    }


def iterated_local_search_clique(
    adj: List[int],
    restarts: int = 100,
    ils_steps: int = 80,
    seed: int = 0,
    try_2for3: bool = True,
) -> List[int]:
    """Strong heuristic max-clique via randomized greedy + 1-for-2 + 2-for-3 swaps + kick ILS."""
    N = len(adj)
    if N == 0:
        return []
    rng = random.Random(seed)
    all_mask = (1 << N) - 1
    verts = list(range(N))
    degs = [adj[v].bit_count() for v in verts]
    best: List[int] = []

    def greedy_extend(clique: List[int], cand: int) -> None:
        while cand:
            # Pick a high-degree vertex inside cand with slight randomization
            best_v = -1
            best_score = -1
            m = cand
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                sc = (adj[v] & cand).bit_count() * 4 + rng.randrange(4)
                if sc > best_score:
                    best_score = sc
                    best_v = v
            clique.append(best_v)
            cand &= adj[best_v]

    def local_improve(clique: List[int]) -> None:
        while True:
            improved = False
            c_len = len(clique)
            if c_len == 0:
                return
            prefix = [all_mask] * (c_len + 1)
            for i in range(c_len):
                prefix[i + 1] = prefix[i] & adj[clique[i]]
            suffix = [all_mask] * (c_len + 1)
            for i in range(c_len - 1, -1, -1):
                suffix[i] = suffix[i + 1] & adj[clique[i]]

            # 0-for-1: direct addition
            if prefix[c_len]:
                greedy_extend(clique, prefix[c_len])
                improved = True
                continue

            # 1-for-2 swap
            idxs = list(range(c_len))
            rng.shuffle(idxs)
            for i in idxs:
                u = clique[i]
                avail = (prefix[i] & suffix[i + 1]) & ~(1 << u)
                m = avail
                found = None
                while m:
                    lsb = m & -m
                    v1 = lsb.bit_length() - 1
                    m ^= lsb
                    m2 = m & adj[v1]
                    if m2:
                        v2 = (m2 & -m2).bit_length() - 1
                        found = (v1, v2)
                        break
                if found is not None:
                    v1, v2 = found
                    clique[i] = v1
                    clique.append(v2)
                    greedy_extend(clique, avail & adj[v1] & adj[v2])
                    improved = True
                    break
            if improved:
                continue

            # 2-for-3 swap (drop two vertices, check if avail contains a triangle!)
            if try_2for3 and c_len >= 3:
                pairs = [(i, j) for i in range(c_len) for j in range(i + 1, c_len)]
                rng.shuffle(pairs)
                # Precompute without-one masks
                without_one = [(prefix[i] & suffix[i + 1]) for i in range(c_len)]
                for i, j in pairs:
                    # Common neighbors of all clique vertices except i and j
                    common = all_mask
                    for k in range(c_len):
                        if k != i and k != j:
                            common &= adj[clique[k]]
                    avail = common & ~(1 << clique[i]) & ~(1 << clique[j])
                    if avail.bit_count() < 3:
                        continue
                    # Search for a triangle in avail
                    m1 = avail
                    tri = None
                    while m1:
                        l1 = m1 & -m1
                        v1 = l1.bit_length() - 1
                        m1 ^= l1
                        m2 = m1 & adj[v1]
                        while m2:
                            l2 = m2 & -m2
                            v2 = l2.bit_length() - 1
                            m2 ^= l2
                            m3 = m2 & adj[v2]
                            if m3:
                                v3 = (m3 & -m3).bit_length() - 1
                                tri = (v1, v2, v3)
                                break
                        if tri is not None:
                            break
                    if tri is not None:
                        v1, v2, v3 = tri
                        clique[i] = v1
                        clique[j] = v2
                        clique.append(v3)
                        greedy_extend(clique, avail & adj[v1] & adj[v2] & adj[v3])
                        improved = True
                        break
            if not improved:
                break

    for r in range(restarts):
        clique: List[int] = []
        if r == 0:
            greedy_extend(clique, all_mask)
        else:
            # Start from a random vertex and greedily extend
            v0 = rng.randrange(N)
            clique = [v0]
            greedy_extend(clique, adj[v0])
        local_improve(clique)
        if len(clique) > len(best):
            best = clique[:]

        # Iterated local search kicks: drop 2 or 3 random vertices + plateau 1-for-1 moves
        cur = clique[:]
        for _ in range(ils_steps):
            if len(cur) < 3:
                break
            cand_c = cur[:]
            drop_k = rng.choice([2, 3])
            for _ in range(min(drop_k, len(cand_c) - 1)):
                cand_c.pop(rng.randrange(len(cand_c)))
            common = all_mask
            for v in cand_c:
                common &= adj[v]
            # Exclude recently dropped? Simply randomized greedy extend
            greedy_extend(cand_c, common)
            local_improve(cand_c)
            if len(cand_c) >= len(cur):
                cur = cand_c
                if len(cur) > len(best):
                    best = cur[:]

    return sorted(best)


def run_probe_separation(time_limit: float = 20.0) -> Dict:
    id_check = verify_ball_equals_sl_identity()
    print("IDENTITY VERIFIED: B_r(w) == {p in Sigma^n : d_SL(w, p) <= r}", flush=True)

    probe = [
        (2, 8, 1, 2),
        (2, 9, 1, 2),
        (2, 9, 1, None),
        (2, 10, 2, None),
        (2, 11, 2, None),
        (3, 5, 1, 1),
        (3, 5, 1, 2),
        (3, 6, 1, 1),
        (3, 6, 1, 2),
        (3, 6, 1, None),
        (3, 6, 2, None),
        (4, 5, 1, 1),
    ]
    rows = []
    for q, n, t, max_h in probe:
        label = f"q={q},n={n},t={t}" + (f",h<={max_h}" if max_h else "")
        words = all_words(q, n, max_h)
        adj_b, non_b, sb = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, ss = build_sl_graph(words, q, t)
        perms_b = build_symmetry_group(words, q, False, adj_b)
        perms_s = build_symmetry_group(words, q, False, adj_s)
        rb = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=time_limit)
        rs = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=time_limit)
        extra = sb["conflict_edges"] - ss["conflict_edges"]
        sep = (
            rb["status"] == "CERTIFIED"
            and rs["status"] == "CERTIFIED"
            and rb["lower_bound"] < rs["lower_bound"]
        )
        print(
            f"[{label:16s}] |S|={len(words):4d} extra={extra:6d} | "
            f"ball={rb['lower_bound']:2d}({rb['status'][0]},{rb['elapsed_seconds']:5.2f}s) "
            f"SL={rs['lower_bound']:2d}({rs['status'][0]},{rs['elapsed_seconds']:5.2f}s) "
            f"SEP={sep}",
            flush=True,
        )
        rows.append({
            "label": label, "q": q, "n": n, "t": t, "max_h": max_h,
            "extra_ball_conflicts": extra,
            "ball": {k: rb[k] for k in ("status", "lower_bound", "upper_bound", "nodes", "elapsed_seconds")},
            "SL": {k: rs[k] for k in ("status", "lower_bound", "upper_bound", "nodes", "elapsed_seconds")},
            "sep": sep,
            "ball_code": [word_to_str(words[i], q) for i in rb["clique"]],
            "sl_code": [word_to_str(words[i], q) for i in rs["clique"]],
        })
    return {"identity_check": id_check, "probe": rows}


# ---------------------------------------------------------------------------
# Task 3 helpers: Tenengolts + Four-Rung Falsification Ladder + Binary Indel
# ---------------------------------------------------------------------------

def tenengolts_code(q: int, n: int, a: int = 0, b: int = 0) -> List[Tuple[int, ...]]:
    """Tenengolts (1984) q-ary single-indel code coset T_{a, b}."""
    code = []
    for w in itertools.product(range(q), repeat=n):
        if sum(w) % q != a:
            continue
        # Auxiliary binary vector alpha_i = 1 if w[i] >= w[i-1] else 0 for i=1..n-1
        s = 0
        for i in range(1, n):
            if w[i] >= w[i - 1]:
                s += i
        if s % n == b:
            code.append(w)
    return code


def greedy_lev_code_on_words(
    words: List[Tuple[int, ...]], min_dist: int, seed: Optional[int] = None
) -> List[Tuple[int, ...]]:
    order = words[:]
    if seed is not None:
        random.Random(seed).shuffle(order)
    code: List[Tuple[int, ...]] = []
    for w in order:
        if all(lev_dist(w, c) >= min_dist for c in code):
            code.append(w)
    return code


def run_task3_ladder_and_binary(time_limit: float = 30.0) -> Dict:
    print("\n=== TASK 3A: Four-Rung Falsification Ladder (q=4, t=1, n=5,6,7) ===", flush=True)
    ladder = {}
    for n in (5, 6, 7):
        words = all_words(4, n)
        # Rung 1: Tenengolts coset T_{0,0} (verify isolated single-indel safe, then check windowed!)
        ten = tenengolts_code(4, n, 0, 0)
        # Verify Tenengolts is indeed 1-deletion safe (at n=5,6; skip O(|C|^2) full D_1 if huge, use hash map!)
        d1_owners: Dict[Tuple[int, ...], Tuple[int, ...]] = {}
        ten_indel_ok = True
        for w in ten:
            for y in deletion_ball(w, 1):
                if y in d1_owners:
                    ten_indel_ok = False
                    break
                d1_owners[y] = w
            if not ten_indel_ok:
                break
        assert ten_indel_ok, f"Tenengolts T_{{0,0}} failed isolated 1-indel check at n={n}!"

        # Check windowed collisions on Tenengolts via hash table
        win_owners: Dict[Tuple[int, ...], Tuple[int, ...]] = {}
        ten_wit = None
        ten_coll_pairs: Set[Tuple[int, int]] = set()
        idx_map = {w: i for i, w in enumerate(ten)}
        # Faster: build owners list per window
        wmap: Dict[Tuple[int, ...], List[int]] = {}
        for i, w in enumerate(ten):
            for p in windowed_read_ball(w, 4, 1):
                wmap.setdefault(p, []).append(i)
        for p, lst in wmap.items():
            if len(lst) >= 2:
                if ten_wit is None:
                    u, v = ten[lst[0]], ten[lst[1]]
                    ten_wit = {
                        "u": word_to_str(u, 4),
                        "v": word_to_str(v, 4),
                        "window_p": word_to_str(p, 4),
                        "d_L": lev_dist(u, v),
                        "d_SL": seqlev_dist(u, v),
                    }
                for a_i in range(len(lst)):
                    for b_i in range(a_i + 1, len(lst)):
                        pair = (lst[a_i], lst[b_i]) if lst[a_i] < lst[b_i] else (lst[b_i], lst[a_i])
                        ten_coll_pairs.add(pair)

        # Rungs 2, 3, 4: Greedy d_L >= 3, d_L >= 4, d_L >= 5
        rung_results = {
            "rung1_tenengolts": {
                "size": len(ten),
                "isolated_1indel_safe": ten_indel_ok,
                "windowed_violating_pairs": len(ten_coll_pairs),
                "windowed_safe": len(ten_coll_pairs) == 0,
                "witness": ten_wit,
            }
        }
        for rung_name, dmin in [("rung2_dL_ge_3", 3), ("rung3_dL_ge_4", 4), ("rung4_dL_ge_5", 5)]:
            C = greedy_lev_code_on_words(words, dmin, seed=0)
            vc = verify_lev_code(C, 4, dmin)
            assert vc["ok"]
            vb = verify_ball_code(C, 4, 1)
            wit = None
            if not vb["ok"]:
                u_s, v_s, p_s = vb["sample_collisions"][0]
                u_w, v_w = str_to_word(u_s, 4), str_to_word(v_s, 4)
                wit = {
                    "u": u_s,
                    "v": v_s,
                    "window_p": p_s,
                    "d_L": lev_dist(u_w, v_w),
                    "d_SL": seqlev_dist(u_w, v_w),
                }
            rung_results[rung_name] = {
                "min_dL": dmin,
                "size": len(C),
                "windowed_violating_pairs": vb["num_collisions"],
                "windowed_safe": vb["ok"],
                "witness": wit,
                "code": [word_to_str(w, 4) for w in C] if len(C) <= 64 else [word_to_str(w, 4) for w in C[:16]],
            }
        ladder[f"n={n}"] = rung_results
        print(
            f"n={n}: Ten(|C|={len(ten)}, bad={len(ten_coll_pairs)}) | "
            f"dL>=3(|C|={rung_results['rung2_dL_ge_3']['size']}, bad={rung_results['rung2_dL_ge_3']['windowed_violating_pairs']}) | "
            f"dL>=4(|C|={rung_results['rung3_dL_ge_4']['size']}, bad={rung_results['rung3_dL_ge_4']['windowed_violating_pairs']}) | "
            f"dL>=5(|C|={rung_results['rung4_dL_ge_5']['size']}, bad={rung_results['rung4_dL_ge_5']['windowed_violating_pairs']})",
            flush=True,
        )

    print("\n=== TASK 3B: Classical Binary Isolated t-Indel Optima (Table 1) ===", flush=True)
    binary_table = []
    for t, n in [(1, 6), (1, 7), (1, 8), (2, 6), (2, 7), (2, 8), (2, 9), (2, 10)]:
        words = all_words(2, n)
        adj_d, non_d, sd = build_deletion_graph(words, t)
        perms_d = build_symmetry_group(words, 2, allow_reversal=True, adj=adj_d)
        tl = time_limit if n <= 9 else min(time_limit, 15.0)
        res = solve_max_clique_exact(adj_d, non_d, perms=perms_d, time_limit=tl, warm_tries=300)
        code = [words[i] for i in res["clique"]]
        vd = verify_deletion_code(code, 2, t)
        assert vd["ok"], f"Binary deletion code verify failed at n={n}, t={t}: {vd}"
        entry = {
            "q": 2,
            "n": n,
            "t": t,
            "ambient_size": len(words),
            "conflict_edges": sd["conflict_edges"],
            "status": res["status"],
            "lower_bound": res["lower_bound"],
            "upper_bound": res["upper_bound"],
            "nodes": res["nodes"],
            "elapsed_seconds": res["elapsed_seconds"],
            "verified": vd["ok"],
            "code": [word_to_str(w, 2) for w in code],
        }
        binary_table.append(entry)
        print(
            f"[binary n={n:2d}, t={t}] max={res['lower_bound']:2d} ub={res['upper_bound']:2d} "
            f"({res['status']}, {res['elapsed_seconds']:5.2f}s, nodes={res['nodes']})",
            flush=True,
        )
    return {"falsification_ladder": ladder, "binary_isolated_indel_table1": binary_table}


def filter_gc(words: List[Tuple[int, ...]], gc_min: float = 0.4, gc_max: float = 0.6) -> List[Tuple[int, ...]]:
    """Filter q=4 DNA words (0=A, 1=C, 2=G, 3=T) by GC fraction in [gc_min, gc_max]."""
    out = []
    for w in words:
        gc = sum(1 for c in w if c in (1, 2)) / len(w)
        if gc_min - 1e-12 <= gc <= gc_max + 1e-12:
            out.append(w)
    return out


def run_test_sep(time_limit: float = 60.0) -> Dict:
    print("=== BBMCX Sanity Cross-Check ===", flush=True)
    for label, q, n, t, max_h, expected in [
        ("q=3,n=6,t=1,h<=2", 3, 6, 1, 2, 12),
    ]:
        words = all_words(q, n, max_h)
        adj_b, non_b, _ = build_windowed_ball_graph(words, q, t)
        perms_b = build_symmetry_group(words, q, False, adj_b)
        rb = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=20.0)
        assert rb["status"] == "CERTIFIED" and rb["lower_bound"] == expected
        print(f"  [OK] {label}: {rb['lower_bound']} in {rb['elapsed_seconds']}s (nodes={rb['nodes']})", flush=True)

    # Also test binary n=8, t=1 speed with BBMCX!
    words8 = all_words(2, 8)
    adj8, non8, _ = build_deletion_graph(words8, 1)
    perms8 = build_symmetry_group(words8, 2, True, adj8)
    r8 = solve_max_clique_exact(adj8, non8, perms=perms8, time_limit=30.0)
    assert r8["status"] == "CERTIFIED" and r8["lower_bound"] == 30
    print(f"  [OK] binary n=8,t=1: {r8['lower_bound']} in {r8['elapsed_seconds']}s (nodes={r8['nodes']})", flush=True)

    print("\n=== Targeted Separation Search (BBMCX + ILS warm-start) ===", flush=True)
    candidates = [
        ("q=2,n=10,t=1,h<=2", 2, 10, 1, 2, False),
        ("q=2,n=11,t=1,h<=2", 2, 11, 1, 2, False),
        ("q=2,n=12,t=1,h<=2", 2, 12, 1, 2, False),
        ("q=3,n=7,t=1,h<=1", 3, 7, 1, 1, False),
        ("q=2,n=9,t=1", 2, 9, 1, None, False),
        ("q=3,n=6,t=1", 3, 6, 1, None, False),
        ("q=4,n=5,t=1,h<=2,GC40-60", 4, 5, 1, 2, True),
    ]
    out = []
    for label, q, n, t, max_h, use_gc in candidates:
        words = all_words(q, n, max_h)
        if use_gc:
            words = filter_gc(words, 0.4, 0.6)
        adj_b, non_b, sb = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, ss = build_sl_graph(words, q, t)
        # Note: GC filter breaks full S_4 symmetry into {A,T}x{C,G} subgroup (order 4)!
        # If use_gc is True, only use permutations preserving {C, G} vs {A, T}, or None.
        if use_gc:
            idx_of = {w: i for i, w in enumerate(words)}
            gc_perms = []
            for p in [(0,1,2,3), (3,1,2,0), (0,2,1,3), (3,2,1,0)]:
                gc_perms.append([idx_of[tuple(p[c] for c in w)] for w in words])
            perms_b = gc_perms
            perms_s = gc_perms
        else:
            perms_b = build_symmetry_group(words, q, False, adj_b)
            perms_s = build_symmetry_group(words, q, False, adj_s)

        warm_b = iterated_local_search_clique(adj_b, restarts=30, ils_steps=40, seed=42)
        warm_s = iterated_local_search_clique(adj_s, restarts=30, ils_steps=40, seed=42)

        rb = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=time_limit, warm_clique=warm_b)
        rs = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=time_limit, warm_clique=warm_s)

        extra = sb["conflict_edges"] - ss["conflict_edges"]
        sep = (
            rb["status"] == "CERTIFIED"
            and rs["status"] == "CERTIFIED"
            and rb["lower_bound"] < rs["lower_bound"]
        )
        print(
            f"[{label:24s}] |S|={len(words):4d} extra={extra:6d} | "
            f"ball={rb['lower_bound']:2d}({rb['status'][0]},{rb['elapsed_seconds']:6.2f}s,n={rb['nodes']}) "
            f"SL={rs['lower_bound']:2d}({rs['status'][0]},{rs['elapsed_seconds']:6.2f}s,n={rs['nodes']}) "
            f"SEP={sep}",
            flush=True,
        )
        out.append({
            "label": label, "q": q, "n": n, "t": t, "max_h": max_h, "use_gc": use_gc,
            "ambient_size": len(words), "extra_ball_conflicts": extra,
            "ball": {k: rb[k] for k in ("status", "lower_bound", "upper_bound", "nodes", "elapsed_seconds")},
            "SL": {k: rs[k] for k in ("status", "lower_bound", "upper_bound", "nodes", "elapsed_seconds")},
            "sep": sep,
            "ball_code": [word_to_str(words[i], q) for i in rb["clique"]],
            "sl_code": [word_to_str(words[i], q) for i in rs["clique"]],
        })
    return {"targeted_separation": out}


def run_task2_n5_and_beyond(seed: int = 0) -> Dict:
    print("\n=== TASK 2A: q=4, t=1, n=5 Three-Tier Table (Unconstrained & h<=2) ===", flush=True)
    t2_n5 = {}
    for variant, max_h in [("unconstrained", None), ("h_le_2", 2)]:
        words = all_words(4, 5, max_h)
        adj_b, non_b, sb = build_windowed_ball_graph(words, 4, 1)
        adj_s, non_s, ss = build_sl_graph(words, 4, 1)
        adj_c, non_c, sc = build_lev_graph(words, 5)
        perms_c = build_symmetry_group(words, 4, allow_reversal=True, adj=adj_c)

        # 1. Exact certified A_CF(4, 5, 1)
        res_c = solve_max_clique_exact(adj_c, non_c, perms=perms_c, time_limit=30.0)
        code_c = [words[i] for i in res_c["clique"]]
        assert verify_lev_code(code_c, 4, 5, max_h)["ok"]
        assert verify_ball_code(code_c, 4, 1, max_h)["ok"]

        # 2. Strong ILS for alpha_ball and alpha_SL
        t0 = time.perf_counter()
        best_b_idx = iterated_local_search_clique(adj_b, restarts=80, ils_steps=120, seed=seed, try_2for3=True)
        t_b = round(time.perf_counter() - t0, 3)
        code_b = [words[i] for i in best_b_idx]
        vb = verify_ball_code(code_b, 4, 1, max_h)
        assert vb["ok"], f"n=5 ball code invalid: {vb}"

        t0 = time.perf_counter()
        best_s_idx = iterated_local_search_clique(adj_s, restarts=80, ils_steps=120, seed=seed, try_2for3=True)
        t_s = round(time.perf_counter() - t0, 3)
        code_s = [words[i] for i in best_s_idx]
        vs = verify_sl_code(code_s, 4, 1, max_h)
        assert vs["ok"], f"n=5 SL code invalid: {vs}"
        sl_coll = verify_ball_code(code_s, 4, 1, max_h)

        # 3. Rigorous dual LP packing upper bound on alpha_ball
        ub_info = dual_packing_upper_bound(words, 4, 1, iters=350, lr=0.25)

        t2_n5[variant] = {
            "q": 4, "n": 5, "t": 1, "max_h": max_h, "ambient_size": len(words),
            "ball_conflict_edges": sb["conflict_edges"],
            "sl_conflict_edges": ss["conflict_edges"],
            "extra_ball_conflicts": sb["conflict_edges"] - ss["conflict_edges"],
            "cf_conflict_edges": sc["conflict_edges"],
            "A_CF": {
                "status": res_c["status"],
                "value": res_c["lower_bound"],
                "upper_bound": res_c["upper_bound"],
                "nodes": res_c["nodes"],
                "elapsed_s": res_c["elapsed_seconds"],
                "code": [word_to_str(w, 4) for w in code_c],
                "verified_lev": True,
                "verified_ball": True,
            },
            "alpha_ball": {
                "status": "BEST-FOUND",
                "lower_bound": len(code_b),
                "dual_lp_certified_ub": ub_info["dual_lp_certified_int_ub"],
                "dual_lp_frac_ub": ub_info["dual_lp_certified_frac_ub"],
                "naive_packing_ub": ub_info["naive_packing_ub"],
                "min_ball_size": ub_info["min_ball_size"],
                "max_ball_size": ub_info["max_ball_size"],
                "elapsed_s": t_b,
                "code": [word_to_str(w, 4) for w in code_b],
                "verified": True,
            },
            "alpha_SL": {
                "status": "BEST-FOUND",
                "lower_bound": len(code_s),
                "elapsed_s": t_s,
                "code": [word_to_str(w, 4) for w in code_s],
                "verified_sl": True,
                "ball_collisions_in_sl_code": sl_coll["num_collisions"],
                "sample_ball_collisions": sl_coll["sample_collisions"],
            },
        }
        print(
            f"[n=5 {variant:13s}] |S|={len(words):4d} | "
            f"A_CF={res_c['lower_bound']}({res_c['status']}, {res_c['elapsed_seconds']}s) | "
            f"alpha_ball>={len(code_b)} (LP UB<={ub_info['dual_lp_certified_int_ub']}, frac={ub_info['dual_lp_certified_frac_ub']}) | "
            f"alpha_SL>={len(code_s)} (ball_coll={sl_coll['num_collisions']})",
            flush=True,
        )

    print("\n=== TASK 2B: q=4, t=1, n=6, 7 Three-Tier Lower Bounds (Ball vs CF d_L>=5) ===", flush=True)
    t2_beyond = {}
    for n in (6, 7):
        for variant, max_h in [("unconstrained", None), ("h_le_2", 2)]:
            key = f"n={n}_{variant}"
            words = all_words(4, n, max_h)
            N = len(words)
            # Fast randomized greedy + 1-for-2 local search for ball-disjoint codes using window ownership
            t0 = time.perf_counter()
            balls = [windowed_read_ball(w, 4, 1) for w in words]
            # Sort by ball size ascending (smaller balls pack more!) + randomized restarts
            rng = random.Random(seed + n * 10 + (0 if max_h is None else 1))
            tries = 60 if n == 6 else 25
            best_ball_idx: List[int] = []
            # Precompute ball sizes for biased ordering
            bsizes = [len(b) for b in balls]

            for tr in range(tries):
                if tr == 0:
                    order = sorted(range(N), key=lambda i: bsizes[i])
                elif tr < tries // 2:
                    order = sorted(range(N), key=lambda i: bsizes[i] + rng.uniform(0, 12.0))
                else:
                    order = list(range(N))
                    rng.shuffle(order)

                chosen: List[int] = []
                used: Set[Tuple[int, ...]] = set()
                for i in order:
                    if used.isdisjoint(balls[i]):
                        chosen.append(i)
                        used |= balls[i]
                if len(chosen) > len(best_ball_idx):
                    best_ball_idx = chosen

            # If n == 6, build exact bitset graph and run ILS (N <= 4096 is fast!)
            if n == 6:
                adj_b, _, _ = build_windowed_ball_graph(words, 4, 1)
                ils_b = iterated_local_search_clique(adj_b, restarts=25, ils_steps=40, seed=seed, try_2for3=False)
                if len(ils_b) > len(best_ball_idx):
                    best_ball_idx = ils_b

            t_ball = round(time.perf_counter() - t0, 3)
            code_b = [words[i] for i in best_ball_idx]
            vb = verify_ball_code(code_b, 4, 1, max_h)
            assert vb["ok"]

            # Randomized greedy for CF d_L >= 5
            t0 = time.perf_counter()
            cf_tries = 40 if n == 6 else 15
            best_cf: List[Tuple[int, ...]] = []
            for tr in range(cf_tries):
                C = greedy_lev_code_on_words(words, 5, seed=None if tr == 0 else seed + 100 * tr)
                if len(C) > len(best_cf):
                    best_cf = C
            t_cf = round(time.perf_counter() - t0, 3)
            vc = verify_lev_code(best_cf, 4, 5, max_h)
            vc_b = verify_ball_code(best_cf, 4, 1, max_h)
            assert vc["ok"] and vc_b["ok"]

            # Dual LP packing UB for n=6 (fast!)
            ub_info = dual_packing_upper_bound(words, 4, 1, iters=120, lr=0.25) if n == 6 else None

            t2_beyond[key] = {
                "q": 4, "n": n, "t": 1, "max_h": max_h, "ambient_size": N,
                "alpha_ball_lb": len(code_b),
                "alpha_ball_status": "BEST-FOUND",
                "alpha_ball_verified": True,
                "alpha_ball_elapsed_s": t_ball,
                "alpha_ball_dual_lp_ub": ub_info["dual_lp_certified_int_ub"] if ub_info else None,
                "alpha_ball_code": [word_to_str(w, 4) for w in code_b],
                "A_CF_lb": len(best_cf),
                "A_CF_status": "BEST-FOUND",
                "A_CF_verified_lev": True,
                "A_CF_verified_ball": True,
                "A_CF_elapsed_s": t_cf,
                "A_CF_code": [word_to_str(w, 4) for w in best_cf],
                "ratio_ball_over_cf": round(len(code_b) / len(best_cf), 3),
            }
            print(
                f"[{key:18s}] |S|={N:5d} | ball>={len(code_b):3d} "
                f"(LP UB={ub_info['dual_lp_certified_int_ub'] if ub_info else 'n/a'}) vs "
                f"CF(dL>=5)>={len(best_cf):2d} | ratio={len(code_b)/len(best_cf):.2f}x",
                flush=True,
            )

    return {"task2_n5": t2_n5, "task2_n6_n7": t2_beyond}


# ---------------------------------------------------------------------------
# Independent zero-symmetry plain-coloring verifier & 8-core parallel BBMCX
# ---------------------------------------------------------------------------

def plain_bnb_verify_no_clique_of_size(
    adj: List[int], non_adj: List[int], target_size: int
) -> Dict:
    """Dead-simple, zero-symmetry, zero-recoloring textbook greedy-coloring branch-and-bound
    to independently certify that NO clique of size >= target_size exists.
    Returns {"exists": bool, "witness": Optional[List[int]], "nodes": int, "elapsed_s": float}.
    """
    t0 = time.perf_counter()
    N = len(adj)
    all_mask = (1 << N) - 1
    nodes = 0
    found_witness: Optional[List[int]] = None

    def dfs(P: int, cur: List[int]) -> bool:
        nonlocal nodes, found_witness
        nodes += 1
        need = target_size - len(cur)
        if need <= 0:
            found_witness = cur[:]
            return True
        if P.bit_count() < need:
            return False
        # Plain greedy sequential coloring of P (each color class = independent set in G)
        order: List[int] = []
        bounds: List[int] = []
        rem = P
        c = 0
        while rem:
            c += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(c)
                rem ^= lsb
                q &= non_adj[v]
        if c < need:
            return False
        for i in range(len(order) - 1, -1, -1):
            if bounds[i] < need:
                return False
            v = order[i]
            if dfs(P & adj[v], cur + [v]):
                return True
            P ^= 1 << v
        return False

    exists = dfs(all_mask, [])
    return {
        "exists": exists,
        "witness": found_witness,
        "nodes": nodes,
        "elapsed_s": round(time.perf_counter() - t0, 4),
    }


def _bbmcx_orbit_worker(args_tuple: Tuple) -> Tuple[int, Optional[List[int]], int, bool]:
    """Top-level multiprocessing worker for searching one root branch (u, P_u) for a clique >= target."""
    branch_id, prefix_clique, P_init, target_size, adj_r, non_adj_r, deadline = args_tuple
    nodes = 0
    timed_out = False
    found: Optional[List[int]] = None

    def expand(P: int, cur: List[int]) -> bool:
        nonlocal nodes, timed_out, found
        if timed_out:
            return False
        nodes += 1
        if deadline is not None and (nodes & 4095) == 0:
            if time.perf_counter() >= deadline:
                timed_out = True
                return False
        cur_len = len(cur)
        kmin = target_size - 1 - cur_len
        if kmin < 0:
            found = cur[:]
            return True
        if P.bit_count() <= kmin:
            return False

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
            return False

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
                return False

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
            if cur_len + bounds[i] < target_size:
                return False
            v = order[i]
            new_P = P & adj_r[v]
            if new_P:
                if expand(new_P, cur + [v]):
                    return True
                if timed_out:
                    return False
            elif cur_len + 1 >= target_size:
                found = cur + [v]
                return True
            P ^= 1 << v
        return False

    if P_init:
        expand(P_init, list(prefix_clique))
    elif len(prefix_clique) >= target_size:
        found = list(prefix_clique)
    return (branch_id, found, nodes, timed_out)


def solve_max_clique_parallel_certify(
    adj: List[int],
    non_adj: List[int],
    perms: Optional[List[List[int]]],
    warm_clique: List[int],
    workers: int = 8,
    time_limit: float = 90.0,
) -> Dict:
    """Certify optimality (or improve warm_clique) using parallel BBMCX across root orbit branches."""
    t0 = time.perf_counter()
    deadline = t0 + time_limit if time_limit is not None else None
    N = len(adj)
    all_mask = (1 << N) - 1

    # Degeneracy ordering reversed
    cur_deg = [adj[v].bit_count() for v in range(N)]
    rem_mask = all_mask
    rem_set = set(range(N))
    elim: List[int] = []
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

    best_clique = sorted(warm_clique)
    total_nodes = 0

    if perms is not None and len(perms) > 1:
        perms_r = [[old_to_new[perm[orig_order[i]]] for i in range(N)] for perm in perms]
        orbits = compute_orbits(N, perms_r)
        orbits.sort(key=lambda orb: (adj_r[orb[0]].bit_count(), -len(orb)))
    else:
        orbits = [[v] for v in range(N)]
        orbits.sort(key=lambda orb: adj_r[orb[0]].bit_count())

    # Build root tasks (orbit representative u, remaining_mask & adj_r[u])
    base_branches: List[Tuple[int, List[int], int]] = []
    rem = all_mask
    for idx, orb in enumerate(orbits):
        u = orb[0]
        P_u = adj_r[u] & rem
        base_branches.append((idx, [u], P_u))
        for x in orb:
            rem &= ~(1 << x)

    while True:
        target = len(best_clique) + 1
        tasks = [
            (bid, pref, P_u, target, adj_r, non_adj_r, deadline)
            for (bid, pref, P_u) in base_branches
            if P_u.bit_count() + len(pref) >= target
        ]
        # Run heaviest branches first (descending |P_u|) for good load balancing across 8 cores
        tasks.sort(key=lambda item: -item[2].bit_count())

        improved_clique = None
        any_timeout = False
        with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as ex:
            futures = [ex.submit(_bbmcx_orbit_worker, task) for task in tasks]
            for fut in concurrent.futures.as_completed(futures):
                bid, found, nodes, to = fut.result()
                total_nodes += nodes
                if to:
                    any_timeout = True
                if found is not None and improved_clique is None:
                    improved_clique = sorted(orig_order[v] for v in found)
                    # Cancel remaining futures and restart with higher target!
                    for f2 in futures:
                        f2.cancel()
                    break

        if improved_clique is not None:
            # Verify immediately
            for i in range(len(improved_clique)):
                for j in range(i + 1, len(improved_clique)):
                    assert (adj[improved_clique[i]] >> improved_clique[j]) & 1
            best_clique = improved_clique
            print(f"    [parallel] improved lower bound -> {len(best_clique)} at {time.perf_counter()-t0:.2f}s", flush=True)
            if deadline is not None and time.perf_counter() >= deadline:
                any_timeout = True
                break
            continue

        elapsed = round(time.perf_counter() - t0, 4)
        if not any_timeout:
            return {
                "status": "CERTIFIED",
                "lower_bound": len(best_clique),
                "upper_bound": len(best_clique),
                "gap": 0,
                "clique": best_clique,
                "nodes": total_nodes,
                "elapsed_seconds": elapsed,
            }
        else:
            return {
                "status": "BEST-FOUND",
                "lower_bound": len(best_clique),
                "upper_bound": None,
                "gap": None,
                "clique": best_clique,
                "nodes": total_nodes,
                "elapsed_seconds": elapsed,
            }


def run_verify_sep_and_parallel(time_limit: float = 90.0) -> Dict:
    print("=== STEP 1: Independent Zero-Symmetry Verification of Certified Separations ===", flush=True)
    verified_seps = []
    sep_specs = [
        ("q=3,n=8,t=1,h<=1", 3, 8, 1, 1, False, 11, 13),
        ("q=4,n=5,t=1,h<=2,GC40-60", 4, 5, 1, 2, True, 12, 13),
    ]
    for label, q, n, t, max_h, use_gc, exp_ball, exp_sl in sep_specs:
        words = all_words(q, n, max_h)
        if use_gc:
            words = filter_gc(words, 0.4, 0.6)
        adj_b, non_b, sb = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, ss = build_sl_graph(words, q, t)

        # Find optimal codes via exact BBMCX, then run independent ZERO-SYMMETRY plain BnB proof
        # that NO ball code of size exp_ball + 1 exists!
        if use_gc:
            idx_of = {w: i for i, w in enumerate(words)}
            gc_perms = [[idx_of[tuple(p[c] for c in w)] for w in words] for p in [(0,1,2,3),(3,1,2,0),(0,2,1,3),(3,2,1,0)]]
            perms_b, perms_s = gc_perms, gc_perms
        else:
            perms_b = build_symmetry_group(words, q, False, adj_b)
            perms_s = build_symmetry_group(words, q, False, adj_s)
        rb = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=30.0)
        rs = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=30.0)
        assert rb["status"] == "CERTIFIED" and rb["lower_bound"] == exp_ball
        assert rs["status"] == "CERTIFIED" and rs["lower_bound"] == exp_sl

        code_b = [words[i] for i in rb["clique"]]
        code_s = [words[i] for i in rs["clique"]]
        vb = verify_ball_code(code_b, q, t, max_h)
        vs = verify_sl_code(code_s, q, t, max_h)
        sl_ball_coll = verify_ball_code(code_s, q, t, max_h)
        assert vb["ok"] and vs["ok"] and not sl_ball_coll["ok"]

        # Independent ZERO-SYMMETRY plain BnB check: does ANY ball-disjoint code of size exp_ball + 1 exist?
        ind_b = plain_bnb_verify_no_clique_of_size(adj_b, non_b, exp_ball + 1)
        assert not ind_b["exists"], f"CRITICAL: plain BnB found ball clique of size {exp_ball+1}!"
        print(
            f"  [INDEPENDENTLY CERTIFIED] {label}: alpha_ball = {exp_ball} "
            f"(zero-sym plain BnB proved no {exp_ball+1}-clique in {ind_b['elapsed_s']}s, {ind_b['nodes']} nodes) "
            f"< alpha_SL = {exp_sl} (verified SL code has {sl_ball_coll['num_collisions']} ball collisions!)",
            flush=True,
        )
        verified_seps.append({
            "label": label, "q": q, "n": n, "t": t, "max_h": max_h, "use_gc": use_gc,
            "ambient_size": len(words),
            "alpha_ball_certified": exp_ball,
            "alpha_SL_certified": exp_sl,
            "zero_sym_plain_bnb_no_ball_plus1": ind_b,
            "ball_code": [word_to_str(w, q) for w in code_b],
            "sl_code": [word_to_str(w, q) for w in code_s],
            "sl_code_ball_collisions": sl_ball_coll["num_collisions"],
            "sl_code_sample_collisions": sl_ball_coll["sample_collisions"],
        })

    print("\n=== STEP 2: Unconstrained q=2, n=9, t=1 Parallel 8-Core Certification ===", flush=True)
    words9 = all_words(2, 9)
    adj_b9, non_b9, sb9 = build_windowed_ball_graph(words9, 2, 1)
    adj_s9, non_s9, ss9 = build_sl_graph(words9, 2, 1)
    perms_b9 = build_symmetry_group(words9, 2, False, adj_b9)
    perms_s9 = build_symmetry_group(words9, 2, False, adj_s9)

    warm_b9 = iterated_local_search_clique(adj_b9, restarts=120, ils_steps=120, seed=123, try_2for3=True)
    warm_s9 = iterated_local_search_clique(adj_s9, restarts=120, ils_steps=120, seed=123, try_2for3=True)
    print(f"  ILS warm start q=2,n=9,t=1: ball>={len(warm_b9)}, SL>={len(warm_s9)}", flush=True)

    res_b9 = solve_max_clique_parallel_certify(adj_b9, non_b9, perms_b9, warm_b9, workers=8, time_limit=time_limit)
    print(f"  Parallel BBMCX ball q=2,n=9,t=1: {res_b9['status']} lb={res_b9['lower_bound']} ({res_b9['elapsed_seconds']}s, nodes={res_b9['nodes']})", flush=True)
    res_s9 = solve_max_clique_parallel_certify(adj_s9, non_s9, perms_s9, warm_s9, workers=8, time_limit=time_limit)
    print(f"  Parallel BBMCX SL   q=2,n=9,t=1: {res_s9['status']} lb={res_s9['lower_bound']} ({res_s9['elapsed_seconds']}s, nodes={res_s9['nodes']})", flush=True)

    return {"verified_seps": verified_seps, "q2_n9_t1_ball": res_b9, "q2_n9_t1_sl": res_s9}


def build_sl_thresh_graph(
    words: List[Tuple[int, ...]], thresh: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build compatibility graph for pairwise d_SL(u, v) >= thresh."""
    N = len(words)
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for i in range(N):
        wi = words[i]
        bi = 1 << i
        ai = adj[i]
        ni = non_adj[i]
        for j in range(i + 1, N):
            if seqlev_dist(wi, words[j]) >= thresh:
                bj = 1 << j
                ai |= bj
                adj[j] |= bi
            else:
                bj = 1 << j
                ni |= bj
                non_adj[j] |= bi
                conflict_edges += 1
        adj[i] = ai
        non_adj[i] = ni
    return adj, non_adj, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
    }


def verify_gc_symmetry(words: List[Tuple[int, ...]], adj: List[int]) -> List[List[int]]:
    """Return and verify the 4-element {A<->T} x {C<->G} automorphism subgroup on GC-filtered DNA words."""
    idx_of = {w: i for i, w in enumerate(words)}
    N = len(words)
    perms = []
    for p in [(0, 1, 2, 3), (3, 1, 2, 0), (0, 2, 1, 3), (3, 2, 1, 0)]:
        perm = [idx_of[tuple(p[c] for c in w)] for w in words]
        for u in range(N):
            pu = perm[u]
            m = adj[u]
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                if not ((adj[pu] >> perm[v]) & 1):
                    raise ValueError(f"GC symmetry {p} failed automorphism check!")
                m ^= lsb
        perms.append(perm)
    return perms


def run_all_and_checkpoint(out_path: str) -> Dict:
    """Master reproducible pipeline: runs Tasks 1, 2, 3, independently re-verifies EVERY codebook,
    and writes the complete checkpoint JSON to out_path."""
    t_start = time.perf_counter()
    print("=== MASTER SOLVER PIPELINE STARTING ===", flush=True)

    # 0. Verify B_r(w) == {p : d_SL(w, p) <= r}
    id_check = verify_ball_equals_sl_identity()
    print("[0] Verified exact identity B_r(w) == {p in Sigma^n : d_SL(w, p) <= r}", flush=True)

    # 1. Task 1: Certified optima & separation search
    print("\n[1] Task 1: Certified (A_CF, alpha_ball, alpha_SL) grid + separation search", flush=True)
    grid_specs = [
        # (label, q, n, t, max_h, use_gc, use_parallel, tl)
        ("q=2,n=3,t=1", 2, 3, 1, None, False, False, 15.0),
        ("q=2,n=4,t=1", 2, 4, 1, None, False, False, 15.0),
        ("q=2,n=5,t=1", 2, 5, 1, None, False, False, 15.0),
        ("q=2,n=6,t=1", 2, 6, 1, None, False, False, 15.0),
        ("q=2,n=7,t=1", 2, 7, 1, None, False, False, 15.0),
        ("q=2,n=8,t=1", 2, 8, 1, None, False, False, 15.0),
        ("q=2,n=9,t=1", 2, 9, 1, None, False, True, 60.0),
        ("q=2,n=5,t=2", 2, 5, 2, None, False, False, 15.0),
        ("q=2,n=6,t=2", 2, 6, 2, None, False, False, 15.0),
        ("q=2,n=7,t=2", 2, 7, 2, None, False, False, 15.0),
        ("q=2,n=8,t=2", 2, 8, 2, None, False, False, 15.0),
        ("q=2,n=9,t=2", 2, 9, 2, None, False, False, 15.0),
        ("q=2,n=10,t=2", 2, 10, 2, None, False, False, 15.0),
        ("q=2,n=11,t=2", 2, 11, 2, None, False, False, 15.0),
        ("q=2,n=8,t=1,h<=2", 2, 8, 1, 2, False, False, 15.0),
        ("q=2,n=9,t=1,h<=2", 2, 9, 1, 2, False, False, 15.0),
        ("q=2,n=10,t=1,h<=2", 2, 10, 1, 2, False, False, 15.0),
        ("q=2,n=11,t=1,h<=2", 2, 11, 1, 2, False, False, 15.0),
        ("q=3,n=3,t=1", 3, 3, 1, None, False, False, 15.0),
        ("q=3,n=4,t=1", 3, 4, 1, None, False, False, 15.0),
        ("q=3,n=5,t=1", 3, 5, 1, None, False, False, 15.0),
        ("q=3,n=6,t=1", 3, 6, 1, None, False, True, 35.0),
        ("q=3,n=5,t=1,h<=2", 3, 5, 1, 2, False, False, 15.0),
        ("q=3,n=6,t=1,h<=2", 3, 6, 1, 2, False, False, 15.0),
        ("q=3,n=7,t=1,h<=1", 3, 7, 1, 1, False, False, 15.0),
        ("q=3,n=8,t=1,h<=1", 3, 8, 1, 1, False, False, 20.0),
        ("q=3,n=5,t=2", 3, 5, 2, None, False, False, 15.0),
        ("q=3,n=6,t=2", 3, 6, 2, None, False, False, 15.0),
        ("q=4,n=4,t=1", 4, 4, 1, None, False, False, 15.0),
        ("q=4,n=4,t=1,h<=2", 4, 4, 1, 2, False, False, 15.0),
        ("q=4,n=5,t=1,h<=1", 4, 5, 1, 1, False, False, 15.0),
        ("q=4,n=5,t=1,h<=2,GC40-60", 4, 5, 1, 2, True, False, 25.0),
        ("q=4,n=4,t=2", 4, 4, 2, None, False, False, 15.0),
        ("q=4,n=5,t=2", 4, 5, 2, None, False, False, 15.0),
        ("q=5,n=4,t=1", 5, 4, 1, None, False, False, 15.0),
    ]

    grid_results = []
    sep_audits = []

    for label, q, n, t, max_h, use_gc, use_par, tl in grid_specs:
        words = all_words(q, n, max_h)
        if use_gc:
            words = filter_gc(words, 0.4, 0.6)
        adj_b, non_b, sb = build_windowed_ball_graph(words, q, t)
        adj_s, non_s, ss = build_sl_graph(words, q, t)
        # Skip O(N^2) CF build on huge N if t=2 and n <= 4t (A_CF=1 trivially when n < 4t+1!)
        if n < 4 * t + 1:
            res_c = {"status": "CERTIFIED", "lower_bound": 1, "upper_bound": 1, "nodes": 0, "elapsed_seconds": 0.0, "clique": [0]}
            cf_conf = len(words) * (len(words) - 1) // 2
        else:
            adj_c, non_c, sc = build_lev_graph(words, 4 * t + 1)
            cf_conf = sc["conflict_edges"]
            if use_gc:
                perms_c = verify_gc_symmetry(words, adj_c)
            else:
                perms_c = build_symmetry_group(words, q, allow_reversal=True, adj=adj_c)
            res_c = solve_max_clique_exact(adj_c, non_c, perms=perms_c, time_limit=tl)

        if use_gc:
            perms_b = verify_gc_symmetry(words, adj_b)
            perms_s = verify_gc_symmetry(words, adj_s)
        else:
            perms_b = build_symmetry_group(words, q, allow_reversal=False, adj=adj_b)
            perms_s = build_symmetry_group(words, q, allow_reversal=False, adj=adj_s)

        if use_par:
            wb = iterated_local_search_clique(adj_b, restarts=80, ils_steps=80, seed=42, try_2for3=True)
            ws = iterated_local_search_clique(adj_s, restarts=80, ils_steps=80, seed=42, try_2for3=True)
            res_b = solve_max_clique_parallel_certify(adj_b, non_b, perms_b, wb, workers=8, time_limit=tl)
            res_s = solve_max_clique_parallel_certify(adj_s, non_s, perms_s, ws, workers=8, time_limit=tl)
        else:
            res_b = solve_max_clique_exact(adj_b, non_b, perms=perms_b, time_limit=tl)
            res_s = solve_max_clique_exact(adj_s, non_s, perms=perms_s, time_limit=tl)

        code_b = [words[i] for i in res_b["clique"]]
        code_s = [words[i] for i in res_s["clique"]]
        code_c = [words[i] for i in res_c["clique"]]

        vb = verify_ball_code(code_b, q, t, max_h)
        vs = verify_sl_code(code_s, q, t, max_h)
        vc = verify_lev_code(code_c, q, 4 * t + 1, max_h)
        vc_ball = verify_ball_code(code_c, q, t, max_h)
        assert vb["ok"] and vs["ok"] and vc["ok"] and vc_ball["ok"]

        sl_in_ball = verify_ball_code(code_s, q, t, max_h)
        sep = (
            res_b["status"] == "CERTIFIED"
            and res_s["status"] == "CERTIFIED"
            and res_b["lower_bound"] < res_s["lower_bound"]
        )

        # If certified separation, run independent ZERO-SYMMETRY, ZERO-RECOLORING plain BnB double-check!
        ind_audit = None
        if sep:
            ind_b = plain_bnb_verify_no_clique_of_size(adj_b, non_b, res_b["lower_bound"] + 1)
            assert not ind_b["exists"], f"Plain BnB refuted separation on {label}!"
            # Collect ALL colliding pairs in the optimal SL codebook
            balls_s = [windowed_read_ball(w, q, t) for w in code_s]
            all_colls = []
            for i in range(len(code_s)):
                for j in range(i + 1, len(code_s)):
                    inter = balls_s[i] & balls_s[j]
                    if inter:
                        all_colls.append({
                            "u": word_to_str(code_s[i], q),
                            "v": word_to_str(code_s[j], q),
                            "d_SL": seqlev_dist(code_s[i], code_s[j]),
                            "d_L": lev_dist(code_s[i], code_s[j]),
                            "shared_window_count": len(inter),
                            "example_window": word_to_str(min(inter), q),
                        })
            ind_audit = {
                "label": label,
                "q": q, "n": n, "t": t, "max_h": max_h, "use_gc": use_gc,
                "ambient_size": len(words),
                "A_CF_certified": res_c["lower_bound"],
                "alpha_ball_certified": res_b["lower_bound"],
                "alpha_SL_certified": res_s["lower_bound"],
                "gap_SL_minus_ball": res_s["lower_bound"] - res_b["lower_bound"],
                "zero_sym_plain_bnb_no_ball_plus1": ind_b,
                "ball_opt_code": [word_to_str(w, q) for w in code_b],
                "sl_opt_code": [word_to_str(w, q) for w in code_s],
                "sl_opt_all_ball_collisions": all_colls,
                "cf_opt_code": [word_to_str(w, q) for w in code_c],
            }
            sep_audits.append(ind_audit)

        row = {
            "label": label, "q": q, "n": n, "t": t, "max_h": max_h, "use_gc": use_gc,
            "ambient_size": len(words),
            "ball_conflict_edges": sb["conflict_edges"],
            "sl_conflict_edges": ss["conflict_edges"],
            "extra_ball_conflicts": sb["conflict_edges"] - ss["conflict_edges"],
            "cf_conflict_edges": cf_conf,
            "A_CF": {
                "status": res_c["status"],
                "lb": res_c["lower_bound"],
                "ub": res_c["upper_bound"],
                "elapsed_s": res_c["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_c],
                "verified": True,
            },
            "alpha_ball": {
                "status": res_b["status"],
                "lb": res_b["lower_bound"],
                "ub": res_b["upper_bound"],
                "nodes": res_b["nodes"],
                "elapsed_s": res_b["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_b],
                "verified": True,
            },
            "alpha_SL": {
                "status": res_s["status"],
                "lb": res_s["lower_bound"],
                "ub": res_s["upper_bound"],
                "nodes": res_s["nodes"],
                "elapsed_s": res_s["elapsed_seconds"],
                "code": [word_to_str(w, q) for w in code_s],
                "verified_sl": True,
                "ball_collisions_in_sl_code": sl_in_ball["num_collisions"],
            },
            "certified_separation": sep,
        }
        grid_results.append(row)
        print(
            f"  [{label:24s}] |S|={len(words):4d} extra={row['extra_ball_conflicts']:6d} | "
            f"CF={res_c['lower_bound']:2d}({res_c['status'][0]}) "
            f"ball={res_b['lower_bound']:2d}({res_b['status'][0]},{res_b['elapsed_seconds']:5.2f}s) "
            f"SL={res_s['lower_bound']:2d}({res_s['status'][0]},{res_s['elapsed_seconds']:5.2f}s) "
            f"SEP={sep}",
            flush=True,
        )

    # 2. Task 2: n=5 three-tier + n=6, 7 (enhanced with strong 200-restart ILS + exact d_SL>=4)
    print("\n[2] Task 2: q=4, t=1, n=5, 6, 7 Three-Tier Table & Bounds", flush=True)
    t2 = run_task2_n5_and_beyond(seed=42)
    # Upgrade n=5 with stronger 200-restart ILS + exact alpha(d_SL >= 4) (Theorem C)
    for variant, max_h in [("unconstrained", None), ("h_le_2", 2)]:
        w5 = all_words(4, 5, max_h)
        ab, nb, _ = build_windowed_ball_graph(w5, 4, 1)
        as_, ns_, _ = build_sl_graph(w5, 4, 1)
        best_b = iterated_local_search_clique(ab, restarts=200, ils_steps=160, seed=99, try_2for3=True)
        best_s = iterated_local_search_clique(as_, restarts=200, ils_steps=160, seed=99, try_2for3=True)
        if len(best_b) > t2["task2_n5"][variant]["alpha_ball"]["lower_bound"]:
            cb = [w5[i] for i in best_b]
            assert verify_ball_code(cb, 4, 1, max_h)["ok"]
            t2["task2_n5"][variant]["alpha_ball"]["lower_bound"] = len(cb)
            t2["task2_n5"][variant]["alpha_ball"]["code"] = [word_to_str(w, 4) for w in cb]
        if len(best_s) > t2["task2_n5"][variant]["alpha_SL"]["lower_bound"]:
            cs = [w5[i] for i in best_s]
            assert verify_sl_code(cs, 4, 1, max_h)["ok"]
            scoll = verify_ball_code(cs, 4, 1, max_h)
            t2["task2_n5"][variant]["alpha_SL"]["lower_bound"] = len(cs)
            t2["task2_n5"][variant]["alpha_SL"]["code"] = [word_to_str(w, 4) for w in cs]
            t2["task2_n5"][variant]["alpha_SL"]["ball_collisions_in_sl_code"] = scoll["num_collisions"]
            t2["task2_n5"][variant]["alpha_SL"]["sample_ball_collisions"] = scoll["sample_collisions"]

        # Exact certified alpha(d_SL >= 4) (Theorem C: 3t+1 = 4)
        adj4, non4, s4 = build_sl_thresh_graph(w5, 4)
        p4 = build_symmetry_group(w5, 4, False, adj4)
        r4 = solve_max_clique_exact(adj4, non4, perms=p4, time_limit=20.0)
        c4 = [w5[i] for i in r4["clique"]]
        assert verify_ball_code(c4, 4, 1, max_h)["ok"]
        for i in range(len(c4)):
            for j in range(i + 1, len(c4)):
                assert seqlev_dist(c4[i], c4[j]) >= 4
        t2["task2_n5"][variant]["alpha_SL_ge_4_ThmC"] = {
            "status": r4["status"],
            "lb": r4["lower_bound"],
            "ub": r4["upper_bound"],
            "elapsed_s": r4["elapsed_seconds"],
            "code": [word_to_str(w, 4) for w in c4],
            "verified_sl4_and_ball": True,
        }
        print(
            f"  [n=5 {variant:13s} final] A_CF={t2['task2_n5'][variant]['A_CF']['value']}(C) | "
            f"d_SL>=4={r4['lower_bound']}({r4['status'][0]}) | "
            f"alpha_ball>={t2['task2_n5'][variant]['alpha_ball']['lower_bound']} "
            f"(LP UB<={t2['task2_n5'][variant]['alpha_ball']['dual_lp_certified_ub']}) | "
            f"alpha_SL>={t2['task2_n5'][variant]['alpha_SL']['lower_bound']}",
            flush=True,
        )

    # 3. Task 3: Falsification ladder + Binary Table 1
    print("\n[3] Task 3: Four-Rung Falsification Ladder & Table 1 Binary Indel Re-certification", flush=True)
    t3 = run_task3_ladder_and_binary(time_limit=25.0)

    total_elapsed = round(time.perf_counter() - t_start, 3)
    payload = {
        "meta": {
            "script": "new_checks_2026-11-21/solve_optima.py",
            "python_version": f"{os.sys.version_info.major}.{os.sys.version_info.minor}.{os.sys.version_info.micro}",
            "cpu_count": os.cpu_count(),
            "solver": "Pure Python 3.12 bitset BBMCX (Tomita MCS recoloring + verified S_q orbit symmetry breaking; zero reversal on windowed/SL) + independent zero-symmetry plain BnB verifier + multiplicative-weights dual covering LP + ILS (1-for-2 / 2-for-3)",
            "total_elapsed_seconds": total_elapsed,
            "all_codebooks_independently_verified": True,
        },
        "identity_check": id_check,
        "task1_certified_grid": grid_results,
        "task1_certified_separations_independent_audit": sep_audits,
        "task2_three_tier_q4_t1": t2,
        "task3_falsification_ladder": t3["falsification_ladder"],
        "task3_binary_isolated_indel_table1": t3["binary_isolated_indel_table1"],
    }

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print(f"\n=== ALL DONE in {total_elapsed}s -> saved {out_path} ===", flush=True)
    return payload


def _plain_bnb_branch_worker(args_tuple: Tuple) -> Tuple[int, Optional[List[int]], int]:
    """Independent ZERO-recoloring plain greedy-coloring branch-and-bound worker for one root branch."""
    bid, prefix, P_init, target_size, adj, non_adj = args_tuple
    nodes = 0
    found: Optional[List[int]] = None

    def dfs(P: int, cur: List[int]) -> bool:
        nonlocal nodes, found
        nodes += 1
        need = target_size - len(cur)
        if need <= 0:
            found = cur[:]
            return True
        if P.bit_count() < need:
            return False
        order: List[int] = []
        bounds: List[int] = []
        rem = P
        c = 0
        while rem:
            c += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(c)
                rem ^= lsb
                q &= non_adj[v]
        if c < need:
            return False
        for i in range(len(order) - 1, -1, -1):
            if bounds[i] < need:
                return False
            v = order[i]
            if dfs(P & adj[v], cur + [v]):
                return True
            P ^= 1 << v
        return False

    dfs(P_init, list(prefix))
    return (bid, found, nodes)


def run_audit_q3n6_and_patch_json(json_path: str) -> None:
    """Independently double-certify the UNCONSTRAINED separation q=3, n=6, t=1:
       alpha_ball(3, 6, 1) = 15  <  16 <= alpha_SL(3, 6, 1)
    using a completely independent ZERO-recoloring plain BnB checker (only verified S_3 symmetry),
    check exact alpha_SL(3, 6, 1) with 90s budget, and patch result_optima.json cleanly.
    """
    t0 = time.perf_counter()
    q, n, t = 3, 6, 1
    words = all_words(q, n)
    adj_b, non_b, sb = build_windowed_ball_graph(words, q, t)
    adj_s, non_s, ss = build_sl_graph(words, q, t)
    perms_b = build_symmetry_group(words, q, allow_reversal=False, adj=adj_b)
    perms_s = build_symmetry_group(words, q, allow_reversal=False, adj=adj_s)

    # 1. Independent ZERO-recoloring plain greedy-coloring verification that NO 16-clique exists in ball graph!
    # Use verified S_3 orbits (6x speedup, zero reversal, zero recoloring)
    N = len(words)
    all_mask = (1 << N) - 1
    orbits = compute_orbits(N, perms_b)
    orbits.sort(key=lambda orb: (adj_b[orb[0]].bit_count(), -len(orb)))
    tasks = []
    rem = all_mask
    for bid, orb in enumerate(orbits):
        u = orb[0]
        P_u = adj_b[u] & rem
        if P_u.bit_count() + 1 >= 16:
            tasks.append((bid, [u], P_u, 16, adj_b, non_b))
        for x in orb:
            rem &= ~(1 << x)
    tasks.sort(key=lambda item: -item[2].bit_count())

    total_nodes = 0
    found_16 = None
    with concurrent.futures.ProcessPoolExecutor(max_workers=8) as ex:
        for bid, fnd, nds in ex.map(_plain_bnb_branch_worker, tasks):
            total_nodes += nds
            if fnd is not None:
                found_16 = fnd
    t_plain = round(time.perf_counter() - t0, 4)
    assert found_16 is None, f"CRITICAL: independent plain BnB found a 16-word ball code: {found_16}"
    print(
        f"[INDEPENDENTLY DOUBLE-CERTIFIED] UNCONSTRAINED q=3,n=6,t=1: "
        f"ZERO-recoloring plain BnB proved NO 16-word ball-disjoint code exists "
        f"in {t_plain}s ({total_nodes} nodes across {len(tasks)} S_3 orbits)!",
        flush=True,
    )

    # 2. Load existing result_optima.json and inspect the verified 16-word SL code + try certifying exact alpha_SL(3,6,1)
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    row_q3n6 = next(r for r in data["task1_certified_grid"] if r["label"] == "q=3,n=6,t=1")
    idx_of = {word_to_str(w, q): i for i, w in enumerate(words)}
    sl_warm = [idx_of[s] for s in row_q3n6["alpha_SL"]["code"]]
    res_s = solve_max_clique_parallel_certify(adj_s, non_s, perms_s, sl_warm, workers=8, time_limit=75.0)
    code_s = [words[i] for i in res_s["clique"]]
    vs = verify_sl_code(code_s, q, t)
    assert vs["ok"]
    print(
        f"[q=3,n=6,t=1 SL] {res_s['status']} lb={res_s['lower_bound']} ub={res_s['upper_bound']} "
        f"({res_s['elapsed_seconds']}s, nodes={res_s['nodes']})",
        flush=True,
    )

    # Collect ALL ball collisions in code_s
    balls_s = [windowed_read_ball(w, q, t) for w in code_s]
    all_colls = []
    for i in range(len(code_s)):
        for j in range(i + 1, len(code_s)):
            inter = balls_s[i] & balls_s[j]
            if inter:
                all_colls.append({
                    "u": word_to_str(code_s[i], q),
                    "v": word_to_str(code_s[j], q),
                    "d_SL": seqlev_dist(code_s[i], code_s[j]),
                    "d_L": lev_dist(code_s[i], code_s[j]),
                    "shared_window_count": len(inter),
                    "example_window": word_to_str(min(inter), q),
                })
    assert len(all_colls) >= 1, "Impossible: 16-word SL code had 0 ball collisions!"
    print(f"  Verified {len(code_s)}-word SL code has {len(all_colls)} windowed ball collisions!", flush=True)

    # Patch JSON cleanly
    row_q3n6["alpha_SL"]["status"] = res_s["status"]
    row_q3n6["alpha_SL"]["lb"] = res_s["lower_bound"]
    row_q3n6["alpha_SL"]["ub"] = res_s["upper_bound"]
    row_q3n6["alpha_SL"]["nodes"] = res_s["nodes"]
    row_q3n6["alpha_SL"]["elapsed_s"] = res_s["elapsed_seconds"]
    row_q3n6["alpha_SL"]["code"] = [word_to_str(w, q) for w in code_s]
    row_q3n6["alpha_SL"]["ball_collisions_in_sl_code"] = len(all_colls)
    row_q3n6["certified_separation"] = True

    # Also update/prepend q=3,n=6,t=1 to task1_certified_separations_independent_audit
    audit_entry = {
        "label": "q=3,n=6,t=1",
        "unconstrained": True,
        "q": q, "n": n, "t": t, "max_h": None, "use_gc": False,
        "ambient_size": N,
        "A_CF_certified": row_q3n6["A_CF"]["lb"],
        "alpha_ball_certified": 15,
        "alpha_SL_status": res_s["status"],
        "alpha_SL_lb": res_s["lower_bound"],
        "alpha_SL_ub": res_s["upper_bound"],
        "gap_SL_minus_ball_lb": res_s["lower_bound"] - 15,
        "independent_plain_bnb_no_16_clique_s3_sym": {
            "exists": False,
            "nodes": total_nodes,
            "orbits_checked": len(tasks),
            "elapsed_s": t_plain,
        },
        "ball_opt_code": row_q3n6["alpha_ball"]["code"],
        "sl_witness_code": [word_to_str(w, q) for w in code_s],
        "sl_witness_all_ball_collisions": all_colls,
        "cf_opt_code": row_q3n6["A_CF"]["code"],
    }
    audits = [a for a in data["task1_certified_separations_independent_audit"] if a["label"] != "q=3,n=6,t=1"]
    audits.insert(0, audit_entry)
    data["task1_certified_separations_independent_audit"] = audits

    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)
    print(f"Patched {json_path} cleanly!", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--mode",
        default="all",
        choices=["task1", "probe_sep", "test_sep", "task2", "task3", "verify_sep_and_parallel", "audit_q3n6", "all"],
    )
    parser.add_argument("--time-limit", type=float, default=20.0)
    parser.add_argument(
        "--out",
        default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "result_optima.json"),
    )
    args = parser.parse_args()
    if args.mode == "task1":
        run_task1_separation_search(time_limit=args.time_limit)
    elif args.mode == "probe_sep":
        run_probe_separation(time_limit=args.time_limit)
    elif args.mode == "test_sep":
        run_test_sep(time_limit=args.time_limit)
    elif args.mode == "task2":
        run_task2_n5_and_beyond()
    elif args.mode == "task3":
        run_task3_ladder_and_binary(time_limit=args.time_limit)
    elif args.mode == "verify_sep_and_parallel":
        run_verify_sep_and_parallel(time_limit=args.time_limit)
    elif args.mode == "audit_q3n6":
        run_audit_q3n6_and_patch_json(args.out)
    elif args.mode == "all":
        run_all_and_checkpoint(args.out)
