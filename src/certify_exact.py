"""Exact optimality certification and three-tier comparison for q = 4, t = 1, n = 4, 5.

Implements a pure-Python 3.12 bitmask branch-and-bound Maximum Clique solver
(BBMC-style greedy coloring + Tomita Re-NUMBER color repair + exact S_4 alphabet-
permutation orbit symmetry breaking + ball-volume packing upper bound for windowed
read balls + 1-for-2 local search warm start).

Certifies (or provides exact [LB, UB] bounds if a time limit is reached):
- q = 4, t = 1, n = 4 (unconstrained & h <= 2): alpha(ball), alpha(SL), A_CF (d_L >= 5).
- q = 4, t = 1, n = 5 (unconstrained & h <= 2): alpha(ball), alpha(SL), A_CF (d_L >= 5).

Note: Alphabet permutations S_4 (order 24) are exact symmetries of the windowed
channel and homopolymer-constrained spaces. String reversal is NOT a symmetry of
the windowed channel and is never used.

Saves machine-readable checkpoint to results/exact_optima.json.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import random
import sys
import time
from typing import Dict, List, Optional, Sequence, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from slcodes_lib import (
    Word,
    canonicalize_sq,
    filter_candidates,
    lev,
    lev_at_least,
    max_homopolymer_run,
    seqlev,
    sq_orbits,
    validate_code,
    window_ball_ints_t1_q4,
    word_to_int,
    word_to_str,
)


def build_compatibility_graph(
    words: Sequence[Word],
    kind: str,
    n: int,
    t: int = 1,
    q: int = 4,
) -> Tuple[List[int], Optional[List[int]]]:
    """Build compatibility adjacency bitmasks `adj[i]` for `kind` in {'ball', 'sl', 'cf'}.

    Returns (adj, ball_sizes) where `ball_sizes` is populated for `kind == 'ball'` and None otherwise.
    Bit j of adj[i] is 1 iff i != j and words[i], words[j] are compatible.
    """
    m = len(words)
    adj = [0] * m
    ball_sizes: Optional[List[int]] = None

    if kind == "ball":
        assert q == 4 and t == 1
        ball_masks = [0] * m
        ball_sizes = [0] * m
        for i, w in enumerate(words):
            b = window_ball_ints_t1_q4(word_to_int(w, 4), n)
            mask = 0
            for p in b:
                mask |= 1 << p
            ball_masks[i] = mask
            ball_sizes[i] = len(b)
        for i in range(m):
            mi = ball_masks[i]
            row = adj[i]
            for j in range(i + 1, m):
                if (mi & ball_masks[j]) == 0:
                    row |= 1 << j
                    adj[j] |= 1 << i
            adj[i] = row
    elif kind == "sl":
        thresh = 2 * t + 1
        for i in range(m):
            ui = words[i]
            row = adj[i]
            for j in range(i + 1, m):
                if seqlev(ui, words[j]) >= thresh:
                    row |= 1 << j
                    adj[j] |= 1 << i
            adj[i] = row
    elif kind == "cf":
        thresh = 4 * t + 1
        for i in range(m):
            ui = words[i]
            row = adj[i]
            for j in range(i + 1, m):
                if lev_at_least(ui, words[j], thresh):
                    row |= 1 << j
                    adj[j] |= 1 << i
            adj[i] = row
    else:
        raise ValueError(f"Unknown graph kind: {kind}")

    return adj, ball_sizes


def certified_ball_lp_dual_upper_bound(
    words: Sequence[Word],
    n: int,
    q: int = 4,
    iters: int = 400,
) -> Dict[str, object]:
    """Compute an exact integer-verified fractional-packing dual upper bound on alpha(ball).

    Any non-negative integer weight vector Y over Sigma^n satisfies:
        M * |C| <= sum_{w in C} sum_{p in B_1(w)} Y[p] <= sum_p Y[p] = S,
    where M = min_{w in V} sum_{p in B_1(w)} Y[p]. Hence |C| <= S // M with zero
    floating-point rounding error.
    """
    assert q == 4
    num_win = 4 ** n
    balls = [list(window_ball_ints_t1_q4(word_to_int(w, 4), n)) for w in words]
    m = len(words)

    # Active windows
    active = [False] * num_win
    for b in balls:
        for p in b:
            active[p] = True

    # Initialize uniform over active windows
    n_act = sum(1 for a in active if a)
    y = [1.0 / n_act if active[p] else 0.0 for p in range(num_win)]
    y_acc = [0.0] * num_win

    # Primal-dual multiplicative weights (Hedge) solving max_{y in Delta} min_i (A y)_i
    x = [1.0 / m] * m
    best_ratio = float("inf")
    best_y = y[:]

    for r in range(1, iters + 1):
        # Compute coverage cov[i] = sum_{p in B_1(w_i)} y[p]
        cov = [sum(y[p] for p in b) for b in balls]
        c_min = min(cov)
        if c_min > 0.0:
            ratio = 1.0 / c_min
            if ratio < best_ratio:
                best_ratio = ratio
                best_y = y[:]

        # Adversary updates x toward lowest-coverage codewords
        eta_x = 12.0 * math.sqrt(math.log(m + 1) / (r + 10.0))
        scale_c = max(c_min, 1e-12)
        x_sum = 0.0
        for i in range(m):
            # Clamp exponent for numerical stability
            arg = -eta_x * (cov[i] - c_min) / scale_c
            if arg < -40.0:
                xi = 0.0
            else:
                xi = x[i] * math.exp(arg)
            x[i] = xi
            x_sum += xi
        inv_x = 1.0 / x_sum
        for i in range(m):
            x[i] *= inv_x

        # Player computes gain[p] = sum_{i : p in B_1(w_i)} x[i] and updates y
        gain = [0.0] * num_win
        for i, b in enumerate(balls):
            xi = x[i]
            if xi > 0.0:
                for p in b:
                    gain[p] += xi
        g_max = max(gain)
        eta_y = 2.0 / math.sqrt(r + 10.0)
        y_sum = 0.0
        for p in range(num_win):
            if active[p]:
                yp = y[p] * math.exp(eta_y * (gain[p] - g_max) / max(g_max, 1e-12))
                y[p] = yp
                y_sum += yp
        inv_y = 1.0 / y_sum
        for p in range(num_win):
            if active[p]:
                y[p] *= inv_y
                y_acc[p] += y[p]

        # Also check time-averaged iterate y_avg
        if r >= 50 and (r % 25 == 0 or r == iters):
            inv_r = 1.0 / r
            y_avg = [v * inv_r for v in y_acc]
            c_min_avg = min(sum(y_avg[p] for p in b) for b in balls)
            if c_min_avg > 0.0 and (1.0 / c_min_avg) < best_ratio:
                best_ratio = 1.0 / c_min_avg
                best_y = y_avg

    # Exact zero-error integer certification
    scale = 10 ** 9
    Y = [max(0, int(round(v * scale))) for v in best_y]
    S = sum(Y)
    M = min(sum(Y[p] for p in b) for b in balls)
    assert M > 0, "Dual certificate has zero minimum coverage!"
    exact_floor_ub = S // M
    return {
        "method": "integer_certified_fractional_packing_dual",
        "exact_rational_S": S,
        "exact_rational_M": M,
        "fractional_bound": round(S / M, 4),
        "certified_integer_upper_bound": exact_floor_ub,
    }


def warm_start_local_search(
    adj: Sequence[int],
    ball_sizes: Optional[Sequence[int]] = None,
    restarts: int = 200,
    seed: int = 42,
    ils_rounds: int = 0,
) -> List[int]:
    """Randomized greedy + 1-for-2 swap local search for a strong initial clique in `adj`."""
    m = len(adj)
    if m == 0:
        return []
    rng = random.Random(seed)
    all_mask = (1 << m) - 1
    best_clique: List[int] = []

    # Pre-sort vertices by descending degree (or ascending ball size) for deterministic seed runs
    deg = [adj[i].bit_count() for i in range(m)]
    base_orders = [
        sorted(range(m), key=lambda i: -deg[i]),
        sorted(range(m), key=lambda i: deg[i]),
    ]
    if ball_sizes is not None:
        base_orders.append(sorted(range(m), key=lambda i: (ball_sizes[i], -deg[i])))

    for r in range(restarts):
        if r < len(base_orders):
            order = base_orders[r]
        else:
            order = list(range(m))
            rng.shuffle(order)

        # Greedy build
        clique: List[int] = []
        cand = all_mask
        for v in order:
            if (cand >> v) & 1:
                clique.append(v)
                cand &= adj[v]
                if not cand:
                    break

        # 1-for-2 local search improvement
        improved = True
        while improved:
            improved = False
            clique_mask = 0
            for v in clique:
                clique_mask |= 1 << v
            # Try removing each vertex `u` in clique and finding 2 mutually compatible vertices in the remaining common neighborhood
            indices = list(range(len(clique)))
            rng.shuffle(indices)
            for idx in indices:
                u = clique[idx]
                rem_mask = all_mask ^ clique_mask
                for j, w in enumerate(clique):
                    if j != idx:
                        rem_mask &= adj[w]
                if rem_mask.bit_count() < 2:
                    continue
                # Extract vertices in rem_mask and check if any pair is compatible
                rem_verts: List[int] = []
                tmp = rem_mask
                while tmp:
                    lsb = tmp & -tmp
                    rem_verts.append(lsb.bit_length() - 1)
                    tmp ^= lsb
                found_pair = None
                for a_i in range(len(rem_verts)):
                    va = rem_verts[a_i]
                    inter = adj[va] & rem_mask
                    if inter:
                        lsb = inter & -inter
                        vb = lsb.bit_length() - 1
                        found_pair = (va, vb)
                        break
                if found_pair is not None:
                    va, vb = found_pair
                    clique.pop(idx)
                    clique.append(va)
                    clique.append(vb)
                    # Greedily extend further if possible
                    ext = all_mask
                    for w in clique:
                        ext &= adj[w]
                    while ext:
                        lsb = ext & -ext
                        w_new = lsb.bit_length() - 1
                        clique.append(w_new)
                        ext &= adj[w_new]
                    improved = True
                    break

        if len(clique) > len(best_clique):
            best_clique = clique[:]

    # Iterated Local Search (random 2-drop perturbation + greedy refill + 1-for-2 swap)
    for _ in range(ils_rounds):
        if len(best_clique) < 3:
            break
        cur = best_clique[:]
        # Drop 2 random vertices
        for _d in range(2):
            cur.pop(rng.randrange(len(cur)))
        # Greedily refill in randomized order
        cand = all_mask
        for w in cur:
            cand &= adj[w]
        while cand:
            verts: List[int] = []
            tmp = cand
            while tmp:
                lsb = tmp & -tmp
                verts.append(lsb.bit_length() - 1)
                tmp ^= lsb
            pick = rng.choice(verts)
            cur.append(pick)
            cand &= adj[pick]
        # 1-for-2 sweep on perturbed clique
        clique_mask = 0
        for v in cur:
            clique_mask |= 1 << v
        for idx in range(len(cur)):
            rem_mask = all_mask ^ clique_mask
            for j, w in enumerate(cur):
                if j != idx:
                    rem_mask &= adj[w]
            if rem_mask.bit_count() < 2:
                continue
            rem_verts = []
            tmp = rem_mask
            while tmp:
                lsb = tmp & -tmp
                rem_verts.append(lsb.bit_length() - 1)
                tmp ^= lsb
            found_pair = None
            for va in rem_verts:
                inter = adj[va] & rem_mask
                if inter:
                    vb = (inter & -inter).bit_length() - 1
                    found_pair = (va, vb)
                    break
            if found_pair is not None:
                cur.pop(idx)
                cur.extend(found_pair)
                ext = all_mask
                for w in cur:
                    ext &= adj[w]
                while ext:
                    lsb = ext & -ext
                    wn = lsb.bit_length() - 1
                    cur.append(wn)
                    ext &= adj[wn]
                break
        if len(cur) > len(best_clique):
            best_clique = cur[:]

    return best_clique


def _degeneracy_order(sub_verts: List[int], adj: Sequence[int]) -> List[int]:
    """Order `sub_verts` in smallest-degree-last order (high-core vertices placed last)."""
    k = len(sub_verts)
    sub_mask = 0
    for v in sub_verts:
        sub_mask |= 1 << v
    rem = sub_mask
    # Map vertex -> current degree inside rem
    active = set(sub_verts)
    order: List[int] = []
    # For speed on small/medium subgraphs, simple iterative min-degree removal
    while active:
        min_v = -1
        min_d = 10**9
        for v in active:
            d = (adj[v] & rem).bit_count()
            if d < min_d:
                min_d = d
                min_v = v
        order.append(min_v)
        active.remove(min_v)
        rem ^= 1 << min_v
    return order


class ExactCliqueSolver:
    """BBMC-style bitmask maximum-clique solver with Re-NUMBER coloring & volume bound."""

    def __init__(
        self,
        sub_adj: List[int],
        sub_non_adj: List[int],
        sub_ball_sizes: Optional[List[int]],
        total_windows: int,
        initial_best: int,
        deadline: float,
    ) -> None:
        self.adj = sub_adj
        self.non_adj = sub_non_adj
        self.ball_sizes = sub_ball_sizes
        self.total_windows = total_windows
        self.best_size = initial_best
        self.best_clique: List[int] = []
        self.nodes = 0
        self.deadline = deadline
        self.timed_out = False
        self.n_verts = len(sub_adj)

    def _color_sort_with_renumber(
        self,
        p_mask: int,
        k_min: int,
    ) -> Tuple[List[int], List[int]]:
        """Greedy bitmask coloring with Tomita Re-NUMBER repair.

        Returns (order, colors) where vertices with color < k_min are kept in front
        (never branched on) and vertices with color >= k_min are placed in ascending
        color order so branching proceeds from the end backwards.
        """
        non_adj = self.non_adj
        adj = self.adj
        q = p_mask
        # C_masks[c] holds bitmask of vertices assigned color c (1-indexed)
        c_masks: List[int] = [0]
        order: List[int] = []
        colors: List[int] = []
        color = 0

        while q:
            color += 1
            c_mask = 0
            avail = q
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                q ^= lsb
                avail &= non_adj[v]
                c_mask |= lsb
            c_masks.append(c_mask)

            # Apply Re-NUMBER repair when color >= k_min
            if color >= k_min and k_min >= 3:
                repaired_mask = c_mask
                tmp = c_mask
                while tmp:
                    lsb = tmp & -tmp
                    v = lsb.bit_length() - 1
                    tmp ^= lsb
                    av = adj[v]
                    # Look for color class k1 < k_min where v has 0 or 1 neighbor
                    recolored = False
                    for k1 in range(1, k_min):
                        inter = av & c_masks[k1]
                        if inter == 0:
                            c_masks[k1] |= lsb
                            repaired_mask ^= lsb
                            recolored = True
                            break
                        if (inter & (inter - 1)) == 0:
                            w = inter.bit_length() - 1
                            aw = adj[w]
                            # Check if w can move to some k2 in (1 .. k_min-1), k2 != k1, with ZERO neighbors
                            for k2 in range(1, k_min):
                                if k2 != k1 and (aw & c_masks[k2]) == 0:
                                    c_masks[k1] = (c_masks[k1] ^ inter) | lsb
                                    c_masks[k2] |= inter
                                    repaired_mask ^= lsb
                                    recolored = True
                                    break
                            if recolored:
                                break
                c_masks[color] = repaired_mask
                if repaired_mask == 0:
                    c_masks.pop()
                    color -= 1

        # Emit vertices grouped by ascending color class
        for c in range(1, len(c_masks)):
            m = c_masks[c]
            while m:
                lsb = m & -m
                order.append(lsb.bit_length() - 1)
                colors.append(c)
                m ^= lsb
        return order, colors

    def _volume_prune(self, p_mask: int, needed: int, free_windows: int) -> bool:
        """Return True if even the `needed` smallest balls in `p_mask` exceed `free_windows`."""
        bs = self.ball_sizes
        if bs is None:
            return False
        if needed <= 0:
            return False
        # Collect ball sizes in p_mask
        sizes: List[int] = []
        m = p_mask
        while m:
            lsb = m & -m
            sizes.append(bs[lsb.bit_length() - 1])
            m ^= lsb
        if len(sizes) < needed:
            return True
        sizes.sort()
        return sum(sizes[:needed]) > free_windows

    def solve(self, root_mask: int, current_clique: List[int], free_windows: int) -> None:
        """Run branch-and-bound search from `root_mask`."""
        self._expand(root_mask, current_clique, free_windows)

    def _expand(self, p_mask: int, clique: List[int], free_windows: int) -> None:
        self.nodes += 1
        if (self.nodes & 4095) == 0:
            if time.perf_counter() >= self.deadline:
                self.timed_out = True
                return

        cur_len = len(clique)
        needed = self.best_size - cur_len + 1
        if p_mask.bit_count() < needed:
            return
        if self.ball_sizes is not None and self._volume_prune(p_mask, needed, free_windows):
            return

        order, colors = self._color_sort_with_renumber(p_mask, needed)
        adj = self.adj
        bs = self.ball_sizes

        # Branch in reverse order (highest color first)
        for i in range(len(order) - 1, -1, -1):
            if self.timed_out:
                return
            if cur_len + colors[i] <= self.best_size:
                return
            v = order[i]
            v_bit = 1 << v
            p_mask ^= v_bit
            new_p = p_mask & adj[v]
            new_free = free_windows - bs[v] if bs is not None else free_windows
            if cur_len + 1 > self.best_size:
                self.best_size = cur_len + 1
                self.best_clique = clique + [v]
            if new_p != 0:
                clique.append(v)
                self._expand(new_p, clique, new_free)
                clique.pop()


def solve_exact_s4(
    words: Sequence[Word],
    kind: str,
    n: int,
    t: int = 1,
    q: int = 4,
    time_limit_sec: float = 45.0,
    warm_restarts: int = 200,
    seed: int = 0,
) -> Dict[str, object]:
    """Solve maximum independent set of conflict graph (max clique of compat graph) with S_4 symmetry."""
    t0 = time.perf_counter()
    adj, ball_sizes = build_compatibility_graph(words, kind=kind, n=n, t=t, q=q)
    m = len(words)
    edge_count = sum(a.bit_count() for a in adj) // 2

    # Warm start via local search (+ ILS perturbation at n=5)
    ils_rounds = 400 if n >= 5 and kind in ("ball", "sl") else 0
    best_global = warm_start_local_search(
        adj, ball_sizes=ball_sizes, restarts=warm_restarts, seed=seed, ils_rounds=ils_rounds
    )
    best_size = len(best_global)

    lp_dual_cert: Optional[Dict[str, object]] = None
    if kind == "ball" and q == 4 and t == 1:
        lp_dual_cert = certified_ball_lp_dual_upper_bound(words, n=n, q=q, iters=500)

    # Trivial edge case: empty compatibility graph
    if edge_count == 0:
        best_global = [0] if m > 0 else []
        best_size = len(best_global)
        return {
            "kind": kind,
            "q": q,
            "n": n,
            "t": t,
            "num_vertices": m,
            "compat_edges": 0,
            "s4_orbits": len(sq_orbits(words)),
            "status": "CERTIFIED",
            "lower_bound": best_size,
            "upper_bound": best_size,
            "best_size": best_size,
            "code": [word_to_str(words[i], q) for i in best_global],
            "total_nodes": 0,
            "orbits_completed": len(sq_orbits(words)),
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        }

    # Exact S_4 orbit decomposition
    word_to_idx = {w: i for i, w in enumerate(words)}
    orbits = sq_orbits(words)
    # Sort orbits by INCREASING compatibility degree of canonical rep (smallest-degree / largest-ball first!)
    # Putting tiny-ball / high-degree orbits (like AAAAA) LAST makes their remaining pool U_k tiny!
    rep_list = sorted(orbits.keys(), key=lambda r: (adj[word_to_idx[r]].bit_count(), r))

    # Precompute bitmasks U_k = union of orbits[rep_list[j]] for j >= k
    orbit_masks: List[int] = []
    for rep in rep_list:
        om = 0
        for w in orbits[rep]:
            om |= 1 << word_to_idx[w]
        orbit_masks.append(om)

    suffix_masks = [0] * len(rep_list)
    acc = 0
    for k in range(len(rep_list) - 1, -1, -1):
        acc |= orbit_masks[k]
        suffix_masks[k] = acc

    total_windows = q ** n
    deadline = t0 + time_limit_sec
    total_nodes = 0
    orbits_completed = 0
    global_ub = best_size
    all_completed = True

    for k, rep in enumerate(rep_list):
        ri = word_to_idx[rep]
        cand_mask = adj[ri] & suffix_masks[k]
        cand_count = cand_mask.bit_count()
        if 1 + cand_count <= best_size:
            orbits_completed += 1
            continue

        # Extract candidate vertices and build compact re-indexed subgraph in degeneracy order
        cand_verts: List[int] = []
        tmp = cand_mask
        while tmp:
            lsb = tmp & -tmp
            cand_verts.append(lsb.bit_length() - 1)
            tmp ^= lsb

        # Degeneracy ordering gives tightest greedy colorings
        ordered_verts = _degeneracy_order(cand_verts, adj)
        sub_n = len(ordered_verts)
        full_to_sub = {v: idx for idx, v in enumerate(ordered_verts)}
        sub_all = (1 << sub_n) - 1
        sub_adj = [0] * sub_n
        sub_non_adj = [0] * sub_n
        for idx, v in enumerate(ordered_verts):
            row = 0
            inter = adj[v] & cand_mask
            while inter:
                lsb = inter & -inter
                u = lsb.bit_length() - 1
                row |= 1 << full_to_sub[u]
                inter ^= lsb
            sub_adj[idx] = row
            sub_non_adj[idx] = (sub_all ^ row) & ~(1 << idx)

        sub_bs = [ball_sizes[v] for v in ordered_verts] if ball_sizes is not None else None
        free_win = total_windows - ball_sizes[ri] if ball_sizes is not None else total_windows

        # Quick root upper bound check before starting search
        solver = ExactCliqueSolver(
            sub_adj=sub_adj,
            sub_non_adj=sub_non_adj,
            sub_ball_sizes=sub_bs,
            total_windows=total_windows,
            initial_best=best_size - 1,
            deadline=deadline,
        )
        root_order, root_colors = solver._color_sort_with_renumber(sub_all, max(1, best_size))
        root_color_ub = 1 + (root_colors[-1] if root_colors else 0)
        root_ub = root_color_ub
        if sub_bs is not None:
            # Tightest volume UB for this orbit
            s_sorted = sorted(sub_bs)
            s_acc = 0
            vol_cnt = 0
            for sz in s_sorted:
                if s_acc + sz <= free_win:
                    s_acc += sz
                    vol_cnt += 1
                else:
                    break
            if 1 + vol_cnt < root_ub:
                root_ub = 1 + vol_cnt

        if root_ub <= best_size:
            orbits_completed += 1
            continue

        if time.perf_counter() >= deadline:
            all_completed = False
            if root_ub > global_ub:
                global_ub = root_ub
            continue

        solver.solve(sub_all, [], free_win)
        total_nodes += solver.nodes

        if solver.best_size + 1 > best_size:
            best_size = solver.best_size + 1
            best_global = [ri] + [ordered_verts[idx] for idx in solver.best_clique]

        if solver.timed_out:
            all_completed = False
            if root_ub > global_ub:
                global_ub = root_ub
        else:
            orbits_completed += 1

    if all_completed:
        global_ub = best_size
    else:
        global_ub = max(global_ub, best_size)
        if lp_dual_cert is not None:
            dual_ub = int(lp_dual_cert["certified_integer_upper_bound"])
            if dual_ub < global_ub:
                global_ub = dual_ub
            if global_ub == best_size:
                all_completed = True

    code_strs = [word_to_str(words[i], q) for i in best_global]
    elapsed = round(time.perf_counter() - t0, 3)

    out_dict: Dict[str, object] = {
        "kind": kind,
        "q": q,
        "n": n,
        "t": t,
        "num_vertices": m,
        "compat_edges": edge_count,
        "s4_orbits": len(rep_list),
        "status": "CERTIFIED" if all_completed else "BEST-FOUND",
        "lower_bound": best_size,
        "upper_bound": global_ub,
        "best_size": best_size,
        "code": code_strs,
        "total_nodes": total_nodes,
        "orbits_completed": orbits_completed,
        "elapsed_sec": elapsed,
    }
    if lp_dual_cert is not None:
        out_dict["lp_dual_certificate"] = lp_dual_cert
    return out_dict


def _independent_verify_entry(entry: Dict[str, object], max_run: Optional[int]) -> Dict[str, object]:
    """Independently verify every returned codebook against its own definition AND windowed validity."""
    code = entry["code"]
    kind = entry["kind"]
    n = entry["n"]
    t = entry["t"]
    q = entry["q"]

    win_val = validate_code(code, mode="windowed", t=t, q=q, max_run=max_run)
    words = [tuple("ACGT".index(c) for c in s) for s in code]
    min_dl = win_val["min_d_L"]
    min_dsl = win_val["min_d_SL"]

    if kind == "ball":
        target_valid = bool(win_val["valid"])
    elif kind == "sl":
        bio_ok = all(max_homopolymer_run(w) <= max_run for w in words) if max_run is not None else True
        sl_ok = (len(words) <= 1) or (min_dsl is not None and min_dsl >= 2 * t + 1)
        target_valid = bio_ok and sl_ok and win_val["duplicates"] == 0
    elif kind == "cf":
        bio_ok = all(max_homopolymer_run(w) <= max_run for w in words) if max_run is not None else True
        cf_ok = (len(words) <= 1) or (min_dl is not None and min_dl >= 4 * t + 1)
        target_valid = bio_ok and cf_ok and bool(win_val["valid"])
    else:
        raise ValueError(kind)

    assert target_valid, f"Independent verification FAILED for {kind} n={n} h={max_run}: {win_val}"
    return {
        "target_criterion_valid": target_valid,
        "windowed_valid": bool(win_val["valid"]),
        "windowed_violation_count": win_val["violation_count"],
        "min_d_L": min_dl,
        "min_d_SL": min_dsl,
        "max_homopolymer_run": win_val["max_homopolymer_run"],
        "first_window_violations": win_val["first_violations"][:3],
    }


def main() -> None:
    os.makedirs("results", exist_ok=True)
    t_total = time.perf_counter()

    specs = [
        # (label, n, max_run, kinds, time_limit_per_kind)
        ("n4_unconstrained", 4, None, ("ball", "sl", "cf"), 30.0),
        ("n4_h2", 4, 2, ("ball", "sl", "cf"), 30.0),
        ("n5_h2", 5, 2, ("cf", "ball", "sl"), 30.0),
        ("n5_unconstrained", 5, None, ("cf", "ball", "sl"), 30.0),
    ]

    results: Dict[str, Dict[str, object]] = {}
    for label, n, max_run, kinds, tl in specs:
        words = filter_candidates(n, q=4, max_run=max_run)
        regime_res: Dict[str, object] = {
            "q": 4,
            "n": n,
            "t": 1,
            "max_run": max_run,
            "candidate_pool_size": len(words),
            "tiers": {},
        }
        for kind in kinds:
            restarts = 300 if n == 5 else 100
            res = solve_exact_s4(
                words,
                kind=kind,
                n=n,
                t=1,
                q=4,
                time_limit_sec=tl,
                warm_restarts=restarts,
                seed=2026 + n * 100 + (0 if max_run is None else max_run),
            )
            res["verification"] = _independent_verify_entry(res, max_run=max_run)
            regime_res["tiers"][kind] = res
            print(
                f"[{label} | {kind:4s}] {res['status']:10s} "
                f"LB={res['lower_bound']:2d} UB={res['upper_bound']:2d} | "
                f"win_valid={res['verification']['windowed_valid']} "
                f"win_viol={res['verification']['windowed_violation_count']} | "
                f"nodes={res['total_nodes']} orbits={res['orbits_completed']}/{res['s4_orbits']} "
                f"({res['elapsed_sec']}s)"
            )
        results[label] = regime_res

    payload = {
        "description": "Exact optimality certification & three-tier bounds for q=4, t=1, n=4,5 (unconstrained and h<=2).",
        "symmetry_group": "S_4 (alphabet permutations only; string reversal excluded)",
        "regimes": results,
        "total_elapsed_sec": round(time.perf_counter() - t_total, 3),
    }
    out_path = os.path.join("results", "exact_optima.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
    print(f"Saved {out_path} in {payload['total_elapsed_sec']}s.")


if __name__ == "__main__":
    main()
