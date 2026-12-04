"""Independent adversarial referee verification script for binary n=10, t=1
(`A_CF(2,10,1) = 8`, `alpha_ball(2,10,1) = 26`, `alpha_SL(2,10,1) = 27`).

Pure Python 3.12 standard library only; zero side effects on import (< 0.05 s);
zero shared code with the author's scripts.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parents[3]
AUTHOR_DIR = REPO_ROOT / "new_checks_2026-11-21" / "swarm_2026-12-03" / "binary_n10_exact"
AUTHOR_JSON = AUTHOR_DIR / "result_binary_n10_exact.json"

WordBits = Tuple[int, ...]


# ---------------------------------------------------------------------------
# 1. Raw Textbook Definitions (Zero Shortcuts)
# ---------------------------------------------------------------------------

def unpack_bits(x: int, n: int) -> WordBits:
    return tuple((x >> (n - 1 - i)) & 1 for i in range(n))


def pack_bits(w: WordBits) -> int:
    v = 0
    for b in w:
        v = (v << 1) | b
    return v


def bits_to_str(w: WordBits) -> str:
    return "".join("1" if b else "0" for b in w)


def str_to_bits(s: str) -> WordBits:
    if not all(ch in ("0", "1") for ch in s):
        raise ValueError(f"Non-binary string: {s!r}")
    return tuple(1 if ch == "1" else 0 for ch in s)


def max_run(w: WordBits) -> int:
    if not w:
        return 0
    best = cur = 1
    prev = w[0]
    for b in w[1:]:
        if b == prev:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = b
            cur = 1
    return best


def wagner_fischer_full(u: WordBits, v: WordBits) -> Tuple[int, int, int, int]:
    """Compute full textbook (|u|+1) x (|v|+1) DP table D[i][j] = d_L(u[:i], v[:j]).
    Returns (d_L(u,v), dir_sl(u,v), dir_sl(v,u), d_SL(u,v)).
    """
    lu, lv = len(u), len(v)
    D = [[0] * (lv + 1) for _ in range(lu + 1)]
    for i in range(lu + 1):
        D[i][0] = i
    for j in range(lv + 1):
        D[0][j] = j
    for i in range(1, lu + 1):
        ui = u[i - 1]
        row = D[i]
        prow = D[i - 1]
        for j in range(1, lv + 1):
            c_sub = prow[j - 1] + (0 if ui == v[j - 1] else 1)
            c_del = prow[j] + 1
            c_ins = row[j - 1] + 1
            m = c_sub if c_sub < c_del else c_del
            row[j] = m if m < c_ins else c_ins
    dl = D[lu][lv]
    dir_uv = min(D[lu])
    dir_vu = min(D[i][lv] for i in range(lu + 1))
    dsl = dir_uv if dir_uv < dir_vu else dir_vu
    return dl, dir_uv, dir_vu, dsl


def edit_ball_1(w: WordBits) -> Set[WordBits]:
    n = len(w)
    out: Set[WordBits] = {w}
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        out.add(w[:i] + (1 - w[i],) + w[i + 1 :])
    for i in range(n + 1):
        out.add(w[:i] + (0,) + w[i:])
        out.add(w[:i] + (1,) + w[i:])
    return out


def edit_ball_t(w: WordBits, t: int) -> Set[WordBits]:
    cur: Set[WordBits] = {w}
    for _ in range(t):
        nxt: Set[WordBits] = set(cur)
        for x in cur:
            nxt |= edit_ball_1(x)
        cur = nxt
    return cur


def fixed_window_ball(w: WordBits, t: int) -> Set[WordBits]:
    """Physical fixed-window read ball B_t(w) = {win_n(x . z) : x in E_t(w), z in {0,1}^*}."""
    n = len(w)
    out: Set[WordBits] = set()
    for x in edit_ball_t(w, t):
        if len(x) >= n:
            out.add(x[:n])
        else:
            pad = n - len(x)
            for z in itertools.product((0, 1), repeat=pad):
                out.add(x + z)
    return out


def fnv1a_64_adj(adj: Sequence[int], n_verts: int) -> Tuple[int, str]:
    nw = (n_verts + 63) >> 6
    h = 14695981039346656037
    prime = 1099511628211
    mask64 = (1 << 64) - 1
    deg_sum = 0
    for u in range(n_verts):
        row = adj[u]
        deg_sum += row.bit_count()
        for w in range(nw):
            word = (row >> (64 * w)) & mask64
            h = ((h ^ word) * prime) & mask64
    return deg_sum >> 1, f"{h:016x}"


# ---------------------------------------------------------------------------
# 2. Exhaustive Textbook-DP Conflict Graph Builder + Library Cross-Checks
# ---------------------------------------------------------------------------

def _dp_worker_n10(chunk: Tuple[int, int]) -> Tuple[int, List[int], List[int], int, int, int]:
    """Worker computing raw textbook DP AND cross-checking against src/slcodes_lib.py
    and project_files/slcode.py on rows [lo, hi) of {0,1}^10."""
    lo, hi = chunk
    if str(REPO_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "src"))
    if str(REPO_ROOT / "project_files") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "project_files"))
    import slcodes_lib  # type: ignore
    import slcode  # type: ignore

    words = [unpack_bits(i, 10) for i in range(1024)]
    cf_upper: List[int] = []
    sl_upper: List[int] = []
    asym_err = 0
    lib_err = 0
    slcode_err = 0

    for u in range(lo, hi):
        wu = words[u]
        m_cf = 0
        m_sl = 0
        for v in range(u + 1, 1024):
            wv = words[v]
            dl_uv, dir_uv, dir_vu, dsl_uv = wagner_fischer_full(wu, wv)
            dl_vu, r_vu, r_uv, dsl_vu = wagner_fischer_full(wv, wu)
            if dl_uv != dl_vu or dsl_uv != dsl_vu or dir_uv != r_uv or dir_vu != r_vu:
                asym_err += 1
            if dl_uv != slcodes_lib.lev(wu, wv) or dsl_uv != slcodes_lib.seqlev(wu, wv):
                lib_err += 1
            if dsl_uv != slcode.seqlev(wu, wv):
                slcode_err += 1
            if dl_uv <= 4:
                m_cf |= 1 << v
            if dsl_uv <= 2:
                m_sl |= 1 << v
        cf_upper.append(m_cf)
        sl_upper.append(m_sl)
    return lo, cf_upper, sl_upper, asym_err, lib_err, slcode_err


def build_and_verify_n10_from_scratch(workers: int = 6) -> Tuple[List[int], List[int], List[int], Dict[str, object]]:
    """Build 1024-vertex G_CF, G_ball, G_SL from raw textbook DP & explicit B_1/B_2 balls,
    and cross-check all 523,776 pairs against src/slcodes_lib.py and project_files/slcode.py."""
    if str(REPO_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "src"))
    import slcodes_lib  # type: ignore

    words = [unpack_bits(i, 10) for i in range(1024)]

    # 1. Explicit B_1 and B_2 balls + slcodes_lib.window_ball parity
    b1_masks = [0] * 1024
    b2_masks = [0] * 1024
    lib_ball_mismatches = 0
    for i, w in enumerate(words):
        b1 = fixed_window_ball(w, 1)
        if b1 != set(slcodes_lib.window_ball(w, 1, q=2)):
            lib_ball_mismatches += 1
        m1 = 0
        for y in b1:
            m1 |= 1 << pack_bits(y)
        b1_masks[i] = m1

        b2 = fixed_window_ball(w, 2)
        m2 = 0
        for y in b2:
            m2 |= 1 << pack_bits(y)
        b2_masks[i] = m2

    # Build G_ball from B_1 overlap via inverted window owners
    win_owners = [0] * 1024
    for u, m1 in enumerate(b1_masks):
        bit_u = 1 << u
        mm = m1
        while mm:
            lb = mm & -mm
            y = lb.bit_length() - 1
            win_owners[y] |= bit_u
            mm ^= lb
    adj_ball = [0] * 1024
    for owners in win_owners:
        mm = owners
        while mm:
            lb = mm & -mm
            u = lb.bit_length() - 1
            adj_ball[u] |= owners
            mm ^= lb
    for u in range(1024):
        adj_ball[u] &= ~(1 << u)

    # 2. All 523,776 pairs textbook DP + library checks
    chunks = []
    # Balance upper-triangular work across chunks
    cur = 0
    target_pairs = 523776 // max(1, workers * 4)
    while cur < 1024:
        acc = 0
        end = cur
        while end < 1024 and (acc < target_pairs or end == cur):
            acc += 1023 - end
            end += 1
        chunks.append((cur, end))
        cur = end

    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            res = list(pool.map(_dp_worker_n10, chunks))
    else:
        res = [_dp_worker_n10(c) for c in chunks]

    adj_cf = [0] * 1024
    adj_sl = [0] * 1024
    asym_err = 0
    lib_err = 0
    slcode_err = 0
    for lo, cf_rows, sl_rows, ae, le, se in res:
        asym_err += ae
        lib_err += le
        slcode_err += se
        for off, (m_cf, m_sl) in enumerate(zip(cf_rows, sl_rows)):
            u = lo + off
            bit_u = 1 << u
            adj_cf[u] |= m_cf
            mm = m_cf
            while mm:
                lb = mm & -mm
                v = lb.bit_length() - 1
                adj_cf[v] |= bit_u
                mm ^= lb
            adj_sl[u] |= m_sl
            mm = m_sl
            while mm:
                lb = mm & -mm
                v = lb.bit_length() - 1
                adj_sl[v] |= bit_u
                mm ^= lb

    # 3. Verify Theorem 2 at t=2: v in B_2(u) <=> u in B_2(v) <=> d_SL(u,v) <= 2
    thm2_b2_mismatches = 0
    for u in range(1024):
        b2_no_self = b2_masks[u] & ~(1 << u)
        if b2_no_self != adj_sl[u]:
            thm2_b2_mismatches += 1

    e_cf, h_cf = fnv1a_64_adj(adj_cf, 1024)
    e_ball, h_ball = fnv1a_64_adj(adj_ball, 1024)
    e_sl, h_sl = fnv1a_64_adj(adj_sl, 1024)

    sl_sub_ball = all((adj_sl[i] & ~adj_ball[i]) == 0 for i in range(1024))
    ball_sub_cf = all((adj_ball[i] & ~adj_cf[i]) == 0 for i in range(1024))

    def is_aut(adj: Sequence[int], perm: Sequence[int]) -> bool:
        for i in range(1024):
            img = 0
            m = adj[i]
            while m:
                lb = m & -m
                j = lb.bit_length() - 1
                img |= 1 << perm[j]
                m ^= lb
            if img != adj[perm[i]]:
                return False
        return True

    p_comp = [i ^ 0x3FF for i in range(1024)]
    p_rev = [pack_bits(unpack_bits(i, 10)[::-1]) for i in range(1024)]
    p_msb = [i ^ 0x200 for i in range(1024)]

    summary = {
        "pairs_checked_textbook_dp": 523776,
        "asymmetry_errors_dl_or_dsl": asym_err,
        "slcodes_lib_pair_mismatches": lib_err,
        "slcode_py_pair_mismatches": slcode_err,
        "slcodes_lib_b1_ball_mismatches": lib_ball_mismatches,
        "thm2_b2_vs_dsl_le_2_mismatches": thm2_b2_mismatches,
        "edges": {"CF": e_cf, "ball": e_ball, "SL": e_sl},
        "fnv1a_64": {"CF": h_cf, "ball": h_ball, "SL": h_sl},
        "hierarchy_E_SL_subset_E_ball_subset_E_CF": sl_sub_ball and ball_sub_cf,
        "silent_window_only_edges": e_ball - e_sl,
        "cf_excess_edges_over_ball": e_cf - e_ball,
        "automorphisms": {
            "bit_complement_0x3ff": {
                "CF": is_aut(adj_cf, p_comp),
                "ball": is_aut(adj_ball, p_comp),
                "SL": is_aut(adj_sl, p_comp),
            },
            "string_reversal": {
                "CF": is_aut(adj_cf, p_rev),
                "ball": is_aut(adj_ball, p_rev),
                "SL": is_aut(adj_sl, p_rev),
            },
            "msb_flip_0x200_on_SL": is_aut(adj_sl, p_msb),
        },
    }
    return adj_cf, adj_ball, adj_sl, summary


def build_graphs_small_n(n: int, t: int = 1) -> Tuple[List[int], List[int], List[int]]:
    """Build exact G_CF (d_L <= 4t), G_ball (B_t overlap), G_SL (d_SL <= 2t) on {0,1}^n."""
    N = 1 << n
    words = [unpack_bits(i, n) for i in range(N)]
    balls = [fixed_window_ball(w, t) for w in words]
    adj_cf = [0] * N
    adj_ball = [0] * N
    adj_sl = [0] * N
    for u in range(N):
        wu = words[u]
        bu = balls[u]
        for v in range(u + 1, N):
            dl, _, _, dsl = wagner_fischer_full(wu, words[v])
            if dl <= 4 * t:
                adj_cf[u] |= 1 << v
                adj_cf[v] |= 1 << u
            if dsl <= 2 * t:
                adj_sl[u] |= 1 << v
                adj_sl[v] |= 1 << u
            if bu & balls[v]:
                adj_ball[u] |= 1 << v
                adj_ball[v] |= 1 << u
    return adj_cf, adj_ball, adj_sl


# ---------------------------------------------------------------------------
# 3. Independent Pure-Python Bitset MIS Solvers
# ---------------------------------------------------------------------------

def referee_mis_zero_sym(adj_raw: Sequence[int], subset: Optional[Sequence[int]] = None) -> Tuple[int, List[int], int]:
    """Independent zero-symmetry bitset branch-and-bound MIS solver in pure Python."""
    verts = list(range(len(adj_raw))) if subset is None else list(subset)
    m = len(verts)
    if m == 0:
        return 0, [], 0

    idx_of = {v: i for i, v in enumerate(verts)}
    sub_adj = [0] * m
    deg = [0] * m
    for i, v in enumerate(verts):
        row = 0
        mm = adj_raw[v]
        while mm:
            lb = mm & -mm
            u = lb.bit_length() - 1
            j = idx_of.get(u)
            if j is not None and j != i:
                row |= 1 << j
            mm ^= lb
        sub_adj[i] = row
        deg[i] = row.bit_count()

    # Minimum-degree-last degeneracy ordering
    alive = [True] * m
    order = [0] * m
    for pos in range(m - 1, -1, -1):
        bi = -1
        bd = -1
        for i in range(m):
            if alive[i] and deg[i] > bd:
                bd = deg[i]
                bi = i
        alive[bi] = False
        order[pos] = verts[bi]
        mm = sub_adj[bi]
        while mm:
            lb = mm & -mm
            j = lb.bit_length() - 1
            if alive[j]:
                deg[j] -= 1
            mm ^= lb

    all_mask = (1 << m) - 1
    p_of = {order[i]: i for i in range(m)}
    adj = [0] * m
    nonadj = [0] * m
    for i in range(m):
        ov = order[i]
        row = 0
        mm = adj_raw[ov]
        while mm:
            lb = mm & -mm
            ou = lb.bit_length() - 1
            j = p_of.get(ou)
            if j is not None and j != i:
                row |= 1 << j
            mm ^= lb
        adj[i] = row
        nonadj[i] = (~row) & all_mask & ~(1 << i)

    best_k = 0
    best_set: List[int] = []
    chosen = [0] * m
    nodes = 0

    def mcs_color_py(U: int, min_req: int) -> Tuple[List[int], List[int]]:
        cap = max(0, min_req - 1)
        rem = U
        cliques: List[int] = []
        while rem and len(cliques) < cap:
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            cq = lb
            cand = rem & adj[v]
            while cand:
                clb = cand & -cand
                u = clb.bit_length() - 1
                rem ^= clb
                cand ^= clb
                cq |= clb
                cand &= adj[u]
            cliques.append(cq)
        if not rem:
            return [], []
        if cap >= 2:
            scan = rem
            while scan:
                lb = scan & -scan
                scan ^= lb
                v = lb.bit_length() - 1
                nv = nonadj[v]
                for c1 in range(cap):
                    bad = cliques[c1] & nv
                    if bad == 0:
                        cliques[c1] |= lb
                        rem ^= lb
                        break
                    if (bad & (bad - 1)) == 0:
                        u = bad.bit_length() - 1
                        nu = nonadj[u]
                        swapped = False
                        for c2 in range(cap):
                            if c2 != c1 and (cliques[c2] & nu) == 0:
                                cliques[c1] ^= bad
                                cliques[c2] |= bad
                                cliques[c1] |= lb
                                rem ^= lb
                                swapped = True
                                break
                        if swapped:
                            break
            if not rem:
                return [], []
        b_v: List[int] = []
        b_c: List[int] = []
        col = len(cliques)
        while rem:
            col += 1
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            b_v.append(v)
            b_c.append(col)
            cand = rem & adj[v]
            while cand:
                clb = cand & -cand
                u = clb.bit_length() - 1
                rem ^= clb
                cand ^= clb
                b_v.append(u)
                b_c.append(col)
                cand &= adj[u]
        return b_v, b_c

    def expand(U: int, d: int) -> None:
        nonlocal best_k, best_set, nodes
        nodes += 1
        need = best_k + 1 - d
        if U.bit_count() < need:
            return
        bv, bc = mcs_color_py(U, need)
        if not bv:
            return
        P = U
        for i in range(len(bv) - 1, -1, -1):
            if d + bc[i] <= best_k:
                return
            v = bv[i]
            P ^= 1 << v
            chosen[d] = v
            if d + 1 > best_k:
                best_k = d + 1
                best_set = chosen[: d + 1]
            Pnxt = P & nonadj[v]
            if Pnxt and d + 1 + Pnxt.bit_count() > best_k:
                expand(Pnxt, d + 1)

    expand(all_mask, 0)
    return best_k, sorted(order[i] for i in best_set), nodes


def referee_mis_s2_halfsplit(adj_raw: Sequence[int], n: int) -> Tuple[int, List[int], int]:
    """Certify exact MIS on {0,1}^n using verified S_2 complement symmetry (H0 <-> H1)
    and pure-Python bitset Tomita MCS (used to certify alpha_SL(2,9,1) = 16 in pure Python)."""
    N = 1 << n
    half = N >> 1
    comp = [i ^ (N - 1) for i in range(N)]
    for i in range(N):
        img = 0
        m = adj_raw[i]
        while m:
            lb = m & -mm if False else (m & -m)
            img |= 1 << comp[lb.bit_length() - 1]
            m ^= lb
        if img != adj_raw[comp[i]]:
            raise ValueError("S_2 complement is not an automorphism!")

    # Certify alpha(H0) = alpha(H1) first via zero-symmetry MIS on 2^{n-1} vertices
    cap_h, h0_sol, n_half = referee_mis_zero_sym(adj_raw, list(range(half)))

    # Permute H0 (0..half-1) and H1 (half..N-1) separately by degeneracy
    order: List[int] = [0] * N
    for h_idx in (0, 1):
        base = h_idx * half
        deg = [(adj_raw[base + i] & (((1 << half) - 1) << base)).bit_count() for i in range(half)]
        alive = [True] * half
        for pos in range(half - 1, -1, -1):
            bi = max((i for i in range(half) if alive[i]), key=lambda i: deg[i])
            alive[bi] = False
            order[base + pos] = base + bi
            for i in range(half):
                if alive[i] and ((adj_raw[base + bi] >> (base + i)) & 1):
                    deg[i] -= 1

    all_mask = (1 << N) - 1
    h0_mask = (1 << half) - 1
    h1_mask = all_mask ^ h0_mask
    p_of = {order[i]: i for i in range(N)}
    adj = [0] * N
    nonadj = [0] * N
    for i in range(N):
        ov = order[i]
        row = 0
        mm = adj_raw[ov]
        while mm:
            lb = mm & -mm
            row |= 1 << p_of[lb.bit_length() - 1]
            mm ^= lb
        row &= ~(1 << i)
        adj[i] = row
        nonadj[i] = (~row) & all_mask & ~(1 << i)

    def mcs_sub(U: int, min_req: int) -> Tuple[List[int], List[int], int]:
        cap = max(0, min_req - 1)
        rem = U
        cliques: List[int] = []
        while rem and len(cliques) < cap:
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            cq = lb
            cand = rem & adj[v]
            while cand:
                clb = cand & -cand
                u = clb.bit_length() - 1
                rem ^= clb
                cand ^= clb
                cq |= clb
                cand &= adj[u]
            cliques.append(cq)
        if not rem:
            return [], [], len(cliques)
        if cap >= 2:
            scan = rem
            while scan:
                lb = scan & -scan
                scan ^= lb
                v = lb.bit_length() - 1
                nv = nonadj[v]
                for c1 in range(cap):
                    bad = cliques[c1] & nv
                    if bad == 0:
                        cliques[c1] |= lb
                        rem ^= lb
                        break
                    if (bad & (bad - 1)) == 0:
                        u = bad.bit_length() - 1
                        nu = nonadj[u]
                        for c2 in range(cap):
                            if c2 != c1 and (cliques[c2] & nu) == 0:
                                cliques[c1] ^= bad
                                cliques[c2] |= bad
                                cliques[c1] |= lb
                                rem ^= lb
                                break
                        else:
                            continue
                        break
            if not rem:
                return [], [], len(cliques)
        bv: List[int] = []
        bc: List[int] = []
        col = len(cliques)
        while rem:
            col += 1
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            bv.append(v)
            bc.append(col)
            cand = rem & adj[v]
            while cand:
                clb = cand & -cand
                u = clb.bit_length() - 1
                rem ^= clb
                cand ^= clb
                bv.append(u)
                bc.append(col)
                cand &= adj[u]
        return bv, bc, col

    total_nodes = n_half
    best_sol = list(h0_sol)
    best_sz = cap_h

    def has_target(T: int) -> Optional[List[int]]:
        nonlocal total_nodes
        need0 = (T + 1) // 2
        sol_path = [0] * T

        def solve_h1(U1: int, req: int, plen: int) -> bool:
            nonlocal total_nodes
            total_nodes += 1
            if req <= 0:
                return True
            if U1.bit_count() < req:
                return False
            bv, bc, _ = mcs_sub(U1, req)
            if not bv:
                return False
            P = U1
            for i in range(len(bv) - 1, -1, -1):
                if bc[i] < req:
                    return False
                v = bv[i]
                P ^= 1 << v
                sol_path[plen] = v
                if req == 1:
                    return True
                Pnxt = P & nonadj[v]
                if Pnxt and solve_h1(Pnxt, req - 1, plen + 1):
                    return True
            return False

        def solve_h0(P_all: int, s0: int) -> bool:
            nonlocal total_nodes
            total_nodes += 1
            P1 = P_all & h1_mask
            ub1 = min(cap_h, P1.bit_count())
            if s0 >= need0 and s0 + ub1 >= T:
                if solve_h1(P1, T - s0, s0):
                    return True
            if s0 >= cap_h or cap_h + ub1 < T:
                return False
            P0 = P_all & h0_mask
            max_a0 = min(cap_h - s0, P0.bit_count())
            if s0 >= 2:
                probe = max(T - need0 - 1, T - (s0 + max_a0) - 1)
                probe = min(probe, ub1 - 1)
                if probe >= 1:
                    bv1, _, k1 = mcs_sub(P1, probe + 1)
                    if not bv1:
                        ub1 = k1
            if cap_h + ub1 < T:
                return False
            min_a0 = max(1, need0 - s0, T - s0 - ub1)
            if max_a0 < min_a0:
                return False
            bv, bc, k0 = mcs_sub(P0, min_a0)
            if not bv:
                return False
            r0 = min(cap_h, s0 + k0)
            if r0 + ub1 < T:
                return False
            P = P_all
            for i in range(len(bv) - 1, -1, -1):
                if bc[i] < min_a0:
                    return False
                v = bv[i]
                P ^= 1 << v
                sol_path[s0] = v
                if solve_h0(P & nonadj[v], s0 + 1):
                    return True
            return False

        if solve_h0(all_mask, 0):
            return sorted(order[v] for v in sol_path)
        return None

    # Step up from best_sz + 1 until infeasible
    while True:
        wit = has_target(best_sz + 1)
        if wit is None:
            break
        best_sz += 1
        best_sol = wit
    return best_sz, best_sol, total_nodes


# ---------------------------------------------------------------------------
# 4. Independent Codebook & Combinatorial Rigidity Audit
# ---------------------------------------------------------------------------

def audit_codebook_from_scratch(words_str: Sequence[str], n: int, t: int = 1) -> Dict[str, object]:
    if str(REPO_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(REPO_ROOT / "src"))
    import slcodes_lib  # type: ignore

    words = [str_to_bits(s) for s in words_str]
    m = len(words)
    unique = len(set(words_str))
    lengths_ok = all(len(s) == n for s in words_str)
    b1_balls = [fixed_window_ball(w, t) for w in words]

    min_dl = 10**9
    min_dsl = 10**9
    min_dh = 10**9
    window_collisions = []
    fullread_collisions = 0

    for i in range(m):
        wi = words[i]
        for j in range(i + 1, m):
            wj = words[j]
            dl, _, _, dsl = wagner_fischer_full(wi, wj)
            dh = sum(a != b for a, b in zip(wi, wj))
            if dl < min_dl:
                min_dl = dl
            if dsl < min_dsl:
                min_dsl = dsl
            if dh < min_dh:
                min_dh = dh
            if slcodes_lib.pair_fullread_collision(wi, wj, t, q=2, fast_path=False) is not None:
                fullread_collisions += 1
            inter = b1_balls[i] & b1_balls[j]
            if inter:
                shared_sorted = sorted(bits_to_str(y) for y in inter)
                window_collisions.append({
                    "u": words_str[i],
                    "v": words_str[j],
                    "d_SL": dsl,
                    "d_L": dl,
                    "d_H": dh,
                    "shared_window_count": len(shared_sorted),
                    "shared_windows": shared_sorted,
                })

    silent_collisions = [c for c in window_collisions if int(c["d_SL"]) >= 2 * t + 1]
    return {
        "size": m,
        "unique_words": unique,
        "lengths_ok": lengths_ok,
        "h0_count": sum(1 for w in words if w[0] == 0),
        "h1_count": sum(1 for w in words if w[0] == 1),
        "max_homopolymer_run": max((max_run(w) for w in words), default=0),
        "min_d_L": min_dl if m >= 2 else None,
        "min_d_SL": min_dsl if m >= 2 else None,
        "min_d_H": min_dh if m >= 2 else None,
        "fullread_collisions": fullread_collisions,
        "window_collision_pairs": len(window_collisions),
        "silent_window_collision_pairs": len(silent_collisions),
        "silent_collisions_detail": silent_collisions,
    }


def audit_rigidity_c27(adj_sl: Sequence[int], c27_str: Sequence[str]) -> Dict[str, object]:
    """Independently verify (1,1)-swap, (2,2)-swap, and (3,3)-swap neighborhoods
    of the 27-word code C_27 inside the 1,024-vertex graph G_SL(2,10,1)."""
    c_idx = sorted(pack_bits(str_to_bits(s)) for s in c27_str)
    m = len(c_idx)
    assert m == 27
    all_mask = (1 << 1024) - 1
    nonadj = [(~adj_sl[v]) & all_mask & ~(1 << v) for v in range(1024)]

    # Precompute intersection of nonadj[x] for subsets via prefix/suffix masks
    pref = [all_mask] * (m + 1)
    suff = [all_mask] * (m + 1)
    for i in range(m):
        pref[i + 1] = pref[i] & nonadj[c_idx[i]]
    for i in range(m - 1, -1, -1):
        suff[i] = suff[i + 1] & nonadj[c_idx[i]]

    # 1. (1,1)-swaps: remove c_idx[i], count valid replacements != c_idx[i]
    swaps_1_1 = 0
    for i in range(m):
        cand = pref[i] & suff[i + 1]
        # c_idx[i] must be in cand; any OTHER bit in cand is a (1,1)-swap neighbor!
        others = cand & ~(1 << c_idx[i])
        swaps_1_1 += others.bit_count()

    # 2. (2,2)-swaps: remove {c_idx[i], c_idx[j]}, count independent pairs != {c_idx[i], c_idx[j]}
    swaps_2_2 = 0
    max_cand_2 = 0
    for i in range(m):
        base_i = pref[i]
        mid = all_mask
        for j in range(i + 1, m):
            cand = base_i & mid & suff[j + 1]
            c_cnt = cand.bit_count()
            if c_cnt > max_cand_2:
                max_cand_2 = c_cnt
            # Enumerate all independent pairs {u, v} subseteq cand
            rem = cand
            orig_pair = (1 << c_idx[i]) | (1 << c_idx[j])
            while rem:
                lb = rem & -rem
                u = lb.bit_length() - 1
                rem ^= lb
                partners = rem & nonadj[u]
                while partners:
                    plb = partners & -partners
                    partners ^= plb
                    if (lb | plb) != orig_pair:
                        swaps_2_2 += 1
            mid &= nonadj[c_idx[j]]

    # 3. Bonus adversarial check: (3,3)-swaps across all C(27, 3) = 2,925 triples!
    swaps_3_3 = 0
    max_cand_3 = 0
    for i in range(m):
        m_i = pref[i]
        for j in range(i + 1, m):
            mid_ij = all_mask
            for r in range(i + 1, j):
                mid_ij &= nonadj[c_idx[r]]
            m_ij = m_i & mid_ij
            mid_jk = all_mask
            for k in range(j + 1, m):
                cand = m_ij & mid_jk & suff[k + 1]
                c_cnt = cand.bit_count()
                if c_cnt > max_cand_3:
                    max_cand_3 = c_cnt
                orig_triple = (1 << c_idx[i]) | (1 << c_idx[j]) | (1 << c_idx[k])
                r1 = cand
                while r1:
                    lb1 = r1 & -r1
                    u1 = lb1.bit_length() - 1
                    r1 ^= lb1
                    r2 = r1 & nonadj[u1]
                    while r2:
                        lb2 = r2 & -r2
                        u2 = lb2.bit_length() - 1
                        r2 ^= lb2
                        r3 = r2 & nonadj[u2]
                        while r3:
                            lb3 = r3 & -r3
                            r3 ^= lb3
                            if (lb1 | lb2 | lb3) != orig_triple:
                                swaps_3_3 += 1
                mid_jk &= nonadj[c_idx[k]]

    return {
        "c27_size": m,
        "one_for_one_swap_neighbors": swaps_1_1,
        "two_for_two_swap_neighbors": swaps_2_2,
        "max_free_candidates_after_removing_2": max_cand_2,
        "three_for_three_swap_neighbors": swaps_3_3,
        "max_free_candidates_after_removing_3": max_cand_3,
    }


# ---------------------------------------------------------------------------
# 5. Edge Cases & Full Verification Pipeline
# ---------------------------------------------------------------------------

def check_edge_cases() -> Dict[str, object]:
    """Test mandatory boundary regimes: t=0, t=1, t=2, small n=1..5, h=1,2."""
    # t=0 at n=4: all 16 words are valid under CF, ball, and SL
    cf0, ball0, sl0 = build_graphs_small_n(4, t=0)
    t0_ok = all(x == 0 for x in cf0) and all(x == 0 for x in ball0) and all(x == 0 for x in sl0)

    # n=1..5 at t=1: check A_CF(2,n,1) = 1,1,1,1,2 and E(G_SL) == E(G_ball) for n <= 5
    small_t1 = {}
    small_t1_ok = True
    exp_acf_1_5 = {1: 1, 2: 1, 3: 1, 4: 1, 5: 2}
    for n in range(1, 6):
        cf, ball, sl = build_graphs_small_n(n, t=1)
        acf = referee_mis_zero_sym(cf)[0]
        aball = referee_mis_zero_sym(ball)[0]
        asl = referee_mis_zero_sym(sl)[0]
        eq_sl_ball = (ball == sl)
        small_t1[n] = {"A_CF": acf, "alpha_ball": aball, "alpha_SL": asl, "G_ball_eq_G_SL": eq_sl_ball}
        if acf != exp_acf_1_5[n] or not eq_sl_ball or aball != asl:
            small_t1_ok = False

    # t=2 at n=6: E(G_SL) == E(G_ball) at n=6, t=2 (binary t=2 silent collisions start at n=12? Wait: let's check!)
    cf_t2_n6, ball_t2_n6, sl_t2_n6 = build_graphs_small_n(6, t=2)
    sl_sub_ball_t2 = all((sl_t2_n6[i] & ~ball_t2_n6[i]) == 0 for i in range(64))
    ball_sub_cf_t2 = all((ball_t2_n6[i] & ~cf_t2_n6[i]) == 0 for i in range(64))

    # Degenerate (q=2, h=1) at n=10, t=1: only 2 alternating words 0101010101 and 1010101010, d_L=2, d_SL=1 -> alpha=1
    alt0 = unpack_bits(0b0101010101, 10)
    alt1 = unpack_bits(0b1010101010, 10)
    dl_alt, _, _, dsl_alt = wagner_fischer_full(alt0, alt1)
    h1_ok = (dl_alt == 2 and dsl_alt == 1)

    return {
        "t0_n4_zero_conflict_edges": t0_ok,
        "n1_to_5_t1_boundary": small_t1,
        "n1_to_5_t1_ok": small_t1_ok,
        "n6_t2_hierarchy_ok": sl_sub_ball_t2 and ball_sub_cf_t2,
        "n6_t2_edges": {
            "CF": fnv1a_64_adj(cf_t2_n6, 64)[0],
            "ball": fnv1a_64_adj(ball_t2_n6, 64)[0],
            "SL": fnv1a_64_adj(sl_t2_n6, 64)[0],
        },
        "q2_h1_n10_degeneracy_dl2_dsl1": h1_ok,
        "EDGE_CASES_OK": t0_ok and small_t1_ok and sl_sub_ball_t2 and ball_sub_cf_t2 and h1_ok,
    }


def run_all_checks(workers: int = 6) -> Dict[str, object]:
    t_start = time.perf_counter()

    edge_res = check_edge_cases()

    # 1. Build & cross-check n=10 across all 523,776 pairs
    t0 = time.perf_counter()
    adj10_cf, adj10_ball, adj10_sl, n10_graph_audit = build_and_verify_n10_from_scratch(workers=workers)
    sec_n10_dp = round(time.perf_counter() - t0, 3)

    # 2. Independently certify A_CF(2,n,1) for n=6..10 and alpha_SL(2,n,1) for n=6..9 in pure Python
    exp_acf = {6: 2, 7: 2, 8: 4, 9: 5, 10: 8}
    exp_asl = {6: 4, 7: 6, 8: 10, 9: 16}
    small_certs = []
    certs_ok = True
    adj9_sl: List[int] = []

    for n in range(6, 11):
        ts = time.perf_counter()
        if n < 10:
            g_cf, g_ball, g_sl = build_graphs_small_n(n, t=1)
        else:
            g_cf, g_ball, g_sl = adj10_cf, adj10_ball, adj10_sl
        if n == 9:
            adj9_sl = g_sl

        e_cf, h_cf = fnv1a_64_adj(g_cf, 1 << n)
        e_ball, h_ball = fnv1a_64_adj(g_ball, 1 << n)
        e_sl, h_sl = fnv1a_64_adj(g_sl, 1 << n)

        acf_val, acf_sol, acf_nodes = referee_mis_zero_sym(g_cf)
        if acf_val != exp_acf[n]:
            certs_ok = False

        asl_val: Optional[int] = None
        asl_nodes: Optional[int] = None
        asl_method: Optional[str] = None
        if n <= 8:
            asl_val, _, asl_nodes = referee_mis_zero_sym(g_sl)
            asl_method = "zero_symmetry_mcs"
        elif n == 9:
            asl_val, _, asl_nodes = referee_mis_s2_halfsplit(g_sl, 9)
            asl_method = "verified_s2_halfsplit_mcs"
        if n <= 9 and asl_val != exp_asl[n]:
            certs_ok = False

        small_certs.append({
            "n": n,
            "edges": {"CF": e_cf, "ball": e_ball, "SL": e_sl},
            "fnv1a_64": {"CF": h_cf, "ball": h_ball, "SL": h_sl},
            "A_CF": acf_val,
            "A_CF_nodes": acf_nodes,
            "A_CF_example_code": [bits_to_str(unpack_bits(v, n)) for v in acf_sol],
            "alpha_SL": asl_val,
            "alpha_SL_nodes": asl_nodes,
            "alpha_SL_method": asl_method,
            "elapsed_sec": round(time.perf_counter() - ts, 3),
        })

    # Verify H0 and H1 of G_SL(2,10,1) are isomorphic to G_SL(2,9,1)
    mask512 = (1 << 512) - 1
    h0_iso_n9 = all((adj10_sl[i] & mask512) == adj9_sl[i] for i in range(512))
    h1_iso_n9 = all(((adj10_sl[512 + i] >> 512) & mask512) == adj9_sl[i] for i in range(512))

    # Constrained n=10 checks (h <= 2 and h <= 3)
    v_h2 = [i for i in range(1024) if max_run(unpack_bits(i, 10)) <= 2]
    v_h3 = [i for i in range(1024) if max_run(unpack_bits(i, 10)) <= 3]
    acf_h2, _, n_acf_h2 = referee_mis_zero_sym(adj10_cf, v_h2)
    aball_h2, _, _ = referee_mis_zero_sym(adj10_ball, v_h2)
    asl_h2, _, _ = referee_mis_zero_sym(adj10_sl, v_h2)
    acf_h3, _, n_acf_h3 = referee_mis_zero_sym(adj10_cf, v_h3)
    constr_ok = (
        len(v_h2) == 178 and acf_h2 == 3 and aball_h2 == 7 and asl_h2 == 7
        and len(v_h3) == 548 and acf_h3 == 5
    )

    # 3. Audit author's result_binary_n10_exact.json codebooks & rigidity
    author_data = json.loads(AUTHOR_JSON.read_text())
    cb_cf8 = audit_codebook_from_scratch(author_data["A_CF"]["codebook"], n=10, t=1)
    cb_ball26 = audit_codebook_from_scratch(author_data["alpha_ball"]["codebook"], n=10, t=1)
    cb_sl27 = audit_codebook_from_scratch(author_data["alpha_SL"]["codebook"], n=10, t=1)
    cb_sl27_comp = audit_codebook_from_scratch(
        author_data["alpha_SL"]["additional_optimal_codebooks"][0]["codebook"], n=10, t=1
    )
    rigidity = audit_rigidity_c27(adj10_sl, author_data["alpha_SL"]["codebook"])

    codebooks_ok = (
        cb_cf8["size"] == 8
        and cb_cf8["unique_words"] == 8
        and cb_cf8["min_d_L"] == 5
        and cb_cf8["window_collision_pairs"] == 0
        and cb_cf8["fullread_collisions"] == 0
        and cb_ball26["size"] == 26
        and cb_ball26["unique_words"] == 26
        and cb_ball26["min_d_SL"] == 3
        and cb_ball26["window_collision_pairs"] == 0
        and cb_ball26["fullread_collisions"] == 0
        and cb_sl27["size"] == 27
        and cb_sl27["unique_words"] == 27
        and cb_sl27["min_d_SL"] == 3
        and cb_sl27["min_d_L"] == 3
        and cb_sl27["min_d_H"] == 3
        and cb_sl27["fullread_collisions"] == 0
        and cb_sl27["silent_window_collision_pairs"] == 3
        and cb_sl27_comp["size"] == 27
        and cb_sl27_comp["unique_words"] == 27
        and cb_sl27_comp["min_d_SL"] == 3
        and cb_sl27_comp["silent_window_collision_pairs"] == 3
        and rigidity["one_for_one_swap_neighbors"] == 0
        and rigidity["two_for_two_swap_neighbors"] == 0
    )

    graphs_ok = (
        n10_graph_audit["asymmetry_errors_dl_or_dsl"] == 0
        and n10_graph_audit["slcodes_lib_pair_mismatches"] == 0
        and n10_graph_audit["slcode_py_pair_mismatches"] == 0
        and n10_graph_audit["slcodes_lib_b1_ball_mismatches"] == 0
        and n10_graph_audit["thm2_b2_vs_dsl_le_2_mismatches"] == 0
        and n10_graph_audit["edges"] == {"CF": 327469, "ball": 106137, "SL": 102523}
        and n10_graph_audit["fnv1a_64"] == {
            "CF": "0707d922cd33f32b",
            "ball": "47dd53096b0e167e",
            "SL": "d3bbd9dbc8b8c78a",
        }
        and bool(n10_graph_audit["hierarchy_E_SL_subset_E_ball_subset_E_CF"])
        and n10_graph_audit["automorphisms"]["bit_complement_0x3ff"] == {"CF": True, "ball": True, "SL": True}
        and n10_graph_audit["automorphisms"]["string_reversal"] == {"CF": True, "ball": False, "SL": False}
        and n10_graph_audit["automorphisms"]["msb_flip_0x200_on_SL"] is False
        and h0_iso_n9
        and h1_iso_n9
    )

    all_ok = bool(edge_res["EDGE_CASES_OK"]) and graphs_ok and certs_ok and constr_ok and codebooks_ok
    return {
        "ALL_REFEREE_PYTHON_CHECKS_OK": all_ok,
        "total_elapsed_seconds": round(time.perf_counter() - t_start, 3),
        "n10_dp_and_library_parity_seconds": sec_n10_dp,
        "edge_case_checks": edge_res,
        "n10_graph_and_symmetry_audit": {
            **n10_graph_audit,
            "H0_induced_isomorphic_to_G_SL_2_9_1": h0_iso_n9,
            "H1_induced_isomorphic_to_G_SL_2_9_1": h1_iso_n9,
        },
        "independent_python_exact_certifications_n6_to_10": small_certs,
        "independent_python_constrained_n10": {
            "h_le_2": {"ambient": len(v_h2), "A_CF": acf_h2, "A_CF_nodes": n_acf_h2, "alpha_ball": aball_h2, "alpha_SL": asl_h2},
            "h_le_3": {"ambient": len(v_h3), "A_CF": acf_h3, "A_CF_nodes": n_acf_h3},
            "OK": constr_ok,
        },
        "codebook_witness_audits": {
            "A_CF_8": cb_cf8,
            "alpha_ball_26": cb_ball26,
            "alpha_SL_27_primary": cb_sl27,
            "alpha_SL_27_complement": cb_sl27_comp,
        },
        "combinatorial_rigidity_audit_C27": rigidity,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Independent referee Python 3.12 verifier for binary n=10, t=1.")
    parser.add_argument("--workers", type=int, default=6, help="Worker processes for 523,776-pair textbook DP check")
    parser.add_argument("--json-out", type=str, default="", help="Optional path to write JSON report")
    args = parser.parse_args()

    res = run_all_checks(workers=args.workers)
    txt = json.dumps(res, indent=2)
    if args.json_out:
        Path(args.json_out).write_text(txt + "\n")
    print(txt)
    if not res["ALL_REFEREE_PYTHON_CHECKS_OK"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
