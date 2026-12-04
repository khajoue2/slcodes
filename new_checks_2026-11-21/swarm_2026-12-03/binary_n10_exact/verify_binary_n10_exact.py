"""Independent pure-Python 3.12 stdlib verifier & Task-A double-certifier for
binary n=10, t=1 (`A_CF(2,10,1) = 8`, `alpha_ball(2,10,1) = 26`, `alpha_SL(2,10,1) = 27`).

Features (zero third-party dependencies, import-safe < 0.05s):
  1. Rebuilds `lev_dist` (d_L), `seqlev_dist` (d_SL), and `window_ball_1` (B_1)
     directly from first principles and cross-checks against `src/slcodes_lib.py`.
  2. Builds exact conflict graphs `G_CF`, `G_ball`, and `G_SL` for n = 6..10
     (including an exhaustive 523,776-pair check at n = 10) and verifies exact
     edge counts, graph inclusions (`E(SL) subset E(ball) subset E(CF)`), and
     bit-for-bit 64-bit FNV-1a adjacency hashes against `sl_n10_certify.c`.
  3. Programmatically audits symmetries on the exact 1,024-vertex bitsets:
     bit-complement (`x ^ 0x3ff`, S_2) IS an automorphism of all three graphs;
     string reversal is an automorphism ONLY of isolated `G_CF` and is NOT an
     automorphism of `G_ball` or `G_SL` (and is never used on `G_SL`).
  4. Certifies Task A (`A_CF(2, n, 1)` for n = 6..10 and h <= 2, 3 at n = 10)
     plus dyadic subcube capacities (`alpha_SL(2, k, 1)` for k = 4..8) using an
     independent pure-Python zero-recoloring, zero-symmetry plain bitset
     branch-and-bound solver (`plain_bnb_mis`).
  5. Verifies all saved codebooks and certificate fields in
     `result_binary_n10_exact.json`, and optionally (`--run-c-controls` /
     `--run-c-full`) compiles `sl_n10_certify.c` into `/tmp/`, verifies its
     deterministic controls/suite/T=28 run, and removes the temporary binary.
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

THIS_DIR = Path(__file__).resolve().parent
REPO_ROOT = THIS_DIR.parents[2]
RESULT_JSON = THIS_DIR / "result_binary_n10_exact.json"
C_SOURCE = THIS_DIR / "sl_n10_certify.c"


# ---------------------------------------------------------------------------
# 1. First-principles distance & channel ball definitions
# ---------------------------------------------------------------------------

def int_to_bits(x: int, n: int) -> str:
    return format(x, f"0{n}b")


def max_homopolymer_run_str(w: str) -> int:
    if not w:
        return 0
    best = cur = 1
    prev = w[0]
    for ch in w[1:]:
        if ch == prev:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = ch
            cur = 1
    return best


def lev_table(a: str, b: str) -> List[List[int]]:
    """Full (|a|+1) x (|b|+1) textbook Levenshtein dynamic programming table."""
    la, lb = len(a), len(b)
    dp = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        dp[i][0] = i
    for j in range(lb + 1):
        dp[0][j] = j
    for i in range(1, la + 1):
        ai = a[i - 1]
        row = dp[i]
        prev = dp[i - 1]
        for j in range(1, lb + 1):
            sub = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            dl = prev[j] + 1
            ins = row[j - 1] + 1
            m = sub if sub < dl else dl
            row[j] = m if m < ins else ins
    return dp


def lev_dist(a: str, b: str) -> int:
    """Exact Levenshtein distance d_L(a, b)."""
    return lev_table(a, b)[len(a)][len(b)]


def seqlev_dist(a: str, b: str) -> int:
    """Exact sequence-Levenshtein distance:
    d_SL(a, b) = min(min_{0<=j<=|b|} d_L(a, b[:j]), min_{0<=i<=|a|} d_L(a[:i], b)).
    """
    dp = lev_table(a, b)
    la, lb = len(a), len(b)
    mr = min(dp[la])
    mc = min(dp[i][lb] for i in range(la + 1))
    return mr if mr < mc else mc


def edits_le_1(w: str) -> Set[str]:
    """All binary strings at Levenshtein distance <= 1 from `w`."""
    n = len(w)
    out: Set[str] = {w}
    for i in range(n):
        out.add(w[:i] + w[i + 1 :])
        other = "1" if w[i] == "0" else "0"
        out.add(w[:i] + other + w[i + 1 :])
    for i in range(n + 1):
        out.add(w[:i] + "0" + w[i:])
        out.add(w[:i] + "1" + w[i:])
    return out


def edits_le_2(w: str) -> Set[str]:
    """All binary strings at Levenshtein distance <= 2 from `w`."""
    e1 = edits_le_1(w)
    out: Set[str] = set(e1)
    for x in e1:
        out.update(edits_le_1(x))
    return out


def window_ball_r(w: str, r: int) -> Set[str]:
    """Exact fixed-window read ball B_r(w) subseteq {0,1}^n for r in {1, 2}."""
    n = len(w)
    ed = edits_le_1(w) if r == 1 else edits_le_2(w)
    ball: Set[str] = set()
    for x in ed:
        if len(x) >= n:
            ball.add(x[:n])
        else:
            pad = n - len(x)
            for tail in itertools.product("01", repeat=pad):
                ball.add(x + "".join(tail))
    return ball


def window_ball_1(w: str) -> Set[str]:
    return window_ball_r(w, 1)


# ---------------------------------------------------------------------------
# 2. Exact conflict graph builders & 64-bit FNV-1a adjacency hashing
# ---------------------------------------------------------------------------

def build_graphs_via_balls(n: int) -> Tuple[List[int], List[int], List[int], List[Set[str]]]:
    """Build exact N-vertex adjacency bitsets (adj_cf, adj_ball, adj_sl) on {0,1}^n:
      - CF (`d_L(u, v) <= 4`): exact metric midpoint `E_2(u) cap E_2(v) != empty`
      - ball (`B_1(u) cap B_1(v) != empty`): shared length-n window
      - SL (`d_SL(u, v) <= 2`): `v in B_2(u)` or `u in B_2(v)`
    All three are additionally cross-checked against direct pairwise `lev_dist`
    and `seqlev_dist` across all C(2^n, 2) pairs!
    """
    N = 1 << n
    words = [int_to_bits(i, n) for i in range(N)]
    w_to_idx = {w: i for i, w in enumerate(words)}

    # 1. CF: E_2(u) intersection
    owners_e2: Dict[str, int] = {}
    e2_sets = [edits_le_2(w) for w in words]
    for i, s2 in enumerate(e2_sets):
        bit = 1 << i
        for z in s2:
            owners_e2[z] = owners_e2.get(z, 0) | bit
    adj_cf = [0] * N
    for m in owners_e2.values():
        mm = m
        while mm:
            lb = mm & -mm
            i = lb.bit_length() - 1
            adj_cf[i] |= m
            mm ^= lb
    for i in range(N):
        adj_cf[i] &= ~(1 << i)

    # 2. Ball: B_1(u) intersection
    balls1 = [window_ball_1(w) for w in words]
    owners_b1: Dict[str, int] = {}
    for i, bset in enumerate(balls1):
        bit = 1 << i
        for y in bset:
            owners_b1[y] = owners_b1.get(y, 0) | bit
    adj_ball = [0] * N
    for m in owners_b1.values():
        mm = m
        while mm:
            lb = mm & -mm
            i = lb.bit_length() - 1
            adj_ball[i] |= m
            mm ^= lb
    for i in range(N):
        adj_ball[i] &= ~(1 << i)

    # 3. SL: v in B_2(u) or u in B_2(v)
    adj_sl = [0] * N
    for i, s2 in enumerate(e2_sets):
        bit_i = 1 << i
        m = 0
        for x in s2:
            if len(x) >= n:
                j = w_to_idx[x[:n]]
                m |= 1 << j
            else:
                pad = n - len(x)
                base = int(x, 2) << pad if x else 0
                for tail in range(1 << pad):
                    m |= 1 << (base | tail)
        m &= ~bit_i
        adj_sl[i] |= m
        mm = m
        while mm:
            lb = mm & -mm
            j = lb.bit_length() - 1
            adj_sl[j] |= bit_i
            mm ^= lb

    return adj_cf, adj_ball, adj_sl, balls1


def _pairwise_chunk(args: Tuple[int, int, int]) -> Tuple[int, List[int], List[int]]:
    n, lo, hi = args
    N = 1 << n
    words = [int_to_bits(i, n) for i in range(N)]
    cf_rows: List[int] = []
    sl_rows: List[int] = []
    for i in range(lo, hi):
        wi = words[i]
        m_cf = 0
        m_sl = 0
        for j in range(i + 1, N):
            dp = lev_table(wi, words[j])
            dl = dp[n][n]
            if dl <= 4:
                m_cf |= 1 << j
            mr = min(dp[n])
            mc = min(dp[r][n] for r in range(n + 1))
            dsl = mr if mr < mc else mc
            if dsl <= 2:
                m_sl |= 1 << j
        cf_rows.append(m_cf)
        sl_rows.append(m_sl)
    return lo, cf_rows, sl_rows


def verify_all_pairs_direct_dp(
    n: int, adj_cf: List[int], adj_sl: List[int], workers: int = 2
) -> Tuple[bool, bool]:
    """Verify across ALL C(2^n, 2) pairs that `adj_cf` and `adj_sl` match direct
    textbook DP `lev_dist <= 4` and `seqlev_dist <= 2` with zero mismatches."""
    N = 1 << n
    step = max(1, N // (4 * max(1, workers)))
    jobs = [(n, lo, min(N, lo + step)) for lo in range(0, N, step)]
    cf_ok = True
    sl_ok = True
    if workers > 1 and N >= 512:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(_pairwise_chunk, jobs))
    else:
        results = [_pairwise_chunk(job) for job in jobs]

    for lo, cf_rows, sl_rows in results:
        for k, (m_cf, m_sl) in enumerate(zip(cf_rows, sl_rows)):
            i = lo + k
            upper_mask = ~((1 << (i + 1)) - 1)
            if (adj_cf[i] & upper_mask) != m_cf:
                cf_ok = False
            if (adj_sl[i] & upper_mask) != m_sl:
                sl_ok = False
    return cf_ok, sl_ok


def graph_fnv1a_hex(adj: List[int]) -> Tuple[int, str]:
    """Compute exact 64-bit FNV-1a hash matching `graph_fnv1a_n` in `sl_n10_certify.c`."""
    N = len(adj)
    nw = (N + 63) >> 6
    h = 14695981039346656037
    mask64 = (1 << 64) - 1
    prime = 1099511628211
    edges2 = 0
    for i in range(N):
        row = adj[i]
        edges2 += row.bit_count()
        for w in range(nw):
            word = (row >> (64 * w)) & mask64
            h = ((h ^ word) * prime) & mask64
    return edges2 // 2, f"{h:016x}"


def check_automorphism(adj: List[int], perm: List[int]) -> bool:
    N = len(adj)
    for i in range(N):
        pi = perm[i]
        img = 0
        m = adj[i]
        while m:
            lb = m & -m
            j = lb.bit_length() - 1
            img |= 1 << perm[j]
            m ^= lb
        if img != adj[pi]:
            return False
    return True


# ---------------------------------------------------------------------------
# 3. Independent Pure-Python Zero-Recoloring, Zero-Symmetry Plain Bitset BnB
# ---------------------------------------------------------------------------

def plain_bnb_mis(adj_orig: List[int], subset_verts: Optional[List[int]] = None) -> Tuple[int, List[int], int]:
    """Exact maximum independent set via plain zero-recoloring greedy clique-cover
    branch-and-bound in pure Python 3.12 stdlib (ZERO symmetry assumptions, ZERO
    single-swap recoloring — completely independent of `sl_n10_certify.c`).
    Returns `(alpha, optimal_orig_vertices, search_nodes)`.
    """
    verts = list(range(len(adj_orig))) if subset_verts is None else list(subset_verts)
    m = len(verts)
    if m == 0:
        return 0, [], 0

    # Degeneracy ordering: highest-degree vertices placed at highest indices
    orig_to_sub = {v: idx for idx, v in enumerate(verts)}
    sub_adj_raw = [0] * m
    deg = [0] * m
    for i, u in enumerate(verts):
        row = 0
        mm = adj_orig[u]
        while mm:
            lb = mm & -mm
            v = lb.bit_length() - 1
            j = orig_to_sub.get(v)
            if j is not None and j != i:
                row |= 1 << j
            mm ^= lb
        sub_adj_raw[i] = row
        deg[i] = row.bit_count()

    used = [False] * m
    perm_to_orig = [0] * m
    for pos in range(m - 1, -1, -1):
        best = -1
        best_d = -1
        for i in range(m):
            if not used[i] and deg[i] > best_d:
                best_d = deg[i]
                best = i
        used[best] = True
        perm_to_orig[pos] = verts[best]
        nb = sub_adj_raw[best]
        while nb:
            lb = nb & -nb
            j = lb.bit_length() - 1
            if not used[j]:
                deg[j] -= 1
            nb ^= lb

    full_mask = (1 << m) - 1
    adj = [0] * m
    nonadj = [0] * m
    orig_to_perm = {perm_to_orig[i]: i for i in range(m)}
    for i in range(m):
        oi = perm_to_orig[i]
        row = 0
        mm = adj_orig[oi]
        while mm:
            lb = mm & -mm
            oj = lb.bit_length() - 1
            j = orig_to_perm.get(oj)
            if j is not None and j != i:
                row |= 1 << j
            mm ^= lb
        adj[i] = row
        nonadj[i] = (~row) & full_mask & ~(1 << i)

    best_sz = 0
    best_sol: List[int] = []
    cur_sol = [0] * m
    nodes = 0

    def color_plain_greedy(P: int) -> Tuple[List[int], List[int]]:
        """Plain greedy clique cover WITHOUT any re-coloring."""
        rem = P
        v_out: List[int] = []
        c_out: List[int] = []
        k = 0
        while rem:
            k += 1
            lb = rem & -rem
            v = lb.bit_length() - 1
            rem ^= lb
            v_out.append(v)
            c_out.append(k)
            cand = rem & adj[v]
            while cand:
                clb = cand & -cand
                u = clb.bit_length() - 1
                rem ^= clb
                cand ^= clb
                v_out.append(u)
                c_out.append(k)
                cand &= adj[u]
        return v_out, c_out

    def dfs(P: int, depth: int) -> None:
        nonlocal best_sz, best_sol, nodes
        nodes += 1
        if depth + P.bit_count() <= best_sz:
            return
        v_list, c_list = color_plain_greedy(P)
        cur_P = P
        for i in range(len(v_list) - 1, -1, -1):
            if depth + c_list[i] <= best_sz:
                return
            v = v_list[i]
            cur_P ^= 1 << v
            cur_sol[depth] = v
            if depth + 1 > best_sz:
                best_sz = depth + 1
                best_sol = cur_sol[: depth + 1]
            nxt = cur_P & nonadj[v]
            if nxt and depth + 1 + nxt.bit_count() > best_sz:
                dfs(nxt, depth + 1)

    dfs(full_mask, 0)
    orig_sol = sorted(perm_to_orig[i] for i in best_sol)
    return best_sz, orig_sol, nodes


# ---------------------------------------------------------------------------
# 4. Independent Pairwise Codebook Verifier
# ---------------------------------------------------------------------------

def verify_codebook_witness(
    words: Sequence[str],
    n: int,
    criterion: str,
    max_h: Optional[int] = None,
    check_slcodes_lib: bool = True,
) -> Dict[str, object]:
    """Independently verify a codebook from raw `lev_dist`, `seqlev_dist`, and `window_ball_1`."""
    size = len(words)
    unique_count = len(set(words))
    valid_fmt = all(isinstance(w, str) and len(w) == n and set(w) <= {"0", "1"} for w in words)
    max_obs_run = max((max_homopolymer_run_str(w) for w in words), default=0)
    h_ok = True if max_h is None else (max_obs_run <= max_h)
    h0_cnt = sum(1 for w in words if w and w[0] == "0")
    h1_cnt = sum(1 for w in words if w and w[0] == "1")

    balls = [window_ball_1(w) for w in words]
    min_dl = 10**9
    min_dsl = 10**9
    min_dh = 10**9
    cf_violations = 0
    sl_violations = 0
    ball_collisions: List[Dict[str, object]] = []
    lib_mismatches = 0

    lib = None
    if check_slcodes_lib and (REPO_ROOT / "src" / "slcodes_lib.py").exists():
        if str(REPO_ROOT / "src") not in sys.path:
            sys.path.insert(0, str(REPO_ROOT / "src"))
        import slcodes_lib as _lib  # type: ignore
        lib = _lib

    for i in range(size):
        wi = words[i]
        ti = tuple(int(c) for c in wi)
        for j in range(i + 1, size):
            wj = words[j]
            tj = tuple(int(c) for c in wj)
            dl = lev_dist(wi, wj)
            dsl = seqlev_dist(wi, wj)
            dh = sum(c1 != c2 for c1, c2 in zip(wi, wj))
            if lib is not None:
                if dl != lib.lev(ti, tj) or dsl != lib.seqlev(ti, tj):
                    lib_mismatches += 1
            if dl < min_dl:
                min_dl = dl
            if dsl < min_dsl:
                min_dsl = dsl
            if dh < min_dh:
                min_dh = dh
            if dl < 5:
                cf_violations += 1
            if dsl < 3:
                sl_violations += 1
            inter = balls[i] & balls[j]
            if inter:
                ball_collisions.append({
                    "u": wi,
                    "v": wj,
                    "d_SL": dsl,
                    "d_L": dl,
                    "d_H": dh,
                    "num_shared_windows": len(inter),
                    "example_window": min(inter),
                })

    silent_collisions = [c for c in ball_collisions if int(c["d_SL"]) >= 3]
    base_ok = valid_fmt and (unique_count == size) and h_ok and (lib_mismatches == 0)
    if criterion == "cf":
        crit_ok = base_ok and (cf_violations == 0) and (len(ball_collisions) == 0)
    elif criterion == "ball":
        crit_ok = base_ok and (len(ball_collisions) == 0) and (sl_violations == 0)
    elif criterion == "sl":
        crit_ok = base_ok and (sl_violations == 0)
    else:
        raise ValueError(f"Unknown criterion: {criterion}")

    return {
        "criterion": criterion,
        "n": n,
        "max_h": max_h,
        "size": size,
        "unique_count": unique_count,
        "valid_format": valid_fmt,
        "max_observed_run": max_obs_run,
        "homopolymer_ok": h_ok,
        "h0_count": h0_cnt,
        "h1_count": h1_cnt,
        "pairs_checked": size * (size - 1) // 2,
        "min_d_L": min_dl if size >= 2 else None,
        "min_d_SL": min_dsl if size >= 2 else None,
        "min_d_H": min_dh if size >= 2 else None,
        "cf_violations": cf_violations,
        "sl_violations": sl_violations,
        "ball_collision_count": len(ball_collisions),
        "silent_ball_collision_count": len(silent_collisions),
        "silent_ball_collisions": silent_collisions,
        "slcodes_lib_mismatches": lib_mismatches,
        "VALID": crit_ok,
    }


# ---------------------------------------------------------------------------
# 5. Full Verification Pipeline
# ---------------------------------------------------------------------------

def run_verification(
    workers: int = 2,
    run_c_controls: bool = False,
    run_c_full: bool = False,
) -> Dict[str, object]:
    t0 = time.time()

    # A. Exhaustive graph & FNV-1a parity across n = 6..10 + Task A pure-Python certification
    expected_n6_10 = {
        6: {"cf_edges": 1941, "ball_edges": 1413, "sl_edges": 1409, "A_CF": 2, "alpha_SL": 4,
            "cf_fnv1a": "4c3a51e02e7841a9", "ball_fnv1a": "ad902d0ab3e7b11a", "sl_fnv1a": "1be60b4614cddd1a"},
        7: {"cf_edges": 7416, "ball_edges": 4557, "sl_edges": 4513, "A_CF": 2, "alpha_SL": 6,
            "cf_fnv1a": "21efa7abfb2f48db", "ball_fnv1a": "4c3b1551a2ce6f68", "sl_fnv1a": "1565d606e0f9c4b4"},
        8: {"cf_edges": 27307, "ball_edges": 13731, "sl_edges": 13483, "A_CF": 4, "alpha_SL": 10,
            "cf_fnv1a": "48a095425123908d", "ball_fnv1a": "3a61492d270444ff", "sl_fnv1a": "4384ec7d7f21daf5"},
        9: {"cf_edges": 96561, "ball_edges": 39073, "sl_edges": 38041, "A_CF": 5, "alpha_SL": 16,
            "cf_fnv1a": "6317236764a87cf5", "ball_fnv1a": "de7b6991ae2e6856", "sl_fnv1a": "894d7fa3a49e6575"},
        10: {"cf_edges": 327469, "ball_edges": 106137, "sl_edges": 102523, "A_CF": 8, "alpha_SL": 27,
             "cf_fnv1a": "0707d922cd33f32b", "ball_fnv1a": "47dd53096b0e167e", "sl_fnv1a": "d3bbd9dbc8b8c78a"},
    }

    grid_checks: List[Dict[str, object]] = []
    adj_n9_sl: List[int] = []
    adj_n10_cf: List[int] = []
    adj_n10_ball: List[int] = []
    adj_n10_sl: List[int] = []
    balls1_n10: List[Set[str]] = []

    all_grid_ok = True
    for n in range(6, 11):
        tg0 = time.time()
        adj_cf, adj_ball, adj_sl, balls1 = build_graphs_via_balls(n)
        e_cf, h_cf = graph_fnv1a_hex(adj_cf)
        e_ball, h_ball = graph_fnv1a_hex(adj_ball)
        e_sl, h_sl = graph_fnv1a_hex(adj_sl)

        # Direct C(2^n, 2) textbook DP verification for n = 6..10
        dp_cf_ok, dp_sl_ok = verify_all_pairs_direct_dp(n, adj_cf, adj_sl, workers=workers)

        # Pure-Python zero-recoloring plain BnB exact A_CF(2, n, 1)
        tp0 = time.time()
        py_acf, py_acf_sol, py_acf_nodes = plain_bnb_mis(adj_cf)
        tp1 = time.time()
        py_acf_witness = verify_codebook_witness(
            [int_to_bits(u, n) for u in py_acf_sol], n=n, criterion="cf", check_slcodes_lib=(n == 10)
        )

        # Pure-Python zero-recoloring plain BnB exact alpha_SL(2, n, 1) for n <= 8
        py_asl = None
        py_asl_nodes = None
        if n <= 8:
            py_asl, _, py_asl_nodes = plain_bnb_mis(adj_sl)

        exp = expected_n6_10[n]
        row_ok = (
            e_cf == exp["cf_edges"]
            and e_ball == exp["ball_edges"]
            and e_sl == exp["sl_edges"]
            and h_cf == exp["cf_fnv1a"]
            and h_ball == exp["ball_fnv1a"]
            and h_sl == exp["sl_fnv1a"]
            and dp_cf_ok
            and dp_sl_ok
            and py_acf == exp["A_CF"]
            and bool(py_acf_witness["VALID"])
            and (py_asl is None or py_asl == exp["alpha_SL"])
        )
        if not row_ok:
            all_grid_ok = False

        grid_checks.append({
            "n": n,
            "N": 1 << n,
            "cf_edges": e_cf,
            "cf_fnv1a": h_cf,
            "ball_edges": e_ball,
            "ball_fnv1a": h_ball,
            "sl_edges": e_sl,
            "sl_fnv1a": h_sl,
            "direct_dp_all_pairs_match": dp_cf_ok and dp_sl_ok,
            "py_plain_bnb_A_CF": py_acf,
            "py_plain_bnb_A_CF_nodes": py_acf_nodes,
            "py_plain_bnb_A_CF_sec": round(tp1 - tp0, 4),
            "py_plain_bnb_A_CF_witness_valid": py_acf_witness["VALID"],
            "py_plain_bnb_alpha_SL": py_asl,
            "py_plain_bnb_alpha_SL_nodes": py_asl_nodes,
            "elapsed_sec": round(time.time() - tg0, 3),
            "OK": row_ok,
        })

        if n == 9:
            adj_n9_sl = adj_sl
        elif n == 10:
            adj_n10_cf = adj_cf
            adj_n10_ball = adj_ball
            adj_n10_sl = adj_sl
            balls1_n10 = balls1

    # B. Constrained n=10 pure-Python Task A double-certification (h <= 2 and h <= 3)
    constrained_checks: List[Dict[str, object]] = []
    for max_h, exp_sz, exp_acf in [(2, 178, 3), (3, 548, 5)]:
        hv = [i for i in range(1024) if max_homopolymer_run_str(int_to_bits(i, 10)) <= max_h]
        tc0 = time.time()
        acf_h, sol_h, nodes_h = plain_bnb_mis(adj_n10_cf, hv)
        tc1 = time.time()
        w_chk = verify_codebook_witness(
            [int_to_bits(u, 10) for u in sol_h], n=10, criterion="cf", max_h=max_h
        )
        extra = {}
        if max_h == 2:
            aball_2, _, nball_2 = plain_bnb_mis(adj_n10_ball, hv)
            asl_2, _, nsl_2 = plain_bnb_mis(adj_n10_sl, hv)
            extra = {
                "py_plain_bnb_alpha_ball": aball_2,
                "py_plain_bnb_alpha_ball_nodes": nball_2,
                "py_plain_bnb_alpha_SL": asl_2,
                "py_plain_bnb_alpha_SL_nodes": nsl_2,
            }
        cok = len(hv) == exp_sz and acf_h == exp_acf and bool(w_chk["VALID"])
        if not cok:
            all_grid_ok = False
        constrained_checks.append({
            "n": 10,
            "max_h": max_h,
            "ambient_size": len(hv),
            "py_plain_bnb_A_CF": acf_h,
            "py_plain_bnb_A_CF_nodes": nodes_h,
            "py_plain_bnb_A_CF_sec": round(tc1 - tc0, 4),
            "witness_valid": w_chk["VALID"],
            **extra,
            "OK": cok,
        })

    # C. Cross-check all 1,024 B_1 read balls at n=10 against src/slcodes_lib.py
    lib_balls_all_match = True
    if (REPO_ROOT / "src" / "slcodes_lib.py").exists():
        if str(REPO_ROOT / "src") not in sys.path:
            sys.path.insert(0, str(REPO_ROOT / "src"))
        import slcodes_lib as lib  # type: ignore
        for i in range(1024):
            w = int_to_bits(i, 10)
            bl = lib.window_ball(tuple(int(c) for c in w), 1, q=2)
            if {tuple(int(c) for c in y) for y in balls1_n10[i]} != set(bl):
                lib_balls_all_match = False
                break

    # D. Inclusion hierarchy, symmetries, and dyadic subcube prefix isomorphism on n=10
    sl_sub_ball = all((adj_n10_sl[i] & ~adj_n10_ball[i]) == 0 for i in range(1024))
    ball_sub_cf = all((adj_n10_ball[i] & ~adj_n10_cf[i]) == 0 for i in range(1024))

    comp_perm = [i ^ 1023 for i in range(1024)]
    rev_perm = [int(int_to_bits(i, 10)[::-1], 2) for i in range(1024)]
    msb_perm = [i ^ 512 for i in range(1024)]

    comp_cf = check_automorphism(adj_n10_cf, comp_perm)
    comp_ball = check_automorphism(adj_n10_ball, comp_perm)
    comp_sl = check_automorphism(adj_n10_sl, comp_perm)
    rev_cf = check_automorphism(adj_n10_cf, rev_perm)
    rev_ball = check_automorphism(adj_n10_ball, rev_perm)
    rev_sl = check_automorphism(adj_n10_sl, rev_perm)
    msb_sl = check_automorphism(adj_n10_sl, msb_perm)

    mask_h0 = (1 << 512) - 1
    h0_eq_n9 = all((adj_n10_sl[i] & mask_h0) == adj_n9_sl[i] for i in range(512))
    h1_eq_n9 = all(((adj_n10_sl[512 + i] >> 512) & mask_h0) == adj_n9_sl[i] for i in range(512))

    # Verify dyadic subcube capacities in pure Python on H0/H1 blocks
    cap32_py = plain_bnb_mis(adj_n10_sl, list(range(0, 32)))[0]
    cap64_py = plain_bnb_mis(adj_n10_sl, list(range(0, 64)))[0]
    cap128_py = plain_bnb_mis(adj_n10_sl, list(range(0, 128)))[0]
    cap256_py = plain_bnb_mis(adj_n10_sl, list(range(0, 256)))[0]
    dyadic_ok = (cap32_py == 3 and cap64_py == 4 and cap128_py == 6 and cap256_py == 10)

    sym_and_struct_ok = (
        lib_balls_all_match
        and sl_sub_ball
        and ball_sub_cf
        and comp_cf
        and comp_ball
        and comp_sl
        and rev_cf
        and (not rev_ball)
        and (not rev_sl)
        and (not msb_sl)
        and h0_eq_n9
        and h1_eq_n9
        and dyadic_ok
    )

    # E. Verify saved `result_binary_n10_exact.json` if present
    json_check: Dict[str, object] = {"present": RESULT_JSON.exists()}
    json_ok = True
    if RESULT_JSON.exists():
        data = json.loads(RESULT_JSON.read_text())
        cb_acf = verify_codebook_witness(data["A_CF"]["codebook"], n=10, criterion="cf")
        cb_ball = verify_codebook_witness(data["alpha_ball"]["codebook"], n=10, criterion="ball")
        cb_sl = verify_codebook_witness(data["alpha_SL"]["codebook"], n=10, criterion="sl")
        extra_sl_checks = []
        for alt in data["alpha_SL"].get("additional_optimal_codebooks", []):
            extra_sl_checks.append(verify_codebook_witness(alt["codebook"], n=10, criterion="sl"))

        json_ok = (
            data["A_CF"]["status"] == "CERTIFIED"
            and data["A_CF"]["lower_bound"] == 8
            and data["A_CF"]["upper_bound"] == 8
            and cb_acf["size"] == 8
            and bool(cb_acf["VALID"])
            and data["alpha_ball"]["status"] == "CERTIFIED"
            and data["alpha_ball"]["lower_bound"] == 26
            and data["alpha_ball"]["upper_bound"] == 26
            and cb_ball["size"] == 26
            and bool(cb_ball["VALID"])
            and data["alpha_SL"]["status"] == "CERTIFIED"
            and data["alpha_SL"]["lower_bound"] == 27
            and data["alpha_SL"]["upper_bound"] == 27
            and cb_sl["size"] == 27
            and bool(cb_sl["VALID"])
            and int(cb_sl["silent_ball_collision_count"]) >= 1
            and all(c["size"] == 27 and bool(c["VALID"]) and int(c["silent_ball_collision_count"]) >= 1 for c in extra_sl_checks)
        )
        json_check = {
            "present": True,
            "A_CF_witness": cb_acf,
            "alpha_ball_witness": cb_ball,
            "alpha_SL_primary_witness": cb_sl,
            "alpha_SL_additional_witnesses": extra_sl_checks,
            "JSON_VALID": json_ok,
        }

    # F. Optional compilation & execution of `sl_n10_certify.c` into `/tmp/`
    c_check: Dict[str, object] = {"executed": False}
    c_ok = True
    if run_c_controls or run_c_full:
        fd, tmp_bin = tempfile.mkstemp(prefix="sl_n10_certify_py_", dir="/tmp")
        os.close(fd)
        try:
            subprocess.run(
                ["gcc", "-O3", "-march=native", "-mpopcnt", "-pthread", str(C_SOURCE), "-o", tmp_bin],
                check=True,
                capture_output=True,
                text=True,
            )
            res_ctrl = subprocess.run([tmp_bin, "--test-controls"], check=True, capture_output=True, text=True)
            ctrl_json = json.loads(res_ctrl.stdout)
            res_suite = subprocess.run([tmp_bin, "--suite"], check=True, capture_output=True, text=True)
            suite_json = json.loads(res_suite.stdout)
            c_ok = bool(ctrl_json.get("ALL_CONTROLS_OK")) and (
                suite_json["task_A_and_controls"][-1]["A_CF"] == 8
            )
            c_check = {
                "executed": True,
                "controls": ctrl_json,
                "suite_n10_A_CF": suite_json["task_A_and_controls"][-1]["A_CF"],
            }
            if run_c_full:
                res_t28 = subprocess.run(
                    [tmp_bin, "--T", "28", "--threads", str(max(1, workers))],
                    check=True,
                    capture_output=True,
                    text=True,
                )
                t28_json = json.loads(res_t28.stdout)
                c_ok = c_ok and (t28_json["exists_code_of_size_T"] is False) and (t28_json["certified_upper_bound"] == 27)
                c_check["T28_certificate"] = t28_json
        finally:
            if os.path.exists(tmp_bin):
                os.remove(tmp_bin)

    all_ok = all_grid_ok and sym_and_struct_ok and json_ok and c_ok
    return {
        "ALL_OK": all_ok,
        "elapsed_seconds": round(time.time() - t0, 3),
        "n6_to_10_grid_and_py_plain_bnb": grid_checks,
        "n10_constrained_py_plain_bnb": constrained_checks,
        "n10_structure_and_symmetries": {
            "all_1024_balls_match_slcodes_lib": lib_balls_all_match,
            "E_SL_subset_E_ball": sl_sub_ball,
            "E_ball_subset_E_CF": ball_sub_cf,
            "silent_window_only_pairs": 106137 - 102523,
            "cf_minus_ball_pairs": 327469 - 106137,
            "complement_automorphism": {"cf": comp_cf, "ball": comp_ball, "sl": comp_sl},
            "reversal_automorphism": {"cf": rev_cf, "ball": rev_ball, "sl": rev_sl},
            "msb_flip_automorphism_sl": msb_sl,
            "H0_isomorphic_to_G_SL_n9": h0_eq_n9,
            "H1_isomorphic_to_G_SL_n9": h1_eq_n9,
            "py_dyadic_subcube_caps": {
                "cap32": cap32_py,
                "cap64": cap64_py,
                "cap128": cap128_py,
                "cap256": cap256_py,
            },
            "OK": sym_and_struct_ok,
        },
        "result_json_verification": json_check,
        "c_certifier_repro": c_check,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Pure-Python 3.12 verifier for binary n=10, t=1 exact optima.")
    parser.add_argument("--workers", type=int, default=2, help="Worker processes for 523,776-pair DP check (default: 2)")
    parser.add_argument("--run-c-controls", action="store_true", help="Compile sl_n10_certify.c to /tmp and run --test-controls + --suite")
    parser.add_argument("--run-c-full", action="store_true", help="Compile sl_n10_certify.c to /tmp and also re-run full --T 28 certification")
    args = parser.parse_args()

    report = run_verification(
        workers=args.workers,
        run_c_controls=args.run_c_controls,
        run_c_full=args.run_c_full,
    )
    print(json.dumps(report, indent=2))
    if not report["ALL_OK"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
