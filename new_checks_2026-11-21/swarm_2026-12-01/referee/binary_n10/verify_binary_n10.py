"""Independent referee verifier for binary_n10 (q=2, n=10, t=1).

Pure Python 3 stdlib only; shares ZERO code with binary_n10/.
Rebuilds B_1(w) and d_SL(u, v) directly from first-principles definitions,
cross-checks against src/slcodes_lib.py, verifies codebooks, checks all
C(1024, 2) = 523,776 pairs, audits symmetries, and audits tables_ball_n10.json
and tables_sl_n10.json.
"""
from __future__ import annotations

import itertools
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Set, Tuple

REPO_ROOT = Path(__file__).resolve().parents[4]
BINARY_N10_DIR = Path(__file__).resolve().parents[2] / "binary_n10"
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# First-principles definitions (independent of binary_n10/ and slcodes_lib.py)
# ---------------------------------------------------------------------------

def ref_edits_le1(w: str) -> Set[str]:
    """Exact set E_1(w) of all binary strings at Levenshtein distance <= 1 from w."""
    n = len(w)
    out: Set[str] = {w}
    # Deletions
    for i in range(n):
        out.add(w[:i] + w[i + 1:])
    # Substitutions
    for i in range(n):
        other = "1" if w[i] == "0" else "0"
        out.add(w[:i] + other + w[i + 1:])
    # Insertions
    for i in range(n + 1):
        out.add(w[:i] + "0" + w[i:])
        out.add(w[:i] + "1" + w[i:])
    return out


def ref_ball1(w: str) -> Set[str]:
    """Exact fixed-window read ball B_1(w) ⊆ {0,1}^n."""
    n = len(w)
    ball: Set[str] = set()
    for x in ref_edits_le1(w):
        if len(x) >= n:
            ball.add(x[:n])
        else:
            pad_len = n - len(x)
            for tail in itertools.product("01", repeat=pad_len):
                ball.add(x + "".join(tail))
    return ball


def ref_lev_table(a: str, b: str) -> List[List[int]]:
    """Full (len(a)+1) x (len(b)+1) Levenshtein DP table."""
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
            v = sub if sub < dl else dl
            row[j] = v if v < ins else ins
    return dp


def ref_d_sl(a: str, b: str) -> int:
    """Sequence-Levenshtein distance directly from definition:
    d_SL(a, b) = min(min_{0<=j<=|b|} d_L(a, b[:j]), min_{0<=i<=|a|} d_L(a[:i], b)).
    """
    dp = ref_lev_table(a, b)
    la, lb = len(a), len(b)
    min_last_row = min(dp[la])
    min_last_col = min(dp[i][lb] for i in range(la + 1))
    return min_last_row if min_last_row < min_last_col else min_last_col


def ref_d_lev(a: str, b: str) -> int:
    return ref_lev_table(a, b)[len(a)][len(b)]


def int_to_bits(x: int, n: int = 10) -> str:
    return format(x, f"0{n}b")


# ---------------------------------------------------------------------------
# Exhaustive graph builders (pure first principles)
# ---------------------------------------------------------------------------

def build_ref_ball_graph(n: int = 10) -> Tuple[List[int], Dict[str, List[int]], List[Set[str]]]:
    N = 1 << n
    words = [int_to_bits(i, n) for i in range(N)]
    balls = [ref_ball1(w) for w in words]
    owners: Dict[str, List[int]] = {}
    for i, bset in enumerate(balls):
        for y in bset:
            owners.setdefault(y, []).append(i)
    adj = [0] * N
    for ws in owners.values():
        m = 0
        for i in ws:
            m |= 1 << i
        for i in ws:
            adj[i] |= m
    for i in range(N):
        adj[i] &= ~(1 << i)
    return adj, owners, balls


def _sl_chunk(args: Tuple[int, int, int]) -> Tuple[int, List[int]]:
    n, lo, hi = args
    N = 1 << n
    words = [int_to_bits(i, n) for i in range(N)]
    rows = []
    for i in range(lo, hi):
        wi = words[i]
        m = 0
        for j in range(i + 1, N):
            if ref_d_sl(wi, words[j]) <= 2:
                m |= 1 << j
        rows.append(m)
    return lo, rows


def build_ref_sl_graph(n: int = 10, workers: int = 2) -> List[int]:
    """Compute d_SL(u, v) <= 2 directly for ALL C(2^n, 2) pairs."""
    N = 1 << n
    step = max(1, N // (4 * workers))
    jobs = [(n, lo, min(N, lo + step)) for lo in range(0, N, step)]
    adj = [0] * N
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for lo, rows in ex.map(_sl_chunk, jobs):
            for k, m in enumerate(rows):
                adj[lo + k] |= m
    for i in range(N):
        m = adj[i] >> (i + 1)
        j = i + 1
        while m:
            if m & 1:
                adj[j] |= 1 << i
            m >>= 1
            j += 1
    return adj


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


def verify_codebook(words: List[str], n: int = 10, name: str = "") -> dict:
    # Load slcodes_lib for cross-check
    sys.path.insert(0, str(REPO_ROOT / "src"))
    import slcodes_lib as lib

    size = len(words)
    unique_count = len(set(words))
    valid_format = all(isinstance(w, str) and len(w) == n and set(w) <= {"0", "1"} for w in words)
    h0_count = sum(1 for w in words if w[0] == "0")
    h1_count = sum(1 for w in words if w[0] == "1")

    balls_ref = [ref_ball1(w) for w in words]
    balls_lib = [lib.window_ball(tuple(int(c) for c in w), 1, q=2) for w in words]
    ball_lib_match = all(
        {tuple(int(c) for c in y) for y in br} == set(bl)
        for br, bl in zip(balls_ref, balls_lib)
    )

    min_dsl = 10**9
    min_dlev = 10**9
    min_dham = 10**9
    dsl_lib_mismatches = 0
    ball_collisions = []
    sl_collisions = []

    for i in range(size):
        wi = words[i]
        ti = tuple(int(c) for c in wi)
        for j in range(i + 1, size):
            wj = words[j]
            tj = tuple(int(c) for c in wj)
            dsl = ref_d_sl(wi, wj)
            dsl_l = lib.seqlev(ti, tj)
            if dsl != dsl_l:
                dsl_lib_mismatches += 1
            dlev = ref_d_lev(wi, wj)
            dham = sum(c1 != c2 for c1, c2 in zip(wi, wj))
            if dsl < min_dsl:
                min_dsl = dsl
            if dlev < min_dlev:
                min_dlev = dlev
            if dham < min_dham:
                min_dham = dham
            if dsl <= 2:
                sl_collisions.append((wi, wj, dsl))
            inter = balls_ref[i] & balls_ref[j]
            if inter:
                ball_collisions.append({
                    "u": wi,
                    "v": wj,
                    "d_SL": dsl,
                    "d_L": dlev,
                    "d_H": dham,
                    "num_shared_windows": len(inter),
                    "example_window": min(inter),
                })

    silent_collisions = [c for c in ball_collisions if c["d_SL"] >= 3]

    return {
        "name": name,
        "size": size,
        "unique_count": unique_count,
        "valid_binary_n10": valid_format,
        "h0_count": h0_count,
        "h1_count": h1_count,
        "pairs_checked": size * (size - 1) // 2,
        "min_d_SL": min_dsl,
        "min_d_L": min_dlev,
        "min_d_H": min_dham,
        "sl_collision_count": len(sl_collisions),
        "ball_collision_count": len(ball_collisions),
        "silent_ball_collision_count": len(silent_collisions),
        "ball_collisions": ball_collisions,
        "matches_slcodes_lib_balls": ball_lib_match,
        "slcodes_lib_dsl_mismatches": dsl_lib_mismatches,
        "valid_sl_code": valid_format and unique_count == size and len(sl_collisions) == 0,
        "valid_ball_code": valid_format and unique_count == size and len(ball_collisions) == 0,
    }


def main() -> None:
    t0 = time.time()
    n = 10
    N = 1 << n

    # 1. Verify codebooks
    gpu_sl_27 = json.load(open(BINARY_N10_DIR / "gpu_sl_T27.json"))
    seed_ball_26 = json.load(open(BINARY_N10_DIR / "seed_ball26.json"))
    seed_sl_26 = json.load(open(BINARY_N10_DIR / "seed_sl26.json"))

    cb_sl27 = verify_codebook(gpu_sl_27["solution"], n=n, name="gpu_sl_T27.json")
    cb_ball26 = verify_codebook(seed_ball_26["codebook"], n=n, name="seed_ball26.json")
    cb_sl26 = verify_codebook(seed_sl_26["codebook"], n=n, name="seed_sl26.json")

    # 2. Build exhaustive reference conflict graphs on all 1024 words & 523,776 pairs
    t1 = time.time()
    adj_ball, owners_ball, balls_ref = build_ref_ball_graph(n)
    t2 = time.time()
    adj_sl = build_ref_sl_graph(n, workers=2)
    t3 = time.time()

    # Cross-check ALL 1024 read balls against slcodes_lib.window_ball
    sys.path.insert(0, str(REPO_ROOT / "src"))
    import slcodes_lib as lib
    ball_lib_all_match = True
    for i in range(N):
        w = int_to_bits(i, n)
        bl = lib.window_ball(tuple(int(c) for c in w), 1, q=2)
        if {tuple(int(c) for c in y) for y in balls_ref[i]} != set(bl):
            ball_lib_all_match = False
            break

    edges_ball = sum(a.bit_count() for a in adj_ball) // 2
    edges_sl = sum(a.bit_count() for a in adj_sl) // 2
    sl_subset_of_ball = all((adj_sl[i] & ~adj_ball[i]) == 0 for i in range(N))
    silent_pairs_total = edges_ball - edges_sl

    # 3. Symmetry audits
    comp_perm = [i ^ (N - 1) for i in range(N)]
    rev_perm = [int(int_to_bits(i, n)[::-1], 2) for i in range(N)]
    flip_msb_perm = [i ^ (N // 2) for i in range(N)]

    comp_aut_ball = check_automorphism(adj_ball, comp_perm)
    comp_aut_sl = check_automorphism(adj_sl, comp_perm)
    rev_aut_ball = check_automorphism(adj_ball, rev_perm)
    rev_aut_sl = check_automorphism(adj_sl, rev_perm)
    flip_msb_aut_ball = check_automorphism(adj_ball, flip_msb_perm)
    flip_msb_aut_sl = check_automorphism(adj_sl, flip_msb_perm)

    # Check if H0 and H1 induced subgraphs are identical under i -> i + 512!
    HALF = N // 2
    mask_h0 = (1 << HALF) - 1
    h0_h1_shift_iso_ball = all((adj_ball[i] & mask_h0) == ((adj_ball[i + HALF] >> HALF) & mask_h0) for i in range(HALF))
    h0_h1_shift_iso_sl = all((adj_sl[i] & mask_h0) == ((adj_sl[i + HALF] >> HALF) & mask_h0) for i in range(HALF))
    # Also check complement inside H0 -> H1: i in H0 maps to (N-1-i) in H1
    h0_h1_comp_diffs_ball = sum(1 for i in range(HALF) if (adj_ball[i] & mask_h0) != ((adj_ball[i + HALF] >> HALF) & mask_h0))

    # 4. Check exactness of tables_ball_n10.json and tables_sl_n10.json for cap64 (independent RDS)
    def exact_alpha_subset(adj_full: List[int], verts: List[int]) -> int:
        m = len(verts)
        pos = {v: k for k, v in enumerate(verts)}
        comp = []
        full = (1 << m) - 1
        for k, v in enumerate(verts):
            a = 0
            mm = adj_full[v]
            while mm:
                lb = mm & -mm
                u = lb.bit_length() - 1
                idx = pos.get(u)
                if idx is not None:
                    a |= 1 << idx
                mm ^= lb
            comp.append((~a) & full & ~((1 << (k + 1)) - 1))
        c = [0] * (m + 1)
        for i in range(m - 1, -1, -1):
            target = c[i + 1] + 1
            found = False
            stack = [(comp[i], 1)]
            while stack and not found:
                P, s = stack.pop()
                while True:
                    if s >= target:
                        found = True
                        break
                    if not P or s + P.bit_count() < target:
                        break
                    lb = P & -P
                    j = lb.bit_length() - 1
                    if s + c[j] < target:
                        break
                    P ^= lb
                    stack.append((P, s))
                    P &= comp[j]
                    s += 1
            c[i] = target if found else c[i + 1]
        return c[0]

    cap64_ball_h0 = [exact_alpha_subset(adj_ball, list(range(64 * k, 64 * (k + 1)))) for k in range(8)]
    cap64_ball_h1 = [exact_alpha_subset(adj_ball, list(range(HALF + 64 * k, HALF + 64 * (k + 1)))) for k in range(8)]
    cap64_sl_h0 = [exact_alpha_subset(adj_sl, list(range(64 * k, 64 * (k + 1)))) for k in range(8)]
    cap64_sl_h1 = [exact_alpha_subset(adj_sl, list(range(HALF + 64 * k, HALF + 64 * (k + 1)))) for k in range(8)]

    tab_ball = json.load(open(BINARY_N10_DIR / "tables_ball_n10.json"))
    tab_sl = json.load(open(BINARY_N10_DIR / "tables_sl_n10.json"))

    report = {
        "codebooks": {
            "gpu_sl_T27": cb_sl27,
            "seed_ball26": cb_ball26,
            "seed_sl26": cb_sl26,
        },
        "graphs": {
            "n": n,
            "num_vertices": N,
            "pairs_tested_exact": N * (N - 1) // 2,
            "ball_edges": edges_ball,
            "sl_edges": edges_sl,
            "silent_window_only_pairs": silent_pairs_total,
            "sl_subset_of_ball": sl_subset_of_ball,
            "all_1024_balls_match_slcodes_lib": ball_lib_all_match,
            "ball_windows_count": len(owners_ball),
            "seconds_ball_graph": round(t2 - t1, 2),
            "seconds_sl_graph": round(t3 - t2, 2),
        },
        "symmetries": {
            "complement_automorphism_ball": comp_aut_ball,
            "complement_automorphism_sl": comp_aut_sl,
            "reversal_automorphism_ball": rev_aut_ball,
            "reversal_automorphism_sl": rev_aut_sl,
            "flip_msb_automorphism_ball": flip_msb_aut_ball,
            "flip_msb_automorphism_sl": flip_msb_aut_sl,
            "h0_h1_shift_isomorphic_ball": h0_h1_shift_iso_ball,
            "h0_h1_shift_isomorphic_sl": h0_h1_shift_iso_sl,
            "h0_h1_shift_diff_vertices_ball": h0_h1_comp_diffs_ball,
        },
        "cap64_audit": {
            "ball_h0": cap64_ball_h0,
            "ball_h1": cap64_ball_h1,
            "ball_h1_matches_tables_json": cap64_ball_h1 == tab_ball["cap64"],
            "sl_h0": cap64_sl_h0,
            "sl_h1": cap64_sl_h1,
            "sl_h1_matches_tables_json": cap64_sl_h1 == tab_sl["cap64"],
            "tables_ball_c0_equals_c1": tab_ball["c0"] == tab_ball["c1"],
            "tables_sl_c0_equals_c1": tab_sl["c0"] == tab_sl["c1"],
        },
        "elapsed_seconds": round(time.time() - t0, 2),
    }

    out_path = OUT_DIR / "verify_binary_n10_output.json"
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
