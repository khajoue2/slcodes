"""Audit of Hawkins et al. (PNAS 2018) published `hawkjo/freebarcodes` lists
and exact verification of Clarke & Ferreira (2004, 2006) Levenshtein Decoding Distance (LD_d).

Pure Python 3.12 standard library only. Import-safe (all execution behind __main__).

Checks every downloaded published barcode list under BOTH:
  1. Exact fixed-window semantics: B_t(u) cap B_t(v) == empty
     (using both our exact O(n * t^3) 3-way banded DP and exact integer-encoded B_1 hash
     table for large t=1 lists up to 56,736 barcodes, cross-checked against explicit window_ball).
  2. Exact full-read semantics: d_SL(u, v) >= 2t + 1.
  3. Distance-tier diagnostics: min d_SL, min d_L, min d_box_t, count of pairs at d_SL == 2t+1,
     d_SL <= 3t, d_L <= 4t (violating Clarke-Ferreira d_L >= 4t+1 while remaining window-safe),
     biological constraints (homopolymer run, GC range, GGC motif, 3bp self-revcomp),
     and direct size comparison against result_optima.json.
"""
from __future__ import annotations

import argparse
from collections import deque
import itertools
import json
import os
import random
import re
import sys
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

# Ensure local sibling module verify_channel_theorems can be imported cleanly
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from verify_channel_theorems import (  # noqa: E402
    Word,
    dp_distances,
    format_word,
    seqlev,
    window_ball,
    window_overlap_dp,
)

BASE_TO_INT: Dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3}
INT_TO_BASE: Tuple[str, ...] = ("A", "C", "G", "T")
REV_COMP_MAP: Dict[str, str] = {"A": "T", "C": "G", "G": "C", "T": "A"}


def encode_dna(seq: str) -> Word:
    return tuple(BASE_TO_INT[c] for c in seq)


def dna_to_int(seq: str) -> int:
    val = 0
    for c in seq:
        val = (val << 2) | BASE_TO_INT[c]
    return val


def int_to_dna(val: int, n: int) -> str:
    chars = [""] * n
    for i in range(n - 1, -1, -1):
        chars[i] = INT_TO_BASE[val & 3]
        val >>= 2
    return "".join(chars)


def rev_comp(seq: str) -> str:
    return "".join(REV_COMP_MAP[c] for c in reversed(seq))


def max_homopolymer_run(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(seq)):
        if seq[i] == seq[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def has_3bp_self_revcomp(seq: str) -> bool:
    """Matches hawkjo/freebarcodes seqiters.py self-reverse-complement check (3+ bp separated)."""
    n = len(seq)
    for i in range(n - 5):
        rc3 = rev_comp(seq[i : i + 3])
        if rc3 in seq[i + 3 :]:
            return True
    return False


def window_ball_t1_ints(w: Word) -> Set[int]:
    """Exact integer-encoded B_1(w) over Sigma_4^n for t = 1.

    Covers:
      - 0 edits: w itself
      - 1 substitution at position i (0 <= i < n)
      - 1 insertion at position i (0 <= i <= n) followed by right-truncation to length n
        (inserting at i = n truncates the inserted base, giving w)
      - 1 deletion at position i (0 <= i < n) followed by right-padding with any base in {0,1,2,3}
    """
    n = len(w)
    # Encode w
    full = 0
    for b in w:
        full = (full << 2) | b
    out: Set[int] = {full}

    # Precompute prefix and suffix bit values
    # Position i (0 = MSB) occupies bits [2*(n-1-i) + 1 : 2*(n-1-i)]
    # 1. Substitutions at position i
    for i in range(n):
        shift = 2 * (n - 1 - i)
        orig = w[i]
        cleared = full & ~(3 << shift)
        for a in range(4):
            if a != orig:
                out.add(cleared | (a << shift))

    # 2. Insertions at position i (0 <= i < n), truncated to length n:
    #    w[:i] + (a,) + w[i:n-1]
    for i in range(n):
        # Prefix w[:i] has i bases, suffix w[i:n-1] has (n - 1 - i) bases
        suf_len = n - 1 - i
        pref = full >> (2 * (n - i))
        suf = (full >> 2) & ((1 << (2 * suf_len)) - 1) if suf_len > 0 else 0
        base_val = (pref << (2 * (suf_len + 1))) | suf
        ins_shift = 2 * suf_len
        for a in range(4):
            out.add(base_val | (a << ins_shift))

    # 3. Deletions at position i (0 <= i < n), right-padded with a in {0,1,2,3}:
    #    w[:i] + w[i+1:] + (a,)
    for i in range(n):
        suf_len = n - 1 - i
        pref = full >> (2 * (n - i))
        suf = full & ((1 << (2 * suf_len)) - 1) if suf_len > 0 else 0
        rem = (pref << (2 * suf_len)) | suf
        rem_shifted = rem << 2
        for a in range(4):
            out.add(rem_shifted | a)

    return out


def dp_distances_fast(a: Word, b: Word, t: int) -> Tuple[int, int, int]:
    """Fast pure-Python (d_L, d_SL, d_box_t) Wagner-Fischer pass."""
    la = len(a)
    lb = len(b)
    i_lo = la - t if la > t else 0
    j_lo = lb - t if lb > t else 0
    prev = list(range(lb + 1))
    min_last_col = lb
    min_box = min(prev[j_lo:]) if i_lo == 0 else la + lb
    rng_lb = range(1, lb + 1)

    for i in range(1, la + 1):
        ai = a[i - 1]
        curr = [0] * (lb + 1)
        curr[0] = i
        c_prev = i
        for j in rng_lb:
            v = prev[j] + 1
            v2 = c_prev + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            if v3 < v:
                v = v3
            curr[j] = v
            c_prev = v
        if c_prev < min_last_col:
            min_last_col = c_prev
        if i >= i_lo:
            rb = min(curr[j_lo:])
            if rb < min_box:
                min_box = rb
        prev = curr

    d_l = prev[lb]
    m_prev = min(prev)
    d_sl = m_prev if m_prev < min_last_col else min_last_col
    d_box = d_sl if d_sl < min_box else min_box
    return d_l, d_sl, d_box


def parse_n_t_from_filename(filename: str) -> Tuple[int, int]:
    m = re.search(r"barcodes(\d+)-(\d+)\.txt$", filename)
    if not m:
        raise ValueError(f"Cannot parse n, t from filename: {filename}")
    return int(m.group(1)), int(m.group(2))


def load_barcode_file(path: str) -> Tuple[List[str], List[Word], Dict[str, object]]:
    with open(path, "r", encoding="utf-8") as f:
        raw_lines = [ln.strip().upper() for ln in f if ln.strip()]
    valid_set = set("ACGT")
    invalid = [s for s in raw_lines if not set(s).issubset(valid_set)]
    lengths = sorted({len(s) for s in raw_lines})
    unique_count = len(set(raw_lines))
    duplicates = len(raw_lines) - unique_count

    max_h = max((max_homopolymer_run(s) for s in raw_lines), default=0)
    gc_fracs = [
        (s.count("G") + s.count("C")) / len(s) for s in raw_lines if len(s) > 0
    ]
    ggc_count = sum(1 for s in raw_lines if "GGC" in s)
    self_rc_count = sum(1 for s in raw_lines if has_3bp_self_revcomp(s))

    words = [encode_dna(s) for s in raw_lines if set(s).issubset(valid_set)]
    stats = {
        "count": len(raw_lines),
        "unique_count": unique_count,
        "duplicates": duplicates,
        "invalid_alphabet_count": len(invalid),
        "lengths_observed": lengths,
        "max_homopolymer_run": max_h,
        "min_gc_frac": round(min(gc_fracs), 4) if gc_fracs else None,
        "max_gc_frac": round(max(gc_fracs), 4) if gc_fracs else None,
        "has_ggc_motif_count": ggc_count,
        "has_3bp_self_revcomp_count": self_rc_count,
    }
    return raw_lines, words, stats


def cross_check_dp_and_hash(hawkins_dir: str) -> Dict[str, object]:
    """Independently cross-check window_overlap_dp and window_ball_t1_ints against brute-force window_ball."""
    t0 = time.perf_counter()
    checks = []
    # Check small primary lists where explicit window_ball is fast
    targets = [
        ("barcodes3-1.txt", 1),
        ("barcodes4-1.txt", 1),
        ("barcodes5-1.txt", 1),
        ("barcodes6-1.txt", 1),
        ("barcodes7-1.txt", 1),
        ("barcodes5-2.txt", 2),
        ("barcodes6-2.txt", 2),
        ("barcodes7-2.txt", 2),
    ]
    total_pairs_checked = 0
    total_dp_mismatches = 0
    total_hash_mismatches = 0

    for fname, t in targets:
        path = os.path.join(hawkins_dir, fname)
        if not os.path.exists(path):
            continue
        raw, words, _ = load_barcode_file(path)
        n = len(words[0])
        explicit_balls = [window_ball(w, 4, t) for w in words]

        hash_mismatches = 0
        if t == 1:
            for idx, w in enumerate(words):
                wb_ints = {dna_to_int(format_word(p, 4)) for p in explicit_balls[idx]}
                fast_ints = window_ball_t1_ints(w)
                if wb_ints != fast_ints:
                    hash_mismatches += 1

        dp_mismatches = 0
        pairs = 0
        for i in range(len(words)):
            for j in range(i + 1, len(words)):
                pairs += 1
                truth = not explicit_balls[i].isdisjoint(explicit_balls[j])
                dp_hit, _ = window_overlap_dp(words[i], words[j], t, reconstruct=False)
                if dp_hit != truth:
                    dp_mismatches += 1

        total_pairs_checked += pairs
        total_dp_mismatches += dp_mismatches
        total_hash_mismatches += hash_mismatches
        checks.append(
            {
                "file": fname,
                "n": n,
                "t": t,
                "barcodes": len(words),
                "pairs_checked": pairs,
                "dp_vs_explicit_ball_mismatches": dp_mismatches,
                "fast_int_ball_vs_explicit_mismatches": hash_mismatches if t == 1 else None,
            }
        )

    # Also cross-check on known colliding witnesses (positive tests!)
    pos_cases = [
        ("AACAC", "ACGAA", 1, True),
        ("ACAC", "CGAA", 1, True),
        ("AAACAC", "CGAGGG", 2, False),  # delta_win=4 but B_2 disjoint!
        ("CGATGTCGTC", "CGTAGTTAGG", 2, True),  # n=10, t=2 colliding witness
    ]
    pos_results = []
    for u_s, v_s, t, expected in pos_cases:
        u = encode_dna(u_s)
        v = encode_dna(v_s)
        dp_hit, wit = window_overlap_dp(u, v, t, reconstruct=True)
        wit_s = format_word(wit, 4) if wit is not None else None
        wit_valid = (
            (seqlev(u, wit) <= t and seqlev(v, wit) <= t)
            if (dp_hit and wit is not None)
            else (not dp_hit)
        )
        hash_ok = True
        if t == 1:
            hash_hit = not window_ball_t1_ints(u).isdisjoint(window_ball_t1_ints(v))
            hash_ok = hash_hit == expected
        pos_results.append(
            {
                "u": u_s,
                "v": v_s,
                "t": t,
                "expected_overlap": expected,
                "dp_overlap": dp_hit,
                "witness": wit_s,
                "witness_valid": wit_valid,
                "hash_matches": hash_ok if t == 1 else None,
            }
        )

    return {
        "hawkins_list_checks": checks,
        "positive_and_boundary_checks": pos_results,
        "total_pairs_checked": total_pairs_checked,
        "total_dp_mismatches": total_dp_mismatches,
        "total_hash_mismatches": total_hash_mismatches,
        "all_passed": (
            total_dp_mismatches == 0
            and total_hash_mismatches == 0
            and all(
                c["dp_overlap"] == c["expected_overlap"]
                and c["witness_valid"]
                and (c["hash_matches"] in (True, None))
                for c in pos_results
            )
        ),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_single_list(
    path: str,
    rel_path: str,
    url: str,
    commit_sha: str,
    list_group: str,
    exact_pair_limit: int = 2000,
    sample_pairs_for_large: int = 100000,
    neighbor_window_for_large: int = 60,
    seed: int = 20261121,
) -> Dict[str, object]:
    """Audit one published Hawkins barcode list under fixed-window and full-read semantics."""
    t0 = time.perf_counter()
    fname = os.path.basename(path)
    n_expected, t = parse_n_t_from_filename(fname)
    raw, words, stats = load_barcode_file(path)
    m = len(words)
    n = len(words[0]) if m > 0 else n_expected
    assert n == n_expected, f"Length mismatch in {fname}: expected {n_expected}, got {n}"
    total_pairs = m * (m - 1) // 2

    window_colliding_pairs = 0
    window_affected_set: Set[int] = set()
    window_witnesses: List[Dict[str, object]] = []
    fullread_colliding_pairs = 0

    min_dl: Optional[int] = None
    min_dsl: Optional[int] = None
    min_dbox: Optional[int] = None
    pairs_dsl_eq_2t1 = 0
    pairs_dsl_le_3t = 0
    pairs_dl_le_4t = 0
    pairs_dbox_le_2t = 0
    dp_calls = 0

    if m <= exact_pair_limit:
        audit_mode = "exact_all_pairs"
        pairs_checked_exact = total_pairs
        for i in range(m):
            u = words[i]
            for j in range(i + 1, m):
                v = words[j]
                dl, dsl, dbox = dp_distances_fast(u, v, t)
                if min_dl is None or dl < min_dl:
                    min_dl = dl
                if min_dsl is None or dsl < min_dsl:
                    min_dsl = dsl
                if min_dbox is None or dbox < min_dbox:
                    min_dbox = dbox

                if dsl <= 2 * t:
                    fullread_colliding_pairs += 1
                if dsl == 2 * t + 1:
                    pairs_dsl_eq_2t1 += 1
                if dsl <= 3 * t:
                    pairs_dsl_le_3t += 1
                if dl <= 4 * t:
                    pairs_dl_le_4t += 1
                if dbox <= 2 * t:
                    pairs_dbox_le_2t += 1
                    dp_calls += 1
                    need_wit = len(window_witnesses) < 10
                    hit, p = window_overlap_dp(u, v, t, reconstruct=need_wit)
                    if hit:
                        window_colliding_pairs += 1
                        window_affected_set.add(i)
                        window_affected_set.add(j)
                        if need_wit and p is not None:
                            window_witnesses.append(
                                {
                                    "u": raw[i],
                                    "v": raw[j],
                                    "p": format_word(p, 4),
                                    "d_L": dl,
                                    "d_SL": dsl,
                                    "d_box": dbox,
                                }
                            )
        distance_stats_scope = "exact_all_pairs"

    elif t == 1:
        # 100% EXACT full-list window collision detection via integer-encoded B_1(w) hash map!
        # By Theorem 4 (Necessity), B_1-disjointness on all pairs ALSO proves 0 full-read collisions!
        audit_mode = "exact_ball_hash_t1"
        pairs_checked_exact = total_pairs
        seen_read: Dict[int, int] = {}
        colliding_pair_set: Set[Tuple[int, int]] = set()
        for idx, w in enumerate(words):
            for r_int in window_ball_t1_ints(w):
                prev = seen_read.get(r_int)
                if prev is None:
                    seen_read[r_int] = idx
                elif prev != idx:
                    pair = (prev, idx) if prev < idx else (idx, prev)
                    if pair not in colliding_pair_set:
                        colliding_pair_set.add(pair)
                        window_affected_set.add(pair[0])
                        window_affected_set.add(pair[1])
                        if len(window_witnesses) < 10:
                            dl, dsl, dbox = dp_distances_fast(words[pair[0]], words[pair[1]], t)
                            window_witnesses.append(
                                {
                                    "u": raw[pair[0]],
                                    "v": raw[pair[1]],
                                    "p": int_to_dna(r_int, n),
                                    "d_L": dl,
                                    "d_SL": dsl,
                                    "d_box": dbox,
                                }
                            )
        window_colliding_pairs = len(colliding_pair_set)
        # Note: if window_colliding_pairs == 0, Theorem 4 rigorously proves fullread_colliding_pairs == 0!
        if window_colliding_pairs > 0:
            # Check full-read collisions among colliding pairs (any fullread collision must be a window collision!)
            for i, j in colliding_pair_set:
                _, dsl, _ = dp_distances_fast(words[i], words[j], t)
                if dsl <= 2 * t:
                    fullread_colliding_pairs += 1

        # Also collect distance distribution diagnostics over lexicographic neighbors + random pairs
        rng = random.Random(seed + n * 100 + t)
        diag_pairs: Set[Tuple[int, int]] = set()
        # Local lexicographic neighborhood (closest prefix-sharing pairs!)
        loc_step = max(1, m // 1500)
        for i in range(0, m, loc_step):
            for j in range(i + 1, min(m, i + 25)):
                diag_pairs.add((i, j))
        while len(diag_pairs) < min(total_pairs, sample_pairs_for_large):
            i = rng.randrange(m)
            j = rng.randrange(m)
            if i != j:
                diag_pairs.add((i, j) if i < j else (j, i))
        for i, j in diag_pairs:
            dl, dsl, dbox = dp_distances_fast(words[i], words[j], t)
            if min_dl is None or dl < min_dl:
                min_dl = dl
            if min_dsl is None or dsl < min_dsl:
                min_dsl = dsl
            if min_dbox is None or dbox < min_dbox:
                min_dbox = dbox
            if dsl == 2 * t + 1:
                pairs_dsl_eq_2t1 += 1
            if dsl <= 3 * t:
                pairs_dsl_le_3t += 1
            if dl <= 4 * t:
                pairs_dl_le_4t += 1
            if dbox <= 2 * t:
                pairs_dbox_le_2t += 1
        distance_stats_scope = f"sampled_{len(diag_pairs)}_pairs_neighbors_plus_random"

    else:
        # Large t >= 2 list (|C| > exact_pair_limit):
        # Audit ALL lexicographically adjacent pairs within +/- neighbor_window_for_large
        # (since lists are sorted alphabetically, prefix-closest pairs sit adjacent)
        # PLUS sample_pairs_for_large uniform random pairs.
        audit_mode = "sampled_neighbors_plus_random"
        rng = random.Random(seed + n * 100 + t)
        checked: Set[Tuple[int, int]] = set()
        # 1. Local neighborhood around every barcode (cap total neighbor pairs at ~250k)
        win = min(neighbor_window_for_large, max(5, 250000 // max(1, m)))
        for i in range(m):
            for j in range(i + 1, min(m, i + 1 + win)):
                checked.add((i, j))
        # 2. Uniform random pairs
        target_rand = min(total_pairs, len(checked) + sample_pairs_for_large)
        while len(checked) < target_rand:
            i = rng.randrange(m)
            j = rng.randrange(m)
            if i != j:
                checked.add((i, j) if i < j else (j, i))

        pairs_checked_exact = len(checked)
        for i, j in checked:
            u = words[i]
            v = words[j]
            dl, dsl, dbox = dp_distances_fast(u, v, t)
            if min_dl is None or dl < min_dl:
                min_dl = dl
            if min_dsl is None or dsl < min_dsl:
                min_dsl = dsl
            if min_dbox is None or dbox < min_dbox:
                min_dbox = dbox
            if dsl <= 2 * t:
                fullread_colliding_pairs += 1
            if dsl == 2 * t + 1:
                pairs_dsl_eq_2t1 += 1
            if dsl <= 3 * t:
                pairs_dsl_le_3t += 1
            if dl <= 4 * t:
                pairs_dl_le_4t += 1
            if dbox <= 2 * t:
                pairs_dbox_le_2t += 1
                dp_calls += 1
                need_wit = len(window_witnesses) < 10
                hit, p = window_overlap_dp(u, v, t, reconstruct=need_wit)
                if hit:
                    window_colliding_pairs += 1
                    window_affected_set.add(i)
                    window_affected_set.add(j)
                    if need_wit and p is not None:
                        window_witnesses.append(
                            {
                                "u": raw[i],
                                "v": raw[j],
                                "p": format_word(p, 4),
                                "d_L": dl,
                                "d_SL": dsl,
                                "d_box": dbox,
                            }
                        )
        distance_stats_scope = f"sampled_{len(checked)}_pairs_neighbors_win{win}_plus_random"

    if window_colliding_pairs > 0:
        verdict = "WINDOWED-UNSAFE"
    elif audit_mode in ("exact_all_pairs", "exact_ball_hash_t1"):
        verdict = "WINDOWED-SAFE (EXACT)"
    else:
        verdict = "NO-COLLISIONS-FOUND (SAMPLED)"

    return {
        "filename": fname,
        "rel_path": rel_path,
        "list_group": list_group,
        "url": url,
        "commit_sha": commit_sha,
        "n": n,
        "t": t,
        "stats": stats,
        "audit_mode": audit_mode,
        "distance_stats_scope": distance_stats_scope,
        "total_pairs": total_pairs,
        "pairs_checked_exact": pairs_checked_exact,
        "window_colliding_pairs": window_colliding_pairs,
        "window_affected_barcodes": len(window_affected_set),
        "window_affected_frac": round(len(window_affected_set) / m, 6) if m > 0 else 0.0,
        "window_collision_witnesses": window_witnesses,
        "fullread_colliding_pairs": fullread_colliding_pairs,
        "min_d_SL": min_dsl,
        "min_d_L": min_dl,
        "min_d_box": min_dbox,
        "pairs_d_SL_eq_2t1": pairs_dsl_eq_2t1,
        "pairs_d_SL_le_3t": pairs_dsl_le_3t,
        "pairs_d_L_le_4t": pairs_dl_le_4t,
        "pairs_d_box_le_2t": pairs_dbox_le_2t,
        "dp_calls": dp_calls,
        "verdict": verdict,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def build_optima_comparison(
    primary_results: List[Dict[str, object]], optima_path: str
) -> List[Dict[str, object]]:
    """Compare Hawkins published primary list sizes against result_optima.json benchmarks."""
    if not os.path.exists(optima_path):
        return []
    with open(optima_path, "r", encoding="utf-8") as f:
        opt = json.load(f)

    by_nt = {(r["n"], r["t"]): r for r in primary_results}
    grid_by_key: Dict[Tuple[int, int, Optional[int], bool], Dict[str, object]] = {}
    for row in opt.get("task1_certified_grid", []):
        if row.get("q") == 4:
            grid_by_key[(row["n"], row["t"], row.get("max_h"), bool(row.get("use_gc")))] = row

    t2 = opt.get("task2_three_tier_q4_t1", {})
    n5 = t2.get("task2_n5", {})
    n67 = t2.get("task2_n6_n7", {})

    comparisons = []

    # n=4, t=1
    if (4, 1) in by_nt:
        h_rec = by_nt[(4, 1)]
        g_unc = grid_by_key.get((4, 1, None, False), {})
        g_h2 = grid_by_key.get((4, 1, 2, False), {})
        comparisons.append(
            {
                "n": 4,
                "t": 1,
                "hawkins_size": h_rec["stats"]["count"],
                "hawkins_verdict": h_rec["verdict"],
                "hawkins_min_dL": h_rec["min_d_L"],
                "opt_unc_alpha_ball": g_unc.get("alpha_ball", {}).get("lb"),
                "opt_unc_status": g_unc.get("alpha_ball", {}).get("status"),
                "opt_h2_alpha_ball": g_h2.get("alpha_ball", {}).get("lb"),
                "opt_h2_status": g_h2.get("alpha_ball", {}).get("status"),
                "opt_A_CF_unc": g_unc.get("A_CF", {}).get("lb"),
                "opt_A_CF_h2": g_h2.get("A_CF", {}).get("lb"),
                "ratio_hawkins_over_CF_h2": round(
                    h_rec["stats"]["count"] / g_h2["A_CF"]["lb"], 3
                )
                if g_h2
                else None,
            }
        )

    # n=5, t=1
    if (5, 1) in by_nt:
        h_rec = by_nt[(5, 1)]
        g_bio = grid_by_key.get((5, 1, 2, True), {})
        comparisons.append(
            {
                "n": 5,
                "t": 1,
                "hawkins_size": h_rec["stats"]["count"],
                "hawkins_verdict": h_rec["verdict"],
                "hawkins_min_dL": h_rec["min_d_L"],
                "opt_unc_alpha_ball_lb": n5.get("unconstrained", {}).get("alpha_ball", {}).get("lower_bound"),
                "opt_unc_alpha_ball_dual_ub": n5.get("unconstrained", {}).get("alpha_ball", {}).get("dual_lp_certified_ub"),
                "opt_h2_alpha_ball_lb": n5.get("h_le_2", {}).get("alpha_ball", {}).get("lower_bound"),
                "opt_h2_alpha_ball_dual_ub": n5.get("h_le_2", {}).get("alpha_ball", {}).get("dual_lp_certified_ub"),
                "opt_h2_gc40_60_alpha_ball_exact": g_bio.get("alpha_ball", {}).get("lb"),
                "opt_h2_gc40_60_status": g_bio.get("alpha_ball", {}).get("status"),
                "opt_A_CF_h2_exact": n5.get("h_le_2", {}).get("A_CF", {}).get("value"),
                "opt_A_CF_bio_exact": g_bio.get("A_CF", {}).get("lb"),
                "ratio_hawkins_over_CF_bio": round(
                    h_rec["stats"]["count"] / g_bio["A_CF"]["lb"], 3
                )
                if g_bio
                else None,
                "ratio_hawkins_over_opt_bio": round(
                    h_rec["stats"]["count"] / g_bio["alpha_ball"]["lb"], 3
                )
                if g_bio
                else None,
            }
        )

    # n=6, t=1
    if (6, 1) in by_nt:
        h_rec = by_nt[(6, 1)]
        r_unc = n67.get("n=6_unconstrained", {})
        r_h2 = n67.get("n=6_h_le_2", {})
        comparisons.append(
            {
                "n": 6,
                "t": 1,
                "hawkins_size": h_rec["stats"]["count"],
                "hawkins_verdict": h_rec["verdict"],
                "hawkins_min_dL": h_rec["min_d_L"],
                "opt_unc_alpha_ball_lb": r_unc.get("alpha_ball_lb"),
                "opt_unc_alpha_ball_dual_ub": r_unc.get("alpha_ball_dual_lp_ub"),
                "opt_h2_alpha_ball_lb": r_h2.get("alpha_ball_lb"),
                "opt_h2_alpha_ball_dual_ub": r_h2.get("alpha_ball_dual_lp_ub"),
                "opt_A_CF_unc_lb": r_unc.get("A_CF_lb"),
                "opt_A_CF_h2_lb": r_h2.get("A_CF_lb"),
                "ratio_hawkins_over_CF_h2": round(
                    h_rec["stats"]["count"] / r_h2["A_CF_lb"], 3
                )
                if r_h2.get("A_CF_lb")
                else None,
            }
        )

    # n=7, t=1
    if (7, 1) in by_nt:
        h_rec = by_nt[(7, 1)]
        r_unc = n67.get("n=7_unconstrained", {})
        r_h2 = n67.get("n=7_h_le_2", {})
        comparisons.append(
            {
                "n": 7,
                "t": 1,
                "hawkins_size": h_rec["stats"]["count"],
                "hawkins_verdict": h_rec["verdict"],
                "hawkins_min_dL": h_rec["min_d_L"],
                "opt_unc_alpha_ball_lb": r_unc.get("alpha_ball_lb"),
                "opt_h2_alpha_ball_lb": r_h2.get("alpha_ball_lb"),
                "opt_A_CF_unc_lb": r_unc.get("A_CF_lb"),
                "opt_A_CF_h2_lb": r_h2.get("A_CF_lb"),
                "ratio_hawkins_over_CF_h2": round(
                    h_rec["stats"]["count"] / r_h2["A_CF_lb"], 3
                )
                if r_h2.get("A_CF_lb")
                else None,
            }
        )

    # n=5, t=2
    if (5, 2) in by_nt:
        h_rec = by_nt[(5, 2)]
        g_unc = grid_by_key.get((5, 2, None, False), {})
        comparisons.append(
            {
                "n": 5,
                "t": 2,
                "hawkins_size": h_rec["stats"]["count"],
                "hawkins_verdict": h_rec["verdict"],
                "hawkins_min_dL": h_rec["min_d_L"],
                "opt_unc_alpha_ball": g_unc.get("alpha_ball", {}).get("lb"),
                "opt_unc_status": g_unc.get("alpha_ball", {}).get("status"),
                "opt_A_CF_unc": g_unc.get("A_CF", {}).get("lb"),
            }
        )

    return comparisons


def verify_clarke_ferreira_ldd() -> Dict[str, object]:
    """Verify Clarke & Ferreira (2004, 2006) LD_d (pure-indel atomic decoding ins/del metric)
    against true physical single-window pure-indel balls B_s^{indel} at s = 1, 2.
    """
    t0 = time.perf_counter()

    def pure_indel_one(w: Word, q: int) -> Set[Word]:
        n = len(w)
        out: Set[Word] = set()
        # Decoding insertion I_d: insert at 0..n-1, drop pos n-1
        for i in range(n):
            for a in range(q):
                out.add(w[:i] + (a,) + w[i : n - 1])
        # Decoding deletion D_d: delete at 0..n-1, borrow a at pos n-1
        for i in range(n):
            rem = w[:i] + w[i + 1 :]
            for a in range(q):
                out.add(rem + (a,))
        out.discard(w)
        return out

    def pure_indel_window_ball(w: Word, q: int, s: int) -> Set[Word]:
        n = len(w)
        frontier: Set[Word] = {w}
        seen: Set[Word] = {w}
        for _ in range(s):
            nxt: Set[Word] = set()
            for x in frontier:
                lx = len(x)
                for i in range(lx):
                    y = x[:i] + x[i + 1 :]
                    if y not in seen:
                        seen.add(y)
                        nxt.add(y)
                for i in range(lx + 1):
                    for a in range(q):
                        y = x[:i] + (a,) + x[i:]
                        if y not in seen:
                            seen.add(y)
                            nxt.add(y)
            frontier = nxt
        out: Set[Word] = set()
        for x in seen:
            if len(x) >= n:
                out.add(x[:n])
            else:
                for tail in itertools.product(range(q), repeat=n - len(x)):
                    out.add(x + tail)
        return out

    regimes = []
    for q, n in [(2, 5), (2, 6), (2, 7)]:
        words = list(itertools.product(range(q), repeat=n))
        adj = {w: pure_indel_one(w, q) for w in words}
        b1 = {w: pure_indel_window_ball(w, q, 1) for w in words}
        b2 = {w: pure_indel_window_ball(w, q, 2) for w in words}
        eq1 = all((adj[w] | {w}) == b1[w] for w in words)

        ldd: Dict[Word, Dict[Word, int]] = {}
        for w in words:
            dist = {w: 0}
            dq = deque([w])
            while dq:
                u = dq.popleft()
                du = dist[u]
                if du >= 4:
                    continue
                for nxt in adj[u]:
                    if nxt not in dist:
                        dist[nxt] = du + 1
                        dq.append(nxt)
            ldd[w] = dist

        s1_mismatch = 0
        s2_ldd_strict = 0
        s2_phys_strict = 0
        s2_pair_ex = None
        for i in range(len(words)):
            u = words[i]
            for j in range(i + 1, len(words)):
                v = words[j]
                if (not b1[u].isdisjoint(b1[v])) != (ldd[u].get(v, 99) <= 2):
                    s1_mismatch += 1
                inter2 = not b2[u].isdisjoint(b2[v])
                ldd_le4 = ldd[u].get(v, 99) <= 4
                if ldd_le4 and not inter2:
                    s2_ldd_strict += 1
                    if s2_pair_ex is None:
                        s2_pair_ex = {
                            "u": format_word(u, q),
                            "v": format_word(v, q),
                            "LD_d_uv": ldd[u][v],
                            "physical_B2_indel_disjoint": True,
                        }
                if inter2 and not ldd_le4:
                    s2_phys_strict += 1

        ball2_extra_ldd = 0
        ball2_extra_phys = 0
        ball2_ex = None
        for w in words:
            ldd_b2 = {z for z, d in ldd[w].items() if d <= 2}
            diff_ldd = ldd_b2 - b2[w]
            if diff_ldd:
                ball2_extra_ldd += len(diff_ldd)
                if ball2_ex is None:
                    z = min(diff_ldd)
                    ball2_ex = {
                        "w": format_word(w, q),
                        "z": format_word(z, q),
                        "LD_d_wz": 2,
                        "in_physical_B2_indel": False,
                    }
            ball2_extra_phys += len(b2[w] - ldd_b2)

        regimes.append(
            {
                "q": q,
                "n": n,
                "num_words": len(words),
                "step1_ball_identical_to_B1_indel": eq1,
                "s1_LDd_ge_3_iff_B1_indel_disjoint_mismatches": s1_mismatch,
                "s2_extra_words_in_LDd_ball_not_in_B2_indel": ball2_extra_ldd,
                "s2_extra_words_in_B2_indel_not_in_LDd_ball": ball2_extra_phys,
                "s2_ball_strict_inclusion_example": ball2_ex,
                "s2_pairs_rejected_by_LDd_ge_5_yet_B2_indel_disjoint": s2_ldd_strict,
                "s2_pairs_overlapping_B2_indel_yet_LDd_ge_5": s2_phys_strict,
                "s2_pair_separation_example": s2_pair_ex,
            }
        )

    # Also verify Clarke & Ferreira (2006) p. 149 example: x = 000000, y = 001100 => LD_d = 2
    x = (0, 0, 0, 0, 0, 0)
    y = (0, 0, 1, 1, 0, 0)
    # 2 steps: 000000 ->(I_d ins 1 at pos 2, drop pos 5) 001000 ->(I_d ins 1 at pos 2, drop pos 5) 001100
    step1 = pure_indel_one(x, 2)
    cf_ex_ldd_eq_2 = (y not in step1) and any(y in pure_indel_one(z, 2) for z in step1)

    return {
        "source": "W. A. Clarke & H. C. Ferreira, SAIEE Africa Research Journal 97(2):146-150, June 2006 (DOI: 10.23919/saiee.2006.9488003; open access)",
        "paper_p149_example_000000_001100_LDd_eq_2_verified": cf_ex_ldd_eq_2,
        "regimes": regimes,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def run_full_audit(
    hawkins_dir: str,
    optima_path: str,
    out_json: str,
    exact_pair_limit: int = 2000,
) -> Dict[str, object]:
    t0 = time.perf_counter()
    manifest_path = os.path.join(hawkins_dir, "manifest.json")
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    print("[1/4] Cross-checking exact DP & fast B_1 integer hash vs explicit window_ball...")
    cross_check = cross_check_dp_and_hash(hawkins_dir)
    print(
        f"      all_passed={cross_check['all_passed']} "
        f"(pairs={cross_check['total_pairs_checked']}, "
        f"dp_mm={cross_check['total_dp_mismatches']}, "
        f"hash_mm={cross_check['total_hash_mismatches']}, "
        f"{cross_check['elapsed_sec']}s)"
    )
    assert cross_check["all_passed"], "Cross-check failed!"

    print("[2/4] Auditing all downloaded published Hawkins lists...")
    primary_results: List[Dict[str, object]] = []
    alt_results: List[Dict[str, object]] = []

    commit_sha = manifest["commit_sha"]
    files_sorted = sorted(
        manifest["files"],
        key=lambda e: (
            1 if "alt_lists" in e["rel"] else 0,
            parse_n_t_from_filename(os.path.basename(e["rel"]))[1],
            parse_n_t_from_filename(os.path.basename(e["rel"]))[0],
        ),
    )

    for entry in files_sorted:
        rel = entry["rel"]
        local_rel = rel.replace("barcodes/", "", 1)
        local_path = os.path.join(hawkins_dir, local_rel)
        list_group = "alt_lists" if "alt_lists" in rel else "primary"
        res = audit_single_list(
            path=local_path,
            rel_path=rel,
            url=entry["url"],
            commit_sha=commit_sha,
            list_group=list_group,
            exact_pair_limit=exact_pair_limit,
        )
        if list_group == "primary":
            primary_results.append(res)
        else:
            alt_results.append(res)
        print(
            f"      {rel:36s} |C|={res['stats']['count']:6d} n={res['n']:2d} t={res['t']} "
            f"| mode={res['audit_mode']:28s} | win_col={res['window_colliding_pairs']:3d} "
            f"fr_col={res['fullread_colliding_pairs']:3d} | min_dSL={res['min_d_SL']} min_dL={res['min_d_L']} "
            f"| {res['verdict']} ({res['elapsed_sec']}s)"
        )

    print("[3/4] Comparing Hawkins sizes against result_optima.json...")
    optima_comp = build_optima_comparison(primary_results, optima_path)

    print("[4/4] Verifying Clarke & Ferreira (2004, 2006) LD_d vs physical B_s^{indel}...")
    cf_verif = verify_clarke_ferreira_ldd()
    print(f"      Done ({cf_verif['elapsed_sec']}s)")

    all_lists = primary_results + alt_results
    exact_lists = [r for r in all_lists if r["audit_mode"] in ("exact_all_pairs", "exact_ball_hash_t1")]
    sampled_lists = [r for r in all_lists if r["audit_mode"] not in ("exact_all_pairs", "exact_ball_hash_t1")]

    output = {
        "meta": {
            "script": "new_checks_2026-11-21/audit_hawkins_published.py",
            "source_repo": manifest["repo"],
            "source_branch": manifest["branch"],
            "source_commit_sha": commit_sha,
            "fetched_date": "2026-11-22",
            "total_lists_audited": len(all_lists),
            "primary_lists_audited": len(primary_results),
            "alt_lists_audited": len(alt_results),
            "exact_lists_count": len(exact_lists),
            "sampled_lists_count": len(sampled_lists),
            "total_window_collisions_found": sum(r["window_colliding_pairs"] for r in all_lists),
            "total_fullread_collisions_found": sum(r["fullread_colliding_pairs"] for r in all_lists),
            "total_elapsed_sec": round(time.perf_counter() - t0, 3),
        },
        "dp_cross_check": cross_check,
        "primary_lists": primary_results,
        "alt_lists": alt_results,
        "optima_comparison": optima_comp,
        "clarke_ferreira_ldd_verification": cf_verif,
    }

    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)
    print(f"Saved complete audit checkpoint to {out_json} ({output['meta']['total_elapsed_sec']}s)")
    return output


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Audit published Hawkins et al. (PNAS 2018) freebarcodes lists."
    )
    parser.add_argument(
        "--hawkins-dir",
        default=os.path.join(_THIS_DIR, "hawkins_lists"),
        help="Directory containing downloaded Hawkins lists and manifest.json",
    )
    parser.add_argument(
        "--optima-json",
        default=os.path.join(_THIS_DIR, "result_optima.json"),
        help="Path to result_optima.json for size comparisons",
    )
    parser.add_argument(
        "--out",
        default=os.path.join(_THIS_DIR, "result_hawkins_audit.json"),
        help="Output JSON checkpoint path",
    )
    parser.add_argument(
        "--exact-pair-limit",
        type=int,
        default=2000,
        help="Max codebook size for exhaustive all-pairs DP audit",
    )
    args = parser.parse_args()
    run_full_audit(
        hawkins_dir=args.hawkins_dir,
        optima_path=args.optima_json,
        out_json=args.out,
        exact_pair_limit=args.exact_pair_limit,
    )


if __name__ == "__main__":
    main()
