"""Empirical silent-failure audit of DNABarcodes-style d_SL >= 3 codebooks at n = 6, 8, 10, 12.

Constructs DNABarcodes-style greedy d_SL >= 3 codebooks (both Conway lexicographic
greedy and randomized greedy, with standard biological filters h <= 3, GC 0.4-0.6)
at deployed barcode lengths n = 6, 8, 10, 12 (t = 1), and audits EVERY pair under
BOTH:
1. Fixed-window extraction decoder: B_1(u) ∩ B_1(v) != ∅ (exact O(|C| * |B_1|) index).
2. Full-read matching decoder: prefix-compatible (x_u, x_v) in E_1(u) x E_1(v) (exact).

Independently verifies that:
- 100% of codebook pairs satisfy d_SL(u, v) >= 3,
- every reported colliding window witness lies in B_1(u) ∩ B_1(v) via reference `window_ball`.

Saves machine-readable checkpoint to results/audit_sl_n8_n12.json.
"""
from __future__ import annotations

import json
import os
import random
import sys
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from slcodes_lib import (
    Word,
    edit_ball,
    filter_candidates,
    int_to_word,
    lev,
    passes_bio_filters,
    seqlev,
    window_ball,
    window_ball_ints_t1_q4,
    word_to_int,
    word_to_str,
)


def _even_mask(n: int) -> int:
    m = 0
    for i in range(n):
        m |= 1 << (2 * i)
    return m


def _hamming_packed(x: int, y: int, even_mask: int) -> int:
    d = x ^ y
    return ((d | (d >> 1)) & even_mask).bit_count()


def seqlev_at_least(a: Word, b: Word, threshold: int) -> bool:
    """Exact early-exit check for d_SL(a, b) >= threshold.

    Soundness: row minima of the edit DP matrix are monotonically non-decreasing in i.
    If min_{r <= i} D[r][lb] >= threshold and min_j D[i][j] >= threshold, then every
    remaining entry in rows > i (including last row and last column) is >= threshold.
    """
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    if prev[lb] < threshold:
        return False
    for i in range(1, la + 1):
        curr = [i] + [0] * lb
        ai = a[i - 1]
        row_min = i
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
            if v < row_min:
                row_min = v
        if curr[lb] < threshold:
            return False
        if row_min >= threshold:
            return True
        prev = curr
    return min(prev) >= threshold


def build_sl_greedy_code(
    pool: Sequence[Word],
    n: int,
    t: int = 1,
    max_code_size: Optional[int] = None,
    strategy: str = "conway_lex",
    seed: int = 0,
) -> List[Word]:
    """Construct a DNABarcodes-style greedy d_SL >= 2t+1 codebook on `pool`."""
    threshold = 2 * t + 1
    order = list(pool)
    if strategy == "conway_lex":
        order.sort()
    elif strategy == "randomized_greedy":
        rng = random.Random(seed)
        rng.shuffle(order)
    else:
        raise ValueError(f"Unknown strategy: {strategy}")

    emask = _even_mask(n)
    emask_m1 = _even_mask(n - 1)
    mask_low = (1 << (2 * (n - 1))) - 1

    chosen: List[Word] = []
    chosen_packed: List[int] = []
    chosen_shift_l: List[int] = []  # w[1:]
    chosen_shift_r: List[int] = []  # w[:-1]

    for w in order:
        if max_code_size is not None and len(chosen) >= max_code_size:
            break
        wp = word_to_int(w, 4)
        wl = wp & mask_low
        wr = wp >> 2
        ok = True
        for j in range(len(chosen)):
            cp = chosen_packed[j]
            # Exact fast rejects (d_SL <= d_L <= Hamming, and 1-base shift Hamming + 1):
            if _hamming_packed(wp, cp, emask) < threshold:
                ok = False
                break
            if threshold >= 2:
                if _hamming_packed(wl, chosen_shift_r[j], emask_m1) < threshold - 1:
                    ok = False
                    break
                if _hamming_packed(wr, chosen_shift_l[j], emask_m1) < threshold - 1:
                    ok = False
                    break
            if not seqlev_at_least(w, chosen[j], threshold):
                ok = False
                break
        if ok:
            chosen.append(w)
            chosen_packed.append(wp)
            chosen_shift_l.append(wl)
            chosen_shift_r.append(wr)

    return chosen


def audit_codebook_dual(
    words: Sequence[Word],
    n: int,
    t: int = 1,
    max_witnesses: int = 15,
) -> Dict[str, object]:
    """Audit all pairs of `words` under both fixed-window and full-read decoders."""
    t0 = time.perf_counter()
    m = len(words)
    total_pairs = m * (m - 1) // 2
    sl_thresh = 2 * t + 1

    # 1. Independently verify 100% of pairs satisfy d_SL >= 2t + 1
    sl_violations = 0
    min_dsl: Optional[int] = None
    for i in range(m):
        ui = words[i]
        for j in range(i + 1, m):
            d = seqlev(ui, words[j])
            if min_dsl is None or d < min_dsl:
                min_dsl = d
            if d < sl_thresh:
                sl_violations += 1
    assert sl_violations == 0, f"Codebook has {sl_violations} pairs failing d_SL >= {sl_thresh}!"

    # 2. Exact fixed-window collision audit via inverted index over B_1(w)
    assert t == 1
    win_owner: Dict[int, List[int]] = {}
    win_coll_pairs: Dict[Tuple[int, int], int] = {}
    for idx, w in enumerate(words):
        wi = word_to_int(w, 4)
        for p in window_ball_ints_t1_q4(wi, n):
            owners = win_owner.get(p)
            if owners is None:
                win_owner[p] = [idx]
            else:
                for prev in owners:
                    pair = (prev, idx)
                    if pair not in win_coll_pairs:
                        win_coll_pairs[pair] = p
                owners.append(idx)

    affected_window_barcodes: Set[int] = set()
    for i, j in win_coll_pairs:
        affected_window_barcodes.add(i)
        affected_window_barcodes.add(j)

    window_witnesses: List[Dict[str, object]] = []
    for (i, j), p_int in sorted(win_coll_pairs.items())[:max_witnesses]:
        u, v = words[i], words[j]
        p_word = int_to_word(p_int, n, 4)
        # Double-check witness independently via reference `window_ball`
        assert p_word in window_ball(u, t, 4) and p_word in window_ball(v, t, 4)
        dsl = seqlev(u, v)
        dl = lev(u, v)
        assert dsl >= sl_thresh
        window_witnesses.append({
            "u": word_to_str(u, 4),
            "v": word_to_str(v, 4),
            "d_L": dl,
            "d_SL": dsl,
            "colliding_window": word_to_str(p_word, 4),
        })

    # 3. Exact full-read collision audit via prefix index over E_1(w) (completely independent!)
    eballs = [edit_ball(w, t, 4) for w in words]
    exact_owner: Dict[Word, List[int]] = {}
    for idx, eb in enumerate(eballs):
        for s in eb:
            exact_owner.setdefault(s, []).append(idx)

    fr_coll_pairs: Dict[Tuple[int, int], Tuple[Word, Word]] = {}
    for idx, eb in enumerate(eballs):
        for s in eb:
            for k in range(len(s) + 1):
                pref = s[:k]
                owners = exact_owner.get(pref)
                if owners:
                    for o in owners:
                        if o == idx:
                            continue
                        pair = (o, idx) if o < idx else (idx, o)
                        if pair not in fr_coll_pairs:
                            fr_coll_pairs[pair] = (pref, s)

    fullread_witnesses: List[Dict[str, object]] = []
    for (i, j), (s1, s2) in sorted(fr_coll_pairs.items())[:max_witnesses]:
        u, v = words[i], words[j]
        fullread_witnesses.append({
            "u": word_to_str(u, 4),
            "v": word_to_str(v, 4),
            "d_L": lev(u, v),
            "d_SL": seqlev(u, v),
            "prefix_compatible_pair": [word_to_str(s1, 4), word_to_str(s2, 4)],
        })

    win_cnt = len(win_coll_pairs)
    fr_cnt = len(fr_coll_pairs)
    affected_cnt = len(affected_window_barcodes)

    return {
        "barcode_count": m,
        "total_pairs": total_pairs,
        "min_d_SL_verified": min_dsl,
        "pairs_passing_SL_ge_3": total_pairs - sl_violations,
        "window_colliding_pairs": win_cnt,
        "silent_window_failures_despite_SL": win_cnt,
        "silent_window_pair_failure_rate_pct": round(100.0 * win_cnt / total_pairs, 4) if total_pairs else 0.0,
        "affected_barcodes_window": affected_cnt,
        "affected_barcode_pct": round(100.0 * affected_cnt / m, 2) if m else 0.0,
        "fullread_colliding_pairs": fr_cnt,
        "window_safe": win_cnt == 0,
        "fullread_safe": fr_cnt == 0,
        "window_witnesses": window_witnesses,
        "fullread_witnesses": fullread_witnesses,
        "audit_elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def _generate_candidate_pool(
    n: int,
    max_run: int,
    gc_min: float,
    gc_max: float,
    sample_size: Optional[int],
    seed: int,
) -> Tuple[List[Word], str]:
    if sample_size is None:
        return filter_candidates(n, q=4, max_run=max_run, gc_min=gc_min, gc_max=gc_max), "exhaustive_filtered"
    rng = random.Random(seed)
    seen: Set[int] = set()
    pool: List[Word] = []
    while len(pool) < sample_size:
        w = tuple(rng.randrange(4) for _ in range(n))
        if not passes_bio_filters(w, max_run=max_run, gc_min=gc_min, gc_max=gc_max):
            continue
        wi = word_to_int(w, 4)
        if wi not in seen:
            seen.add(wi)
            pool.append(w)
    return pool, f"uniform_random_sample_{sample_size}"


def main() -> None:
    os.makedirs("results", exist_ok=True)
    t_total = time.perf_counter()

    # Standard bio filters matching DNABarcodes defaults (homopolymer <= 3, GC 0.4-0.6)
    max_run = 3
    gc_min, gc_max = 0.4, 0.6

    # (n, pool_sample_or_None, max_code_size_or_None)
    # At n=6,8 we use exhaustive filtered candidate pool; at n=10,12 we draw a large filtered pool
    # and cap at standard 384-plex plate size (or maximal on pool) so pairwise d_SL verification is 100% exhaustive.
    configs = [
        (6, None, None),
        (8, None, 384),
        (10, 6000, 384),
        (12, 6000, 384),
    ]

    audits = []
    for n, sample_sz, cap in configs:
        seed = 202611 + n * 100
        pool, pool_mode = _generate_candidate_pool(n, max_run, gc_min, gc_max, sample_sz, seed=seed)

        for strategy in ("conway_lex", "randomized_greedy"):
            t0 = time.perf_counter()
            code = build_sl_greedy_code(
                pool, n=n, t=1, max_code_size=cap, strategy=strategy, seed=seed + 7
            )
            build_sec = round(time.perf_counter() - t0, 3)
            report = audit_codebook_dual(code, n=n, t=1, max_witnesses=15)
            entry = {
                "q": 4,
                "n": n,
                "t": 1,
                "design_rule": "d_SL >= 3 (DNABarcodes-style greedy)",
                "strategy": strategy,
                "filters": {"max_run": max_run, "gc_min": gc_min, "gc_max": gc_max},
                "pool_mode": pool_mode,
                "candidate_pool_size": len(pool),
                "max_code_size_cap": cap,
                "build_elapsed_sec": build_sec,
                "audit": report,
                "code": [word_to_str(w, 4) for w in code],
            }
            audits.append(entry)
            print(
                f"[n={n:2d} | {strategy:17s}] |C|={report['barcode_count']:3d} "
                f"pairs={report['total_pairs']:5d} (min_dSL={report['min_d_SL_verified']}) | "
                f"WINDOW SILENT FAILURES={report['window_colliding_pairs']:4d} "
                f"({report['silent_window_pair_failure_rate_pct']:.3f}% pairs, "
                f"{report['affected_barcodes_window']}/{report['barcode_count']} = {report['affected_barcode_pct']}% barcodes) | "
                f"FULL-READ COLLISIONS={report['fullread_colliding_pairs']} "
                f"(build={build_sec}s, audit={report['audit_elapsed_sec']}s)"
            )

    payload = {
        "description": "Dual-decoder (fixed-window vs full-read) empirical silent-failure audit of DNABarcodes-style d_SL >= 3 codebooks at n=6,8,10,12 (t=1).",
        "audits": audits,
        "total_elapsed_sec": round(time.perf_counter() - t_total, 3),
    }
    out_path = os.path.join("results", "audit_sl_n8_n12.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
    print(f"Saved {out_path} in {payload['total_elapsed_sec']}s.")


if __name__ == "__main__":
    main()
