"""Generate and independently verify windowed-safe DNA barcode whitelists at n = 6, 8, 10, 12.

Compares:
1. Exact ball-disjoint codes (windowed mode, randomized greedy + 1-for-2 local search).
2. Clarke-Ferreira metric codes (d_L >= 5, randomized greedy on the exact same candidate pool).

Biological filters: homopolymer run h <= 2 (and h <= 3), GC content in [0.4, 0.6].
Every generated codebook is independently verified for:
- zero duplicates,
- 100% biological filter compliance,
- exact pairwise read-ball disjointness (B_1(u) ∩ B_1(v) = ∅ for all u != v),
- and (for CF codes) exact pairwise d_L(u, v) >= 5.

Saves machine-readable checkpoint to results/whitelists_n6_n12.json.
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
    filter_candidates,
    gc_fraction,
    int_to_word,
    lev,
    lev_at_least,
    max_homopolymer_run,
    passes_bio_filters,
    validate_code,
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


def _base_counts(w: Word) -> Tuple[int, int, int, int]:
    c0 = c1 = c2 = c3 = 0
    for b in w:
        if b == 0:
            c0 += 1
        elif b == 1:
            c1 += 1
        elif b == 2:
            c2 += 1
        else:
            c3 += 1
    return (c0, c1, c2, c3)


def _comp_lb(ca: Tuple[int, int, int, int], cb: Tuple[int, int, int, int]) -> int:
    return (abs(ca[0] - cb[0]) + abs(ca[1] - cb[1]) + abs(ca[2] - cb[2]) + abs(ca[3] - cb[3])) >> 1


def sample_filtered_pool(
    n: int,
    max_run: int,
    gc_min: float,
    gc_max: float,
    pool_size: Optional[int],
    seed: int,
) -> Tuple[List[Word], str]:
    """Return (candidates, pool_mode). Exhaustive when pool_size is None; reproducible sample otherwise."""
    if pool_size is None:
        return filter_candidates(n, q=4, max_run=max_run, gc_min=gc_min, gc_max=gc_max), "exhaustive_filtered"

    rng = random.Random(seed)
    seen: Set[int] = set()
    pool: List[Word] = []
    # Rejection sample uniformly over {0..3}^n passing bio filters
    while len(pool) < pool_size:
        w = tuple(rng.randrange(4) for _ in range(n))
        if not passes_bio_filters(w, max_run=max_run, gc_min=gc_min, gc_max=gc_max):
            continue
        wi = word_to_int(w, 4)
        if wi not in seen:
            seen.add(wi)
            pool.append(w)
    return pool, f"uniform_random_sample_{pool_size}"


def build_windowed_ball_code(
    pool: Sequence[Word],
    n: int,
    restarts: int,
    do_local_search: bool,
    seed: int,
) -> List[Word]:
    """Build a large windowed-safe (ball-disjoint) code via randomized greedy + 1-for-2 local search."""
    rng = random.Random(seed)
    pool_ints = [word_to_int(w, 4) for w in pool]
    # Precompute packed-int window balls for the candidate pool
    balls = [window_ball_ints_t1_q4(wi, n) for wi in pool_ints]
    m = len(pool)

    # Restart 0: sort by ascending ball size (smallest window footprint first)
    best_indices: List[int] = []
    for r in range(restarts):
        if r == 0:
            order = sorted(range(m), key=lambda i: (len(balls[i]), pool_ints[i]))
        else:
            order = list(range(m))
            rng.shuffle(order)

        used: Set[int] = set()
        chosen: List[int] = []
        for idx in order:
            b = balls[idx]
            if used.isdisjoint(b):
                chosen.append(idx)
                used |= b
        if len(chosen) > len(best_indices):
            best_indices = chosen

    if do_local_search and best_indices:
        # 1-for-2 swap local search using window-ownership map
        chosen_set = set(best_indices)
        for _pass in range(25):
            owner: Dict[int, int] = {}
            for c_idx in best_indices:
                for p in balls[c_idx]:
                    owner[p] = c_idx

            blocked_by: Dict[int, List[int]] = {}
            free_adds: List[int] = []
            for idx in range(m):
                if idx in chosen_set:
                    continue
                hit = -1
                multi = False
                for p in balls[idx]:
                    o = owner.get(p)
                    if o is not None:
                        if hit == -1:
                            hit = o
                        elif hit != o:
                            multi = True
                            break
                if multi:
                    continue
                if hit == -1:
                    free_adds.append(idx)
                else:
                    blocked_by.setdefault(hit, []).append(idx)

            swapped = False
            # First take any free additions
            if free_adds:
                used = set(owner.keys())
                for idx in free_adds:
                    if used.isdisjoint(balls[idx]):
                        best_indices.append(idx)
                        chosen_set.add(idx)
                        used |= balls[idx]
                        swapped = True
                if swapped:
                    continue

            # Now search for a 1-for-2 replacement
            for victim, cands in blocked_by.items():
                if len(cands) < 2:
                    continue
                # Check if any pair in cands has disjoint balls
                found = None
                limit = min(len(cands), 40)
                for a_i in range(limit):
                    ba = balls[cands[a_i]]
                    for b_i in range(a_i + 1, limit):
                        if ba.isdisjoint(balls[cands[b_i]]):
                            found = (cands[a_i], cands[b_i])
                            break
                    if found is not None:
                        break
                if found is not None:
                    best_indices.remove(victim)
                    chosen_set.remove(victim)
                    best_indices.append(found[0])
                    best_indices.append(found[1])
                    chosen_set.add(found[0])
                    chosen_set.add(found[1])
                    swapped = True
                    break

            if not swapped:
                break

    return [pool[i] for i in best_indices]


def build_cf_d5_code(
    pool: Sequence[Word],
    n: int,
    restarts: int,
    seed: int,
    threshold: int = 5,
) -> List[Word]:
    """Build a Clarke-Ferreira (d_L >= 5) code on `pool` using fast exact Hamming/composition pruning."""
    rng = random.Random(seed)
    m = len(pool)
    packed = [word_to_int(w, 4) for w in pool]
    counts = [_base_counts(w) for w in pool]
    emask = _even_mask(n)

    best_indices: List[int] = []
    for r in range(restarts):
        order = list(range(m))
        if r > 0:
            rng.shuffle(order)

        chosen_idx: List[int] = []
        chosen_words: List[Word] = []
        chosen_packed: List[int] = []
        chosen_counts: List[Tuple[int, int, int, int]] = []

        for idx in order:
            w = pool[idx]
            wp = packed[idx]
            wc = counts[idx]
            ok = True
            for j in range(len(chosen_words)):
                # Exact fast reject: d_L(w, c) <= Hamming(w, c)
                if _hamming_packed(wp, chosen_packed[j], emask) < threshold:
                    ok = False
                    break
                # Exact fast accept: d_L(w, c) >= composition L1 / 2
                if _comp_lb(wc, chosen_counts[j]) >= threshold:
                    continue
                if not lev_at_least(w, chosen_words[j], threshold):
                    ok = False
                    break
            if ok:
                chosen_idx.append(idx)
                chosen_words.append(w)
                chosen_packed.append(wp)
                chosen_counts.append(wc)

        if len(chosen_idx) > len(best_indices):
            best_indices = chosen_idx

    return [pool[i] for i in best_indices]


def verify_all_pairs_dl_ge(words: Sequence[Word], n: int, threshold: int = 5) -> bool:
    """Independently verify d_L(u, v) >= threshold for EVERY unordered pair in `words`."""
    packed = [word_to_int(w, 4) for w in words]
    counts = [_base_counts(w) for w in words]
    emask = _even_mask(n)
    m = len(words)
    for i in range(m):
        wi, pi, ci = words[i], packed[i], counts[i]
        for j in range(i + 1, m):
            if _hamming_packed(pi, packed[j], emask) < threshold:
                return False
            if _comp_lb(ci, counts[j]) >= threshold:
                continue
            if not lev_at_least(wi, words[j], threshold):
                return False
    return True


def main() -> None:
    os.makedirs("results", exist_ok=True)
    t_total = time.perf_counter()

    # (n, max_run, gc_min, gc_max, pool_size_or_None, ball_restarts, cf_restarts, local_search)
    configs = [
        (6, 2, 0.4, 0.6, None, 100, 40, True),
        (6, 3, 0.4, 0.6, None, 100, 40, True),
        (8, 2, 0.4, 0.6, None, 15, 5, True),
        (8, 3, 0.4, 0.6, None, 15, 5, True),
        (10, 2, 0.4, 0.6, 5000, 5, 2, True),
        (10, 3, 0.4, 0.6, 5000, 5, 2, True),
        (12, 2, 0.4, 0.6, 3500, 3, 1, True),
        (12, 3, 0.4, 0.6, 3500, 3, 1, True),
    ]

    benchmarks = []
    for n, h, gc_min, gc_max, pool_sz, b_rest, cf_rest, do_ls in configs:
        t0 = time.perf_counter()
        seed = 202600 + n * 10 + h
        pool, pool_mode = sample_filtered_pool(n, h, gc_min, gc_max, pool_sz, seed=seed)

        t_b0 = time.perf_counter()
        ball_words = build_windowed_ball_code(pool, n, restarts=b_rest, do_local_search=do_ls, seed=seed + 1)
        t_b = round(time.perf_counter() - t_b0, 3)

        t_c0 = time.perf_counter()
        cf_words = build_cf_d5_code(pool, n, restarts=cf_rest, seed=seed + 2, threshold=5)
        t_c = round(time.perf_counter() - t_c0, 3)

        ball_strs = [word_to_str(w, 4) for w in ball_words]
        cf_strs = [word_to_str(w, 4) for w in cf_words]

        # Independent verification for BOTH codebooks
        compute_min = len(ball_strs) <= 400
        ball_val = validate_code(
            ball_strs, mode="windowed", t=1, q=4, max_run=h, gc_min=gc_min, gc_max=gc_max,
            compute_min_distances=compute_min,
        )
        cf_val = validate_code(
            cf_strs, mode="windowed", t=1, q=4, max_run=h, gc_min=gc_min, gc_max=gc_max,
            compute_min_distances=len(cf_strs) <= 400,
        )
        cf_all_dl5 = verify_all_pairs_dl_ge(cf_words, n, threshold=5)

        assert ball_val["valid"] is True, f"Ball validation failed at n={n}, h={h}: {ball_val}"
        assert cf_val["valid"] is True and cf_all_dl5, f"CF validation failed at n={n}, h={h}: {cf_val}"

        ratio = round(len(ball_strs) / len(cf_strs), 3) if cf_strs else None
        entry = {
            "q": 4,
            "n": n,
            "t": 1,
            "filters": {"max_run": h, "gc_min": gc_min, "gc_max": gc_max},
            "pool_mode": pool_mode,
            "candidate_pool_size": len(pool),
            "windowed_ball": {
                "mode": "windowed",
                "status": "HEURISTIC",
                "restarts": b_rest,
                "local_search_1for2": do_ls,
                "size": len(ball_strs),
                "elapsed_sec": t_b,
                "valid": ball_val["valid"],
                "validation": ball_val,
                "code": ball_strs,
            },
            "clarke_ferreira_dL5": {
                "mode": "cf-4t1",
                "status": "HEURISTIC",
                "restarts": cf_rest,
                "size": len(cf_strs),
                "elapsed_sec": t_c,
                "valid": cf_val["valid"] and cf_all_dl5,
                "verified_all_pairs_dL_ge_5": cf_all_dl5,
                "validation": cf_val,
                "code": cf_strs,
            },
            "ball_to_cf_size_ratio": ratio,
            "elapsed_sec": round(time.perf_counter() - t0, 3),
        }
        benchmarks.append(entry)
        print(
            f"[n={n:2d}, h<={h}, GC 0.4-0.6 | pool={len(pool):5d} ({pool_mode})] "
            f"ball={len(ball_strs):4d} (valid={ball_val['valid']}, {t_b}s) vs "
            f"CF(dL>=5)={len(cf_strs):4d} (valid={cf_val['valid'] and cf_all_dl5}, {t_c}s) | "
            f"ratio={ratio}x"
        )

    payload = {
        "description": "Independently verified windowed-safe DNA barcode whitelists at n=6,8,10,12 (t=1): exact ball-disjoint vs Clarke-Ferreira (d_L >= 5).",
        "benchmarks": benchmarks,
        "total_elapsed_sec": round(time.perf_counter() - t_total, 3),
    }
    out_path = os.path.join("results", "whitelists_n6_n12.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
    print(f"Saved {out_path} in {payload['total_elapsed_sec']}s.")


if __name__ == "__main__":
    main()
