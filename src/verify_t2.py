"""Exhaustive and targeted verification of windowed & full-read channel theorems at t = 2.

Verifies:
1. Necessity (Theorem A): B_2(u) ∩ B_2(v) = ∅  =>  d_SL(u, v) >= 2t + 1 = 5.
2. Sufficiency & Tightness (Theorem B): d_L(u, v) >= 4t + 1 = 9 => B_2(u) ∩ B_2(v) = ∅,
   with explicit tightness witnesses at d_L = 4t = 8 (and falsification of 2t+3 = 7).
3. SL Insufficiency at t = 2: pairs with d_SL >= 5 yet B_2(u) ∩ B_2(v) != ∅.
4. Decoder Ordering: window-disjoint => full-read-safe (strict implication).
5. Full-read SL Soundness check at t = 2: whether d_SL >= 5 => prefix-incompatible E_2(u), E_2(v).

Runs exhaustively over q = 2, n = 4..8, exhaustively (modulo exact S_4 isomorphism)
over q = 4, n = 4..5, and runs targeted + witness checks over q = 4, n = 6..10.
Saves checkpoint to results/verify_t2.json.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
import time
from typing import Dict, List, Optional, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from slcodes_lib import (
    Word,
    canonicalize_sq,
    edit_ball,
    find_prefix_collision,
    lev,
    pair_fullread_collision,
    pair_window_collision,
    seqlev,
    sq_orbits,
    window_ball,
    word_to_int,
    word_to_str,
)


def _bin_str_index(s: Word) -> int:
    """Unique positive integer index for a binary string: (1 << len(s)) | bits(s)."""
    x = 1
    for b in s:
        x = (x << 1) | b
    return x


def verify_binary_exhaustive(n: int, t: int = 2) -> Dict[str, object]:
    """Exhaustively verify all unordered pairs in {0, 1}^n for radius t."""
    t0 = time.perf_counter()
    q = 2
    words = list(itertools.product((0, 1), repeat=n))
    N = len(words)

    eballs: List[frozenset] = []
    win_masks: List[int] = []
    eb_masks: List[int] = []
    pref_masks: List[int] = []

    for w in words:
        eb = edit_ball(w, t, q)
        eballs.append(eb)
        wb = window_ball(w, t, q)
        wm = 0
        for p in wb:
            wm |= 1 << word_to_int(p, 2)
        win_masks.append(wm)

        em = 0
        pm = 0
        for s in eb:
            idx = _bin_str_index(s)
            em |= 1 << idx
            # Add all prefixes of s (including empty string at index 1)
            cur = idx
            while cur >= 1:
                pm |= 1 << cur
                cur >>= 1
        eb_masks.append(em)
        pref_masks.append(pm)

    total_pairs = 0
    win_disjoint_pairs = 0
    fr_safe_pairs = 0
    sl_ge_thresh_pairs = 0
    dl_ge_4t1_pairs = 0
    dl_eq_4t_pairs = 0
    dl_eq_4t_win_coll = 0
    dl_eq_2t3_pairs = 0
    dl_eq_2t3_win_coll = 0

    necessity_violations = 0
    sufficiency_4t1_violations = 0
    decoder_ordering_violations = 0
    sl_window_collisions = 0
    sl_fullread_collisions = 0
    fr_safe_but_win_colliding = 0

    sl_win_witness: Optional[Dict[str, object]] = None
    sl_fr_witness: Optional[Dict[str, object]] = None
    dl_4t_witness: Optional[Dict[str, object]] = None
    dl_2t3_witness: Optional[Dict[str, object]] = None
    necessity_witness: Optional[Dict[str, object]] = None

    sl_thresh = 2 * t + 1
    cf_thresh = 4 * t + 1
    wrong_thresh = 2 * t + 3

    for i in range(N):
        u = words[i]
        wmu = win_masks[i]
        emu = eb_masks[i]
        pmu = pref_masks[i]
        for j in range(i + 1, N):
            v = words[j]
            total_pairs += 1
            dl = lev(u, v)
            dsl = seqlev(u, v)
            inter_mask = wmu & win_masks[j]
            win_disjoint = inter_mask == 0
            fr_safe = ((emu & pref_masks[j]) | (eb_masks[j] & pmu)) == 0

            if win_disjoint:
                win_disjoint_pairs += 1
                if dsl < sl_thresh:
                    necessity_violations += 1
                    if necessity_witness is None:
                        necessity_witness = {"u": word_to_str(u, 2), "v": word_to_str(v, 2), "d_L": dl, "d_SL": dsl}
                if not fr_safe:
                    decoder_ordering_violations += 1
            else:
                if fr_safe:
                    fr_safe_but_win_colliding += 1

            if fr_safe:
                fr_safe_pairs += 1

            if dl >= cf_thresh:
                dl_ge_4t1_pairs += 1
                if not win_disjoint:
                    sufficiency_4t1_violations += 1

            if dl == 4 * t:
                dl_eq_4t_pairs += 1
                if not win_disjoint:
                    dl_eq_4t_win_coll += 1
                    if dl_4t_witness is None:
                        p_int = (inter_mask & -inter_mask).bit_length() - 1
                        p_str = format(p_int, f"0{n}b")
                        dl_4t_witness = {
                            "u": word_to_str(u, 2),
                            "v": word_to_str(v, 2),
                            "d_L": dl,
                            "d_SL": dsl,
                            "colliding_window": p_str,
                        }

            if dl == wrong_thresh:
                dl_eq_2t3_pairs += 1
                if not win_disjoint:
                    dl_eq_2t3_win_coll += 1
                    if dl_2t3_witness is None:
                        p_int = (inter_mask & -inter_mask).bit_length() - 1
                        p_str = format(p_int, f"0{n}b")
                        dl_2t3_witness = {
                            "u": word_to_str(u, 2),
                            "v": word_to_str(v, 2),
                            "d_L": dl,
                            "d_SL": dsl,
                            "colliding_window": p_str,
                        }

            if dsl >= sl_thresh:
                sl_ge_thresh_pairs += 1
                if not win_disjoint:
                    sl_window_collisions += 1
                    if sl_win_witness is None:
                        p_int = (inter_mask & -inter_mask).bit_length() - 1
                        p_str = format(p_int, f"0{n}b")
                        sl_win_witness = {
                            "u": word_to_str(u, 2),
                            "v": word_to_str(v, 2),
                            "d_L": dl,
                            "d_SL": dsl,
                            "colliding_window": p_str,
                        }
                if not fr_safe:
                    sl_fullread_collisions += 1
                    if sl_fr_witness is None:
                        wit = find_prefix_collision(eballs[i], eballs[j])
                        sl_fr_witness = {
                            "u": word_to_str(u, 2),
                            "v": word_to_str(v, 2),
                            "d_L": dl,
                            "d_SL": dsl,
                            "prefix_compatible_pair": [word_to_str(wit[0], 2), word_to_str(wit[1], 2)] if wit else None,
                        }

    elapsed = round(time.perf_counter() - t0, 3)
    return {
        "q": 2,
        "n": n,
        "t": t,
        "scope": "exhaustive_all_unordered_pairs",
        "total_words": N,
        "total_pairs": total_pairs,
        "window_disjoint_pairs": win_disjoint_pairs,
        "fullread_safe_pairs": fr_safe_pairs,
        "pairs_d_SL_ge_2t1": sl_ge_thresh_pairs,
        "pairs_d_L_ge_4t1": dl_ge_4t1_pairs,
        "necessity_violations": necessity_violations,
        "sufficiency_4t1_violations": sufficiency_4t1_violations,
        "decoder_ordering_violations": decoder_ordering_violations,
        "fullread_safe_but_window_colliding": fr_safe_but_win_colliding,
        "sl_window_collisions": sl_window_collisions,
        "sl_fullread_collisions": sl_fullread_collisions,
        "pairs_d_L_eq_4t": dl_eq_4t_pairs,
        "d_L_eq_4t_window_collisions": dl_eq_4t_win_coll,
        "pairs_d_L_eq_2t3": dl_eq_2t3_pairs,
        "d_L_eq_2t3_window_collisions": dl_eq_2t3_win_coll,
        "witnesses": {
            "sl_window_collision": sl_win_witness,
            "sl_fullread_collision": sl_fr_witness,
            "d_L_eq_4t_tightness": dl_4t_witness,
            "d_L_eq_2t3_failure": dl_2t3_witness,
            "necessity_violation": necessity_witness,
        },
        "elapsed_sec": elapsed,
    }


def verify_quaternary_exhaustive_s4(n: int, t: int = 2) -> Dict[str, object]:
    """Exhaustively verify all unordered pairs in {0,1,2,3}^n at radius t using exact S_4 orbit reduction."""
    t0 = time.perf_counter()
    q = 4
    words = list(itertools.product(range(q), repeat=n))
    orbits = sq_orbits(words)
    reps = sorted(orbits.keys())

    # Precompute edit balls, prefix sets, and window-ball bitmasks for all 4^n words
    word_to_idx = {w: i for i, w in enumerate(words)}
    win_masks: List[int] = [0] * len(words)
    eb_sets: List[frozenset] = [frozenset()] * len(words)
    pref_sets: List[set] = [set()] * len(words)

    for idx, w in enumerate(words):
        eb = edit_ball(w, t, q)
        eb_sets[idx] = eb
        ps = set()
        for s in eb:
            for k in range(len(s) + 1):
                ps.add(s[:k])
        pref_sets[idx] = ps
        wm = 0
        for p in window_ball(w, t, q):
            wm |= 1 << word_to_int(p, 4)
        win_masks[idx] = wm

    sl_thresh = 2 * t + 1
    cf_thresh = 4 * t + 1

    # Accumulate exact unordered pair counts weighted by orbit size / 2
    # Each ordered pair (u, v) with u != v is visited orbit_size times when u = rep.
    # Dividing ordered counts by 2 gives exact unordered pair counts!
    ord_total = 0
    ord_win_disjoint = 0
    ord_fr_safe = 0
    ord_sl_ge = 0
    ord_necessity_viol = 0
    ord_suff_viol = 0
    ord_order_viol = 0
    ord_sl_win_coll = 0
    ord_sl_fr_coll = 0
    ord_fr_not_win = 0

    sl_win_witness: Optional[Dict[str, object]] = None
    sl_fr_witness: Optional[Dict[str, object]] = None

    for rep in reps:
        mult = len(orbits[rep])
        ri = word_to_idx[rep]
        wmu = win_masks[ri]
        ebu = eb_sets[ri]
        psu = pref_sets[ri]
        for j, v in enumerate(words):
            if j == ri:
                continue
            ord_total += mult
            inter_mask = wmu & win_masks[j]
            win_disjoint = inter_mask == 0
            # Fast check: window-disjoint implies fullread-safe, but we STILL check independently!
            fr_safe = ebu.isdisjoint(pref_sets[j]) and eb_sets[j].isdisjoint(psu)
            dl = lev(rep, v)
            dsl = seqlev(rep, v)

            if win_disjoint:
                ord_win_disjoint += mult
                if dsl < sl_thresh:
                    ord_necessity_viol += mult
                if not fr_safe:
                    ord_order_viol += mult
            else:
                if fr_safe:
                    ord_fr_not_win += mult

            if fr_safe:
                ord_fr_safe += mult

            if dl >= cf_thresh and not win_disjoint:
                ord_suff_viol += mult

            if dsl >= sl_thresh:
                ord_sl_ge += mult
                if not win_disjoint:
                    ord_sl_win_coll += mult
                    if sl_win_witness is None:
                        p_int = (inter_mask & -inter_mask).bit_length() - 1
                        p_word = tuple((p_int >> (2 * (n - 1 - k))) & 3 for k in range(n))
                        sl_win_witness = {
                            "u": word_to_str(rep, 4),
                            "v": word_to_str(v, 4),
                            "d_L": dl,
                            "d_SL": dsl,
                            "colliding_window": word_to_str(p_word, 4),
                        }
                if not fr_safe:
                    ord_sl_fr_coll += mult
                    if sl_fr_witness is None:
                        wit = find_prefix_collision(ebu, eb_sets[j])
                        sl_fr_witness = {
                            "u": word_to_str(rep, 4),
                            "v": word_to_str(v, 4),
                            "d_L": dl,
                            "d_SL": dsl,
                            "prefix_compatible_pair": [word_to_str(wit[0], 4), word_to_str(wit[1], 4)] if wit else None,
                        }

    assert ord_total % 2 == 0
    elapsed = round(time.perf_counter() - t0, 3)
    return {
        "q": 4,
        "n": n,
        "t": t,
        "scope": "exhaustive_all_unordered_pairs_via_exact_S4_orbits",
        "s4_orbits": len(reps),
        "total_words": len(words),
        "total_pairs": ord_total // 2,
        "window_disjoint_pairs": ord_win_disjoint // 2,
        "fullread_safe_pairs": ord_fr_safe // 2,
        "pairs_d_SL_ge_2t1": ord_sl_ge // 2,
        "necessity_violations": ord_necessity_viol // 2,
        "sufficiency_4t1_violations": ord_suff_viol // 2,
        "decoder_ordering_violations": ord_order_viol // 2,
        "fullread_safe_but_window_colliding": ord_fr_not_win // 2,
        "sl_window_collisions": ord_sl_win_coll // 2,
        "sl_fullread_collisions": ord_sl_fr_coll // 2,
        "witnesses": {
            "sl_window_collision": sl_win_witness,
            "sl_fullread_collision": sl_fr_witness,
        },
        "elapsed_sec": elapsed,
    }


def verify_quaternary_targeted_t2() -> Dict[str, object]:
    """Targeted witness & randomized checks for q = 4, t = 2 at n = 6..10."""
    t = 2
    q = 4
    tightness_witnesses = []
    # Universal Theorem B tightness family:
    # u = 0^(n-2t) 1^(2t), v = 0^(n-4t) 1^(2t) 0^(2t), p = 0^(n-4t) 1^t 0^(2t) 1^t
    for n in (8, 9, 10):
        u = (0,) * (n - 2 * t) + (1,) * (2 * t)
        v = (0,) * (n - 4 * t) + (1,) * (2 * t) + (0,) * (2 * t)
        p = (0,) * (n - 4 * t) + (1,) * t + (0,) * (2 * t) + (1,) * t
        dl = lev(u, v)
        dsl = seqlev(u, v)
        # Verify directly without fast path: p in B_2(u) and p in B_2(v)
        # Wait: at n=8..10, t=2, |B_2(w)| is ~5000..12000, very fast for 2 words!
        bu = window_ball(u, t, q)
        bv = window_ball(v, t, q)
        in_both = (p in bu) and (p in bv)
        assert dl == 4 * t, f"Expected d_L={4*t}, got {dl}"
        assert in_both, f"Expected p in B_2(u) & B_2(v) at n={n}"
        tightness_witnesses.append({
            "q": q,
            "n": n,
            "t": t,
            "u": word_to_str(u, 4),
            "v": word_to_str(v, 4),
            "d_L": dl,
            "d_SL": dsl,
            "colliding_window": word_to_str(p, 4),
            "verified_in_both_balls": in_both,
        })

    # Also verify d_L = 2t + 3 = 7 fails at n = 7, q = 4, t = 2:
    # Take u = 0^3 1^4 = AAACCCC, v = 1^3 0^4 = CCCAAAA -> d_L = 7? Let's check!
    # Wait: u = AAACCCC, v = CCCAAAA: delete 3 As -> CCCC, insert 3 As -> CCCAAAA? No, insert 4 As at end, delete 1 C -> 3+4 = 7?
    # Actually let's check both u = AAACCCC, v = CCCAAAA (from u insert CC at start -> CCAAACCCC[:7] = CCAAACC;
    # from v = CCCAAAA delete C at pos 0, delete A at pos 6 -> CCAAA, pad CC -> CCAAACC!).
    u7 = (0, 0, 0, 1, 1, 1, 1)
    v7 = (1, 1, 1, 0, 0, 0, 0)
    p7 = (1, 1, 0, 0, 0, 1, 1)
    dl7 = lev(u7, v7)
    dsl7 = seqlev(u7, v7)
    bu7 = window_ball(u7, 2, 4)
    bv7 = window_ball(v7, 2, 4)
    in_both_7 = (p7 in bu7) and (p7 in bv7)
    wrong_2t3_witness_q4_n7 = {
        "q": 4,
        "n": 7,
        "t": 2,
        "u": word_to_str(u7, 4),
        "v": word_to_str(v7, 4),
        "d_L": dl7,
        "d_SL": dsl7,
        "colliding_window": word_to_str(p7, 4),
        "verified_in_both_balls": in_both_7,
    }

    # Randomized pair checks at q = 4, t = 2, n = 6, 7, 8 (focusing on d_SL >= 5 and d_L >= 9)
    rng = random.Random(20261121)
    sampled_checks = []
    for n, num_samples in ((6, 120), (7, 80), (8, 50)):
        nec_v = suff_v = ord_v = sl_win_c = sl_fr_c = sl_ok_cnt = 0
        ex_sl_win = None
        ex_sl_fr = None
        for _ in range(num_samples):
            u = tuple(rng.randrange(4) for _ in range(n))
            v = tuple(rng.randrange(4) for _ in range(n))
            if u == v:
                continue
            dl = lev(u, v)
            dsl = seqlev(u, v)
            wit_win = pair_window_collision(u, v, t, q, fast_path=False)
            win_disjoint = wit_win is None
            wit_fr = pair_fullread_collision(u, v, t, q, fast_path=False)
            fr_safe = wit_fr is None
            if win_disjoint and dsl < 5:
                nec_v += 1
            if dl >= 9 and not win_disjoint:
                suff_v += 1
            if win_disjoint and not fr_safe:
                ord_v += 1
            if dsl >= 5:
                sl_ok_cnt += 1
                if not win_disjoint:
                    sl_win_c += 1
                    if ex_sl_win is None:
                        ex_sl_win = {
                            "u": word_to_str(u, 4),
                            "v": word_to_str(v, 4),
                            "d_L": dl,
                            "d_SL": dsl,
                            "colliding_window": word_to_str(wit_win, 4),
                        }
                if not fr_safe:
                    sl_fr_c += 1
                    if ex_sl_fr is None:
                        ex_sl_fr = {
                            "u": word_to_str(u, 4),
                            "v": word_to_str(v, 4),
                            "d_L": dl,
                            "d_SL": dsl,
                            "prefix_compatible_pair": [word_to_str(wit_fr[0], 4), word_to_str(wit_fr[1], 4)],
                        }
        sampled_checks.append({
            "q": 4,
            "n": n,
            "t": 2,
            "sampled_pairs": num_samples,
            "pairs_d_SL_ge_5": sl_ok_cnt,
            "necessity_violations": nec_v,
            "sufficiency_4t1_violations": suff_v,
            "decoder_ordering_violations": ord_v,
            "sl_window_collisions": sl_win_c,
            "sl_fullread_collisions": sl_fr_c,
            "sl_window_witness": ex_sl_win,
            "sl_fullread_witness": ex_sl_fr,
        })

    return {
        "tightness_4t_witnesses": tightness_witnesses,
        "wrong_2t3_witness_q4_n7": wrong_2t3_witness_q4_n7,
        "sampled_q4_checks": sampled_checks,
    }


def main() -> None:
    os.makedirs("results", exist_ok=True)
    t_start = time.perf_counter()

    binary_results = []
    for n in range(4, 9):
        res = verify_binary_exhaustive(n, t=2)
        binary_results.append(res)
        print(
            f"[q=2, t=2, n={n}] pairs={res['total_pairs']} | "
            f"nec_viol={res['necessity_violations']} suff4t1_viol={res['sufficiency_4t1_violations']} "
            f"ord_viol={res['decoder_ordering_violations']} | "
            f"SL>=5: {res['pairs_d_SL_ge_2t1']} (win_coll={res['sl_window_collisions']}, fr_coll={res['sl_fullread_collisions']}) | "
            f"dL=8_coll={res['d_L_eq_4t_window_collisions']}/{res['pairs_d_L_eq_4t']} "
            f"dL=7_coll={res['d_L_eq_2t3_window_collisions']}/{res['pairs_d_L_eq_2t3']} ({res['elapsed_sec']}s)"
        )

    q4_exhaustive = []
    for n in (4, 5):
        res = verify_quaternary_exhaustive_s4(n, t=2)
        q4_exhaustive.append(res)
        print(
            f"[q=4, t=2, n={n} S4-exhaustive] pairs={res['total_pairs']} | "
            f"nec_viol={res['necessity_violations']} suff4t1_viol={res['sufficiency_4t1_violations']} "
            f"ord_viol={res['decoder_ordering_violations']} | "
            f"SL>=5: {res['pairs_d_SL_ge_2t1']} (win_coll={res['sl_window_collisions']}, fr_coll={res['sl_fullread_collisions']}) "
            f"({res['elapsed_sec']}s)"
        )

    q4_targeted = verify_quaternary_targeted_t2()
    print("[q=4, t=2 targeted] tightness witnesses verified:",
          all(w["verified_in_both_balls"] and w["d_L"] == 8 for w in q4_targeted["tightness_4t_witnesses"]))
    print("[q=4, t=2 n=7 dL=7 witness]:", q4_targeted["wrong_2t3_witness_q4_n7"])

    payload = {
        "description": "Exhaustive (q=2 n=4..8; q=4 n=4..5) and targeted (q=4 n=6..10) verification at t = 2.",
        "t": 2,
        "binary_exhaustive": binary_results,
        "quaternary_exhaustive": q4_exhaustive,
        "quaternary_targeted": q4_targeted,
        "total_elapsed_sec": round(time.perf_counter() - t_start, 3),
    }
    out_path = os.path.join("results", "verify_t2.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
        f.write("\n")
    print(f"Saved {out_path} in {payload['total_elapsed_sec']}s.")


if __name__ == "__main__":
    main()
