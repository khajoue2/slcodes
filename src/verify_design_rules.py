"""Exhaustive small-n checks of two design rules derived from slcodes Theorems 10 and 11/15 (t = 1, DNA).

Pure Python 3.12 stdlib. Writes results/design_candidates_2026-12-01/design_rule_checks.json.

C1  "read one extra base": if d_SL(u0, v0) >= 3 for payloads of length m, then for ANY following bases a, b
    the windows of length m+1 never collide: B_1(u0.a) and B_1(v0.b) are disjoint. Also checks the simple decoder
    "whitelist barcode within sequence-Levenshtein distance 1 of the (m+1)-base window" is unique and correct.
C2  "guard": which constant suffixes g (1, 2 or 3 bases) make EVERY payload pair with d_L >= 3 window-safe,
    i.e. B_1(x.g) and B_1(y.g) disjoint.
"""
import itertools
import json
import os
import random
import sys
import time

_SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)
from whitelist_audit.engine import window_ball_ints_t1, dna_to_int, int_to_dna, dp_distances  # noqa: E402

B = "ACGT"


def seqlev(a, b):
    return dp_distances(a, b, 1)[1]


def lev(a, b):
    return dp_distances(a, b, 1)[0]


def words(m):
    return ["".join(p) for p in itertools.product(B, repeat=m)]


def colliding_pairs(ball_sets):
    """ball_sets: list of sets of ints. Returns set of (i, j), i < j, whose sets intersect."""
    inv = {}
    for i, s in enumerate(ball_sets):
        for p in s:
            inv.setdefault(p, []).append(i)
    pairs = set()
    for lst in inv.values():
        if len(lst) > 1:
            for a in range(len(lst)):
                for b in range(a + 1, len(lst)):
                    pairs.add((lst[a], lst[b]))
    return pairs


def check_c1(m):
    W = words(m)
    n = m + 1
    union_balls = []
    for w in W:
        s = set()
        for a in B:
            s |= window_ball_ints_t1(dna_to_int(w + a), n)
        union_balls.append(s)
    coll = colliding_pairs(union_balls)
    bad = 0
    example = None
    for (i, j) in coll:
        if seqlev(W[i], W[j]) >= 3:
            bad += 1
            example = (W[i], W[j])
    # converse: how many pairs with d_SL <= 2 do NOT collide (rule is then conservative for those)
    sl_le2 = 0
    sl_le2_not_colliding = 0
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            if seqlev(W[i], W[j]) <= 2:
                sl_le2 += 1
                if (i, j) not in coll:
                    sl_le2_not_colliding += 1
    return {
        "m": m,
        "window": n,
        "pairs_total": len(W) * (len(W) - 1) // 2,
        "pairs_colliding_with_extra_base": len(coll),
        "colliding_pairs_with_dSL_ge_3 (must be 0)": bad,
        "counterexample": example,
        "pairs_dSL_le_2": sl_le2,
        "pairs_dSL_le_2_but_not_colliding": sl_le2_not_colliding,
    }


def check_c1_decoder(m, seed=1):
    rng = random.Random(seed)
    W = words(m)
    rng.shuffle(W)
    code = []
    for w in W:
        if all(seqlev(w, c) >= 3 for c in code):
            code.append(w)
    n = m + 1
    tested = 0
    wrong = 0
    ambiguous = 0
    for c in code:
        for a in B:
            for p_int in window_ball_ints_t1(dna_to_int(c + a), n):
                p = int_to_dna(p_int, n)
                hits = [x for x in code if seqlev(x, p) <= 1]
                tested += 1
                if c not in hits:
                    wrong += 1
                if len(hits) != 1:
                    ambiguous += 1
    return {"m": m, "code_size": len(code), "windows_tested": tested, "true_barcode_missed": wrong, "not_unique": ambiguous}


def lev_le2_pairs(W):
    """Pairs with d_L <= 2, via intersection of classical 1-edit balls."""
    def e1(w):
        out = {w}
        L = len(w)
        for i in range(L):
            out.add(w[:i] + w[i + 1:])
            for a in B:
                if a != w[i]:
                    out.add(w[:i] + a + w[i + 1:])
        for i in range(L + 1):
            for a in B:
                out.add(w[:i] + a + w[i:])
        return out
    inv = {}
    for i, w in enumerate(W):
        for x in e1(w):
            inv.setdefault(x, []).append(i)
    pairs = set()
    for lst in inv.values():
        if len(lst) > 1:
            for a in range(len(lst)):
                for b in range(a + 1, len(lst)):
                    pairs.add((lst[a], lst[b]))
    return pairs


def check_c2(m, guards):
    W = words(m)
    close = lev_le2_pairs(W)
    # spot-check the ball-intersection characterisation of d_L <= 2 against the DP
    rng = random.Random(7)
    for _ in range(3000):
        i, j = sorted(rng.sample(range(len(W)), 2))
        assert ((i, j) in close) == (lev(W[i], W[j]) <= 2)
    valid = []
    fails = {}
    for g in guards:
        n = m + len(g)
        balls = [window_ball_ints_t1(dna_to_int(w + g), n) for w in W]
        inv = {}
        for i, s in enumerate(balls):
            for p in s:
                inv.setdefault(p, []).append(i)
        witness = None
        for p, lst in inv.items():
            if len(lst) > 1:
                for a in range(len(lst)):
                    for b in range(a + 1, len(lst)):
                        if (lst[a], lst[b]) not in close:
                            witness = (W[lst[a]], W[lst[b]], int_to_dna(p, n))
                            break
                    if witness:
                        break
            if witness:
                break
        if witness is None:
            valid.append(g)
        else:
            fails[g] = witness
    return valid, fails


def main():
    t0 = time.time()
    out = {}
    out["C1_pairs"] = [check_c1(m) for m in (3, 4, 5)]
    for r in out["C1_pairs"]:
        print("C1", r)
    out["C1_decoder"] = [check_c1_decoder(m) for m in (5, 6)]
    for r in out["C1_decoder"]:
        print("C1 decoder", r)

    out["C2"] = {}
    for k in (1, 2, 3):
        guards = ["".join(p) for p in itertools.product(B, repeat=k)]
        surviving = guards
        per_m = {}
        last_fails = {}
        for m in (3, 4, 5, 6):
            if not surviving:
                break
            surviving, fails = check_c2(m, surviving)
            last_fails.update(fails)
            per_m[m] = list(surviving)
            print(f"C2 guard length {k}, payload m={m}: {len(surviving)} valid: {surviving}")
        out["C2"][k] = {"valid_through_m6": surviving, "per_m": per_m,
                        "example_failures": {g: last_fails[g] for g in list(last_fails)[:6]}}
    out["elapsed_sec"] = round(time.time() - t0, 1)
    out_dir = os.path.join(os.path.dirname(_SRC_DIR), "results", "design_candidates_2026-12-01")
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "design_rule_checks.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("elapsed", out["elapsed_sec"])


if __name__ == "__main__":
    main()
