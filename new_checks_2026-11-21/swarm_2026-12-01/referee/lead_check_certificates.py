"""Independent re-check (team lead) of the swarm's clique-cover upper-bound certificates and codebooks.

Pure Python 3.12 stdlib. Imports none of the solver agents' code. The read ball B_1 and d_SL are written
here from the channel definition, then cross-checked against the repository's own implementations.

Checked files (read-only):
  ball_n6/cert_ub_unc.json, ball_n6/cert_ub_h2.json, ball_n6/code_lb_unc.json, ball_n6/code_lb_h2.json
  binary_n10/cert_ball_clique_lp.json, binary_n10/cert_sl_clique_lp.json, binary_n10/seed_ball26.json, seed_sl26.json

A weighted clique cover (weights y_K >= 0 on cliques K of the conflict graph) proves
  alpha <= sum_K y_K / min_v sum_{K contains v} y_K,
because every independent set meets each clique in at most one vertex.
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SWARM = os.path.dirname(HERE)
ROOT = os.path.dirname(os.path.dirname(SWARM))


def ball1(w, alphabet):
    """B_1(w): every length-n window of x.z with x within one edit of w and z arbitrary."""
    n = len(w)
    out = {w}
    for i in range(n):
        for a in alphabet:
            if a != w[i]:
                out.add(w[:i] + a + w[i + 1:])            # substitution
        short = w[:i] + w[i + 1:]                          # deletion -> one unknown base is pulled in
        for a in alphabet:
            out.add(short + a)
    for i in range(n + 1):
        for a in alphabet:
            out.add((w[:i] + a + w[i:])[:n])               # insertion -> last base is cut off
    return frozenset(out)


def d_sl(a, b):
    """Sequence-Levenshtein distance: minimum plain edit distance between one string and any prefix of the other."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    best = prev[lb]
    for i in range(1, la + 1):
        cur = [i] + [0] * lb
        for j in range(1, lb + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (a[i - 1] != b[j - 1]))
        best = min(best, cur[lb])
        prev = cur
    return min(best, min(prev))


def max_run(w):
    m = c = 1
    for i in range(1, len(w)):
        c = c + 1 if w[i] == w[i - 1] else 1
        m = max(m, c)
    return m


def cross_check_definitions():
    """My ball and d_SL must equal the repository's reference implementations."""
    sys.path.insert(0, os.path.join(ROOT, "src"))
    sys.path.insert(0, os.path.join(ROOT, "new_checks_2026-11-21"))
    from whitelist_audit.engine import window_ball_ints_t1, dna_to_int, int_to_dna
    import slcodes_lib
    import slcode
    bad = 0
    words6 = ["".join(p) for p in itertools.product("ACGT", repeat=6)]
    for w in words6:
        mine = ball1(w, "ACGT")
        eng = {int_to_dna(x, 6) for x in window_ball_ints_t1(dna_to_int(w), 6)}
        ref = {"".join("ACGT"[c] for c in p) for p in slcode.sl_ball(tuple("ACGT".index(c) for c in w), 6)}
        bad += (mine != eng) + (mine != ref)
    words10 = ["".join(p) for p in itertools.product("01", repeat=10)]
    for w in words10:
        mine = ball1(w, "01")
        lib = {"".join(str(c) for c in p) for p in slcodes_lib.window_ball(tuple(int(c) for c in w), 1, 2)}
        bad += mine != lib
    import random
    rng = random.Random(3)
    sl_bad = 0
    for _ in range(20000):
        a, b = rng.choice(words10), rng.choice(words10)
        ta, tb = tuple(int(c) for c in a), tuple(int(c) for c in b)
        sl_bad += d_sl(a, b) != slcodes_lib.seqlev(ta, tb)
        sl_bad += d_sl(a, b) != slcode.seqlev(ta, tb)
    return {"ball_mismatches_q4_n6_all_words_vs_engine_and_slcode": bad, "dsl_mismatches_20000_binary_pairs": sl_bad}


def check_dna_n6(cert_file, code_file, max_h):
    alphabet = "ACGT"
    cert = json.load(open(os.path.join(SWARM, "ball_n6", cert_file)))
    words = ["".join(p) for p in itertools.product(alphabet, repeat=6)]
    allowed = [w for w in words if max_h is None or max_run(w) <= max_h]
    balls = {w: ball1(w, alphabet) for w in words}

    def adjacent(u, v):
        return not balls[u].isdisjoint(balls[v])

    perms = ["".join(p) for p in itertools.permutations(alphabet)]
    cover = dict.fromkeys(words, 0)
    total = 0
    pair_checks = 0
    not_clique = 0
    for cl in cert["cliques"]:
        y = int(cl["Y"])
        assert y >= 0
        total += 24 * y
        base = cl["words"]
        assert len(set(base)) == len(base)
        for p in perms:
            tr = str.maketrans(alphabet, p)
            img = [w.translate(tr) for w in base]
            for a in range(len(img)):
                for b in range(a + 1, len(img)):
                    pair_checks += 1
                    if not adjacent(img[a], img[b]):
                        not_clique += 1
            for w in set(img):
                cover[w] += y
    min_cover = min(cover[w] for w in allowed)
    bound = Fraction(total, min_cover)
    code = json.load(open(os.path.join(SWARM, "ball_n6", code_file)))["codebook"]
    collisions = sum(1 for a in range(len(code)) for b in range(a + 1, len(code)) if adjacent(code[a], code[b]))
    return {
        "case": "DNA n=6 t=1 fixed-window, " + ("unconstrained" if max_h is None else f"max run <= {max_h}"),
        "allowed_words": len(allowed),
        "cliques_listed": len(cert["cliques"]),
        "clique_image_pairs_checked": pair_checks,
        "pairs_not_adjacent (must be 0)": not_clique,
        "bound_exact": f"{bound.numerator}/{bound.denominator}",
        "bound_float": float(bound),
        "upper_bound": bound.numerator // bound.denominator,
        "claimed_upper_bound": cert["upper_bound"],
        "codebook_size": len(code),
        "codebook_distinct": len(set(code)) == len(code),
        "codebook_all_allowed": all(w in set(allowed) for w in code),
        "codebook_colliding_pairs (must be 0)": collisions,
    }


def check_binary_n10(graph, cert_file, code_file):
    alphabet = "01"
    cert = json.load(open(os.path.join(SWARM, "binary_n10", cert_file)))
    words = ["".join(p) for p in itertools.product(alphabet, repeat=10)]
    balls = {w: ball1(w, alphabet) for w in words}
    if graph == "ball":
        def adjacent(u, v):
            return not balls[u].isdisjoint(balls[v])
    else:
        def adjacent(u, v):
            return d_sl(u, v) <= 2
    cover = dict.fromkeys(words, Fraction(0))
    total = Fraction(0)
    pair_checks = 0
    not_clique = 0
    seen = {}
    for cl in cert["certificate"]["cliques"]:
        y = Fraction(cl["weight"])
        assert y >= 0
        total += y
        ws = cl["words"]
        assert len(set(ws)) == len(ws)
        for a in range(len(ws)):
            for b in range(a + 1, len(ws)):
                key = (ws[a], ws[b]) if ws[a] < ws[b] else (ws[b], ws[a])
                r = seen.get(key)
                if r is None:
                    r = adjacent(*key)
                    seen[key] = r
                    pair_checks += 1
                if not r:
                    not_clique += 1
        for w in ws:
            cover[w] += y
    min_cover = min(cover.values())
    bound = total / min_cover
    code = json.load(open(os.path.join(SWARM, "binary_n10", code_file)))["codebook"]
    collisions = sum(1 for a in range(len(code)) for b in range(a + 1, len(code)) if adjacent(code[a], code[b]))
    ball_coll = sum(1 for a in range(len(code)) for b in range(a + 1, len(code))
                    if not balls[code[a]].isdisjoint(balls[code[b]]))
    return {
        "case": f"binary n=10 t=1, graph={graph}",
        "cliques_listed": len(cert["certificate"]["cliques"]),
        "distinct_pairs_checked": pair_checks,
        "pairs_not_adjacent (must be 0)": not_clique,
        "bound_float": float(bound),
        "upper_bound": bound.numerator // bound.denominator,
        "claimed_upper_bound": cert["upper_bound"],
        "codebook_size": len(code),
        "codebook_distinct": len(set(code)) == len(code),
        "codebook_conflicting_pairs_under_own_criterion (must be 0)": collisions,
        "codebook_fixed_window_collisions": ball_coll,
    }


def main():
    t0 = time.time()
    out = {"definitions": cross_check_definitions()}
    print(out["definitions"])
    out["results"] = [
        check_dna_n6("cert_ub_unc.json", "code_lb_unc.json", None),
        check_dna_n6("cert_ub_h2.json", "code_lb_h2.json", 2),
        check_binary_n10("ball", "cert_ball_clique_lp.json", "seed_ball26.json"),
        check_binary_n10("sl", "cert_sl_clique_lp.json", "seed_sl26.json"),
    ]
    ok = out["definitions"]["ball_mismatches_q4_n6_all_words_vs_engine_and_slcode"] == 0 \
        and out["definitions"]["dsl_mismatches_20000_binary_pairs"] == 0
    for r in out["results"]:
        print(r)
        ok &= r["pairs_not_adjacent (must be 0)"] == 0 and r["upper_bound"] == r["claimed_upper_bound"] \
            and r["codebook_distinct"]
        ok &= r.get("codebook_colliding_pairs (must be 0)", 0) == 0
        ok &= r.get("codebook_conflicting_pairs_under_own_criterion (must be 0)", 0) == 0
        ok &= r.get("codebook_all_allowed", True)
    out["ALL_OK"] = bool(ok)
    out["elapsed_sec"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "lead_check_certificates_output.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("ALL_OK =", out["ALL_OK"], " elapsed", out["elapsed_sec"])
    if not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
