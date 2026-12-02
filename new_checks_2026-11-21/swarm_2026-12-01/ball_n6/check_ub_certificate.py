"""Independent exact checker for an upper-bound certificate written by lp_cuts_ub.py.

Uses only the reference slcode.sl_ball / slcode.maxrun and integer arithmetic (no floats, no code shared with
the solver). Certificate: cliques C_i with positive integer weights Y_i. The checker
  1. rebuilds the conflict graph by brute-force pairwise ball intersection over all words,
  2. for each of the 24 letter permutations g, checks explicitly that g(C_i) is a set of valid words that
     pairwise conflict (so no symmetry argument is needed),
  3. computes cover(v) = sum of Y_i over all (i, g) with v in g(C_i), and
  4. reports floor(24 * sum_i Y_i / min_v cover(v)).
Soundness: an independent set I meets each clique at most once, so
  |I| * min cover <= sum_{v in I} cover(v) = sum_{(i,g)} Y_i |I ∩ g(C_i)| <= 24 * sum_i Y_i.
Exit code 0 iff the recomputed bound equals the claimed "upper_bound".
"""
import itertools
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import slcode  # noqa: E402


def main():
    t0 = time.perf_counter()
    path = sys.argv[1]
    d = json.load(open(path))
    n, max_h = d["problem"]["n"], d["problem"]["max_h"]
    assert (d["problem"]["q"], n, d["problem"]["t"]) == (4, 6, 1) and slcode.Q == 4
    words = [w for w in itertools.product(range(4), repeat=n) if max_h is None or slcode.maxrun(w) <= max_h]
    idx = {w: i for i, w in enumerate(words)}
    N = len(words)
    balls = [slcode.sl_ball(w, n) for w in words]
    adj = [0] * N
    edges = 0
    for i in range(N):
        Bi = balls[i]
        for j in range(i + 1, N):
            if not Bi.isdisjoint(balls[j]):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
                edges += 1
    perms = list(itertools.permutations(range(4)))
    cover = [0] * N
    total = 0
    checked = 0
    for item in d["cliques"]:
        Y = int(item["Y"])
        if Y <= 0:
            print("FAIL: non-positive weight")
            sys.exit(1)
        base = [tuple("ACGT".index(c) for c in s) for s in item["words"]]
        if len(set(base)) != len(base):
            print("FAIL: repeated word in clique")
            sys.exit(1)
        for p in perms:
            vs = []
            for w in base:
                g = tuple(p[a] for a in w)
                if g not in idx:
                    print("FAIL: image outside vertex set")
                    sys.exit(1)
                vs.append(idx[g])
            cm = 0
            for v in vs:
                cm |= 1 << v
            for v in vs:
                if (adj[v] | (1 << v)) & cm != cm:
                    print("FAIL: image is not a conflict clique")
                    sys.exit(1)
            for v in vs:
                cover[v] += Y
            total += Y
            checked += 1
    mc = min(cover)
    if mc <= 0:
        print("FAIL: uncovered vertex")
        sys.exit(1)
    ub = total // mc
    ok = (ub == d["upper_bound"])
    print("file=%s max_h=%s words=%d conflict_edges=%d cliques=%d clique_images_checked=%d" % (
        os.path.basename(path), max_h, N, edges, len(d["cliques"]), checked))
    print("total_weight=%d min_cover=%d exact_ratio=%d/%d ~ %.8f  floor=%d  claimed=%d  CERTIFICATE_VALID=%s  (%.1fs)" % (
        total, mc, total, mc, total / mc, ub, d["upper_bound"], ok, time.perf_counter() - t0))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
