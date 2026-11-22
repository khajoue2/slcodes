"""Sanity check (2026-11-21): lower-bound alpha(ball) at q=4, n=5, t=1 by randomized greedy.
Compares against the '6, certified' entry in the three-tier table of the Aug draft."""
import itertools, random, json
from slcode import sl_ball, maxrun, Q

def run(n=5, tries=300, seed=0):
    words = list(itertools.product(range(Q), repeat=n))
    balls = {w: frozenset(sl_ball(w, n)) for w in words}
    rng = random.Random(seed); best = []
    for _ in range(tries):
        order = words[:]; rng.shuffle(order)
        C, used = [], set()
        for w in order:
            if used.isdisjoint(balls[w]):
                C.append(w); used |= balls[w]
        if len(C) > len(best): best = C
    # independent re-verification of pairwise disjointness
    ok = all(balls[a].isdisjoint(balls[b]) for a, b in itertools.combinations(best, 2))
    return best, ok, sorted({len(b) for b in balls.values()})

if __name__ == "__main__":
    best, ok, sizes = run()
    s = ["".join("ACGT"[i] for i in w) for w in best]
    out = {"n": 5, "q": 4, "t": 1, "greedy_ball_code_size": len(best), "pairwise_disjoint": ok,
           "max_homopolymer_run": max(maxrun(w) for w in best), "code": s,
           "ball_size_min_max": [sizes[0], sizes[-1]]}
    json.dump(out, open("result_check_n5_ball_code.json", "w"), indent=1)
    print(out)
