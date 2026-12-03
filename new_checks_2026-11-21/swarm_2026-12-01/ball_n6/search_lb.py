"""Iterated local search for large ball-disjoint codes (independent sets of the conflict graph),
optionally restricted to codes invariant under a subgroup H of the alphabet permutations S_4
(search runs on the quotient graph of H-orbits; every generator is verified as an automorphism).

Output is BEST-FOUND only; verify with verify_codebook.py (independent brute force).
"""
import argparse
import json
import random
import time

import common

GROUPS = {
    "none": [],
    "z2": [(1, 0, 3, 2)],
    "z2b": [(2, 3, 0, 1)],          # the involution inside the cyclic group "z4"
    "t2": [(1, 0, 2, 3)],
    "z4": [(1, 2, 3, 0)],
    "v4": [(1, 0, 3, 2), (2, 3, 0, 1)],
    "z3": [(1, 2, 0, 3)],
    "s3": [(1, 2, 0, 3), (1, 0, 2, 3)],
    "d4": [(1, 2, 3, 0), (2, 1, 0, 3)],
    "a4": [(1, 2, 0, 3), (1, 0, 3, 2)],
}


def quotient(words, adj, gens):
    """Return (orbit vertex lists, weights, quotient adjacency) keeping only internally conflict-free orbits."""
    if not gens:
        return [[v] for v in range(len(words))], [1] * len(words), list(adj)
    for g in gens:
        if not common.is_automorphism(adj, common.vertex_perm(words, g)):
            raise RuntimeError("generator %r is not an automorphism" % (g,))
    H = common.group_closure(gens)
    oid, orbs = common.orbits_of(words, H)
    omask = [sum(1 << v for v in o) for o in orbs]
    nb = []
    for o in orbs:
        m = 0
        for v in o:
            m |= adj[v]
        nb.append(m)
    good = [i for i in range(len(orbs)) if not (nb[i] & omask[i])]
    new_id = {o: k for k, o in enumerate(good)}
    qadj = []
    for i in good:
        m = 0
        for u in common.bits(nb[i]):
            k = new_id.get(oid[u])
            if k is not None:
                m |= 1 << k
        qadj.append(m)
    return [orbs[i] for i in good], [len(orbs[i]) for i in good], qadj


def ils(adj, wts, time_limit, seed, log=None, init=None):
    """ARW-style ILS for maximum (weighted by orbit size) independent set on bitset adjacency."""
    rng = random.Random(seed)
    M = len(adj)
    ALL = (1 << M) - 1
    uniform = len(set(wts)) == 1
    t0 = time.perf_counter()

    def fill(S, smask, cov):
        free = ALL & ~cov & ~smask
        while free:
            r = rng.randrange(M)
            hi = free >> r
            l = (hi & -hi) << r if hi else (free & -free)
            v = l.bit_length() - 1
            S.append(v)
            smask |= l
            cov |= adj[v]
            free &= ~(adj[v] | l)
        return smask, cov

    def local(S):
        """Repeated (1,2)-swaps + fill until none applies. Mutates S."""
        while True:
            cov1 = cov2 = smask = 0
            for s in S:
                a = adj[s]
                cov2 |= cov1 & a
                cov1 |= a
                smask |= 1 << s
            free = ALL & ~cov1 & ~smask
            if free:
                fill(S, smask, cov1)
                continue
            one = cov1 & ~cov2
            done = True
            order = list(range(len(S)))
            rng.shuffle(order)
            for k in order:
                s = S[k]
                L = one & adj[s]
                if L & (L - 1) == 0:
                    continue
                m = L
                hit = None
                while m:
                    l = m & -m
                    u = l.bit_length() - 1
                    m ^= l
                    R = L & ~adj[u] & ~l
                    if R:
                        if uniform or wts[u] + wts[(R & -R).bit_length() - 1] > wts[s]:
                            hit = (u, (R & -R).bit_length() - 1)
                            break
                if hit:
                    S[k] = hit[0]
                    S.append(hit[1])
                    done = False
                    break
            if done:
                return

    def weight(S):
        return len(S) * wts[0] if uniform else sum(wts[v] for v in S)

    S = list(init) if init else []
    if S:
        sm = cv = 0
        for q in S:
            assert not (cv >> q) & 1 and not (sm & adj[q]), "init is not independent"
            sm |= 1 << q
            cv |= adj[q]
        fill(S, sm, cv)
    else:
        fill(S, 0, 0)
    local(S)
    init_sol = list(S)
    best = list(S)
    bw = weight(S)
    cur = list(S)
    cw = bw
    it = 0
    since = 0
    while time.perf_counter() - t0 < time_limit:
        it += 1
        since += 1
        T = list(cur)
        k = 1 if rng.random() < 0.7 else rng.randint(2, 4)
        for _ in range(k):
            v = rng.randrange(M)
            a = adj[v] | (1 << v)
            T = [s for s in T if not (a >> s) & 1]
            T.append(v)
        local(T)
        tw = weight(T)
        if tw >= cw or (since > 2000 and rng.random() < 0.02 and tw >= cw - 2 * max(wts)):
            cur, cw = T, tw
        if tw > bw:
            best, bw = list(T), tw
            since = 0
            if log:
                log(bw, it, time.perf_counter() - t0)
        if since > 40000:
            if init:
                cur = list(init_sol)       # warm-started runs return to the seed instead of restarting from scratch
            else:
                cur = []
                fill(cur, 0, 0)
                local(cur)
            cw = weight(cur)
            since = 0
    return best, bw, it


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--group", default="none", choices=sorted(GROUPS))
    ap.add_argument("--time", type=float, default=60.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--init", default=None, help="codebook JSON to warm-start from (must be invariant under --group)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    words = common.build_words(2 if a.case == "h2" else None)
    adj, _, _ = common.build_conflict_graph(words)
    orbs, wts, qadj = quotient(words, adj, GROUPS[a.group])
    print("case=%s group=%s quotient_vertices=%d" % (a.case, a.group, len(orbs)), flush=True)

    def log(bw, it, el):
        print("  best=%d iter=%d t=%.1fs" % (bw, it, el), flush=True)

    init = None
    if a.init:
        cw = {common.s2w(x) for x in json.load(open(a.init))["codebook"]}
        init = [k for k, o in enumerate(orbs) if all(words[v] in cw for v in o)]
        assert sum(wts[k] for k in init) == len(cw), "init code is not a union of valid orbits"
        print("warm start from %s (%d words, %d quotient vertices)" % (a.init, len(cw), len(init)), flush=True)
    best, bw, it = ils(qadj, wts, a.time, a.seed, log, init)
    code = sorted(v for o in best for v in orbs[o])
    assert len(code) == bw
    for i, u in enumerate(code):
        for v in code[i + 1:]:
            assert not (adj[u] >> v) & 1
    res = {
        "problem": {"q": 4, "n": 6, "t": 1, "max_h": 2 if a.case == "h2" else None, "mode": "windowed ball-disjoint (sl_ball)"},
        "method": {"name": "ARW-style ILS on quotient conflict graph", "group": a.group,
                   "group_generators": GROUPS[a.group], "seed": a.seed, "time_limit": a.time, "iterations": it,
                   "warm_start": a.init},
        "status": "BEST-FOUND",
        "lower_bound": bw,
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "codebook": [common.w2s(words[v]) for v in code],
    }
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    print("DONE case=%s group=%s lower_bound=%d iters=%d elapsed=%.1fs -> %s" % (a.case, a.group, bw, it, time.perf_counter() - t0, a.out), flush=True)


if __name__ == "__main__":
    main()
