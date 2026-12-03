"""Exhaustive (r, r+1)-swap search around a ball-disjoint code (pure stdlib).

For every r-subset T of the code S, let L(T) be the words outside S all of whose conflicts with S lie in T.
If G[L(T)] has an independent set of size r+1, then (S minus T) plus that set is a larger code. The search is
exhaustive for each r <= --max-r (exact small maximum-independent-set calls), so a negative answer shows that S
cannot be enlarged by exchanging at most max-r words. Output is BEST-FOUND; verify with verify_codebook.py.
"""
import argparse
import itertools
import json
import time

import common
import mis


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["unc", "h2"], required=True)
    ap.add_argument("--init", required=True)
    ap.add_argument("--max-r", type=int, default=4)
    ap.add_argument("--time", type=float, default=600.0)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    t0 = time.perf_counter()
    max_h = 2 if a.case == "h2" else None
    words = common.build_words(max_h)
    idx = {w: i for i, w in enumerate(words)}
    adj, _, _ = common.build_conflict_graph(words)
    S = [idx[common.s2w(s)] for s in json.load(open(a.init))["codebook"]]
    smask = 0
    for v in S:
        assert not (adj[v] & smask), "init not independent"
        smask |= 1 << v
    pos = {v: i for i, v in enumerate(S)}
    # group outside vertices by their set of conflicting code words (as a bitmask over positions in S)
    groups = {}
    for v in range(len(words)):
        if (smask >> v) & 1:
            continue
        nb = adj[v] & smask
        if nb.bit_count() > a.max_r:
            continue
        key = 0
        for u in common.bits(nb):
            key |= 1 << pos[u]
        groups[key] = groups.get(key, 0) | (1 << v)
    assert 0 not in groups, "code is not maximal (a free vertex exists)"
    print("case=%s |S|=%d groups(<=%d conflicts)=%d" % (a.case, len(S), a.max_r, len(groups)), flush=True)
    found = None
    complete_r = 0
    stats = []
    for r in range(1, a.max_r + 1):
        tr = time.perf_counter()
        cnt = calls = 0
        timed_out = False
        for T in itertools.combinations(range(len(S)), r):
            cnt += 1
            if (cnt & 4095) == 0 and time.perf_counter() - t0 > a.time:
                timed_out = True
                break
            L = 0
            tm = 0
            for i in T:
                tm |= 1 << i
            sub = tm
            while sub:                      # enumerate non-empty submasks of T
                g = groups.get(sub)
                if g:
                    L |= g
                sub = (sub - 1) & tm
            if L.bit_count() <= r:
                continue
            calls += 1
            best, wit, nodes, comp = mis.mis_exact(adj, L, start_best=r)
            assert comp
            if best > r:
                found = (T, wit)
                break
        stats.append({"r": r, "subsets": cnt, "mis_calls": calls, "seconds": round(time.perf_counter() - tr, 1),
                      "complete": not timed_out and found is None})
        print("  r=%d subsets=%d mis_calls=%d found=%s timed_out=%s (%.1fs)" % (r, cnt, calls, found is not None, timed_out, time.perf_counter() - tr), flush=True)
        if found or timed_out:
            break
        complete_r = r
    res = {"problem": {"q": 4, "n": 6, "t": 1, "max_h": max_h, "mode": "windowed ball-disjoint (sl_ball)"},
           "method": {"name": "exhaustive (r, r+1)-swap search", "init": a.init, "max_r": a.max_r, "stats": stats,
                      "swap_optimal_up_to_r": complete_r},
           "status": "BEST-FOUND", "elapsed_seconds": round(time.perf_counter() - t0, 2)}
    if found:
        T, wit = found
        new = [v for i, v in enumerate(S) if i not in T] + list(wit)
        for i, p in enumerate(new):
            for q in new[i + 1:]:
                assert not (adj[p] >> q) & 1
        res["lower_bound"] = len(new)
        res["codebook"] = sorted(common.w2s(words[v]) for v in new)
    else:
        res["lower_bound"] = len(S)
        res["codebook"] = sorted(common.w2s(words[v]) for v in S)
    with open(a.out, "w") as f:
        json.dump(res, f, indent=1)
    print("DONE case=%s start=%d result=%d swap_optimal_up_to_r=%d elapsed=%.1fs -> %s" % (
        a.case, len(S), res["lower_bound"], complete_r, time.perf_counter() - t0, a.out), flush=True)


if __name__ == "__main__":
    main()
