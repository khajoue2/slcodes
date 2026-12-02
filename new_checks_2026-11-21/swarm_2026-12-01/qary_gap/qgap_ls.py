"""Local-search lower bounds (BEST-FOUND) for single-deletion codes; writes ls_code_q{q}_n{n}.json
(keeps the largest code over invocations)."""
import json
import os
import sys
import time
from qgap_core import build_graph, local_search_mis, is_independent, cosets, tenengolts_syndrome

if __name__ == "__main__":
    q, n, secs, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    init_mode = sys.argv[5] if len(sys.argv) > 5 else "random"
    S, adj, cl = build_graph(q, n)
    N = len(S)
    init = None
    if init_mode == "coset":
        init = max(cosets(q, n, tenengolts_syndrome).values(), key=len)
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, f"ls_code_q{q}_n{n}.json")
    if init_mode == "resume" and os.path.exists(path):
        strs = json.load(open(path))["code"]
        ix = {"".join(map(str, s)): i for i, s in enumerate(S)}
        init = [ix[s] for s in strs]
    best, it = local_search_mis(adj, N, secs, seed, init)
    assert is_independent(best, adj)
    print(f"q={q} n={n} seed={seed} init={init_mode} size={len(best)} iters={it}", flush=True)
    old = json.load(open(path))["size"] if os.path.exists(path) else 0
    if len(best) > old:
        json.dump({"q": q, "n": n, "size": len(best), "seed": seed, "init": init_mode, "seconds": secs,
                   "code": sorted("".join(map(str, S[v])) for v in best)}, open(path, "w"))
