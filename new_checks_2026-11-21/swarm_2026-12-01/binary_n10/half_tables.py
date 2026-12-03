"""Russian-doll tables for the two prefix halves of the conflict graph (pure stdlib).

  python3 half_tables.py ball|sl N_LEN

Writes tables_<graph>_n<N>.json with
  c0[j] = alpha(conflict graph on {w : j <= w < HALF})          (prefix-0 half, suffix sets)
  c1[j] = alpha(conflict graph on {w : HALF + j <= w < 2 HALF})  (prefix-1 half, suffix sets)
  cap64[k] = alpha of the k-th aligned 64-word block of the prefix-1 half
Words are integers in lexicographic order.  These are exact (exhaustive Russian-doll search)
and are used only as pruning bounds by the search scripts; check_exhaustive.py recomputes them.
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import common
import rds_subset


def _table(args):
    kind, n, lo, hi = args
    adj_full = common.build_graph(kind, n)
    adj = rds_subset.induced(adj_full, list(range(lo, hi)))
    c, reached, nodes, best, done = rds_subset.rds(adj, 1e12)
    assert done
    return c, nodes


if __name__ == "__main__":
    kind = sys.argv[1]
    n = int(sys.argv[2])
    N = 1 << n
    HALF = N // 2
    t0 = time.time()
    jobs = [(kind, n, 0, HALF), (kind, n, HALF, N)]
    jobs += [(kind, n, HALF + 64 * k, HALF + 64 * (k + 1)) for k in range(HALF // 64)]
    with ProcessPoolExecutor(max_workers=2) as ex:
        res = list(ex.map(_table, jobs))
    out = {"graph": kind, "n": n, "c0": res[0][0], "c1": res[1][0],
           "cap64": [r[0][0] for r in res[2:]],
           "rds_nodes": [res[0][1], res[1][1]], "seconds": round(time.time() - t0, 1)}
    json.dump(out, open("tables_%s_n%d.json" % (kind, n), "w"))
    print("alpha(H0)", out["c0"][0], "alpha(H1)", out["c1"][0], "cap64", out["cap64"], "nodes", out["rds_nodes"],
          "sec", out["seconds"])
