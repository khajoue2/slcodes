"""Exploratory: on the prefix-0 half H_0 (512 words), count DFS nodes / solutions when
enumerating all independent sets of size >= T0 with Russian-doll suffix bounds.  Pure stdlib.

  python3 half_enum_probe.py ball|sl T0 SECONDS
"""
from __future__ import annotations

import json
import os
import sys
import time

import common
import rds_subset


def load_or_build_table(kind):
    fn = "table_c0_%s.json" % kind
    if os.path.exists(fn):
        return json.load(open(fn))["c"]
    adj_full = common.build_graph(kind)
    verts = list(range(512))
    adj = rds_subset.induced(adj_full, verts)
    c, reached, nodes, best, done = rds_subset.rds(adj, 1e9)
    assert done
    tmp = fn + ".tmp%d" % os.getpid()
    json.dump({"graph": kind, "vertices": "prefix 0 half, lexicographic", "c": c, "nodes": nodes}, open(tmp, "w"))
    os.replace(tmp, fn)
    return c


if __name__ == "__main__":
    kind = sys.argv[1]
    T0 = int(sys.argv[2])
    lim = float(sys.argv[3])
    c = load_or_build_table(kind)
    adj_full = common.build_graph(kind)
    adj = rds_subset.induced(adj_full, list(range(512)))
    N = 512
    full = (1 << N) - 1
    comp = [(~adj[j]) & full & ~((1 << (j + 1)) - 1) for j in range(N)]
    t0 = time.time()
    nodes = 0
    sols = {}
    stack = [(full, 0)]
    complete = True
    while stack:
        P, size = stack.pop()
        while True:
            nodes += 1
            if not P:
                if size >= T0:
                    sols[size] = sols.get(size, 0) + 1
                break
            lb = P & -P
            j = lb.bit_length() - 1
            if size + c[j] < T0:
                break
            P ^= lb
            stack.append((P, size))
            P &= comp[j]
            size += 1
        if (nodes & 0xFFFFF) < 64 and time.time() - t0 > lim:
            complete = False
            break
    # note: counts MAXIMAL-within-order leaves reached with P empty (every independent set of size >= T0
    # that is maximal w.r.t. adding later vertices); enough to gauge the search effort.
    print(json.dumps({"graph": kind, "T0": T0, "complete": complete, "nodes": nodes, "leaf_solutions_by_size": sols,
                      "seconds": round(time.time() - t0, 1)}))
