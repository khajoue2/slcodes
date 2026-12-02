"""Exact alpha of the conflict graph induced on a union of 4-bit-prefix blocks (pure stdlib).

  python3 rds_subset.py ball|sl BLOCKMASK_HEX [SECONDS]

BLOCKMASK bit b set  <=>  include the 64 words whose first four bits spell b (b = 0..15).
Russian-doll search in lexicographic order.  Prints one JSON line.
"""
from __future__ import annotations

import json
import sys
import time

import common


def rds(adj, limit_s):
    N = len(adj)
    full = (1 << N) - 1
    comp = [(~adj[j]) & full & ~((1 << (j + 1)) - 1) for j in range(N)]
    c = [0] * (N + 1)
    nodes = 0
    t0 = time.time()
    best = ()
    for i in range(N - 1, -1, -1):
        target = c[i + 1] + 1
        found = None
        stack = [(comp[i], 1, (i,))]
        while stack:
            P, size, chosen = stack.pop()
            while True:
                nodes += 1
                if size >= target:
                    found = chosen
                    break
                if not P or size + P.bit_count() < target:
                    break
                lb = P & -P
                j = lb.bit_length() - 1
                if size + c[j] < target:
                    break
                P ^= lb
                stack.append((P, size, chosen))
                P &= comp[j]
                size += 1
                chosen = chosen + (j,)
            if found:
                break
        if found:
            c[i] = target
            best = found
        else:
            c[i] = c[i + 1]
        if (i & 15) == 0 and time.time() - t0 > limit_s:
            return c, i, nodes, best, False
    return c, 0, nodes, best, True


def induced(adj_full, verts):
    pos = {v: k for k, v in enumerate(verts)}
    out = []
    for v in verts:
        m = 0
        for u in common.bits(adj_full[v]):
            k = pos.get(u)
            if k is not None:
                m |= 1 << k
        out.append(m)
    return out


if __name__ == "__main__":
    kind = sys.argv[1]
    bm = int(sys.argv[2], 16)
    lim = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
    adj_full = common.build_graph(kind)
    verts = [v for v in range(1024) if (bm >> (v >> 6)) & 1]
    adj = induced(adj_full, verts)
    t0 = time.time()
    c, reached, nodes, best, done = rds(adj, lim)
    print(json.dumps({"graph": kind, "blockmask": "%04x" % bm, "num_vertices": len(verts),
                      "alpha": c[reached] if done else None, "complete": done, "reached_index": reached,
                      "lower_bound": len(best), "nodes": nodes, "seconds": round(time.time() - t0, 2),
                      "witness": [common.w2s(verts[k]) for k in best]}), flush=True)
