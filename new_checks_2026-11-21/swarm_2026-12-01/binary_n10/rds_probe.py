"""Exploratory Russian-doll (Ostergard/cliquer style) exact search probe.  Pure stdlib.

  python3 rds_probe.py ball|sl N_LEN SECONDS

Vertices in lexicographic order; c[i] = alpha(conflict graph induced on words >= w_i).
Prints progress so the growth of the search effort can be judged.  Exploratory only.
"""
from __future__ import annotations

import sys
import time

import common


def rds(adj, limit_s, report_every=32):
    N = len(adj)
    full = (1 << N) - 1
    later = [full & ~((1 << (j + 1)) - 1) for j in range(N)]
    comp = [(~adj[j]) & later[j] for j in range(N)]
    c = [0] * (N + 1)
    nodes = 0
    t0 = time.time()
    best_sets = {}
    for i in range(N - 1, -1, -1):
        target = c[i + 1] + 1
        found = None
        # iterative DFS: stack of (P, size, chosen list)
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
                # branch: take j (explore first), or skip j (continue loop later)
                stack.append((P, size, chosen))
                P = P & comp[j]
                size += 1
                chosen = chosen + (j,)
            if found:
                break
        c[i] = target if found else c[i + 1]
        if found:
            best_sets[i] = found
        if i % report_every == 0:
            print("i", i, "c", c[i], "nodes", nodes, "sec", round(time.time() - t0, 1), flush=True)
        if time.time() - t0 > limit_s:
            print("TIME LIMIT at i", i, "c", c[i], "nodes", nodes, flush=True)
            return c, i, nodes
    return c, 0, nodes


if __name__ == "__main__":
    kind = sys.argv[1]
    n = int(sys.argv[2])
    lim = float(sys.argv[3])
    adj = common.build_graph(kind, n)
    t0 = time.time()
    c, reached, nodes = rds(adj, lim, report_every=max(1, len(adj) // 32))
    print("kind", kind, "n", n, "reached", reached, "c[reached]", c[reached], "nodes", nodes,
          "sec", round(time.time() - t0, 2))
