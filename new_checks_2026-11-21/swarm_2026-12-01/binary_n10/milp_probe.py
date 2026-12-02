"""Exploratory MILP (HiGHS via scipy) for the n=10 conflict graph with prefix-block rank cuts.

SEARCH code (needs venv scipy).  The reported dual bound is NOT a certificate.
  .venv/bin/python milp_probe.py ball|sl SECONDS [lp]
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix

import common

if __name__ == "__main__":
    kind = sys.argv[1]
    tl = float(sys.argv[2])
    lp_only = len(sys.argv) > 3 and sys.argv[3] == "lp"
    N = 1024
    adj = common.build_graph(kind)
    cliques = set()
    if kind == "ball":
        _, owners = common.build_ball_graph()
        for ws in owners.values():
            cliques.add(tuple(sorted(ws)))
    try:
        cert = json.load(open("cert_%s_clique_lp.json" % kind))
        for item in cert["certificate"]["cliques"]:
            cliques.add(tuple(sorted(int(s, 2) for s in item["words"])))
    except FileNotFoundError:
        pass
    # make sure every conflict edge is covered by some clique row; add missing edges as rows
    cov = [0] * N
    for K in cliques:
        m = 0
        for v in K:
            m |= 1 << v
        for v in K:
            cov[v] |= m
    extra = 0
    for v in range(N):
        miss = adj[v] & ~cov[v]
        for u in common.bits(miss):
            if u > v:
                cliques.add((v, u))
                extra += 1
    rows, cols, rhs = [], [], []
    r = 0
    for K in cliques:
        for v in K:
            rows.append(r)
            cols.append(v)
        rhs.append(1.0)
        r += 1
    caps = {1: 16, 2: 10, 3: 6, 4: 4}
    for L, cap in caps.items():
        for p in range(1 << L):
            for v in range(N):
                if v >> (10 - L) == p:
                    rows.append(r)
                    cols.append(v)
            rhs.append(float(cap))
            r += 1
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, N))
    print("rows", r, "cliques", len(cliques), "extra edge rows", extra, flush=True)
    t0 = time.time()
    lp = linprog(-np.ones(N), A_ub=A, b_ub=np.array(rhs), bounds=(0, 1), method="highs")
    print("LP relaxation value", -lp.fun, "sec", round(time.time() - t0, 2), flush=True)
    if not lp_only:
        res = milp(-np.ones(N), constraints=LinearConstraint(A, -np.inf, np.array(rhs)),
                   integrality=np.ones(N), bounds=Bounds(0, 1),
                   options={"time_limit": tl, "disp": True})
        print("status", res.status, res.message)
        print("best primal", -res.fun if res.fun is not None else None, "dual bound", -res.mip_dual_bound if res.mip_dual_bound is not None else None,
              "nodes", res.mip_node_count, "sec", round(time.time() - t0, 1))
        if res.x is not None:
            code = [common.w2s(i) for i in range(N) if res.x[i] > 0.5]
            print("code", len(code), json.dumps(code))
