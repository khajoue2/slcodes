"""Exploration (numpy/scipy HiGHS): clique-LP bound of G - N[v] for a few orbit representatives v."""
import os, sys, json, time, itertools
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog
import theta_sdp as ts
import slcode

if __name__ == "__main__":
    case = sys.argv[1]; nrep = int(sys.argv[2])
    max_h = 2 if case == "h2" else None
    words, idx, A = ts.build_graph(6, max_h)
    N = len(words)
    sym = ts.Sym(words, idx, A)
    # clique pool: windows + all images of the cliques in the saved LP certificate
    pool = set()
    bw = {}
    for i, w in enumerate(words):
        for y in slcode.sl_ball(w, 6):
            bw.setdefault(y, []).append(i)
    for lst in bw.values():
        pool.add(tuple(sorted(lst)))
    cert = json.load(open("cert_ub_%s.json" % case))
    for c in cert["cliques"]:
        base = np.array([idx[tuple("ACGT".index(ch) for ch in s)] for s in c["words"]])
        for g in range(24):
            pool.add(tuple(sorted(int(v) for v in sym.vp[g, base])))
    pool = [np.array(c) for c in pool]
    rows = np.concatenate([np.full(len(c), r) for r, c in enumerate(pool)])
    cols = np.concatenate(pool)
    Inc = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(pool), N))
    print("pool cliques:", len(pool), flush=True)
    t = time.time()
    res = linprog(-np.ones(N), A_ub=Inc, b_ub=np.ones(len(pool)), bounds=(0, None), method="highs")
    print("full graph LP with this pool: %.4f (%.1fs)" % (-res.fun, time.time() - t), flush=True)
    order = np.argsort(-sym.osize, kind="stable")
    rng = np.random.default_rng(0)
    picks = list(range(min(4, sym.n_orb))) + [int(o) for o in rng.choice(sym.n_orb, size=nrep, replace=False)]
    for o in picks:
        v = int(sym.reps[o])
        keep = ~A[v]
        keep[v] = False
        sub = Inc[:, keep]
        nz = np.asarray(sub.sum(axis=1)).ravel() > 0
        t = time.time()
        r = linprog(-np.ones(int(keep.sum())), A_ub=sub[nz], b_ub=np.ones(int(nz.sum())), bounds=(0, None), method="highs")
        print("rep %s (orbit size %d, deg %d): |V - N[v]| = %d, clique-LP = %.4f -> branch bound 1 + LP = %.4f (%.1fs)" % (
            "".join("ACGT"[a] for a in words[v]), int(sym.osize[o]), int(A[v].sum()), int(keep.sum()), -r.fun, 1 - r.fun, time.time() - t), flush=True)
