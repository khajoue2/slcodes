"""Diagnostic (numpy): how strongly does the theta' primal solution violate conditional window-packing
constraints  sum_{j in C_y} X_ij <= X_ii  (C_y = words whose read ball contains window y)?"""
import os, sys, time, itertools
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import theta_sdp as ts
import slcode

if __name__ == "__main__":
    n = int(sys.argv[1]); case = sys.argv[2]; iters = int(sys.argv[3])
    max_h = 2 if case == "h2" else None
    words, idx, A = ts.build_graph(n, max_h)
    sym = ts.Sym(words, idx, A)
    res = ts.admm(sym, True, iters, 1e9, 1e-7, 2.0 * sym.N, log_every=500)
    X = sym.full(res["state"][0])
    windows = list(itertools.product(range(4), repeat=n))
    widx = {w: i for i, w in enumerate(windows)}
    Inc = np.zeros((sym.N, len(windows)))
    for i, w in enumerate(words):
        for y in slcode.sl_ball(w, n):
            Inc[i, widx[y]] = 1.0
    dX = np.diag(X).copy()
    Xo = X * (~A)            # drop edge entries (should be ~0)
    np.fill_diagonal(Xo, 0.0)
    Sm = (Xo @ Inc) / dX[:, None]          # s(i, y) excluding i itself
    Sm = Sm * (1.0 - Inc)                  # only windows outside B(i)
    print("bound", res["bound"], "row sums / diag (should be ~theta):", (X.sum(1) / dX).min(), (X.sum(1) / dX).max())
    print("s(i,y): max %.4f  mean %.4f  frac>1: %.4f  frac>1.05: %.4f" % (Sm.max(), Sm.mean(), (Sm > 1).mean(), (Sm > 1.05).mean()))
    r = sym.reps
    Sr = Sm[r]
    print("per-orbit-rep max over y: top10", np.sort(Sr.max(1))[-10:])
    print("total positive violation mass sum_i X_ii * sum_y max(0, s-1):", float((dX[:, None] * np.maximum(Sm - 1, 0)).sum()))
