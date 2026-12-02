"""Lovasz theta (and Schrijver theta') of the conflict graph by a boundary-point / ADMM method.

SEARCH code: needs the project venv (numpy; cupy optional with --gpu).  Not a checker.

  .venv/bin/python theta_bp.py --graph ball|sl --n 10 [--gpu] [--prime] --iters 600 --out FILE.npz

For any symmetric matrix A with A_ii >= 1, A_ij >= 1 on non-conflicting pairs (A_ij free on
conflict edges), every code C satisfies |C|^2 <= 1_C' A 1_C <= lambda_max(A) |C|, hence
alpha <= lambda_max(A).  theta fixes A = 1 off the edges; theta' also lets A exceed 1 there.
The script saves the best A found (as J - Y, Y supported on edges; plus optional P >= 0).
"""
from __future__ import annotations

import argparse
import time

import numpy as np

import common


def adjacency_matrix(adj):
    N = len(adj)
    M = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for j in common.bits(adj[i]):
            M[i, j] = 1.0
    return M


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", choices=["ball", "sl"], required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--gpu", action="store_true")
    ap.add_argument("--prime", action="store_true", help="Schrijver theta' (nonnegativity)")
    ap.add_argument("--iters", type=int, default=600)
    ap.add_argument("--sigma", type=float, default=0.0)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()

    if args.gpu:
        import cupy as xp
    else:
        xp = np
    t0 = time.time()
    adj = common.build_graph(args.graph, args.n)
    N = len(adj)
    E = xp.asarray(adjacency_matrix(adj))            # 1 on conflict edges
    NE = 1.0 - E - xp.eye(N)                         # 1 on non-edges (off diagonal)
    J = xp.ones((N, N))
    I = xp.eye(N)
    X = I / N
    Z = xp.zeros((N, N))
    S = xp.zeros((N, N))                             # multiplier of X >= 0 on non-edges (theta')
    sigma = args.sigma if args.sigma > 0 else 1.0 / N
    best = float("inf")
    bestY = None
    bestP = None
    for it in range(1, args.iters + 1):
        # multiplier update for fixed Z, S, X:   Z = t I + Y - J - S
        G = Z + S + J + X / sigma
        t = float(xp.trace(G) - 1.0 / sigma) / N
        Y = E * G
        if args.prime:
            # S >= 0 on non-edges and diagonal, minimising the same augmented Lagrangian
            R = t * I + Y - J - Z - X / sigma
            S = xp.maximum(R, 0.0) * (NE + I)
        W = t * I + Y - J - S - X / sigma
        W = (W + W.T) / 2
        lam, V = xp.linalg.eigh(W)
        pos = lam > 0
        Vp = V[:, pos]
        Z = (Vp * lam[pos]) @ Vp.T
        Xn = sigma * (Z - W)
        rd = float(xp.linalg.norm(Xn - X)) / sigma
        X = Xn
        rp = float(xp.sqrt((xp.trace(X) - 1.0) ** 2 + xp.sum((E * X) ** 2)))
        if args.prime:
            rp = float(np.sqrt(rp ** 2 + float(xp.sum(xp.minimum(X * NE, 0.0) ** 2))))
        if it % 10 == 0:
            # rigorous-in-exact-arithmetic bound from the current multipliers
            A = J - Y + S
            A = (A + A.T) / 2
            ub = float(xp.linalg.eigvalsh(A)[-1])
            if ub < best:
                best = ub
                bestY = Y.copy()
                bestP = S.copy()
            if it % 50 == 0:
                print("it", it, "t", round(t, 5), "primal<J,X>", round(float(xp.sum(X)), 5), "ub", round(ub, 5),
                      "best", round(best, 5), "rp", "%.2e" % rp, "rd", "%.2e" % rd, "sigma", "%.3e" % sigma,
                      "sec", round(time.time() - t0, 1), flush=True)
            # balance residuals
            if rp > 5 * rd * 1.0:
                sigma *= 0.8
            elif rd > 5 * rp:
                sigma *= 1.25
    print("graph", args.graph, "n", args.n, "prime", args.prime, "best_ub", best, "sec", round(time.time() - t0, 1))
    if args.out:
        if args.gpu:
            bestY = xp.asnumpy(bestY)
            bestP = xp.asnumpy(bestP)
        np.savez_compressed(args.out, Y=bestY, P=bestP, best=best)


if __name__ == "__main__":
    main()
