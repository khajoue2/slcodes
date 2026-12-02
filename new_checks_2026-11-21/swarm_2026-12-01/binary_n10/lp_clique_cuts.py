"""Clique-cut LP upper bound with an exact rational dual certificate (q=2, n=10, t=1).

  python3 lp_clique_cuts.py --graph ball|sl --seconds 420 --seed 1 --out CERT.json

Primal:  max sum_w x_w  s.t.  x(K) <= 1 for cliques K of the conflict graph, x >= 0.
Any independent set (code) is feasible, so every dual-feasible weighting y of cliques
(sum_{K ni w} y_K >= 1 for all w) proves alpha <= sum_K y_K.

The LP is solved in bit-complement orbit space (512 variables) with a dense tableau
simplex (primal start, dual-simplex warm start after each round of cuts).  Cuts are
found by weighted greedy clique heuristics.  The saved certificate is symmetry-free:
an explicit list of cliques (each K and its complement image) with rational weights.
It is validated independently by check_certificates.py.
"""
from __future__ import annotations

import argparse
import json
import random
import time
from fractions import Fraction
from pathlib import Path

import common

EPS = 1e-9


class Tableau:
    """max c.x, rows a.x + s = 1, x,s >= 0.  Dense tableau with removable slack columns."""

    def __init__(self, nvar, obj):
        self.nvar = nvar
        self.rows = []          # each row: list of floats over current columns
        self.b = []
        self.basis = []         # column index basic in each row
        self.red = [-float(c) for c in obj]   # reduced-cost row (z_j - c_j)
        self.objval = 0.0
        self.slack_tag = []     # tag for column nvar + k
        self.pivots = 0

    def ncols(self):
        return self.nvar + len(self.slack_tag)

    def add_row(self, coefs, tag):
        """coefs: dict var -> coefficient (rhs = 1)."""
        for r in self.rows:
            r.append(0.0)
        self.red.append(0.0)
        self.slack_tag.append(tag)
        nc = self.ncols()
        row = [0.0] * nc
        for j, a in coefs.items():
            row[j] = float(a)
        row[nc - 1] = 1.0
        rhs = 1.0
        for i, bj in enumerate(self.basis):
            f = row[bj]
            if f != 0.0:
                ri = self.rows[i]
                row = [a - f * p for a, p in zip(row, ri)]
                row[bj] = 0.0
                rhs -= f * self.b[i]
        self.rows.append(row)
        self.b.append(rhs)
        self.basis.append(nc - 1)

    def pivot(self, l, e):
        self.pivots += 1
        pr = self.rows[l]
        inv = 1.0 / pr[e]
        pr = [v * inv for v in pr]
        pr[e] = 1.0
        self.rows[l] = pr
        bl = self.b[l] * inv
        self.b[l] = bl
        rows = self.rows
        b = self.b
        for i in range(len(rows)):
            if i == l:
                continue
            ri = rows[i]
            f = ri[e]
            if f > 1e-13 or f < -1e-13:
                ri = [a - f * p for a, p in zip(ri, pr)]
                ri[e] = 0.0
                rows[i] = ri
                b[i] -= f * bl
            elif f != 0.0:
                ri[e] = 0.0
        f = self.red[e]
        if f != 0.0:
            self.red = [a - f * p for a, p in zip(self.red, pr)]
            self.red[e] = 0.0
            self.objval -= f * bl
        self.basis[l] = e

    def primal(self, max_iter=200000):
        it = 0
        stall = 0
        last = self.objval
        while it < max_iter:
            it += 1
            red = self.red
            if stall > 30:
                e = next((j for j, v in enumerate(red) if v < -EPS), -1)
            else:
                mv = min(red)
                e = red.index(mv) if mv < -EPS else -1
            if e < 0:
                return True
            l = -1
            best = float("inf")
            for i, r in enumerate(self.rows):
                a = r[e]
                if a > 1e-9:
                    ratio = self.b[i] / a
                    if ratio < best - 1e-12 or (stall > 30 and abs(ratio - best) <= 1e-12 and self.basis[i] < self.basis[l]):
                        best = ratio
                        l = i
            if l < 0:
                raise RuntimeError("unbounded")
            self.pivot(l, e)
            if abs(self.objval - last) < 1e-12:
                stall += 1
            else:
                stall = 0
            last = self.objval
        return False

    def dual(self, max_iter=200000, deadline=None):
        # Dual simplex keeps the reduced-cost row dual feasible at every step, so an
        # early stop at the deadline still leaves a valid (slightly weaker) dual bound.
        it = 0
        while it < max_iter:
            it += 1
            if deadline is not None and (it & 7) == 0 and time.time() > deadline:
                return False
            mb = min(self.b)
            if mb >= -1e-9:
                return True
            l = self.b.index(mb)
            r = self.rows[l]
            red = self.red
            e = -1
            best = float("inf")
            for j, a in enumerate(r):
                if a < -1e-9:
                    ratio = red[j] / (-a)
                    if ratio < best:
                        best = ratio
                        e = j
            if e < 0:
                raise RuntimeError("infeasible")
            self.pivot(l, e)
        return False

    def purge(self):
        """Drop rows whose own slack is basic with positive value (non-binding cuts)."""
        drop_rows = []
        drop_cols = set()
        for i, bj in enumerate(self.basis):
            if bj >= self.nvar and self.b[i] > 1e-7:
                drop_rows.append(i)
                drop_cols.add(bj)
        if not drop_rows:
            return 0
        dr = set(drop_rows)
        keep_cols = [j for j in range(self.ncols()) if j not in drop_cols]
        remap = {j: k for k, j in enumerate(keep_cols)}
        self.rows = [[r[j] for j in keep_cols] for i, r in enumerate(self.rows) if i not in dr]
        self.b = [v for i, v in enumerate(self.b) if i not in dr]
        self.basis = [remap[bj] for i, bj in enumerate(self.basis) if i not in dr]
        self.red = [self.red[j] for j in keep_cols]
        self.slack_tag = [t for k, t in enumerate(self.slack_tag) if (self.nvar + k) not in drop_cols]
        return len(drop_rows)

    def solution(self):
        x = [0.0] * self.nvar
        for i, bj in enumerate(self.basis):
            if bj < self.nvar:
                x[bj] = max(0.0, self.b[i])
        y = {self.slack_tag[k]: max(0.0, self.red[self.nvar + k]) for k in range(len(self.slack_tag))}
        return x, y


def greedy_clique(adj, wt, seed_v, rng, noise):
    K = [seed_v]
    cand = adj[seed_v]
    while cand:
        best = -1.0
        bu = -1
        m = cand
        while m:
            lb = m & -m
            u = lb.bit_length() - 1
            m ^= lb
            s = wt[u] + noise * rng.random()
            if s > best:
                best = s
                bu = u
        K.append(bu)
        cand &= adj[bu]
    return K


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", choices=["ball", "sl"], required=True)
    ap.add_argument("--seconds", type=float, default=420.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--max-cuts-per-round", type=int, default=60)
    ap.add_argument("--out", type=str, required=True)
    args = ap.parse_args()

    t0 = time.time()
    rng = random.Random(args.seed)
    n = common.N_LEN
    N = 1 << n
    comp = N - 1
    if args.graph == "ball":
        adj, owners = common.build_ball_graph(n)
    else:
        adj = common.build_sl_graph(n)
        # seeds only: the ball-window word sets are NOT cliques of the SL graph in general;
        # below a maximal SL-clique is greedily extracted from each (and asserted to be a clique).
        owners = common.build_ball_graph(n)[1]
    # orbit index: representative = min(w, ~w)
    reps = [w for w in range(N) if w < (w ^ comp)]
    oidx = {}
    for k, w in enumerate(reps):
        oidx[w] = k
        oidx[w ^ comp] = k
    nvar = len(reps)

    def canon(K):
        a = tuple(sorted(K))
        b = tuple(sorted(v ^ comp for v in K))
        return min(a, b)

    def is_clique(K):
        return all((adj[a] >> b) & 1 for i, a in enumerate(K) for b in K[i + 1:])

    cuts = {}       # canonical clique tuple -> id
    cut_list = []

    def add_cut(tab, K):
        c = canon(K)
        if c in cuts:
            return False
        assert is_clique(c)
        cuts[c] = len(cut_list)
        cut_list.append(c)
        coefs = {}
        for v in c:
            coefs[oidx[v]] = coefs.get(oidx[v], 0) + 1
        tab.add_row(coefs, cuts[c])
        return True

    tab = Tableau(nvar, [2.0] * nvar)
    deg = [bin(a).count("1") for a in adj]
    # initial rows: window cliques (ball graph) extended to maximal, plus one greedy clique per vertex
    for y, ws in sorted(owners.items()):
        wmask = 0
        for v in ws:
            wmask |= 1 << v
        K = []
        cand = ~0
        pool = sorted(ws, key=lambda z: -bin(adj[z] & wmask).count("1"))
        for v in pool:
            if (cand >> v) & 1:
                K.append(v)
                cand &= adj[v]
        while cand:
            u = max(common.bits(cand), key=lambda z: deg[z])
            K.append(u)
            cand &= adj[u]
        add_cut(tab, K)
    covered = set()
    for c in cut_list:
        covered.update(c)
        covered.update(v ^ comp for v in c)
    for v in range(N):
        if v not in covered:
            K = greedy_clique(adj, deg, v, rng, 0.0)
            add_cut(tab, K)
            covered.update(K)
            covered.update(u ^ comp for u in K)
    print("initial rows", len(tab.rows), "build seconds", round(time.time() - t0, 1), flush=True)
    tab.primal()
    print("primal pivots", tab.pivots, flush=True)
    history = [{"stage": "initial", "rows": len(tab.rows), "lp": round(tab.objval, 6),
                "seconds": round(time.time() - t0, 1)}]
    print(history[-1], flush=True)

    deadline = t0 + args.seconds
    rnd = 0
    converged = False
    while time.time() < deadline:
        rnd += 1
        xo, _ = tab.solution()
        wt = [xo[oidx[v]] for v in range(N)]
        found = {}
        support = [v for v in range(N) if wt[v] > 1e-7]
        for noise in (0.0, 0.05, 0.2, 0.5):
            for v in support:
                K = greedy_clique(adj, wt, v, rng, noise)
                val = sum(wt[u] for u in K)
                if val > 1.0 + 1e-6:
                    c = canon(K)
                    if c not in cuts and c not in found:
                        found[c] = val
            if len(found) >= args.max_cuts_per_round and noise > 0:
                break
        if not found:
            converged = True
            break
        top = sorted(found.items(), key=lambda kv: -kv[1])[: args.max_cuts_per_round]
        for c, _v in top:
            add_cut(tab, list(c))
        finished = tab.dual(deadline=deadline + 20)
        dropped = tab.purge() if finished else 0
        history.append({"stage": "round_%d" % rnd, "added": len(top), "max_viol": round(top[0][1], 4),
                        "rows": len(tab.rows), "dropped": dropped, "lp": round(tab.objval, 6),
                        "seconds": round(time.time() - t0, 1)})
        print(history[-1], flush=True)

    # ---- exact rational dual certificate (symmetry-free) ----
    _, y = tab.solution()
    D = 10 ** 7
    cert = []
    for cid, val in y.items():
        if val > 1e-9:
            num = int(round(val * D)) + 1          # round up slightly
            K = cut_list[cid]
            Kc = tuple(sorted(v ^ comp for v in K))
            cert.append((K, Fraction(num, 2 * D)))
            cert.append((Kc, Fraction(num, 2 * D)))
    cover = [Fraction(0)] * N
    for K, wgt in cert:
        for v in K:
            cover[v] += wgt
    mincov = min(cover)
    total = sum(wgt for _, wgt in cert)
    bound = total / mincov
    int_ub = bound.numerator // bound.denominator
    out = {
        "problem": {"q": 2, "n": 10, "t": 1, "constraint": "none",
                    "criterion": "pairwise disjoint B_1 read balls" if args.graph == "ball" else "pairwise d_SL >= 3",
                    "conflict": "B_1(u) & B_1(v) nonempty" if args.graph == "ball" else "d_SL(u,v) <= 2"},
        "graph": args.graph,
        "method": {"name": "clique-cut LP, dense tableau primal/dual simplex in complement-orbit space, greedy weighted clique separation",
                   "seed": args.seed, "time_limit_seconds": args.seconds,
                   "separation_converged_heuristically": converged,
                   "time_limit_hit": not converged, "pivots": tab.pivots, "rounds": rnd,
                   "cuts_generated": len(cut_list)},
        "status": "CERTIFIED-UPPER-BOUND (pending check_certificates.py)",
        "lp_float_value": tab.objval,
        "dual_total_weight": "%d/%d" % (total.numerator, total.denominator),
        "dual_min_cover": "%d/%d" % (mincov.numerator, mincov.denominator),
        "frac_upper_bound": float(bound),
        "upper_bound": int_ub,
        "certificate": {
            "explanation": "weights y_K on cliques K of the conflict graph; alpha <= sum(y_K) / min_w sum_{K ni w} y_K",
            "cliques": [{"weight": "%d/%d" % (wgt.numerator, wgt.denominator),
                         "words": [common.w2s(v) for v in K]} for K, wgt in cert],
        },
        "history": history,
        "elapsed_seconds": round(time.time() - t0, 2),
    }
    Path(args.out).write_text(json.dumps(out))
    print("frac_ub", float(bound), "int_ub", int_ub, "cliques", len(cert), "elapsed", out["elapsed_seconds"],
          "converged", converged, flush=True)


if __name__ == "__main__":
    main()
