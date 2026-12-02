"""Exact (Fraction) fractional-matching LP  nu*_1(Sigma_q^n)  for the single-deletion
hypergraph, orbit-reduced under alphabet permutations x reversal, with a
symmetry-independent dual certificate check:
    w : Sigma_q^{n-1} -> Q_{>=0},  sum_{y in D_1(x)} w(y) >= 1 for EVERY x
    ==>  every single-deletion code C has |C| <= sum_y w(y).
"""
import itertools
import sys
import time
from fractions import Fraction
from qgap_core import all_strings, del_ball, runs


def orbit_map(q, m):
    """canonical representative under S_q x reversal (both verified to commute with D_1 by caller)."""
    perms = list(itertools.permutations(range(q)))
    rep = {}
    for s in all_strings(q, m):
        if s in rep:
            continue
        orb = set()
        for p in perms:
            t = tuple(p[a] for a in s)
            orb.add(t)
            orb.add(t[::-1])
        r = min(orb)
        for t in orb:
            rep[t] = r
    return rep


def simplex_max(c, A):
    """max c.z  s.t. A z <= 1, z >= 0 (all data >= 0).  Dense Fraction tableau, Bland's rule.
    Returns (value, z, dual)."""
    m, nv = len(A), len(c)
    T = [[Fraction(a) for a in row] + [Fraction(int(i == j)) for j in range(m)] + [Fraction(1)]
         for i, row in enumerate(A)]
    obj = [Fraction(-x) for x in c] + [Fraction(0)] * (m + 1)
    basis = [nv + i for i in range(m)]
    while True:
        e = next((j for j in range(nv + m) if obj[j] < 0), None)
        if e is None:
            break
        best = None
        for i in range(m):
            if T[i][e] > 0:
                ratio = T[i][-1] / T[i][e]
                if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]):
                    best = (ratio, i)
        if best is None:
            raise RuntimeError("unbounded")
        r = best[1]
        pv = T[r][e]
        T[r] = [v / pv for v in T[r]]
        for i in range(m):
            if i != r and T[i][e] != 0:
                f = T[i][e]
                Ti, Tr = T[i], T[r]
                T[i] = [a - f * b if b else a for a, b in zip(Ti, Tr)]
        f = obj[e]
        obj = [a - f * b if b else a for a, b in zip(obj, T[r])]
        basis[r] = e
    z = [Fraction(0)] * nv
    for i, b in enumerate(basis):
        if b < nv:
            z[b] = T[i][-1]
    dual = [obj[nv + i] for i in range(m)]
    return obj[-1], z, dual


def nu_star(q, n):
    X = all_strings(q, n)
    repx = orbit_map(q, n)
    repy = orbit_map(q, n - 1)
    xo = sorted(set(repx.values()))
    yo = sorted(set(repy.values()))
    xi = {r: i for i, r in enumerate(xo)}
    yi = {r: i for i, r in enumerate(yo)}
    osz = [0] * len(xo)
    for x in X:
        osz[xi[repx[x]]] += 1
    # row for y-orbit rep y0: number of x in each x-orbit with y0 in D_1(x)
    A = [[0] * len(xo) for _ in yo]
    sup = {}
    for x in X:
        for y in del_ball(x):
            if repy[y] == y:
                A[yi[y]][xi[repx[x]]] += 1
    val, z, dual = simplex_max(osz, A)
    # ---- certificate checks on the FULL (un-reduced) hypergraph
    ysz = [0] * len(yo)
    for y in all_strings(q, n - 1):
        ysz[yi[repy[y]]] += 1
    w = {y: dual[yi[repy[y]]] / ysz[yi[repy[y]]] for y in all_strings(q, n - 1)}
    assert all(v >= 0 for v in w.values())
    assert all(sum(w[y] for y in del_ball(x)) >= 1 for x in X), "dual infeasible"
    dual_val = sum(w.values())
    zfull = {x: z[xi[repx[x]]] for x in X}
    load = {}
    for x in X:
        for y in del_ball(x):
            load[y] = load.get(y, 0) + zfull[x]
    assert all(v <= 1 for v in load.values()), "primal infeasible"
    primal_val = sum(zfull.values())
    assert primal_val == dual_val == val
    kk = sum(Fraction(1, runs(y)) for y in all_strings(q, n - 1))
    return {"q": q, "n": n, "x_orbits": len(xo), "y_orbits": len(yo),
            "nu_star": str(val), "nu_star_float": float(val), "floor_nu_star": val.numerator // val.denominator,
            "kk_weight_bound": str(kk), "kk_weight_bound_float": float(kk),
            "primal_dual_equal_exact": True}


if __name__ == "__main__":
    for q, n in [(3, 3), (3, 4), (3, 5), (3, 6), (3, 7), (4, 3), (4, 4), (4, 5), (4, 6), (2, 7), (2, 8)]:
        t0 = time.time()
        r = nu_star(q, n)
        print(r, round(time.time() - t0, 1), flush=True)
