"""SEARCH code (numpy/cupy; NOT a checker).  Exhaustive level-by-level table join for linear syndrome
families over Z_M, q = 3:   f(x) = <g, c(x)> mod M,  c(x) in Z^12 a fixed integer feature vector.

  family F1:  c(x) = position-weighted adjacent-pair counts (incl. boundary pair (x_n,$))
              f(x) = sum_i i*g(x_i,x_{i+1})                [contains D-VT; Tenengolts for G=Z_q x Z_n]
  family F2:  c(x) = (symbol counts, ordered-pair counts i<j)
              f(x) = sum_i psi(x_i) + sum_{i<j} phi(x_i,x_j) [contains sum_i i*w(x_i), i.e. binary VT]

Valid  <=>  <g, d> != 0 mod M for all d in Delta_n = {c(x)-c(x') : x != x' share a deletion}.
Gauge: first variable fixed to 0 (a constant shift of f in both families).
GPU memory is capped at 1.0 GB (pool limit) and temporaries are kept below ~200 MB.
"""
import sys
import time
import numpy as np
from qgap_core import all_strings

Q = 3


def feat_F1(x):
    n = len(x)
    c = [0] * 12
    for i in range(n):
        b = x[i + 1] if i + 1 < n else 3
        c[x[i] * 4 + b] += i + 1
    return c


def feat_F2(x):
    n = len(x)
    c = [0] * 12
    for i in range(n):
        c[x[i]] += 1
        for j in range(i + 1, n):
            c[3 + 3 * x[i] + x[j]] += 1
    return c


# variable orders: binary sub-alphabet {0,1} first, then symbol 2, then the mixed (1,2) terms
ORDER = {
    "F1": [0 * 4 + 0, 0 * 4 + 3, 0 * 4 + 1, 1 * 4 + 0, 1 * 4 + 1, 1 * 4 + 3, 0 * 4 + 2, 2 * 4 + 0, 2 * 4 + 2, 2 * 4 + 3,
           1 * 4 + 2, 2 * 4 + 1],
    "F2": [0, 1, 3 + 0, 3 + 1, 3 + 3, 3 + 4, 2, 3 + 2, 3 + 6, 3 + 8, 3 + 5, 3 + 7],
}
NAMES = {
    "F1": {a * 4 + b: f"g{a}{'$' if b == 3 else b}" for a in range(3) for b in range(4)},
    "F2": {**{a: f"psi{a}" for a in range(3)}, **{3 + 3 * a + b: f"phi{a}{b}" for a in range(3) for b in range(3)}},
}
FEAT = {"F1": feat_F1, "F2": feat_F2}


def deltas(n, fam, max_runs=None):
    feat = FEAT[fam]
    out = set()
    for y in all_strings(Q, n - 1):
        if max_runs is not None and 1 + sum(1 for i in range(1, len(y)) if y[i] != y[i - 1]) > max_runs:
            continue
        sup = set()
        for i in range(n):
            for c in range(Q):
                sup.add(y[:i] + (c,) + y[i:])
        feats = [feat(x) for x in sorted(sup)]
        for i in range(len(feats)):
            for j in range(i + 1, len(feats)):
                out.add(tuple(a - b for a, b in zip(feats[i], feats[j])))
    return np.array(sorted(out), dtype=np.int64)


def exhaustive(D, M, fam, xp, cap=40_000_000, verbose=False):
    cols = ORDER[fam]
    Dp = (D[:, cols] % M).astype(np.int64)
    Dp = np.unique(Dp, axis=0)
    if (np.abs(Dp).sum(1) == 0).any():
        return np.zeros((0, 12), dtype=np.int16), 0          # some constraint is identically 0 mod M
    last = np.array([np.nonzero(r)[0].max() for r in Dp])
    table = np.zeros((1, 1), dtype=np.int16)
    CB, rows_ext = 256, 150_000
    for j in range(1, 12):
        Dj = xp.asarray(Dp[last == j][:, :j + 1].astype(np.int32))
        out, tot = [], 0
        vals = xp.arange(M, dtype=xp.int32)
        chunk = max(1, rows_ext // M)
        for s in range(0, len(table), chunk):
            T = xp.asarray(table[s:s + chunk].astype(np.int32))
            r = T.shape[0]
            ext = xp.concatenate([xp.repeat(T, M, axis=0), xp.tile(vals, r)[:, None]], axis=1)
            if Dj.shape[0]:
                ok = xp.ones(ext.shape[0], dtype=bool)
                for cs in range(0, Dj.shape[0], CB):
                    P = (ext @ Dj[cs:cs + CB].T) % M
                    ok &= (P != 0).all(axis=1)
                    del P
                ext = ext[ok]
            ext = ext.get() if hasattr(ext, "get") else ext
            out.append(ext.astype(np.int16))
            tot += len(ext)
            if tot > cap:
                return None, j
        table = np.concatenate(out) if out else np.zeros((0, j + 1), dtype=np.int16)
        if verbose:
            print(f"    level {j}: constraints {Dj.shape[0]}, table {len(table)}", flush=True)
        if len(table) == 0:
            return table, j
    return table, 11


if __name__ == "__main__":
    fam, n, Mlo, Mhi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    use_gpu = "gpu" in sys.argv
    xp = np
    if use_gpu:
        import cupy as xp
        xp.get_default_memory_pool().set_limit(size=1000 * 1024 ** 2)
    mr = next((int(a[5:]) for a in sys.argv if a.startswith("runs=")), None)
    D = deltas(n, fam, mr)
    if mr is not None:
        print(f"  (constraints restricted to cliques of y with at most {mr} runs)")
    print(f"family {fam} q=3 n={n} distinct deltas={len(D)}  (omega={(Q-1)*n+1}, qn={Q*n})", flush=True)
    for M in range(Mlo, Mhi + 1):
        t0 = time.time()
        table, lvl = exhaustive(D, M, fam, xp, verbose="-v" in sys.argv)
        if table is None:
            print(f"  M={M}: table overflow at level {lvl} t={time.time()-t0:.1f}", flush=True)
            continue
        print(f"  M={M}: valid g (gauge-fixed): {len(table)}  (level {lvl}) t={time.time()-t0:.1f}", flush=True)
        for row in table[:2]:
            print("     e.g.", {NAMES[fam][c]: int(v) for c, v in zip(ORDER[fam], row)}, flush=True)
        if len(table) and "save" in sys.argv:
            np.save(f"/tmp/claude-1000/-home-farzaneh-projects-slcodes/a928a98f-48d7-4ff8-b1a5-f7431ee17c7a/scratchpad/{fam}_q3_n{n}_M{M}.npy", table)
