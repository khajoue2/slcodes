"""SEARCH code (numpy/cupy; NOT a checker).  First-order position-linear syndromes (family F1):
    f(x) = sum_{i=1..n} i * g(x_i, x_{i+1})  mod M,   x_{n+1} = '$' (boundary symbol),
g : Sigma x (Sigma u {$}) -> Z_M.  D-VT is the member g(a,b) = (a-b) mod q, g(a,$) = a, M = qn.
Question: smallest M for which some g makes every level set a single-deletion code.
A syndrome is valid iff g . delta != 0 (mod M) for every difference delta = c(x) - c(x') of feature
vectors of two distinct supersequences x, x' of a common y.
"""
import sys
import time
import numpy as np
from qgap_core import all_strings


def feature(x, q):
    n = len(x)
    c = [0] * (q * (q + 1))
    for i in range(n):
        b = x[i + 1] if i + 1 < n else q
        c[x[i] * (q + 1) + b] += i + 1
    return c


def deltas(q, n):
    out = set()
    for y in all_strings(q, n - 1):
        sup = set()
        for i in range(n):
            for c in range(q):
                sup.add(y[:i] + (c,) + y[i:])
        feats = [feature(x, q) for x in sorted(sup)]
        for i in range(len(feats)):
            for j in range(i + 1, len(feats)):
                d = tuple(a - b for a, b in zip(feats[i], feats[j]))
                nz = next(v for v in d if v != 0)
                if nz < 0:
                    d = tuple(-v for v in d)
                out.add(d)
    return np.array(sorted(out), dtype=np.int64)


def search(D, M, B, steps, seed, xp=np):
    rng = np.random.default_rng(seed)
    E, K = D.shape
    Dm = xp.asarray(D % M)
    G = xp.asarray(rng.integers(0, M, size=(B, K)))
    G[:, 0] = 0
    P = (G @ Dm.T) % M
    viol = (P == 0).sum(1)
    best = int(viol.min())
    vals = xp.arange(M)
    for it in range(steps):
        k = int(rng.integers(1, K))
        # try all M values for coordinate k in every chain
        base = (P - G[:, k:k + 1] * Dm[None, :, k]) % M               # B x E
        cand = (base[:, None, :] + vals[None, :, None] * Dm[None, None, :, k]) % M   # B x M x E
        cv = (cand == 0).sum(2).astype(xp.float64)                      # B x M
        cv += xp.asarray(rng.random((B, M))) * 0.5                      # random tie-break
        noise = xp.asarray(rng.random(B) < 0.05)
        choice = xp.where(noise, xp.asarray(rng.integers(0, M, size=B)), cv.argmin(1))
        G[:, k] = choice
        P = (base + choice[:, None] * Dm[None, :, k]) % M
        viol = (P == 0).sum(1)
        m = int(viol.min())
        if m < best:
            best = m
        if m == 0:
            b = int(viol.argmin())
            g = G[b]
            return 0, [int(v) for v in (g.get() if hasattr(g, "get") else g)], it
    return best, None, steps


if __name__ == "__main__":
    q, n = int(sys.argv[1]), int(sys.argv[2])
    Mlo, Mhi = int(sys.argv[3]), int(sys.argv[4])
    B, steps = int(sys.argv[5]), int(sys.argv[6])
    use_gpu = len(sys.argv) > 7 and sys.argv[7] == "gpu"
    xp = np
    if use_gpu:
        import cupy as xp
    t0 = time.time()
    D = deltas(q, n)
    print(f"q={q} n={n} distinct deltas={len(D)} build {time.time()-t0:.1f}s", flush=True)
    for M in range(Mlo, Mhi + 1):
        t0 = time.time()
        best, g, it = search(D, M, B, steps, 1000 + M, xp)
        print(f"  M={M}: min violations={best} g={g} it={it} t={time.time()-t0:.1f}", flush=True)
