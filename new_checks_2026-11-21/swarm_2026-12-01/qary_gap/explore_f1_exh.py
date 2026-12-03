"""SEARCH code (numpy/cupy; NOT a checker).  Exhaustive table-join search over the first-order
position-linear family F1 (cyclic group Z_M), q = 3:
    f(x) = sum_i i*g(x_i,x_{i+1}) mod M,  x_{n+1} = '$'.
Gauge: g(0,0) = 0 (adding a constant to all 12 entries shifts f by a constant).
Prints the number of valid g (all level sets are single-deletion codes) for each M.
"""
import sys
import time
import numpy as np
from explore_f1 import deltas

ORDER = [(0, 0), (0, 3), (0, 1), (1, 0), (1, 1), (1, 3), (0, 2), (2, 0), (2, 2), (2, 3), (1, 2), (2, 1)]


def exhaustive(D, M, xp, cap=60_000_000, verbose=False):
    """Level-by-level table join.  GPU memory: every temporary is kept below ~200 MB."""
    q = 3
    cols = [a * (q + 1) + b for a, b in ORDER]
    Dp = (D[:, cols] % M).astype(np.int64)              # constraints in search order
    Dp = np.unique(Dp, axis=0)
    Dp = Dp[np.abs(Dp).sum(1) > 0]
    last = np.array([np.nonzero(r)[0].max() for r in Dp])
    table = np.zeros((1, 1), dtype=np.int16)            # g00 = 0
    CB = 256                                            # constraints per block
    rows_ext = 150_000                                  # expanded rows per chunk: 150k*256*4 B = 154 MB
    for j in range(1, 12):
        Dj = xp.asarray(Dp[last == j][:, :j + 1].astype(np.int32))
        out = []
        tot = 0
        vals = xp.arange(M, dtype=xp.int32)
        chunk = max(1, rows_ext // M)
        for s in range(0, len(table), chunk):
            T = xp.asarray(table[s:s + chunk].astype(np.int32))          # r x j
            r = T.shape[0]
            ext = xp.concatenate([xp.repeat(T, M, axis=0), xp.tile(vals, r)[:, None]], axis=1)  # rM x (j+1)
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
    n = int(sys.argv[1]); Mlo = int(sys.argv[2]); Mhi = int(sys.argv[3])
    use_gpu = len(sys.argv) > 4 and sys.argv[4] == "gpu"
    xp = np
    if use_gpu:
        import cupy as xp
        xp.get_default_memory_pool().set_limit(size=1000 * 1024 ** 2)      # hard cap: 1.0 GB VRAM
    D = deltas(3, n)
    print(f"q=3 n={n} distinct deltas={len(D)}", flush=True)
    for M in range(Mlo, Mhi + 1):
        t0 = time.time()
        table, lvl = exhaustive(D, M, xp, verbose="-v" in sys.argv)
        if table is None:
            print(f"  M={M}: table overflow at level {lvl} t={time.time()-t0:.1f}", flush=True)
            continue
        print(f"  M={M}: valid g (gauge g00=0): {len(table)}  (died/finished at level {lvl}) t={time.time()-t0:.1f}", flush=True)
        if len(table):
            for row in table[:3]:
                g = dict(zip(ORDER, [int(v) for v in row]))
                print("     e.g.", {f"{a}{'$' if b == 3 else b}": v for (a, b), v in g.items()}, flush=True)
            np.save(f"/tmp/claude-1000/-home-farzaneh-projects-slcodes/a928a98f-48d7-4ff8-b1a5-f7431ee17c7a/scratchpad/f1_q3_n{n}_M{M}.npy", table)
