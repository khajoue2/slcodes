"""Exact k-colourability of the single-deletion confusability graph G_q(n)
(= partitions of Sigma_q^n into k single-deletion codes).  DSATUR backtracking."""
import sys
import time
from qgap_core import build_graph, bits, all_strings, idx, cosets, tenengolts_syndrome


class Timeout(Exception):
    pass


def k_colourable(adj, N, k, time_limit, pre=None):
    """Return (colouring list | None, proved, nodes)."""
    t0 = time.time()
    nb = [bits(adj[v]) for v in range(N)]
    col = [-1] * N
    forb = [0] * N          # bitmask of forbidden colours
    cnt = [[0] * k for _ in range(N)]
    st = {"nodes": 0}
    full = (1 << k) - 1

    def assign(v, c):
        col[v] = c
        for u in nb[v]:
            cnt[u][c] += 1
            if cnt[u][c] == 1:
                forb[u] |= 1 << c

    def unassign(v, c):
        col[v] = -1
        for u in nb[v]:
            cnt[u][c] -= 1
            if cnt[u][c] == 0:
                forb[u] &= ~(1 << c)

    def rec(nused, ncol):
        st["nodes"] += 1
        if st["nodes"] % 4096 == 0 and time.time() - t0 > time_limit:
            raise Timeout
        if ncol == N:
            return True
        bv = -1
        bs = -1
        for v in range(N):
            if col[v] < 0:
                s = forb[v].bit_count()
                if s > bs:
                    bs = s
                    bv = v
                    if s >= k:
                        return False
        v = bv
        avail = full & ~forb[v]
        lim = min(k, nused + 1)
        for c in range(lim):
            if avail >> c & 1:
                assign(v, c)
                if rec(max(nused, c + 1), ncol + 1):
                    return True
                unassign(v, c)
        return False

    npre = 0
    nused = 0
    for v, c in (pre or {}).items():
        assign(v, c)
        npre += 1
        nused = max(nused, c + 1)
    try:
        ok = rec(nused, npre)
    except Timeout:
        return None, False, st["nodes"]
    return (list(col) if ok else None), True, st["nodes"]


if __name__ == "__main__":
    q, n, tl = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    S, adj, cl = build_graph(q, n)
    N = len(S)
    omega = max(m.bit_count() for m in cl.values())
    assert omega == (q - 1) * n + 1
    # pre-colour one maximum clique I_1(0^{n-1})
    y0 = tuple([0] * (n - 1))
    pre = {v: i for i, v in enumerate(bits(cl[y0]))}
    k_lo = int(sys.argv[4]) if len(sys.argv) > 4 else omega
    for k in range(k_lo, q * n + 1):
        t0 = time.time()
        colr, proved, nodes = k_colourable(adj, N, k, tl, pre)
        if colr is not None:
            assert all(colr[v] != colr[u] for v in range(N) for u in bits(adj[v]))
            sizes = sorted([colr.count(c) for c in range(k)], reverse=True)
            print(f"q={q} n={n} k={k}: COLOURABLE sizes={sizes} nodes={nodes} t={time.time()-t0:.1f}", flush=True)
            break
        print(f"q={q} n={n} k={k}: {'NOT colourable (proved)' if proved else 'UNDECIDED (timeout)'} nodes={nodes} t={time.time()-t0:.1f}", flush=True)
