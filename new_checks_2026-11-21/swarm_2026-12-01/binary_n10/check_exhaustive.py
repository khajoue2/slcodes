"""Pure-stdlib exhaustive checker: is there a binary code of size T (q=2, t=1, length n)?

  python3 check_exhaustive.py ball|sl N T [--workers 3] [--seconds LIMIT] [--out FILE.json]

Standalone (imports nothing from the search scripts).  Everything is rebuilt from the
definitions:
  ball: u,v conflict  <=>  B_1(u) & B_1(v) nonempty  (<=1 edit, then truncate / pad to n);
  sl  : u,v conflict  <=>  d_SL(u,v) <= 2  (full DP, min over last row and last column).
Steps
  1. conflict graph on all 2^n words (lexicographic order) straight from the definition;
  2. brute-force check that the bit-complement is an automorphism (it swaps the halves
     H0 = 0*, H1 = 1*), so a T-code may be assumed to have >= ceil(T/2) words in H0;
  3. exact Russian-doll tables c0, c1 (alpha of every lexicographic suffix set inside H0, H1)
     and cap64 (alpha of each aligned 64-word block of H1), each by exhaustive search;
  4. exhaustive take/skip depth-first search for a code of size T with the pruning rules
     listed in the docstring of gpu_search.py (all are valid upper bounds, see `search`).
Output: one JSON line; "exists_code_of_size_T": false together with "complete": true is a
proof by exhaustion that alpha < T.  The total node count is deterministic and must equal
the GPU search's count.
"""
from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

M64 = (1 << 64) - 1


# ---------------------------------------------------------------- definitions
def edits_le1(w):
    out = {w}
    L = len(w)
    for i in range(L):
        out.add(w[:i] + w[i + 1:])
        for a in (0, 1):
            out.add(w[:i] + (a,) + w[i:])
            if a != w[i]:
                out.add(w[:i] + (a,) + w[i + 1:])
    for a in (0, 1):
        out.add(w + (a,))
    return out


def read_ball(w):
    n = len(w)
    B = set()
    for x in edits_le1(w):
        if len(x) >= n:
            B.add(x[:n])
        else:
            for suf in itertools.product((0, 1), repeat=n - len(x)):
                B.add(x + suf)
    return B


def d_sl(a, b):
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    best = prev[lb]
    for i in range(1, la + 1):
        ai = a[i - 1]
        cur = [i] + [0] * lb
        for j in range(1, lb + 1):
            v = prev[j - 1] + (0 if ai == b[j - 1] else 1)
            x = prev[j] + 1
            if x < v:
                v = x
            x = cur[j - 1] + 1
            if x < v:
                v = x
            cur[j] = v
        if cur[lb] < best:
            best = cur[lb]
        prev = cur
    m = min(prev)
    return m if m < best else best


def word(i, n):
    return tuple((i >> (n - 1 - k)) & 1 for k in range(n))


def _sl_rows(args):
    n, lo, hi = args
    N = 1 << n
    ws = [word(i, n) for i in range(N)]
    out = []
    for i in range(lo, hi):
        m = 0
        wi = ws[i]
        for j in range(i + 1, N):
            if d_sl(wi, ws[j]) <= 2:
                m |= 1 << j
        out.append(m)
    return lo, out


def build_graph(kind, n, workers):
    N = 1 << n
    adj = [0] * N
    if kind == "ball":
        owners = {}
        for i in range(N):
            for y in read_ball(word(i, n)):
                owners.setdefault(y, []).append(i)
        for ws in owners.values():
            m = 0
            for i in ws:
                m |= 1 << i
            for i in ws:
                adj[i] |= m
        for i in range(N):
            adj[i] &= ~(1 << i)
    else:
        step = max(1, N // (8 * workers))
        jobs = [(n, lo, min(N, lo + step)) for lo in range(0, N, step)]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for lo, rows in ex.map(_sl_rows, jobs):
                for k, m in enumerate(rows):
                    adj[lo + k] |= m
        for i in range(N):
            m = adj[i] >> (i + 1)
            j = i + 1
            while m:
                if m & 1:
                    adj[j] |= 1 << i
                m >>= 1
                j += 1
    return adj


def complement_is_automorphism(adj, n):
    N = 1 << n
    c = N - 1
    for i in range(N):
        img = 0
        m = adj[i]
        while m:
            lb = m & -m
            img |= 1 << ((lb.bit_length() - 1) ^ c)
            m ^= lb
        if img != adj[i ^ c]:
            return False
    return True


# ---------------------------------------------------------------- Russian-doll tables
def rds_table(adj, lo, hi):
    """c[k] = alpha of the conflict graph on vertices lo+k .. hi-1 (exhaustive)."""
    size = hi - lo
    mask = ((1 << hi) - 1) & ~((1 << lo) - 1)
    comp = {}
    for j in range(lo, hi):
        comp[j] = (~adj[j]) & mask & ~((1 << (j + 1)) - 1)
    c = [0] * (size + 1)
    for i in range(hi - 1, lo - 1, -1):
        target = c[i + 1 - lo] + 1
        found = False
        stack = [(comp[i], 1)]
        while stack and not found:
            P, s = stack.pop()
            while True:
                if s >= target:
                    found = True
                    break
                if not P or s + P.bit_count() < target:
                    break
                lb = P & -P
                j = lb.bit_length() - 1
                if s + c[j - lo] < target:
                    break
                P ^= lb
                stack.append((P, s))
                P &= comp[j]
                s += 1
        c[i - lo] = target if found else c[i + 1 - lo]
    return c


def _rds_job(args):
    adj, lo, hi = args
    return rds_table(adj, lo, hi)


# ---------------------------------------------------------------- main search
class Ctx:
    pass


def make_ctx(adj, n, T, c0, c1, cap64):
    x = Ctx()
    N = 1 << n
    x.N, x.HALF, x.T = N, N // 2, T
    x.need0 = (T + 1) // 2
    full = (1 << N) - 1
    x.comp = [(~adj[j]) & full & ~((1 << (j + 1)) - 1) for j in range(N)]
    x.c0, x.c1, x.cap64 = c0, c1, cap64
    x.nblk = x.HALF // 64
    x.lowmask = (1 << x.HALF) - 1
    return x


def search(x, stack, budget):
    """Run the take/skip DFS on the given stack of nodes (P, s0, s1, path) for at most `budget`
    node visits.  Returns (nodes, solution_or_None).  The stack is modified in place and
    holds the still-pending nodes on return.

    Validity of the prunings (C = hypothetical T-code extending the node, need0 <= |C & H0|):
      r0 = min(s0 + c0[j], c0[0]) >= |C & H0|       (c0[j] bounds what can still be added in H0);
      ub1 >= |C & H1| because C & H1 lies in the allowed set A1, it has at most cap64[b] words in
            block b, and at most c1[64k] words in the blocks >= k;
      phase 2: s1 + c1[j] and s1 + |candidates| bound |C & H1|.
    """
    T, need0, HALF = x.T, x.need0, x.HALF
    comp, c0, c1, cap64, nblk = x.comp, x.c0, x.c1, x.cap64, x.nblk
    cap0 = c0[0]
    c1cut = [c1[64 * (k + 1)] for k in range(nblk)]
    c1_0 = c1[0]
    nodes = 0
    while stack and nodes < budget:
        P, s0, s1, path = stack.pop()
        while True:
            nodes += 1
            if not P:
                break
            lb = P & -P
            j = lb.bit_length() - 1
            if j < HALF:
                r0 = s0 + c0[j]
                if r0 > cap0:
                    r0 = cap0
                if r0 < need0:
                    break
                up = P >> HALF
                acc = 0
                ub1 = c1_0
                for k in range(nblk):
                    pc = (up & M64).bit_count()
                    up >>= 64
                    cw = cap64[k]
                    acc += pc if pc < cw else cw
                    v = acc + c1cut[k]
                    if v < ub1:
                        ub1 = v
                if r0 + ub1 < T:
                    break
                P ^= lb
                stack.append((P, s0, s1, path))
                P &= comp[j]
                s0 += 1
                path = path + (j,)
            else:
                need1 = T - s0
                if s1 + c1[j - HALF] < need1:
                    break
                if s1 + P.bit_count() < need1:
                    break
                P ^= lb
                stack.append((P, s0, s1, path))
                P &= comp[j]
                s1 += 1
                path = path + (j,)
                if s1 >= need1:
                    return nodes, path
    return nodes, None


_CTX = None


def _init(ctx):
    global _CTX
    _CTX = ctx


def _work(batch):
    total = 0
    for node in batch:
        st = [node]
        nd, sol = search(_CTX, st, 1 << 62)
        total += nd
        if sol:
            return total, sol
    return total, None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("graph", choices=["ball", "sl"])
    ap.add_argument("n", type=int)
    ap.add_argument("T", type=int)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--split", type=int, default=3000)
    ap.add_argument("--out", type=str, default="")
    args = ap.parse_args()
    t0 = time.time()
    n, T = args.n, args.T
    N = 1 << n
    HALF = N // 2
    adj = build_graph(args.graph, n, args.workers)
    edges = sum(a.bit_count() for a in adj) // 2
    aut = complement_is_automorphism(adj, n)
    assert aut, "complement is not an automorphism"
    t1 = time.time()
    jobs = [(adj, 0, HALF), (adj, HALF, N)] + [(adj, HALF + 64 * k, HALF + 64 * (k + 1)) for k in range(HALF // 64)]
    with ProcessPoolExecutor(max_workers=min(2, args.workers)) as ex:
        tabs = list(ex.map(_rds_job, jobs))
    c0, c1 = tabs[0], tabs[1]
    cap64 = [t[0] for t in tabs[2:]]
    t2 = time.time()
    ctx = make_ctx(adj, n, T, c0, c1, cap64)
    # split the root into many pending nodes (deterministic total node count)
    front = [((1 << N) - 1, 0, 0, ())]
    total = 0
    solution = None
    budget = 2000
    while front and len(front) < args.split and solution is None:
        nxt = []
        for node in front:
            st = [node]
            nd, sol = search(ctx, st, budget)
            total += nd
            if sol:
                solution = sol
                break
            nxt.extend(st)
        front = nxt
    if solution is None and front:
        chunk = max(1, len(front) // (args.workers * 40))
        batches = [front[i:i + chunk] for i in range(0, len(front), chunk)]
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_init, initargs=(ctx,)) as ex:
            for nd, sol in ex.map(_work, batches):
                total += nd
                if sol and solution is None:
                    solution = sol
    res = {
        "check": "exhaustive", "graph": args.graph, "n": n, "T": T, "need0": ctx.need0,
        "conflict_edges": edges, "complement_automorphism_verified": aut,
        "alpha_H0": c0[0], "alpha_H1": c1[0], "cap64": cap64,
        "exists_code_of_size_T": solution is not None,
        "complete": True, "total_nodes": total,
        "certified_upper_bound": None if solution is not None else T - 1,
        "solution": ["".join(str(b) for b in word(v, n)) for v in solution] if solution else None,
        "seconds_graph": round(t1 - t0, 1), "seconds_tables": round(t2 - t1, 1),
        "seconds_search": round(time.time() - t2, 1), "seconds_total": round(time.time() - t0, 1),
        "workers": args.workers,
    }
    if solution:
        res["complete"] = True
        res["solution_pairwise_ok"] = all((adj[a] >> b) & 1 == 0 for a in solution for b in solution if a != b)
    print(json.dumps(res))
    if args.out:
        json.dump(res, open(args.out, "w"), indent=1)


if __name__ == "__main__":
    main()
