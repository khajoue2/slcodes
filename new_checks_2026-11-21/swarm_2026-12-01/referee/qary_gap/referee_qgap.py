#!/usr/bin/env python3
"""Independent referee re-computation for swarm_2026-12-01/qary_gap/REPORT.md
(q-ary single-deletion codes, the "1/q versus 1/(q-1)" constant).

Pure Python 3.12 stdlib.  NOTHING is imported from the author's directory.  The
author's JSON files are only READ (saved codebooks, reported numbers) so that
they can be compared with what this file recomputes from the definitions:

  G_q(n): vertices Sigma_q^n, x ~ x' iff D_1(x) and D_1(x') intersect.

Methods deliberately differ from the author's:
  * graph built pair-by-pair from the definition (plus an LCS >= n-1 cross-check);
  * exact LP by a fraction-free INTEGER simplex (author: Fraction tableau), reduced
    LP assembled from insertion balls, certificate verified on the full hypergraph;
  * exact optima by a set-packing search that branches on the deleted word y
    ("y is covered by which codeword, or by none") with a verified weight bound
    (author: vertex branch-and-bound with greedy clique-cover bound);
  * "not ((q-1)n+1)-colourable" by exhaustive search for a partition of Sigma_q^n
    into PERFECT codes (author: DSATUR), plus an own DSATUR as a second opinion.

Usage:  python3 referee_qgap.py <task> [args]
  tasks: lemmas | baselines | codebooks | lp | lpverify | exact | chromatic
Each task writes out_<task>.json next to this file.
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction
from math import lcm

HERE = os.path.dirname(os.path.abspath(__file__))
AUTHOR_DIR = os.path.normpath(os.path.join(HERE, "..", "..", "qary_gap"))
CHECKS_DIR = os.path.normpath(os.path.join(HERE, "..", "..", ".."))

# ------------------------------------------------------------------ numbers claimed in REPORT.md
CLAIM_A = {(2, 3): 2, (2, 4): 4, (2, 5): 6, (2, 6): 10, (2, 7): 16,
           (3, 2): 3, (3, 3): 5, (3, 4): 11, (3, 5): 24, (4, 2): 4, (4, 3): 8, (4, 4): 24}
CLAIM_LB = {(3, 6): 56, (3, 7): 132, (4, 5): 64, (4, 6): 202}
CLAIM_UB = {(3, 6): 62, (3, 7): 153, (4, 5): 69, (4, 6): 231}
CLAIM_NU = {(3, 2): "3", (3, 3): "5", (3, 4): "12", (3, 5): "174/7", (3, 6): "18048/287",
            (3, 7): "15029450980671/97849382272", (4, 2): "4", (4, 3): "8", (4, 4): "25",
            (4, 5): "2852/41", (4, 6): "597394/2575", (2, 7): "343/20", (2, 8): "693519/22871"}
CLAIM_MAXT = {(3, 2): 2, (3, 3): 5, (3, 4): 8, (3, 5): 17, (3, 6): 46, (3, 7): 105, (3, 8): 278, (3, 9): 737,
              (3, 10): 1978, (4, 2): 3, (4, 3): 6, (4, 4): 20, (4, 5): 52, (4, 6): 178, (4, 7): 586, (4, 8): 2070}
CLAIM_MAXDVT = {(3, 2): 2, (3, 3): 3, (3, 4): 8, (3, 5): 17, (3, 6): 42, (3, 7): 105, (3, 8): 278, (3, 9): 729,
                (3, 10): 1978, (4, 2): 2, (4, 3): 6, (4, 4): 16, (4, 5): 52, (4, 6): 172, (4, 7): 586, (4, 8): 2048}
CLAIM_SUB = {(3, 3): [5, 3, 3], (3, 4): [8, 8, 8], (3, 5): [19, 19, 19], (4, 3): [6, 6, 6, 6], (4, 4): [20, 16, 18, 16]}
CLAIM_CHI = {(3, 2): 6, (3, 3): 7, (3, 4): 10, (4, 2): 7, (4, 3): 11}
CLAIM_CHI_N2 = {3: 6, 4: 7, 5: 10, 6: 11}


class Budget(Exception):
    pass


# ------------------------------------------------------------------ primitives (from the definitions)
def words(q, n):
    return list(itertools.product(range(q), repeat=n))


def D1(x):
    return {x[:i] + x[i + 1:] for i in range(len(x))}


def I1(y, q):
    return {y[:i] + (c,) + y[i:] for i in range(len(y) + 1) for c in range(q)}


def nruns(x):
    return sum(1 for i in range(len(x)) if i == 0 or x[i] != x[i - 1])


def lcs_len(u, v):
    prev = [0] * (len(v) + 1)
    for a in u:
        cur = [0]
        for j, b in enumerate(v):
            cur.append(prev[j] + 1 if a == b else max(prev[j + 1], cur[j]))
        prev = cur
    return prev[-1]


def conflict_naive(u, v):
    """Definition, with no set machinery: some single deletion of u equals some single deletion of v."""
    n = len(u)
    for i in range(n):
        a = u[:i] + u[i + 1:]
        for j in range(n):
            if a == v[:j] + v[j + 1:]:
                return True
    return False


def bits(m):
    out = []
    while m:
        low = m & -m
        out.append(low.bit_length() - 1)
        m ^= low
    return out


def graph_from_definition(W):
    """Adjacency bitmasks, pair by pair: i ~ j iff D1(W[i]) and D1(W[j]) intersect."""
    balls = [D1(x) for x in W]
    N = len(W)
    adj = [0] * N
    for i in range(N):
        bi = balls[i]
        ai = 0
        for j in range(i + 1, N):
            if not bi.isdisjoint(balls[j]):
                ai |= 1 << j
                adj[j] |= 1 << i
        adj[i] |= ai
    return adj


def code_check(code):
    """Three independent verdicts on 'pairwise no shared single-deletion descendant'."""
    code = [tuple(c) for c in code]
    distinct = len(set(code)) == len(code)
    seen = {}
    ok_ball = True
    for c in code:
        for y in D1(c):
            if y in seen and seen[y] != c:
                ok_ball = False
            seen[y] = c
    ok_naive = ok_lcs = True
    bad = None
    for i in range(len(code)):
        for j in range(i + 1, len(code)):
            a = conflict_naive(code[i], code[j])
            b = lcs_len(code[i], code[j]) >= len(code[i]) - 1
            if a:
                ok_naive = False
                bad = (code[i], code[j])
            if b:
                ok_lcs = False
    return {"distinct": distinct, "ball_disjoint": ok_ball, "naive_pairwise": ok_naive, "lcs_pairwise": ok_lcs,
            "is_code": distinct and ok_ball and ok_naive and ok_lcs, "witness": bad, "covered_y": len(seen)}


def s2t(s):
    return tuple(int(ch) for ch in s)


def t2s(t):
    return "".join(map(str, t))


# ------------------------------------------------------------------ baselines (definitions from the papers)
def tenengolts_syndrome(x, q):
    """Tenengolts 1984: alpha_1 = 1, alpha_i = [x_i >= x_{i-1}] (i >= 2);
    T_{a,b} = {x : sum_i x_i = a (mod q), sum_{i=1..n} (i-1) alpha_i = b (mod n)}."""
    n = len(x)
    alpha = [1] + [1 if x[i] >= x[i - 1] else 0 for i in range(1, n)]
    return (sum(x) % q, sum(i * alpha[i] for i in range(n)) % n)      # 0-based i is (i+1)-1


def dvt_syndrome(x, q):
    """Nguyen-Cai-Siegel differential VT: y_i = x_i - x_{i+1} mod q (i < n), y_n = x_n;
    DVT_s = {x : sum_{i=1..n} i*y_i = s (mod qn)}."""
    n = len(x)
    y = [(x[i] - x[i + 1]) % q for i in range(n - 1)] + [x[n - 1] % q]
    return sum((i + 1) * y[i] for i in range(n)) % (q * n)


def maxrun(x):
    best = cur = 0
    prev = None
    for a in x:
        cur = cur + 1 if a == prev else 1
        prev = a
        best = max(best, cur)
    return best


def coset_table(q, n, syn, check_codes):
    cos = {}
    for x in itertools.product(range(q), repeat=n):
        cos.setdefault(syn(x, q), []).append(x)
    sizes = sorted(len(v) for v in cos.values())
    all_codes = None
    if check_codes:
        all_codes = True
        for ws in cos.values():
            seen = set()
            for x in ws:
                d = D1(x)
                if not seen.isdisjoint(d):
                    all_codes = False
                seen |= d
    return cos, {"nonempty": len(cos), "qn": q * n, "max": sizes[-1], "min_nonempty": sizes[0],
                 "all_cosets_are_codes": all_codes}


# ------------------------------------------------------------------ exact LP (fraction-free integer simplex)
def int_simplex(c, A):
    """max c.z  s.t.  A z <= (1,...,1), z >= 0, integer data.  Integer tableau with common denominator D
    (Edmonds / Bareiss style pivoting), Dantzig rule with a permanent switch to Bland after a stall.
    Returns (value, z, u, pivots) as exact Fractions; u = multipliers of the rows.
    The caller never trusts this routine: every (z, u) is re-verified on the full hypergraph."""
    m, nv = len(A), len(c)
    ncol = nv + m
    T = [list(A[i]) + [1 if k == i else 0 for k in range(m)] + [1] for i in range(m)]
    T.append([-v for v in c] + [0] * (m + 1))
    basis = list(range(nv, nv + m))
    D = 1
    stall = 0
    bland = False
    pivots = 0
    while True:
        obj = T[m]
        e = -1
        if bland:
            for j in range(ncol):
                if obj[j] < 0:
                    e = j
                    break
        else:
            mn = 0
            for j in range(ncol):
                if obj[j] < mn:
                    mn = obj[j]
                    e = j
        if e < 0:
            break
        r = -1
        for i in range(m):
            a = T[i][e]
            if a > 0:
                if r < 0:
                    r = i
                else:
                    lhs = T[i][ncol] * T[r][e]
                    rhs = T[r][ncol] * a
                    if lhs < rhs or (lhs == rhs and basis[i] < basis[r]):
                        r = i
        if r < 0:
            raise RuntimeError("unbounded LP")
        p = T[r][e]
        Tr = T[r]
        old_num = T[m][ncol]
        for i in range(m + 1):
            if i == r:
                continue
            Ti = T[i]
            f = Ti[e]
            if f:
                T[i] = [(p * a - f * b) // D for a, b in zip(Ti, Tr)]
            elif p != D:
                T[i] = [(p * a) // D for a in Ti]
        stall = stall + 1 if T[m][ncol] * D == old_num * p else 0
        D = p
        basis[r] = e
        pivots += 1
        if stall > 25:
            bland = True
    z = [Fraction(0)] * nv
    for i, b in enumerate(basis):
        if b < nv:
            z[b] = Fraction(T[i][ncol], D)
    u = [Fraction(T[m][nv + i], D) for i in range(m)]
    return Fraction(T[m][ncol], D), z, u, pivots


def canon_map(q, m, use_reversal=True):
    perms = list(itertools.permutations(range(q)))
    rep = {}
    for s in itertools.product(range(q), repeat=m):
        best = None
        for p in perms:
            t = tuple(p[a] for a in s)
            if best is None or t < best:
                best = t
            if use_reversal:
                t = t[::-1]
                if t < best:
                    best = t
        rep[s] = best
    return rep


def lp_reduced(q, n, use_reversal=True):
    """Orbit-reduced packing LP (rows assembled from INSERTION balls of the y-representatives)."""
    X = words(q, n)
    Y = words(q, n - 1)
    cx = canon_map(q, n, use_reversal)
    cy = canon_map(q, n - 1, use_reversal)
    xr = sorted(set(cx.values()))
    yr = sorted(set(cy.values()))
    xi = {r: j for j, r in enumerate(xr)}
    yi = {r: i for i, r in enumerate(yr)}
    xs = [0] * len(xr)
    ys = [0] * len(yr)
    for x in X:
        xs[xi[cx[x]]] += 1
    for y in Y:
        ys[yi[cy[y]]] += 1
    A = [[0] * len(xr) for _ in yr]
    for i, y in enumerate(yr):
        for x in I1(y, q):
            A[i][xi[cx[x]]] += 1
    val, z, u, piv = int_simplex(xs, A)
    zfull = {x: z[xi[cx[x]]] for x in X}
    wfull = {y: u[yi[cy[y]]] / ys[yi[cy[y]]] for y in Y}
    return val, zfull, wfull, {"x_orbits": len(xr), "y_orbits": len(yr), "pivots": piv}


def lp_full(q, n, Xsub):
    """Un-reduced packing LP on the hyperedges D1(x), x in Xsub (no symmetry used at all)."""
    Y = words(q, n - 1)
    yi = {y: i for i, y in enumerate(Y)}
    A = [[0] * len(Xsub) for _ in Y]
    for j, x in enumerate(Xsub):
        for y in D1(x):
            A[yi[y]][j] = 1
    val, z, u, piv = int_simplex([1] * len(Xsub), A)
    return val, {x: z[j] for j, x in enumerate(Xsub)}, {y: u[yi[y]] for y in Y}, {"pivots": piv}


def verify_lp(q, n, zfull, wfull, Xsub=None):
    """Exact, symmetry-free verification straight from the definition.
    primal: z >= 0 and every y in Sigma_q^{n-1} carries load <= 1;
    dual:   w >= 0 and every word x (of Xsub, default all) has sum_{y in D1(x)} w(y) >= 1.
    Returns (primal value, dual value, primal ok, dual ok)."""
    X = Xsub if Xsub is not None else words(q, n)
    load = {}
    p_ok = all(v >= 0 for v in zfull.values()) and set(zfull) <= set(X)
    for x, v in zfull.items():
        if v:
            for y in D1(x):
                load[y] = load.get(y, 0) + v
    p_ok = p_ok and all(v <= 1 for v in load.values())
    d_ok = all(v >= 0 for v in wfull.values())
    for x in X:
        if sum(wfull.get(y, 0) for y in D1(x)) < 1:
            d_ok = False
            break
    return sum(zfull.values()), sum(wfull.values()), p_ok, d_ok


# ------------------------------------------------------------------ exact set-packing search (branch on y)
def packing_search(Dm, Wy, L, M, target, time_limit=None):
    """Exhaustive search for `target` pairwise disjoint hyperedges.
    Dm[e]: bitmask of edge e over points 0..M-1.  Wy: non-negative integer point weights with
    sum_{y in e} Wy[y] >= L for EVERY edge (asserted below).  Hence any packing P that lives inside a point
    set R satisfies L*|P| <= sum_{e in P} W(e) <= W(R), which is the only bound used.
    Branching: take the lowest still-available point y; either one edge through y (fully inside the available
    set) is chosen, or y is declared uncovered.  Every packing is reached exactly once.
    Returns (edge list | None, exhaustive?, nodes)."""
    nE = len(Dm)
    We = []
    cand = [[] for _ in range(M)]
    for e in range(nE):
        s = 0
        for y in bits(Dm[e]):
            s += Wy[y]
            cand[y].append(e)
        assert s >= L, "weight certificate violated"
        We.append(s)
    for y in range(M):
        cand[y].sort(key=lambda e: (We[e], e))
    t0 = time.time()
    st = {"nodes": 0, "sol": None}
    chosen = []

    def rec(avail, wav, size):
        st["nodes"] += 1
        if time_limit is not None and (st["nodes"] & 4095) == 0 and time.time() - t0 > time_limit:
            raise Budget
        if size >= target:
            st["sol"] = list(chosen)
            return True
        if size + wav // L < target or not avail:
            return False
        low = avail & -avail
        y = low.bit_length() - 1
        gone = ~avail
        for e in cand[y]:
            d = Dm[e]
            if (d & gone) == 0:
                chosen.append(e)
                if rec(avail & ~d, wav - We[e], size + 1):
                    return True
                chosen.pop()
        return rec(avail ^ low, wav - Wy[y], size)

    try:
        rec((1 << M) - 1, sum(Wy), 0)
    except Budget:
        return None, False, st["nodes"]
    return st["sol"], True, st["nodes"]


def exact_alpha(q, n, Xsub, wfull, time_limit, label=""):
    """alpha of the conflict graph restricted to Xsub, given ANY verified dual-feasible weights wfull.
    Tries target = floor(sum w), floor(sum w)-1, ... ; the first target that succeeds is the optimum because
    every larger target was either excluded by the weight bound or refuted exhaustively."""
    Y = words(q, n - 1)
    L = 1
    for y in Y:
        L = lcm(L, wfull[y].denominator)
    order = sorted(range(len(Y)), key=lambda i: (-wfull[Y[i]], i))          # heavy points are branched first
    pos = {Y[i]: k for k, i in enumerate(order)}
    Wy = [int(wfull[Y[i]] * L) for i in order]
    Dm = [sum(1 << pos[y] for y in D1(x)) for x in Xsub]
    ub = sum(Wy) // L
    log = []
    for target in range(ub, 0, -1):
        t0 = time.time()
        sol, exhaustive, nodes = packing_search(Dm, Wy, L, len(Y), target, time_limit)
        log.append({"target": target, "found": sol is not None, "exhaustive": exhaustive, "nodes": nodes,
                    "seconds": round(time.time() - t0, 2)})
        if sol is not None:
            code = [Xsub[e] for e in sol]
            chk = code_check(code)
            assert chk["is_code"] and len(code) == target
            return {"alpha": target, "weight_bound": str(Fraction(sum(Wy), L)), "floor_weight_bound": ub,
                    "code": [t2s(c) for c in code], "log": log, "status": "exact"}
        if not exhaustive:
            return {"alpha": None, "weight_bound": str(Fraction(sum(Wy), L)), "floor_weight_bound": ub,
                    "log": log, "status": "undecided (time limit)"}
    return {"alpha": 0, "log": log, "status": "exact"}


# ------------------------------------------------------------------ colouring machinery
def k_colouring(adj, N, k, pre=None, time_limit=None):
    """Own DSATUR-type exhaustive k-colouring search.  Returns (colouring | None, complete?, nodes)."""
    nbrs = [bits(a) for a in adj]
    col = [-1] * N
    cnt = [[0] * k for _ in range(N)]
    sat = [0] * N
    st = {"nodes": 0}
    t0 = time.time()

    def put(v, c):
        col[v] = c
        for u in nbrs[v]:
            row = cnt[u]
            if row[c] == 0:
                sat[u] += 1
            row[c] += 1

    def unput(v, c):
        col[v] = -1
        for u in nbrs[v]:
            row = cnt[u]
            row[c] -= 1
            if row[c] == 0:
                sat[u] -= 1

    def rec(ncol, nused):
        st["nodes"] += 1
        if time_limit is not None and (st["nodes"] & 1023) == 0 and time.time() - t0 > time_limit:
            raise Budget
        if ncol == N:
            return True
        v = -1
        bs = -1
        bd = -1
        for u in range(N):
            if col[u] < 0:
                s = sat[u]
                if s > bs or (s == bs and len(nbrs[u]) > bd):
                    v, bs, bd = u, s, len(nbrs[u])
        if bs >= k:
            return False
        row = cnt[v]
        for c in range(min(k, nused + 1)):
            if row[c] == 0:
                put(v, c)
                if rec(ncol + 1, max(nused, c + 1)):
                    return True
                unput(v, c)
        return False

    npre = 0
    nused = 0
    for v, c in (pre or {}).items():
        if c >= k or cnt[v][c]:
            return None, True, 0            # the pre-coloured clique alone already needs more than k colours
        put(v, c)
        npre += 1
        nused = max(nused, c + 1)
    try:
        ok = rec(npre, nused)
    except Budget:
        return None, False, st["nodes"]
    return (list(col) if ok else None), True, st["nodes"]


def colouring_is_proper(W, col, k):
    """From the definition: every colour class has pairwise disjoint deletion balls; all words coloured."""
    if len(col) != len(W) or any(c < 0 or c >= k for c in col):
        return False
    for c in range(k):
        seen = set()
        for x, cc in zip(W, col):
            if cc == c:
                d = D1(x)
                if not seen.isdisjoint(d):
                    return False
                seen |= d
    return True


def perfect_setup(q, n):
    X = words(q, n)
    Y = words(q, n - 1)
    yi = {y: i for i, y in enumerate(Y)}
    Dm = [sum(1 << yi[y] for y in D1(x)) for x in X]
    cand = [[] for _ in Y]
    for j, x in enumerate(X):
        for y in D1(x):
            cand[yi[y]].append(j)
    return X, Y, Dm, cand


def gen_perfect_codes(x0, U, Dm, cand, fullY, counter=None):
    """Yield (as word bitmasks) every perfect code C (each y in exactly one D1(c)) with C inside U; if x0 is
    not None, only those containing word x0.  Exact-cover search, fewest-candidates branching."""
    chosen = [] if x0 is None else [x0]

    def rec(unc):
        if counter is not None:
            counter[0] += 1
        if not unc:
            m = 0
            for j in chosen:
                m |= 1 << j
            yield m
            return
        bestc = None
        mm = unc
        nunc = ~unc
        while mm:
            low = mm & -mm
            mm ^= low
            cs = [j for j in cand[low.bit_length() - 1] if (U >> j) & 1 and (Dm[j] & nunc) == 0]
            if bestc is None or len(cs) < len(bestc):
                bestc = cs
                if len(cs) <= 1:
                    break
        for j in bestc:
            chosen.append(j)
            yield from rec(unc & ~Dm[j])
            chosen.pop()

    yield from rec(fullY if x0 is None else fullY & ~Dm[x0])


def perfect_partition(q, n, time_limit):
    """Exhaustive search for a partition of Sigma_q^n into perfect single-deletion codes.
    By Lemma A (|I_1(y)| = (q-1)n+1, a clique) this is equivalent to (q-1)n+1-colourability of G_q(n).
    The class of the lowest unassigned word is enumerated at every level.
    Returns (list of classes | None, exhaustive?, stats)."""
    X, Y, Dm, cand = perfect_setup(q, n)
    fullY = (1 << len(Y)) - 1
    st = {"levels": 0, "classes_tried": 0, "cover_nodes": [0]}
    classes = []
    t0 = time.time()

    def rec(U):
        st["levels"] += 1
        if U == 0:
            return True
        x0 = (U & -U).bit_length() - 1
        for C in gen_perfect_codes(x0, U, Dm, cand, fullY, st["cover_nodes"]):
            st["classes_tried"] += 1
            if (st["classes_tried"] & 255) == 0 and time.time() - t0 > time_limit:
                raise Budget
            classes.append(C)
            if rec(U & ~C):
                return True
            classes.pop()
        return False

    try:
        ok = rec((1 << len(X)) - 1)
    except Budget:
        return None, False, {k: (v[0] if isinstance(v, list) else v) for k, v in st.items()}
    st2 = {k: (v[0] if isinstance(v, list) else v) for k, v in st.items()}
    if not ok:
        return None, True, st2
    return [[X[j] for j in bits(C)] for C in classes], True, st2


def max_clique(adj, N):
    best = [[]]
    cur = []

    def rec(P):
        if not P:
            if len(cur) > len(best[0]):
                best[0] = list(cur)
            return
        while P:
            if len(cur) + P.bit_count() <= len(best[0]):
                return
            low = P & -P
            v = low.bit_length() - 1
            P ^= low
            cur.append(v)
            rec(P & adj[v])
            cur.pop()

    rec((1 << N) - 1)
    return best[0]


def max_clique_size(adj, N):
    return len(max_clique(adj, N))


def chromatic_exact(W, adj, time_limit):
    """chi by the own DSATUR with a pre-coloured MAXIMUM clique (computed here), k = omega, omega+1, ...
    Returns (chi | None if undecided, omega, log)."""
    N = len(W)
    cl = max_clique(adj, N)
    assert all(adj[u] >> v & 1 for u in cl for v in cl if u != v)
    pre = {v: i for i, v in enumerate(cl)}
    log = []
    for k in range(len(cl), N + 1):
        colr, complete, nodes = k_colouring(adj, N, k, pre, time_limit)
        log.append({"k": k, "colourable": colr is not None, "exhaustive": complete, "nodes": nodes})
        if colr is not None:
            assert colouring_is_proper(W, colr, k)
            return k, len(cl), log
        if not complete:
            return None, len(cl), log
    return None, len(cl), log


def alpha_small(adj, mask):
    """Plain exact independence number of the subgraph induced by `mask` (tiny graphs only)."""
    if not mask:
        return 0
    v = (mask & -mask).bit_length() - 1
    rest = mask & ~(1 << v)
    if not (adj[v] & rest):
        return 1 + alpha_small(adj, rest)
    return max(1 + alpha_small(adj, rest & ~adj[v]), alpha_small(adj, rest))


# ================================================================== TASK: lemmas
def task_lemmas():
    out = {"lemma_A": [], "graph_facts": [], "lemma_B": [], "lemma_B_q2_chromatic": [], "prop_C": [],
           "prop_C_constructions": []}
    # ---- Lemma A: |I_1(y)| = (q-1)n+1, #insertions of c = n - m_c(y), I_1(y) is a clique
    for q, nmax in [(1, 6), (2, 13), (3, 9), (4, 7), (5, 6), (6, 5), (7, 5)]:
        for n in range(1, nmax + 1):
            ok_size = ok_count = ok_clique = True
            for y in itertools.product(range(q), repeat=n - 1):
                S = I1(y, q)
                ok_size &= len(S) == (q - 1) * n + 1
                tot = 0
                for c in range(q):
                    ins_c = {y[:i] + (c,) + y[i:] for i in range(n)}
                    ok_count &= len(ins_c) == n - y.count(c)
                    tot += len(ins_c)
                ok_count &= tot == len(S)
                ok_clique &= all(y in D1(x) for x in S)
            out["lemma_A"].append({"q": q, "n": n, "size_ok": ok_size, "count_ok": ok_count, "clique_ok": ok_clique})
    print("[Lemma A] cases", len(out["lemma_A"]), "all ok:",
          all(r["size_ok"] and r["count_ok"] and r["clique_ok"] for r in out["lemma_A"]), flush=True)

    # ---- graph facts: three definitions of adjacency agree, automorphisms, true clique number
    cases = [(2, n) for n in range(2, 9)] + [(3, n) for n in range(2, 6)] + [(4, 2), (4, 3), (4, 4), (5, 2), (5, 3),
                                                                             (6, 2)]
    for q, n in cases:
        W = words(q, n)
        N = len(W)
        adj = graph_from_definition(W)
        ins = [I1(x, q) for x in W]
        same_ins = same_lcs = True
        for i in range(N):
            for j in range(i + 1, N):
                a = bool(adj[i] >> j & 1)
                if a != (not ins[i].isdisjoint(ins[j])):
                    same_ins = False
                if a != (lcs_len(W[i], W[j]) >= n - 1):
                    same_lcs = False
        ix = {x: i for i, x in enumerate(W)}
        gens = {"shift a->a+1": lambda x: tuple((a + 1) % q for a in x),
                "swap 0<->1": lambda x: tuple(1 - a if a < 2 else a for a in x),
                "reversal": lambda x: x[::-1]}
        auts = {}
        for name, g in gens.items():
            img = [ix[g(x)] for x in W]
            ok = True
            for v in range(N):
                m = 0
                for u in bits(adj[v]):
                    m |= 1 << img[u]
                if m != adj[img[v]]:
                    ok = False
                    break
            auts[name] = ok
        om = max_clique_size(adj, N)
        row = {"q": q, "n": n, "edges": sum(a.bit_count() for a in adj) // 2, "insertion_graph_equal": same_ins,
               "lcs_graph_equal": same_lcs, "automorphisms": auts, "clique_number": om,
               "(q-1)n+1": (q - 1) * n + 1, "natural_clique_is_maximum": om == (q - 1) * n + 1}
        out["graph_facts"].append(row)
        print("[graph]", row, flush=True)

    # ---- Lemma B: supersequences of y inside the sum class a are exactly the insertions of c = a - sum(y)
    for q, nmax in [(2, 11), (3, 9), (4, 7), (5, 6), (6, 5), (7, 5)]:
        for n in range(1, nmax + 1):
            formula_ok = True
            mx = [0] * q
            for y in itertools.product(range(q), repeat=n - 1):
                sy = sum(y) % q
                by = {}
                for x in I1(y, q):
                    by.setdefault(sum(x) % q, set()).add(x)
                for a in range(q):
                    c = (a - sy) % q
                    S = by.get(a, set())
                    formula_ok &= S == {y[:i] + (c,) + y[i:] for i in range(n)} and len(S) == n - y.count(c)
                    mx[a] = max(mx[a], len(S))
            wit_ok = None
            if q >= 3 and n >= 2:
                wit_ok = True
                for a in range(q):
                    y = (0,) * (n - 1) if a else (1,) + (0,) * (n - 2)
                    S = [x for x in I1(y, q) if sum(x) % q == a]
                    wit_ok &= len(S) == n and all(conflict_naive(S[i], S[j]) for i in range(n) for j in range(i))
            out["lemma_B"].append({"q": q, "n": n, "formula_ok": formula_ok, "max_natural_clique_per_class": mx,
                                   "all_equal_n": all(v == n for v in mx), "report_witnesses_ok": wit_ok})
    print("[Lemma B] formula ok everywhere:", all(r["formula_ok"] for r in out["lemma_B"]),
          "| q>=3,n>=2 max==n and witnesses ok:",
          all(r["all_equal_n"] and r["report_witnesses_ok"] for r in out["lemma_B"] if r["q"] >= 3 and r["n"] >= 2),
          "| cases where some class has max < n:",
          [(r["q"], r["n"], r["max_natural_clique_per_class"]) for r in out["lemma_B"] if not r["all_equal_n"]],
          flush=True)
    # outside the stated regime (q = 2): true chromatic number of each sum class
    for n in range(2, 7):
        W = words(2, n)
        for a in range(2):
            cls = [x for x in W if sum(x) % 2 == a]
            adj = graph_from_definition(cls)
            chi, om, log = chromatic_exact(cls, adj, 30)
            out["lemma_B_q2_chromatic"].append({"q": 2, "n": n, "a": a, "chi_of_sum_class": chi, "clique_number": om,
                                                "n_classes_needed_by_lemma": n,
                                                "lemma_B_would_hold": (chi >= n) if chi is not None else None})
    print("[Lemma B, q=2 (outside regime)]", [(r["n"], r["a"], r["chi_of_sum_class"]) for r in
                                               out["lemma_B_q2_chromatic"]], flush=True)

    # ---- Proposition C (n = 2)
    for q in range(1, 9):
        W = words(q, 2)
        N = len(W)
        adj = graph_from_definition(W)
        supp_ok = all(bool(adj[i] >> j & 1) == bool(set(W[i]) & set(W[j])) for i in range(N) for j in range(i))
        nonconst = sum(1 << i for i, x in enumerate(W) if x[0] != x[1])
        a_nc = alpha_small(adj, nonconst) if q <= 7 else None
        pred = 2 * q if q % 2 else 2 * q - 1
        chi = None
        note = ""
        if q <= 6:
            chi, om_, clog = chromatic_exact(W, adj, 300)
            note = str(clog)
        row = {"q": q, "supports_criterion_ok": supp_ok, "alpha_nonconstant_words": a_nc, "floor(q/2)": q // 2,
               "clique_number": max_clique_size(adj, N), "chi_exact_own_search": chi, "predicted": pred,
               "match": (chi == pred) if chi is not None else None, "note": note}
        out["prop_C"].append(row)
        print("[Prop C]", row, flush=True)
    # explicit colourings from the proof, verified from the definition
    for q in range(2, 42):
        W = words(q, 2)
        classes = []
        if q % 2:
            for i in range(q):
                M = [tuple(sorted(((i - j) % q, (i + j) % q))) for j in range(1, (q - 1) // 2 + 1)]
                classes.append([(a, b) for a, b in M] + [(i, i)])
                classes.append([(b, a) for a, b in M])
        else:
            for i in range(q - 1):
                F = [tuple(sorted((i, q - 1)))] + [tuple(sorted(((i - j) % (q - 1), (i + j) % (q - 1))))
                                                   for j in range(1, (q - 2) // 2 + 1)]
                classes.append([(a, b) for a, b in F])
                classes.append([(b, a) for a, b in F])
            classes.append([(a, a) for a in range(q)])
        flat = [w for c in classes for w in c]
        part_ok = len(flat) == q * q and set(flat) == set(W)
        codes_ok = all(not conflict_naive(c[i], c[j]) for c in classes for i in range(len(c)) for j in range(i))
        out["prop_C_constructions"].append({"q": q, "classes": len(classes), "predicted": 2 * q if q % 2 else 2 * q - 1,
                                            "is_partition": part_ok, "all_classes_codes": codes_ok})
    print("[Prop C constructions q=2..41] all ok:",
          all(r["is_partition"] and r["all_classes_codes"] and r["classes"] == r["predicted"]
              for r in out["prop_C_constructions"]), flush=True)
    return out


# ================================================================== TASK: baselines
def task_baselines():
    out = {"cosets": [], "vs_author": [], "vs_repo": {}}
    for q, nmax in [(2, 12), (3, 10), (4, 8), (5, 6)]:
        for n in range(2, nmax + 1):
            cosT, sT = coset_table(q, n, tenengolts_syndrome, True)
            cosD, sD = coset_table(q, n, dvt_syndrome, True)
            # Lemma B consequence: for q >= 3 every one of the qn Tenengolts cosets is non-empty
            row = {"q": q, "n": n, "tenengolts": sT, "dvt": sD, "avg": q ** n / (q * n),
                   "maxT/avg": sT["max"] * q * n / q ** n, "T_00": len(cosT.get((0, 0), []))}
            out["cosets"].append(row)
            if (q, n) in CLAIM_MAXT:
                okT = sT["max"] == CLAIM_MAXT[(q, n)]
                okD = sD["max"] == CLAIM_MAXDVT[(q, n)]
                out["vs_author"].append({"q": q, "n": n, "maxT_mine": sT["max"], "maxT_report": CLAIM_MAXT[(q, n)],
                                         "maxDVT_mine": sD["max"], "maxDVT_report": CLAIM_MAXDVT[(q, n)],
                                         "agree": okT and okD})
            print(f"[cosets] q={q} n={n} T: max={sT['max']} min={sT['min_nonempty']} nonempty={sT['nonempty']}/{q*n} "
                  f"codes={sT['all_cosets_are_codes']} | DVT: max={sD['max']} min={sD['min_nonempty']} "
                  f"nonempty={sD['nonempty']}/{q*n} codes={sD['all_cosets_are_codes']} | maxT/avg={row['maxT/avg']:.4f} "
                  f"T00={row['T_00']}", flush=True)
    print("[cosets] agreement with REPORT maxT/maxDVT:", all(r["agree"] for r in out["vs_author"]),
          "on", len(out["vs_author"]), "cases", flush=True)
    # ---- repo checkpoints
    lev = json.load(open(os.path.join(CHECKS_DIR, "result_levenshtein_extensions.json")))
    mine = {(r["q"], r["n"]): r for r in out["cosets"]}
    rows = []
    for r in lev["dvt_constrained_audit"]["unconstrained_correctness"]:
        m = mine[(r["q"], r["n"])]["dvt"]
        rows.append({"q": r["q"], "n": r["n"], "repo_max": r["max_coset"], "repo_min": r["min_coset"],
                     "mine_max": m["max"], "mine_min": m["min_nonempty"] if m["nonempty"] == r["num_cosets"] else 0,
                     "agree": r["max_coset"] == m["max"] and r["min_coset"] == (m["min_nonempty"] if m["nonempty"] == r["num_cosets"] else 0)})
    out["vs_repo"]["dvt_unconstrained (result_levenshtein_extensions.json)"] = rows
    print("[repo] D-VT unconstrained max/min agree:", all(r["agree"] for r in rows), "on", len(rows), "rows", flush=True)
    rows = []
    for r in lev["dvt_constrained_audit"]["constrained_dvt_cosets"]:
        q, h, n = r["q"], r["h"], r["n"]
        if q ** n > 70000:
            continue
        cnt = {}
        for x in itertools.product(range(q), repeat=n):
            if maxrun(x) <= h:
                s = dvt_syndrome(x, q)
                cnt[s] = cnt.get(s, 0) + 1
        sizes = [cnt.get(s, 0) for s in range(q * n)]
        rows.append({"q": q, "h": h, "n": n, "repo_max": r["max"], "repo_min": r["min"], "mine_max": max(sizes),
                     "mine_min": min(sizes), "agree": r["max"] == max(sizes) and r["min"] == min(sizes)})
    out["vs_repo"]["dvt_constrained (result_levenshtein_extensions.json)"] = rows
    print("[repo] D-VT constrained S_q(n,h) max/min agree:", all(r["agree"] for r in rows), "on", len(rows), "rows",
          flush=True)
    asy = json.load(open(os.path.join(CHECKS_DIR, "result_asymptotics.json")))
    rows = []
    for key, tab in asy["p4_constrained_indel_bounds"]["nonbinary_tenengolts_tables"].items():
        q = int(key.split(",")[0].split("=")[1])
        h = int(key.split(",")[1].split("=")[1])
        for r in tab:
            n = r["n"]
            if q ** n > 70000:
                continue
            cnt = {}
            for x in itertools.product(range(q), repeat=n):
                if maxrun(x) <= h:
                    s = tenengolts_syndrome(x, q)
                    cnt[s] = cnt.get(s, 0) + 1
            sizes = [cnt.get((a, b), 0) for a in range(q) for b in range(n)]
            rows.append({"q": q, "h": h, "n": n, "repo_max": r["max_coset"], "repo_min": r["min_coset"],
                         "mine_max": max(sizes), "mine_min": min(sizes),
                         "agree": r["max_coset"] == max(sizes) and r["min_coset"] == min(sizes)})
    out["vs_repo"]["tenengolts_constrained (result_asymptotics.json)"] = rows
    print("[repo] Tenengolts constrained S_q(n,h) max/min agree:", all(r["agree"] for r in rows), "on", len(rows),
          "rows", flush=True)
    opt = json.load(open(os.path.join(CHECKS_DIR, "result_optima.json")))
    rows = []
    for n in (5, 6, 7):
        repo = opt["task3_falsification_ladder"][f"n={n}"]["rung1_tenengolts"]["size"]
        rows.append({"q": 4, "n": n, "repo_T00": repo, "mine_T00": mine[(4, n)]["T_00"], "agree": repo == mine[(4, n)]["T_00"]})
    out["vs_repo"]["tenengolts_T00 (result_optima.json)"] = rows
    print("[repo] Tenengolts T_{0,0} sizes q=4 n=5,6,7:", rows, flush=True)
    return out


# ================================================================== TASK: codebooks
def task_codebooks():
    out = {"ls_codes": [], "json_optimal_codes": [], "json_vs_report": []}
    for (q, n), lb in CLAIM_LB.items():
        d = json.load(open(os.path.join(AUTHOR_DIR, f"ls_code_q{q}_n{n}.json")))
        code = [s2t(s) for s in d["code"]]
        shape_ok = all(len(c) == n and all(0 <= a < q for a in c) for c in code)
        chk = code_check(code)
        covered = set().union(*[D1(c) for c in code])
        addable = [t2s(x) for x in itertools.product(range(q), repeat=n) if covered.isdisjoint(D1(x))]
        row = {"q": q, "n": n, "file_size_field": d["size"], "words": len(code), "report_LB": lb, "shape_ok": shape_ok,
               **{k: chk[k] for k in ("distinct", "ball_disjoint", "naive_pairwise", "lcs_pairwise", "is_code")},
               "maximal": not addable, "addable_examples": addable[:5],
               "matches_report": chk["is_code"] and shape_ok and len(code) == lb == d["size"]}
        out["ls_codes"].append(row)
        print("[ls code]", row, flush=True)
    extra = os.path.join(HERE, "found_codes.json")
    if os.path.exists(extra):
        out["referee_search_codes"] = []
        for key, strs in json.load(open(extra)).items():
            q, n = (int(v) for v in key.split(","))
            code = [s2t(s) for s in strs]
            chk = code_check(code)
            row = {"q": q, "n": n, "words": len(code), "shape_ok": all(len(c) == n and max(c) < q for c in code),
                   "is_code": chk["is_code"], "report_LB": CLAIM_LB.get((q, n)), "report_UB": CLAIM_UB.get((q, n))}
            out["referee_search_codes"].append(row)
            print("[referee search code, verified from the definition]", row, flush=True)
    for fn in ("result_qary_gap.json", "result_qary_gap_slow.json"):
        res = json.load(open(os.path.join(AUTHOR_DIR, fn)))
        for r in res["cases"]:
            q, n = r["q"], r["n"]
            if "optimal_code" in r:
                code = [s2t(s) for s in r["optimal_code"]]
                chk = code_check(code)
                hist = {str(k): sum(1 for c in code if nruns(c) == k) for k in range(1, n + 1)}
                consts = sum(1 for c in code if nruns(c) == 1)
                row = {"file": fn, "q": q, "n": n, "A_json": r["A_exact"], "A_report": CLAIM_A.get((q, n)),
                       "words": len(code), "is_code": chk["is_code"], "runs_hist_mine": hist,
                       "runs_hist_json_equal": hist == r["runs_hist"], "covered_y_mine": chk["covered_y"],
                       "covered_y_json": r["covered_y"], "total_y": q ** (n - 1), "constant_words_in_code": consts,
                       "perfect": chk["covered_y"] == q ** (n - 1),
                       "ok": chk["is_code"] and len(code) == r["A_exact"] == CLAIM_A.get((q, n))
                             and chk["covered_y"] == r["covered_y"]}
                out["json_optimal_codes"].append(row)
                print("[json optimal code]", row, flush=True)
            else:
                out["json_vs_report"].append({"file": fn, "q": q, "n": n, "LB_json": r["A_lower_best_found"],
                                              "LB_report": CLAIM_LB[(q, n)],
                                              "agree": r["A_lower_best_found"] == CLAIM_LB[(q, n)]})
        for r in res["lp"]:
            key = (r["q"], r["n"])
            if key in CLAIM_NU:
                out["json_vs_report"].append({"file": fn, "q": r["q"], "n": r["n"], "nu_json": r["nu_star"],
                                              "nu_report": CLAIM_NU[key], "agree": r["nu_star"] == CLAIM_NU[key]})
        for r in res["chromatic"]:
            out["json_vs_report"].append({"file": fn, "q": r["q"], "n": r["n"], "chi_json": r["chi"],
                                          "chi_report": CLAIM_CHI[(r["q"], r["n"])],
                                          "agree": r["chi"] == CLAIM_CHI[(r["q"], r["n"])], "log": r["log"]})
        for r in res["sum_class"]:
            if "alpha_inside_sum_class" in r:
                v = [r["alpha_inside_sum_class"][str(a)] for a in range(r["q"])]
                out["json_vs_report"].append({"file": fn, "q": r["q"], "n": r["n"], "sub_alpha_json": v,
                                              "sub_alpha_report": CLAIM_SUB[(r["q"], r["n"])],
                                              "agree": v == CLAIM_SUB[(r["q"], r["n"])]})
    print("[json vs report] all agree:", all(r["agree"] for r in out["json_vs_report"]), "on",
          len(out["json_vs_report"]), "entries", flush=True)
    return out


# ================================================================== TASK: lp
LP_CASES = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 7), (2, 8), (3, 2), (3, 3), (3, 4), (3, 5), (3, 6), (4, 2), (4, 3),
            (4, 4), (4, 5), (4, 6), (3, 7)]


def task_lp(only=None):
    out = {"cases": []}
    certs = {}
    for q, n in LP_CASES:
        if only and (q, n) not in only:
            continue
        t0 = time.time()
        val, z, w, info = lp_reduced(q, n)
        pv, dv, p_ok, d_ok = verify_lp(q, n, z, w)
        row = {"q": q, "n": n, **info, "nu_star": str(val), "nu_star_float": float(val),
               "floor": val.numerator // val.denominator, "primal_feasible": p_ok, "dual_feasible": d_ok,
               "primal_value": str(pv), "dual_value": str(dv), "primal_equals_dual": pv == dv == val,
               "report_value": CLAIM_NU.get((q, n)),
               "agrees_with_report": (str(val) == CLAIM_NU[(q, n)]) if (q, n) in CLAIM_NU else None}
        # second solve with no symmetry at all (small cases) / without reversal (medium cases)
        if q ** n <= 300:
            v2, z2, w2, i2 = lp_full(q, n, words(q, n))
            pv2, dv2, p2, d2 = verify_lp(q, n, z2, w2)
            row["unreduced_lp_value"] = str(v2)
            row["unreduced_ok"] = p2 and d2 and pv2 == dv2 == v2 == val
        elif q ** n <= 1100:
            v2, z2, w2, i2 = lp_reduced(q, n, use_reversal=False)
            pv2, dv2, p2, d2 = verify_lp(q, n, z2, w2)
            row["no_reversal_lp_value"] = str(v2)
            row["no_reversal_ok"] = p2 and d2 and pv2 == dv2 == v2 == val
        row["seconds"] = round(time.time() - t0, 2)
        out["cases"].append(row)
        certs[f"{q},{n}"] = {"nu_star": str(val),
                             "dual_w": {t2s(y): str(v) for y, v in w.items() if v},
                             "primal_z": {t2s(x): str(v) for x, v in z.items() if v}}
        print("[lp]", row, flush=True)
        json.dump(certs, open(os.path.join(HERE, "lp_certificates.json"), "w"))
    return out


def task_lpverify():
    """Re-verify the saved certificates from the file alone (no simplex involved)."""
    certs = json.load(open(os.path.join(HERE, "lp_certificates.json")))
    out = {"cases": []}
    for key, c in certs.items():
        q, n = (int(v) for v in key.split(","))
        w = {y: Fraction(0) for y in words(q, n - 1)}
        for s, v in c["dual_w"].items():
            w[s2t(s)] = Fraction(v)
        z = {s2t(s): Fraction(v) for s, v in c["primal_z"].items()}
        pv, dv, p_ok, d_ok = verify_lp(q, n, z, w)
        row = {"q": q, "n": n, "dual_feasible": d_ok, "dual_value": str(dv), "floor_dual_value": dv.numerator // dv.denominator,
               "primal_feasible": p_ok, "primal_value": str(pv), "nu_star_exact": pv == dv,
               "report_value": CLAIM_NU.get((q, n)),
               "agrees_with_report": (str(dv) == CLAIM_NU[(q, n)]) if (q, n) in CLAIM_NU else None,
               "report_UB": CLAIM_UB.get((q, n), CLAIM_A.get((q, n)))}
        out["cases"].append(row)
        print("[lpverify]", row, flush=True)
    return out


# ================================================================== TASK: exact
def task_exact(time_limit=600.0, only=None):
    out = {"full": [], "sum_class": [], "kk_weight_runs": []}
    full_cases = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 7), (3, 2), (3, 3), (3, 4), (4, 2), (4, 3), (4, 4), (3, 5)]
    for q, n in full_cases:
        if only and (q, n) not in only:
            continue
        t0 = time.time()
        X = words(q, n)
        val, z, w, info = lp_reduced(q, n)
        pv, dv, p_ok, d_ok = verify_lp(q, n, z, w)
        assert d_ok and dv == val
        r = exact_alpha(q, n, X, w, time_limit)
        row = {"q": q, "n": n, "alpha_mine": r["alpha"], "report": CLAIM_A.get((q, n)),
               "agree": r["alpha"] == CLAIM_A.get((q, n)), "weight_bound": r.get("weight_bound"),
               "status": r["status"], "log": r["log"], "code": r.get("code"), "seconds": round(time.time() - t0, 2)}
        out["full"].append(row)
        print("[exact]", {k: v for k, v in row.items() if k != "code"}, flush=True)
    for q, n in [(3, 3), (3, 4), (4, 3), (4, 4), (3, 5)]:
        if only and (q, n) not in only:
            continue
        vals = []
        lps = []
        for a in range(q):
            t0 = time.time()
            Xa = [x for x in words(q, n) if sum(x) % q == a]
            val, z, w, info = lp_full(q, n, Xa)
            pv, dv, p_ok, d_ok = verify_lp(q, n, z, w, Xa)
            assert p_ok and d_ok and pv == dv == val
            r = exact_alpha(q, n, Xa, w, time_limit)
            vals.append(r["alpha"])
            lps.append(str(val))
            print(f"[sum class] q={q} n={n} a={a} |A_a|={len(Xa)} LP inside class={val} (~{float(val):.3f}) "
                  f"alpha={r['alpha']} {r['status']} log={r['log']} t={time.time()-t0:.1f}", flush=True)
        row = {"q": q, "n": n, "alpha_inside_sum_class_mine": vals, "report": CLAIM_SUB[(q, n)],
               "agree": vals == CLAIM_SUB[(q, n)], "lp_inside_class": lps, "q^(n-1)/n": q ** (n - 1) / n,
               "q^n/((q-1)n)": q ** n / ((q - 1) * n)}
        out["sum_class"].append(row)
        print("[sum class]", row, flush=True)
    # LP-free second opinion: Kulkarni-Kiyavash weights w(y) = 1/r(y) (feasible because r(y) <= r(x) for y in D1(x))
    for q, n in [(3, 4), (4, 4)]:
        if only and (q, n) not in only:
            continue
        X = words(q, n)
        w = {y: Fraction(1, nruns(y)) for y in words(q, n - 1)}
        pv, dv, p_ok, d_ok = verify_lp(q, n, {}, w)
        assert d_ok
        t0 = time.time()
        Y = words(q, n - 1)
        L = 1
        for y in Y:
            L = lcm(L, w[y].denominator)
        order = sorted(range(len(Y)), key=lambda i: (-w[Y[i]], i))
        pos = {Y[i]: k for k, i in enumerate(order)}
        Wy = [int(w[Y[i]] * L) for i in order]
        Dm = [sum(1 << pos[y] for y in D1(x)) for x in X]
        sol, exhaustive, nodes = packing_search(Dm, Wy, L, len(Y), CLAIM_A[(q, n)] + 1, min(time_limit, 240.0))
        row = {"q": q, "n": n, "weights": "1/r(y)", "weight_bound": str(dv), "target": CLAIM_A[(q, n)] + 1,
               "found": sol is not None, "exhaustive": exhaustive, "nodes": nodes,
               "seconds": round(time.time() - t0, 2)}
        out["kk_weight_runs"].append(row)
        print("[exact, KK weights]", row, flush=True)
    return out


# ================================================================== TASK: chromatic
def task_chromatic(time_limit=900.0, only=None):
    out = {"perfect_codes": [], "perfect_partition": [], "colourings": [], "dsatur_cross_check": [], "summary": []}
    found = {}
    cases = [(3, 2), (3, 3), (4, 2), (5, 2), (6, 2), (3, 4), (4, 3), (7, 2)]
    for q, n in cases:
        if only and (q, n) not in only:
            continue
        k0 = (q - 1) * n + 1
        X, Y, Dm, cand = perfect_setup(q, n)
        fullY = (1 << len(Y)) - 1
        t0 = time.time()
        cnt = 0
        sizes = {}
        for C in gen_perfect_codes(None, (1 << len(X)) - 1, Dm, cand, fullY):
            cnt += 1
            s = C.bit_count()
            sizes[s] = sizes.get(s, 0) + 1
            if cnt >= 5_000_000:
                break
        row = {"q": q, "n": n, "number_of_perfect_codes": cnt, "truncated": cnt >= 5_000_000,
               "by_size": {str(k): v for k, v in sorted(sizes.items())}, "seconds": round(time.time() - t0, 2)}
        out["perfect_codes"].append(row)
        print("[perfect codes]", row, flush=True)
        t0 = time.time()
        part, exhaustive, st = perfect_partition(q, n, time_limit if (q, n) != (7, 2) else 60.0)
        ok = None
        if part is not None:
            flat = [x for c in part for x in c]
            ok = (len(part) == k0 and len(flat) == len(X) and set(flat) == set(X)
                  and all(code_check(c)["is_code"] and code_check(c)["covered_y"] == len(Y) for c in part))
            found[f"{q},{n},{k0}"] = [[t2s(x) for x in c] for c in part]
        row = {"q": q, "n": n, "k=(q-1)n+1": k0, "partition_into_perfect_codes_exists": part is not None if exhaustive else None,
               "exhaustive": exhaustive, "verified_from_definition": ok, "class_sizes": sorted((len(c) for c in part), reverse=True) if part else None,
               "stats": st, "seconds": round(time.time() - t0, 2)}
        out["perfect_partition"].append(row)
        print("[perfect partition]", row, flush=True)
    # explicit colourings with the claimed chromatic number, and DSATUR second opinion on the lower bounds
    for (q, n), chi in list(CLAIM_CHI.items()):
        if only and (q, n) not in only:
            continue
        W = words(q, n)
        N = len(W)
        adj = graph_from_definition(W)
        ix = {x: i for i, x in enumerate(W)}
        clique = sorted(ix[x] for x in I1((0,) * (n - 1), q))
        pre = {v: i for i, v in enumerate(clique)}
        t0 = time.time()
        colr, complete, nodes = k_colouring(adj, N, chi, pre, time_limit=120)
        ok = colr is not None and colouring_is_proper(W, colr, chi)
        if ok:
            found[f"{q},{n},{chi}"] = [[t2s(W[v]) for v in range(N) if colr[v] == c] for c in range(chi)]
        row = {"q": q, "n": n, "k": chi, "colouring_found": colr is not None, "proper_from_definition": ok,
               "class_sizes": sorted((colr.count(c) for c in range(chi)), reverse=True) if colr else None,
               "nodes": nodes, "seconds": round(time.time() - t0, 2)}
        out["colourings"].append(row)
        print("[colouring with claimed chi]", row, flush=True)
        json.dump(found, open(os.path.join(HERE, "found_colourings.json"), "w"))
    for (q, n), chi in list(CLAIM_CHI.items()):
        if only and (q, n) not in only:
            continue
        W = words(q, n)
        N = len(W)
        adj = graph_from_definition(W)
        ix = {x: i for i, x in enumerate(W)}
        clique = sorted(ix[x] for x in I1((0,) * (n - 1), q))
        pre = {v: i for i, v in enumerate(clique)}
        t0 = time.time()
        colr, complete, nodes = k_colouring(adj, N, chi - 1, pre, time_limit=time_limit if (q, n) == (4, 3) else 200)
        row = {"q": q, "n": n, "k": chi - 1, "colourable": colr is not None, "exhaustive": complete, "nodes": nodes,
               "seconds": round(time.time() - t0, 2)}
        out["dsatur_cross_check"].append(row)
        print("[own DSATUR, k = chi-1]", row, flush=True)
    return out


# ================================================================== EXTRA (beyond the report): open cases
def task_tighten(q, n, target, time_limit):
    """Is there a single-deletion code of size `target` in Sigma_q^n?  LP-dual-weighted packing search.
    'refuted' is rigorous (weight certificate asserted, search exhaustive) but rests on this one implementation."""
    X = words(q, n)
    val, z, w, info = lp_reduced(q, n)
    pv, dv, p_ok, d_ok = verify_lp(q, n, z, w)
    assert d_ok and dv == val
    Y = words(q, n - 1)
    L = 1
    for y in Y:
        L = lcm(L, w[y].denominator)
    order = sorted(range(len(Y)), key=lambda i: (-w[Y[i]], i))
    pos = {Y[i]: k for k, i in enumerate(order)}
    Wy = [int(w[Y[i]] * L) for i in order]
    Dm = [sum(1 << pos[y] for y in D1(x)) for x in X]
    t0 = time.time()
    sol, exhaustive, nodes = packing_search(Dm, Wy, L, len(Y), target, time_limit)
    row = {"q": q, "n": n, "target": target, "lp_bound": str(val), "found": sol is not None, "exhaustive": exhaustive,
           "verdict": "code found" if sol is not None else ("refuted: alpha < target" if exhaustive else "undecided"),
           "nodes": nodes, "seconds": round(time.time() - t0, 1)}
    if sol is not None:
        code = [X[e] for e in sol]
        assert code_check(code)["is_code"]
        row["code"] = [t2s(c) for c in code]
    print("[tighten]", {k: v for k, v in row.items() if k != "code"}, flush=True)
    return row


def count_exact_covers_static(Dm, cand, fullY, time_limit):
    """Second, deliberately naive exact-cover enumerator (always branch on the LOWEST uncovered y, no candidate
    counting); used only to cross-check gen_perfect_codes.  Returns (list of covers as word-index lists, complete?)."""
    res = []
    chosen = []
    t0 = time.time()
    st = [0]

    def rec(unc):
        st[0] += 1
        if (st[0] & 4095) == 0 and time.time() - t0 > time_limit:
            raise Budget
        if not unc:
            res.append(list(chosen))
            return
        y = (unc & -unc).bit_length() - 1
        for j in cand[y]:
            if (Dm[j] & ~unc) == 0:
                chosen.append(j)
                rec(unc & ~Dm[j])
                chosen.pop()

    try:
        rec(fullY)
    except Budget:
        return res, False, st[0]
    return res, True, st[0]


def task_chi35(time_limit):
    """Beyond the report (which leaves 11 <= chi(G_3(5)) <= 15): enumerate ALL perfect codes of Sigma_3^5.
    An 11-colouring would be a partition into 11 perfect codes (Lemma A, equality case)."""
    q, n = 3, 5
    X, Y, Dm, cand = perfect_setup(q, n)
    fullY = (1 << len(Y)) - 1
    t0 = time.time()
    nodes = [0]
    codes = [C for C in gen_perfect_codes(None, (1 << len(X)) - 1, Dm, cand, fullY, nodes)]
    t1 = time.time() - t0
    verified = []
    for C in codes:
        code = [X[j] for j in bits(C)]
        chk = code_check(code)
        verified.append({"size": len(code), "is_code": chk["is_code"], "covers_all_81": chk["covered_y"] == len(Y),
                         "contains_constant_word": any(nruns(c) == 1 for c in code), "code": [t2s(c) for c in code]})
    covers2, complete2, nodes2 = count_exact_covers_static(Dm, cand, fullY, time_limit)
    same = complete2 and sorted(sum(1 << j for j in c) for c in covers2) == sorted(codes)
    pairwise_disjoint_max = 0
    if codes:
        pairwise_disjoint_max = 1
        for i in range(len(codes)):
            for j in range(i):
                if codes[i] & codes[j] == 0:
                    pairwise_disjoint_max = 2
    part, exhaustive, st = perfect_partition(q, n, time_limit)
    row = {"q": q, "n": n, "number_of_perfect_codes": len(codes), "enumeration_nodes": nodes[0],
           "enumeration_seconds": round(t1, 2), "perfect_codes": verified,
           "static_order_enumerator_complete": complete2, "static_order_enumerator_nodes": nodes2,
           "static_order_enumerator_same_set": same,
           "partition_into_11_perfect_codes_exists": (part is not None) if exhaustive else None,
           "partition_search_exhaustive": exhaustive, "partition_stats": st,
           "consequence": "chi(G_3(5)) >= 12" if (exhaustive and part is None) else "none"}
    print("[chi(3,5)]", {k: v for k, v in row.items() if k != "perfect_codes"}, flush=True)
    for v in verified:
        print("[chi(3,5)] perfect code:", {k: x for k, x in v.items() if k != "code"}, " ".join(v["code"]), flush=True)
    return row


def main():
    sys.setrecursionlimit(100000)
    task = sys.argv[1] if len(sys.argv) > 1 else ""
    only = None
    args = sys.argv[2:]
    tl = None
    for a in args:
        if a.startswith("--only="):
            only = {tuple(int(v) for v in s.split(",")) for s in a[7:].split(";")}
        if a.startswith("--time="):
            tl = float(a[7:])
    t0 = time.time()
    if task == "lemmas":
        res = task_lemmas()
    elif task == "baselines":
        res = task_baselines()
    elif task == "codebooks":
        res = task_codebooks()
    elif task == "lp":
        res = task_lp(only)
    elif task == "lpverify":
        res = task_lpverify()
    elif task == "exact":
        res = task_exact(tl or 600.0, only)
    elif task == "chromatic":
        res = task_chromatic(tl or 900.0, only)
    elif task == "tighten":
        q_, n_, tgt = int(args[0]), int(args[1]), int(args[2])
        res = task_tighten(q_, n_, tgt, tl or 150.0)
        only = None
        task = f"tighten_q{q_}_n{n_}_t{tgt}"
    elif task == "chi35":
        res = task_chi35(tl or 120.0)
    else:
        print(__doc__)
        return 2
    res["elapsed_seconds"] = round(time.time() - t0, 1)
    suffix = "" if not only else "_" + "_".join(f"{q}{n}" for q, n in sorted(only))
    path = os.path.join(HERE, f"out_{task}{suffix}.json")
    json.dump(res, open(path, "w"), indent=1, default=str)
    print("wrote", path, "elapsed", res["elapsed_seconds"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
