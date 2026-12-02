"""Core utilities for the q-ary single-deletion 1/q vs 1/(q-1) gap study.

Pure Python 3.12 stdlib.  Vertices of the confusability graph G_q(n) are the
strings of Sigma_q^n (indexed by their base-q value); x ~ x' iff
D_1(x) & D_1(x') != {} (they share a length-(n-1) subsequence).  A
single-deletion code is an independent set of G_q(n).
"""
import itertools
import random
import time


def all_strings(q, n):
    return list(itertools.product(range(q), repeat=n))


def idx(x, q):
    v = 0
    for a in x:
        v = v * q + a
    return v


def del_ball(x):
    return {x[:i] + x[i + 1:] for i in range(len(x))}


def ins_ball(x, q):
    return {x[:i] + (a,) + x[i:] for i in range(len(x) + 1) for a in range(q)}


def runs(x):
    return 1 + sum(1 for i in range(1, len(x)) if x[i] != x[i - 1]) if x else 0


def build_graph(q, n):
    """Return (strings, adj bitmasks, cliques) ; cliques[y] = bitmask of I_1(y)."""
    S = all_strings(q, n)
    cl = {}
    for x in S:
        b = 1 << idx(x, q)
        for y in del_ball(x):
            cl[y] = cl.get(y, 0) | b
    adj = [0] * len(S)
    for y, m in cl.items():
        mm = m
        while mm:
            low = mm & -mm
            v = low.bit_length() - 1
            adj[v] |= m
            mm ^= low
    for v in range(len(S)):
        adj[v] &= ~(1 << v)
    return S, adj, cl


def build_graph_insertion(q, n):
    """Adjacency defined through shared single-INSERTION outputs (length n+1)."""
    S = all_strings(q, n)
    cl = {}
    for x in S:
        b = 1 << idx(x, q)
        for z in ins_ball(x, q):
            cl[z] = cl.get(z, 0) | b
    adj = [0] * len(S)
    for z, m in cl.items():
        mm = m
        while mm:
            low = mm & -mm
            v = low.bit_length() - 1
            adj[v] |= m
            mm ^= low
    for v in range(len(S)):
        adj[v] &= ~(1 << v)
    return adj


def is_independent(vs, adj):
    m = 0
    for v in vs:
        m |= 1 << v
    return all(adj[v] & m == 0 for v in vs)


def bits(m):
    out = []
    while m:
        low = m & -m
        out.append(low.bit_length() - 1)
        m ^= low
    return out


# ---------------------------------------------------------------- syndromes
def tenengolts_syndrome(x, q):
    """Tenengolts (1984): (sum x_i mod q, sum_{i=2..n} (i-1)*alpha_i mod n),
    alpha_i = 1 iff x_i >= x_{i-1}."""
    n = len(x)
    a = sum(x) % q
    b = sum((i) * (1 if x[i] >= x[i - 1] else 0) for i in range(1, n)) % n
    return (a, b)


def dvt_syndrome(x, q):
    """Nguyen-Cai-Siegel differential VT: sum k*y_k mod qn, y_k=(x_k-x_{k+1}) mod q, x_{n+1}=0."""
    n = len(x)
    s = 0
    for k in range(1, n + 1):
        nxt = x[k] if k < n else 0
        s += k * ((x[k - 1] - nxt) % q)
    return s % (q * n)


def cosets(q, n, syn):
    d = {}
    for x in all_strings(q, n):
        d.setdefault(syn(x, q), []).append(idx(x, q))
    return d


# ---------------------------------------------------------------- exact MIS
class Timeout(Exception):
    pass


def exact_mis(adj, N, lb_set=None, time_limit=None, order=None, fake_lb=0):
    """Bitset branch and bound (Tomita/San Segundo style on the complement):
    bound = greedy partition of the candidate set into cliques of G.
    Returns (best_set, proved_optimal, nodes)."""
    t0 = time.time()
    if order is None:
        order = list(range(N))
    pos = {v: i for i, v in enumerate(order)}
    # relabel
    radj = [0] * N
    for v in range(N):
        m = 0
        for u in bits(adj[v]):
            m |= 1 << pos[u]
        radj[pos[v]] = m
    full = (1 << N) - 1
    nonadj = [full & ~radj[v] & ~(1 << v) for v in range(N)]
    if lb_set and not is_independent(lb_set, adj):
        raise ValueError("lb_set is not independent")
    best = [pos[v] for v in (lb_set or [])]
    state = {"best": list(best), "nodes": 0}
    if fake_lb > len(best):
        # search only for sets of size > fake_lb; if none is found (and the
        # search completes) this certifies alpha <= fake_lb.
        state["best"] = [-1] * fake_lb

    def expand(P, cur):
        state["nodes"] += 1
        if time_limit is not None and state["nodes"] % 2048 == 0 and time.time() - t0 > time_limit:
            raise Timeout
        # greedy clique cover
        ordv = []
        bnd = []
        unc = P
        k = 0
        while unc:
            k += 1
            Q = unc
            while Q:
                low = Q & -Q
                v = low.bit_length() - 1
                ordv.append(v)
                bnd.append(k)
                unc ^= low
                Q &= radj[v]
        for i in range(len(ordv) - 1, -1, -1):
            if len(cur) + bnd[i] <= len(state["best"]):
                return
            v = ordv[i]
            cur.append(v)
            newP = P & nonadj[v]
            if newP:
                expand(newP, cur)
            elif len(cur) > len(state["best"]):
                state["best"] = list(cur)
            cur.pop()
            P &= ~(1 << v)

    proved = True
    try:
        expand(full, [])
    except Timeout:
        proved = False
    if state["best"] and state["best"][0] == -1:
        return [], proved, state["nodes"]
    return sorted(order[v] for v in state["best"]), proved, state["nodes"]


# ---------------------------------------------------------------- local search
def local_search_mis(adj, N, seconds, seed, init=None):
    """Iterated local search: forced-insertion kicks + greedy completion,
    accepting non-worsening moves.  Returns (best independent set, iterations).
    The returned set is re-validated by the caller with is_independent."""
    rng = random.Random(seed)
    nb = [bits(adj[v]) for v in range(N)]
    inS = [False] * N
    tight = [0] * N
    log = []

    def add(v):
        inS[v] = True
        for u in nb[v]:
            tight[u] += 1
        log.append((1, v))

    def rem(v):
        inS[v] = False
        for u in nb[v]:
            tight[u] -= 1
        log.append((0, v))

    for v in (init or []):
        if not inS[v] and tight[v] == 0:
            add(v)
    free = [v for v in range(N) if not inS[v] and tight[v] == 0]
    rng.shuffle(free)
    for v in free:
        if tight[v] == 0:
            add(v)
    cur = sum(inS)
    best = [v for v in range(N) if inS[v]]
    t0 = time.time()
    it = 0
    while True:
        it += 1
        if it % 256 == 0 and time.time() - t0 > seconds:
            break
        del log[:]
        k = 1 if rng.random() < 0.7 else 2
        touched = set()
        for _ in range(k):
            v = rng.randrange(N)
            for _t in range(2):          # tournament: prefer low tightness
                u2 = rng.randrange(N)
                if inS[v] or (not inS[u2] and tight[u2] < tight[v]):
                    v = u2
            if inS[v]:
                continue
            for u in nb[v]:
                if inS[u]:
                    rem(u)
                    touched.add(u)
                    touched.update(nb[u])
            add(v)
        cand = [v for v in touched if not inS[v] and tight[v] == 0]
        rng.shuffle(cand)
        for v in cand:
            if tight[v] == 0 and not inS[v]:
                add(v)
        new = cur + sum(1 if op else -1 for op, _ in log)
        if new >= cur:
            cur = new
            if cur > len(best):
                best = [v for v in range(N) if inS[v]]
        else:
            ops = list(log)
            for op, v in reversed(ops):
                if op:
                    rem(v)
                else:
                    add(v)
    return best, it
