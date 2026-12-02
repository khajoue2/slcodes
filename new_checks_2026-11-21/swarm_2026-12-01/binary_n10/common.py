"""Shared graph builders for q=2, n=10, t=1 (ball-disjointness and d_SL >= 3 conflict graphs).

Pure stdlib, no side effects on import.  Words are ints 0..2^n-1; the string form is
format(i, '0{n}b') with string index 0 = most significant bit.
Only the bit-complement is used as a symmetry (string reversal is NOT a symmetry).
"""
from __future__ import annotations

from typing import Dict, List, Set

N_LEN = 10


def w2s(i: int, n: int = N_LEN) -> str:
    return format(i, "0%db" % n)


def edits1(w: str) -> Set[str]:
    """All strings within <= 1 edit (ins/del/sub) of w, binary alphabet."""
    out = {w}
    L = len(w)
    for i in range(L):
        out.add(w[:i] + w[i + 1:])
        out.add(w[:i] + ("1" if w[i] == "0" else "0") + w[i + 1:])
    for i in range(L + 1):
        out.add(w[:i] + "0" + w[i:])
        out.add(w[:i] + "1" + w[i:])
    return out


def ball1(w: str) -> Set[str]:
    """Fixed-window read ball B_1(w): <=1 edit, then truncate / adversarially pad to len(w)."""
    n = len(w)
    B: Set[str] = set()
    for x in edits1(w):
        if len(x) >= n:
            B.add(x[:n])
        else:
            pad = n - len(x)
            for p in range(1 << pad):
                B.add(x + format(p, "0%db" % pad))
    return B


def build_ball_graph(n: int = N_LEN):
    """Return (adj bitmasks of the conflict graph, windows dict window->list of word ints)."""
    N = 1 << n
    owners: Dict[str, List[int]] = {}
    for i in range(N):
        for y in ball1(w2s(i, n)):
            owners.setdefault(y, []).append(i)
    adj = [0] * N
    for ws in owners.values():
        m = 0
        for i in ws:
            m |= 1 << i
        for i in ws:
            adj[i] |= m
    for i in range(N):
        adj[i] &= ~(1 << i)
    return adj, owners


def build_sl_graph(n: int = N_LEN):
    """Conflict graph of d_SL(u,v) <= 2 on {0,1}^n (adj bitmasks).

    d_SL(u,v) = min(min_j lev(u, v[:j]), min_i lev(u[:i], v)); a value <= 2 forces the
    prefix length to be in {n-2, n-1, n}.
    """
    N = 1 << n
    pref: Dict[str, List[int]] = {}
    for i in range(N):
        s = w2s(i, n)
        for L in (n - 2, n - 1, n):
            pref.setdefault(s[:L], []).append(i)
    adj = [0] * N
    for i in range(N):
        e2: Set[str] = set()
        for x in edits1(w2s(i, n)):
            e2 |= edits1(x)
        m = 0
        for x in e2:
            if n - 2 <= len(x) <= n:
                for v in pref.get(x, ()):
                    m |= 1 << v
        adj[i] |= m
        mm = m
        while mm:
            lb = mm & -mm
            adj[lb.bit_length() - 1] |= 1 << i
            mm ^= lb
    for i in range(N):
        adj[i] &= ~(1 << i)
    return adj


def build_graph(kind: str, n: int = N_LEN):
    if kind == "ball":
        return build_ball_graph(n)[0]
    if kind == "sl":
        return build_sl_graph(n)
    raise ValueError(kind)


def bits(m: int) -> List[int]:
    out = []
    while m:
        lb = m & -m
        out.append(lb.bit_length() - 1)
        m ^= lb
    return out


def seqlev(a: str, b: str) -> int:
    """Reference O(n^2) DP for the sequence-Levenshtein distance (used for self-tests)."""
    la, lb = len(a), len(b)
    D = [[0] * (lb + 1) for _ in range(la + 1)]
    for i in range(la + 1):
        D[i][0] = i
    for j in range(lb + 1):
        D[0][j] = j
    for i in range(1, la + 1):
        for j in range(1, lb + 1):
            D[i][j] = min(D[i - 1][j] + 1, D[i][j - 1] + 1, D[i - 1][j - 1] + (a[i - 1] != b[j - 1]))
    return min(min(D[la]), min(D[i][lb] for i in range(la + 1)))


if __name__ == "__main__":
    import random
    import time

    t0 = time.time()
    adjb, owners = build_ball_graph()
    eb = sum(bin(a).count("1") for a in adjb) // 2
    adjs = build_sl_graph()
    es = sum(bin(a).count("1") for a in adjs) // 2
    N = 1 << N_LEN
    comp = N - 1
    # complement automorphism check on both adjacency bitsets
    ok_c = True
    for g in (adjb, adjs):
        for i in range(N):
            img = 0
            for j in bits(g[i]):
                img |= 1 << (j ^ comp)
            if img != g[i ^ comp]:
                ok_c = False
    sub = all((adjs[i] & ~adjb[i]) == 0 for i in range(N))
    rng = random.Random(1)
    bad = 0
    for _ in range(20000):
        u, v = rng.randrange(N), rng.randrange(N)
        if u == v:
            continue
        if (seqlev(w2s(u), w2s(v)) <= 2) != bool((adjs[u] >> v) & 1):
            bad += 1
    print("ball_edges", eb, "sl_edges", es, "sl_subset_of_ball", sub,
          "complement_automorphism", ok_c, "sl_dp_mismatches_20000", bad,
          "windows", len(owners), "secs", round(time.time() - t0, 2))
