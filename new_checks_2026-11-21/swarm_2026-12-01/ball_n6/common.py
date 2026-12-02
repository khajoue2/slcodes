"""Shared helpers for alpha_ball(q=4, n=6, t=1) bounds. Pure stdlib; no side effects on import.

Vertices are words of {0,1,2,3}^6 (optionally restricted to max homopolymer run <= h).
Two words conflict iff their fixed-window read balls (reference slcode.sl_ball) intersect.
"""
import itertools
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import slcode  # reference implementation (new_checks_2026-11-21/slcode.py)  # noqa: E402

Q, N_LEN = 4, 6
ALPH = "ACGT"


def w2s(w):
    return "".join(ALPH[a] for a in w)


def s2w(s):
    return tuple(ALPH.index(c) for c in s)


def build_words(max_h=None):
    ws = [w for w in itertools.product(range(Q), repeat=N_LEN)]
    if max_h is not None:
        ws = [w for w in ws if slcode.maxrun(w) <= max_h]
    return ws


def build_conflict_graph(words):
    """adj[i] = bitmask of j != i with sl_ball(words[i]) & sl_ball(words[j]) nonempty."""
    balls = [slcode.sl_ball(w, N_LEN) for w in words]
    by_window = {}
    for i, B in enumerate(balls):
        bit = 1 << i
        for y in B:
            by_window[y] = by_window.get(y, 0) | bit
    adj = []
    for i, B in enumerate(balls):
        m = 0
        for y in B:
            m |= by_window[y]
        adj.append(m & ~(1 << i))
    return adj, balls, by_window


def bits(m):
    out = []
    while m:
        l = m & -m
        out.append(l.bit_length() - 1)
        m ^= l
    return out


def all_perms():
    return list(itertools.permutations(range(Q)))


def vertex_perm(words, p):
    idx = {w: i for i, w in enumerate(words)}
    return [idx[tuple(p[a] for a in w)] for w in words]


def is_automorphism(adj, vp):
    for v, m in enumerate(adj):
        img = 0
        for u in bits(m):
            img |= 1 << vp[u]
        if img != adj[vp[v]]:
            return False
    return True


def group_closure(gens):
    ident = tuple(range(Q))
    G = {ident}
    frontier = [ident]
    while frontier:
        nxt = []
        for g in frontier:
            for h in gens:
                c = tuple(h[g[a]] for a in range(Q))
                if c not in G:
                    G.add(c)
                    nxt.append(c)
        frontier = nxt
    return sorted(G)


def orbits_of(words, perms):
    vps = [vertex_perm(words, p) for p in perms]
    oid = [-1] * len(words)
    orbs = []
    for v in range(len(words)):
        if oid[v] < 0:
            o = sorted({vp[v] for vp in vps})
            for u in o:
                oid[u] = len(orbs)
            orbs.append(o)
    return oid, orbs
