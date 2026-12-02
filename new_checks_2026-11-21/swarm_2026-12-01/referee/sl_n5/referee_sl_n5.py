#!/usr/bin/env python3
"""Referee re-computation of alpha_SL(q=4, n=5, t=1).

Imports NOTHING from swarm_2026-12-01/sl_n5/ and does not read its JSON for
any step of the proof (the JSON is only opened at the very end, for a
report-only comparison of counts).  The only project import is the reference
distance new_checks_2026-11-21/slcode.py::seqlev.

Argument re-established here (written by the referee):
  Let I be independent in G (u~v iff d_SL(u,v) <= 2), |I| >= 18.  Partition
  the 1024 words into 4 blocks by first letter.  Some block x holds
  m >= ceil(18/4) = 5 words of I.  s = I n B_x is an independent set of B_x;
  alpha(B_x) = 6 (stage S2), so |s| in {5, 6} and s contains... no: s IS an
  independent set of size exactly 5 or 6.  I \\ s lies in
  R(s) = {v not in B_x, v non-adjacent to all of s} and has >= 18 - |s| words.
  So it suffices that for EVERY block x and EVERY independent 5-set s of B_x,
  G[R(s)] has no independent 13-set, and for every independent 6-set no 12-set.
  (No maximality of the block is needed; dropping it only weakens the cases.)

Stages:
  S1  graph from slcode.seqlev; sampled check of seqlev against a from-scratch
      prefix-Levenshtein definition; alphabet perms are automorphisms, reversal is not
  S2  per-block enumeration of independent sets (all 4 blocks, no symmetry)
  S3  lower bound: the 17-word codebook (hard-coded below, checked pairwise)
  S4  sanity of the search: brute-force comparison on random small subgraphs,
      positive control on the 17-code
  S5  m = 6: ALL independent 6-sets of ALL four blocks (no symmetry at all)
  S6  m = 5: by default one representative per S_3-orbit in block A (referee's
      own canonical form).  --no-s3 does every 5-set of block A;
      --all-blocks does every 5-set of every block (symmetry-free proof);
      --sample K additionally does K random 5-sets from blocks C, G, T.

Search algorithm (differs from both author programs): decision procedure
branching include/exclude on a maximum-degree vertex, pruned by a bottom-up
greedy clique cover that stops as soon as k cliques are seen.
Vertex indexing also differs: first letter is the LEAST significant digit.
"""
import argparse
import itertools
import json
import multiprocessing as mp
import os
import random
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
REF_DIR = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
AUTHOR_JSON = os.path.normpath(os.path.join(HERE, "..", "..", "sl_n5", "result_sl_n5_exact.json"))
ALPH = "ACGT"
N = 5
NV = 4 ** N

CODE17 = ["AAAAT", "AACGC", "ACTGA", "ATTTT", "CAGGA", "CATCC", "CCACA", "CGTGT", "GATAG",
          "GCCCG", "GGCTT", "GGGGG", "GTCAA", "TCTCT", "TGCGA", "TTACC", "TTGGT"]

ADJ = []          # filled in main before the pool forks
BLOCKMASK = []


def word(i):
    return tuple((i >> (2 * p)) & 3 for p in range(N))


def idx(w):
    return sum(c << (2 * p) for p, c in enumerate(w))


def plain_lev(a, b):
    memo = {}

    def f(i, j):
        if i == 0 or j == 0:
            return i + j
        key = (i, j)
        if key not in memo:
            memo[key] = min(f(i - 1, j) + 1, f(i, j - 1) + 1, f(i - 1, j - 1) + (a[i - 1] != b[j - 1]))
        return memo[key]
    return f(len(a), len(b))


def dsl_from_scratch(a, b):
    """min over prefixes: lev(a[:i], b) and lev(a, b[:j])."""
    return min(min(plain_lev(a[:i], b) for i in range(len(a) + 1)),
               min(plain_lev(a, b[:j]) for j in range(len(b) + 1)))


def exists_is(P, k, st):
    """Is there an independent set of size k inside vertex mask P?"""
    st[0] += 1
    if k <= 0:
        return True
    if P.bit_count() < k:
        return False
    adj = ADJ
    R = P
    cnt = 0
    while R and cnt < k:
        cnt += 1
        low = R & -R
        R ^= low
        C = R & adj[low.bit_length() - 1]
        while C:
            l2 = C & -C
            R ^= l2
            C &= adj[l2.bit_length() - 1]
    if cnt < k:
        return False
    bestv, bestd = -1, -1
    T = P
    while T:
        low = T & -T
        T ^= low
        v = low.bit_length() - 1
        d = (adj[v] & P).bit_count()
        if d > bestd:
            bestd, bestv = d, v
    if bestd == 0:
        return True
    bit = 1 << bestv
    if exists_is(P & ~adj[bestv] & ~bit, k - 1, st):
        return True
    return exists_is(P & ~bit, k, st)


def brute_alpha(verts):
    best = 0

    def rec(i, chosen_mask, size):
        nonlocal best
        if size > best:
            best = size
        for j in range(i, len(verts)):
            v = verts[j]
            if not (ADJ[v] & chosen_mask):
                rec(j + 1, chosen_mask | (1 << v), size + 1)
    rec(0, 0, 0)
    return best


def residual(s, blk):
    P = ((1 << NV) - 1) & ~BLOCKMASK[blk]
    for v in s:
        P &= ~ADJ[v]
    return P


def _job(args):
    chunk, need = args
    bad, nodes, maxres = [], 0, 0
    for blk, s in chunk:
        P = residual(s, blk)
        maxres = max(maxres, P.bit_count())
        st = [0]
        if exists_is(P, need, st):
            bad.append((blk, s))
        nodes += st[0]
    return bad, nodes, maxres


def run(pool, cases, need, chunk=50):
    jobs = [(cases[i:i + chunk], need) for i in range(0, len(cases), chunk)]
    bad, nodes, maxres = [], 0, 0
    for b, nd, mr in pool.imap_unordered(_job, jobs):
        bad.extend(b)
        nodes += nd
        maxres = max(maxres, mr)
    return bad, nodes, maxres


def enum_block(blk):
    """All independent sets of block blk of size 5 and 6; counts by size."""
    verts = [v for v in range(NV) if v & 3 == blk]
    counts = [0] * 10
    five, six = [], []

    def rec(pos, forb, cur):
        k = len(cur)
        counts[k] += 1
        if k == 5:
            five.append(tuple(cur))
        elif k == 6:
            six.append(tuple(cur))
        for p in range(pos, len(verts)):
            v = verts[p]
            if not (forb >> v) & 1:
                cur.append(v)
                rec(p + 1, forb | ADJ[v], cur)
                cur.pop()
    rec(0, 0, [])
    return counts, five, six


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--no-s3", action="store_true", help="all 5-sets of block A, no S_3 reduction")
    ap.add_argument("--all-blocks", action="store_true", help="all 5-sets of all 4 blocks (symmetry-free)")
    ap.add_argument("--sample", type=int, default=3000, help="random 5-sets from blocks C,G,T")
    ap.add_argument("--seed", type=int, default=20261201)
    ap.add_argument("--out", default=os.path.join(HERE, "referee_sl_n5_output.json"))
    args = ap.parse_args()
    assert args.workers <= 3
    t0 = time.time()
    rep = {"args": vars(args).copy()}
    ok_all = True

    def note(name, ok, detail):
        nonlocal ok_all
        ok_all &= bool(ok)
        rep[name] = {"ok": bool(ok), "detail": detail}
        print(f"[{'OK' if ok else 'FAIL'}] {name}: {detail}  (t={time.time()-t0:.0f}s)", flush=True)

    sys.path.insert(0, REF_DIR)
    import slcode

    # ---------------- S1 graph
    W = [word(i) for i in range(NV)]
    assert all(idx(W[i]) == i for i in range(NV))
    adj = [0] * NV
    for i in range(NV):
        for j in range(i + 1, NV):
            if slcode.seqlev(W[i], W[j]) <= 2:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    ADJ.extend(adj)
    BLOCKMASK.extend(sum(1 << v for v in range(NV) if v & 3 == b) for b in range(4))
    edges = sum(a.bit_count() for a in adj) // 2
    rng = random.Random(args.seed)
    mism = 0
    for _ in range(4000):
        a, b = W[rng.randrange(NV)], W[rng.randrange(NV)]
        if slcode.seqlev(a, b) != dsl_from_scratch(a, b):
            mism += 1
    for la in range(0, 4):  # unequal lengths too
        for a in itertools.product(range(4), repeat=la):
            for b in itertools.product(range(4), repeat=3):
                if slcode.seqlev(a, b) != dsl_from_scratch(a, b) or slcode.seqlev(a, b) != slcode.seqlev(b, a):
                    mism += 1
    note("S1a_graph", mism == 0, f"{NV} vertices, {edges} edges from slcode.seqlev; seqlev vs from-scratch "
         f"prefix-Levenshtein mismatches (4000 random n=5 pairs + all pairs of lengths <=3 x 3): {mism}")

    def is_aut(pm):
        for v in range(NV):
            a, img = adj[v], 0
            while a:
                low = a & -a
                a ^= low
                img |= 1 << pm[low.bit_length() - 1]
            if img != adj[pm[v]]:
                return False
        return True

    perms = list(itertools.permutations(range(4)))
    pmaps = {p: [idx(tuple(p[c] for c in w)) for w in W] for p in perms}
    naut = sum(is_aut(pm) for pm in pmaps.values())
    rev = is_aut([idx(w[::-1]) for w in W])
    rev_witness = None
    if not rev:
        for i in range(NV):
            for j in range(i + 1, NV):
                e1 = (adj[i] >> j) & 1
                e2 = (adj[idx(W[i][::-1])] >> idx(W[j][::-1])) & 1
                if e1 != e2:
                    rev_witness = ("".join(ALPH[c] for c in W[i]), "".join(ALPH[c] for c in W[j]),
                                   slcode.seqlev(W[i], W[j]), slcode.seqlev(W[i][::-1], W[j][::-1]))
                    break
            if rev_witness:
                break
    note("S1b_symmetry", naut == 24 and not rev,
         f"alphabet permutations that are automorphisms {naut}/24; reversal automorphism: {rev}; "
         f"reversal witness (u, v, d_SL, d_SL of reversals): {rev_witness}")

    # ---------------- S2 block enumeration, all four blocks
    blocks = [enum_block(b) for b in range(4)]
    cts = [b[0][:8] for b in blocks]
    note("S2_blocks", all(c[7] == 0 and c[6] > 0 for c in cts) and all(c == cts[0] for c in cts),
         f"independent sets by size, block A: {cts[0]}; blocks C,G,T identical: "
         f"{all(c == cts[0] for c in cts)}; no 7-set in any block: {all(c[7] == 0 for c in cts)}")

    # ---------------- S3 lower bound
    cw = [tuple(ALPH.index(c) for c in w) for w in CODE17]
    dmin = min(slcode.seqlev(a, b) for a, b in itertools.combinations(cw, 2))
    dmin2 = min(dsl_from_scratch(a, b) for a, b in itertools.combinations(cw, 2))
    note("S3_lower_bound", len(set(CODE17)) == 17 and dmin >= 3 and dmin2 >= 3
         and all(len(w) == 5 for w in CODE17),
         f"17 distinct words; min pairwise d_SL = {dmin} (slcode.seqlev), {dmin2} (from scratch)")

    # ---------------- S4 search sanity
    bad_cmp = 0
    ntest = 400
    for _ in range(ntest):
        verts = rng.sample(range(NV), rng.randint(8, 30))
        a = brute_alpha(verts)
        P = sum(1 << v for v in verts)
        if not exists_is(P, a, [0]) or exists_is(P, a + 1, [0]):
            bad_cmp += 1
    by = {b: [idx(w) for w in cw if w[0] == b] for b in range(4)}
    big = max(range(4), key=lambda b: len(by[b]))
    s = tuple(sorted(by[big]))
    others = [idx(w) for w in cw if w[0] != big]
    P = residual(s, big)
    pc = (all((P >> v) & 1 for v in others) and exists_is(P, len(others), [0])
          and not exists_is(P, len(others) + 1, [0]))
    note("S4_search_sanity", bad_cmp == 0 and pc,
         f"decision procedure vs brute-force alpha on {ntest} random induced subgraphs (8-30 vertices): "
         f"{bad_cmp} disagreements; positive control: 17-code has {len(s)} words in block {ALPH[big]}, "
         f"search finds the {len(others)}-extension and rejects {len(others)+1}: {pc}")

    # ---------------- S5 / S6
    stabA = [pmaps[p] for p in perms if p[0] == 0]
    assert len(stabA) == 6 and all(all(pm[v] & 3 == 0 for v in range(0, NV, 4)) for pm in stabA)

    def canon(s):
        return min(tuple(sorted(pm[v] for v in s)) for pm in stabA)

    fiveA = blocks[0][1]
    orb = {}
    for s in fiveA:
        orb.setdefault(canon(s), 0)
        orb[canon(s)] += 1
    reps5 = sorted(orb)
    six_orb = {canon(s) for s in blocks[0][2]}
    assert sum(orb.values()) == len(fiveA) and all(c in (1, 2, 3, 6) for c in orb.values())

    cases6 = [(b, s) for b in range(4) for s in blocks[b][2]]
    if args.all_blocks:
        cases5 = [(b, s) for b in range(4) for s in blocks[b][1]]
        scope5 = "ALL independent 5-sets of ALL four blocks (no symmetry used)"
    elif args.no_s3:
        cases5 = [(0, s) for s in fiveA]
        scope5 = "ALL independent 5-sets of block A (S_4 used for block choice, S_3 not used)"
    else:
        cases5 = [(0, s) for s in reps5]
        scope5 = "one representative per S_3-orbit of independent 5-sets of block A"
    sample = []
    if args.sample and not args.all_blocks:
        pool5 = [(b, s) for b in (1, 2, 3) for s in blocks[b][1]]
        sample = rng.sample(pool5, min(args.sample, len(pool5)))

    with mp.get_context("fork").Pool(args.workers) as pool:
        t = time.time()
        bad6, nodes6, mr6 = run(pool, cases6, 12)
        note("S5_six_sets", not bad6,
             f"ALL {len(cases6)} independent 6-sets of all four blocks (no symmetry; {len(six_orb)} S_3-orbits "
             f"in block A): cases whose residual has an independent 12-set: {len(bad6)}; nodes {nodes6}; "
             f"max residual {mr6}; {time.time()-t:.1f}s")
        t = time.time()
        bad5, nodes5, mr5 = run(pool, cases5, 13)
        note("S6_five_sets", not bad5,
             f"{scope5}: {len(cases5)} cases; residual has an independent 13-set in {len(bad5)}; "
             f"nodes {nodes5}; max residual {mr5}; {time.time()-t:.1f}s"
             + (f"; first offending case {bad5[0]}" if bad5 else ""))
        if sample:
            t = time.time()
            bads, nodess, _ = run(pool, sample, 13)
            note("S6b_sample_other_blocks", not bads,
                 f"{len(sample)} random independent 5-sets from blocks C,G,T (no symmetry): "
                 f"13-set extensions {len(bads)}; nodes {nodess}; {time.time()-t:.1f}s")
        # control: with need-1 the same pipeline must report extensions somewhere
        t = time.time()
        ctl = [(0, s) for s in reps5[:1500]]
        badc, _, _ = run(pool, ctl, 12)
        note("S6c_control_need12", len(badc) > 0,
             f"same pipeline with need 12 on first {len(ctl)} 5-set reps: {len(badc)} cases extend "
             f"(must be > 0, else the pipeline could not detect a 17-code); {time.time()-t:.1f}s")

    # ---------------- report-only comparison with the author's JSON
    try:
        with open(AUTHOR_JSON) as f:
            aj = json.load(f)
        u = aj["upper_bound_certificate"]

        def conv(v):  # author index: first letter most significant
            return idx(tuple((v >> (2 * (N - 1 - p))) & 3 for p in range(N)))
        a5 = {canon(tuple(conv(v) for v in s)) for s in u["five_set_reps"]}
        a6 = {canon(tuple(conv(v) for v in s)) for s in u["six_set_reps"]}
        rep["compare_author"] = {
            "author_counts": u["block_A_independent_set_counts_by_size"], "referee_counts": cts[0],
            "five_orbits_author": len(a5), "five_orbits_referee": len(reps5), "same_orbit_sets_5": a5 == set(reps5),
            "six_orbits_author": len(a6), "six_orbits_referee": len(six_orb), "same_orbit_sets_6": a6 == six_orb,
            "edges_author": aj["problem"]["sl_conflict_edges"], "edges_referee": edges,
            "author_codebook_equals_CODE17": sorted(aj["codebook"]) == sorted(CODE17)}
        print("compare_author:", rep["compare_author"], flush=True)
    except Exception as e:  # report-only
        rep["compare_author"] = {"error": repr(e)}

    rep["ALL_OK"] = ok_all
    rep["elapsed_seconds"] = round(time.time() - t0, 1)
    with open(args.out, "w") as f:
        json.dump(rep, f, indent=1, default=str)
    print(f"ALL_OK = {ok_all}  wall {rep['elapsed_seconds']}s -> {args.out}", flush=True)
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()
