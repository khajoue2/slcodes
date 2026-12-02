#!/usr/bin/env python3
"""Independent checker for result_sl_n5_exact.json  (alpha_SL(4,5,1) = 17).

Shares NO code with solve_sl_n5_exact.py:
  * words are strings; the conflict graph is built from explicit edit
    generation (u ~ v iff a prefix of one word lies within Levenshtein
    distance 2 of the other word), not from the DP;
  * that graph is cross-checked on all 523,776 pairs against the project
    reference DP new_checks_2026-11-21/slcode.py::seqlev (imported read-only);
  * alphabet permutations act on strings; reversal is shown NOT to be a symmetry;
  * the 5-/6-subsets of block A are re-enumerated (ascending order) and every
    one must be S_3-equivalent to a representative listed in the certificate
    (covering check), and no independent 7-set may exist;
  * each listed case is re-proved with a different exact algorithm
    (decision procedure branching on a whole clique of a top-down greedy
    clique partition: "use one vertex of the clique, or none").

Checks, in order:
  C1 graph/reference agreement         C2 24 alphabet automorphisms, reversal not
  C3 codebook: 17 distinct words, all pairwise d_SL >= 3 (brute force, two definitions)
  C4 block A: no independent 7-set; counts match
  C5 covering of all independent 5-/6-sets of block A by the listed representatives
  C6 every 6-set rep: residual has no independent 12-set
  C7 every 5-set rep: residual has no independent 13-set
  C8 positive control: the decision procedure DOES find the 12-set extension
     of the known 17-word code (and correctly rejects 13)
  C9 pigeonhole arithmetic: 18 words in 4 blocks => max block >= 5; block alpha 6

Writes check_sl_n5_certificate_output.json.  Exit code 0 iff ALL_OK.
"""
import argparse
import itertools
import json
import multiprocessing as mp
import os
import sys
import time

ALPH = "ACGT"
N = 5
HERE = os.path.dirname(os.path.abspath(__file__))
CERT = os.path.join(HERE, "result_sl_n5_exact.json")
OUT = os.path.join(HERE, "check_sl_n5_certificate_output.json")
REF_DIR = os.path.normpath(os.path.join(HERE, "..", ".."))


def one_edit(s):
    """All strings at Levenshtein distance <= 1 from s (explicit generation)."""
    out = {s}
    for i in range(len(s) + 1):
        for c in ALPH:
            out.add(s[:i] + c + s[i:])
    for i in range(len(s)):
        out.add(s[:i] + s[i + 1:])
        for c in ALPH:
            out.add(s[:i] + c + s[i + 1:])
    return out


def two_edits(s):
    out = set()
    for x in one_edit(s):
        out |= one_edit(x)
    return out


def build_graph_by_generation():
    words = ["".join(p) for p in itertools.product(ALPH, repeat=N)]
    index = {w: i for i, w in enumerate(words)}
    nbr = [set() for _ in words]
    for i, u in enumerate(words):
        for x in two_edits(u):
            if len(x) > N:
                continue
            # every word v having x as a prefix satisfies lev(u, v[:len(x)]) <= 2
            for tail in itertools.product(ALPH, repeat=N - len(x)):
                j = index[x + "".join(tail)]
                if j != i:
                    nbr[i].add(j)
                    nbr[j].add(i)
    adj = [0] * len(words)
    for i, s in enumerate(nbr):
        m = 0
        for j in s:
            m |= 1 << j
        adj[i] = m
    return words, index, adj


def clique_partition_topdown(adj, P):
    """Greedy partition of P into cliques, scanning from the highest index."""
    cliques = []
    R = P
    while R:
        C = R
        members = 0
        while C:
            v = C.bit_length() - 1
            members |= 1 << v
            C &= adj[v] & ~(1 << v)
        cliques.append(members)
        R &= ~members
    return cliques


def has_independent_set(adj, P, k, stats):
    """Decide whether G[P] contains an independent set of size k (exact)."""
    stats[0] += 1
    if k <= 0:
        return True
    if P.bit_count() < k:
        return False
    cliques = clique_partition_topdown(adj, P)
    if len(cliques) < k:
        return False
    # branch on the smallest clique: an independent set uses <= 1 of its vertices
    C = min(cliques, key=int.bit_count)
    rest = P & ~C
    while C:
        v = C.bit_length() - 1
        C &= ~(1 << v)
        if has_independent_set(adj, rest & ~adj[v], k - 1, stats):
            return True
    return has_independent_set(adj, rest, k, stats)


_G = {}


def _init():
    words, index, adj = build_graph_by_generation()
    _G["adj"] = adj
    _G["outside_A"] = sum(1 << i for i, w in enumerate(words) if w[0] != "A")


def _job(args):
    chunk, need = args
    adj = _G["adj"]
    bad, nodes = [], 0
    for s in chunk:
        P = _G["outside_A"]
        for v in s:
            P &= ~adj[v]
        st = [0]
        if has_independent_set(adj, P, need, st):
            bad.append(s)
        nodes += st[0]
    return bad, nodes


def run(pool, reps, need, chunk=64):
    jobs = [(reps[i:i + chunk], need) for i in range(0, len(reps), chunk)]
    bad, nodes = [], 0
    for b, nd in pool.imap_unordered(_job, jobs):
        bad.extend(b)
        nodes += nd
    return bad, nodes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cert", default=CERT)
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    t0 = time.time()
    checks = {}

    def record(name, ok, detail):
        checks[name] = {"ok": bool(ok), "detail": detail}
        print(f"[{'OK' if ok else 'FAIL'}] {name}: {detail}", flush=True)

    with open(args.cert) as f:
        cert = json.load(f)
    ubc = cert["upper_bound_certificate"]
    target = ubc["target_excluded"]

    # ---- C1 graph
    words, index, adj = build_graph_by_generation()
    n = len(words)
    edges = sum(a.bit_count() for a in adj) // 2
    sys.path.insert(0, REF_DIR)
    import slcode  # project reference implementation (read-only import)
    tup = [tuple(ALPH.index(c) for c in w) for w in words]
    mism = 0
    for i in range(n):
        for j in range(i + 1, n):
            if (slcode.seqlev(tup[i], tup[j]) <= 2) != bool((adj[i] >> j) & 1):
                mism += 1
    record("C1_graph", mism == 0 and edges == cert["problem"]["sl_conflict_edges"] and n == 1024,
           f"{n} vertices, {edges} edges by edit generation; mismatches vs slcode.seqlev over all "
           f"{n*(n-1)//2} pairs: {mism}; certificate edge count {cert['problem']['sl_conflict_edges']}")

    # ---- C2 symmetries (acting on strings)
    def image_ok(fn):
        pm = [index[fn(w)] for w in words]
        for v in range(n):
            a, img = adj[v], 0
            while a:
                b = a.bit_length() - 1
                img |= 1 << pm[b]
                a &= ~(1 << b)
            if img != adj[pm[v]]:
                return False
        return True

    tables = [str.maketrans(ALPH, "".join(p)) for p in itertools.permutations(ALPH)]
    n_aut = sum(image_ok(lambda w, t=t: w.translate(t)) for t in tables)
    rev = image_ok(lambda w: w[::-1])
    record("C2_symmetry", n_aut == 24 and not rev,
           f"alphabet permutations that are automorphisms: {n_aut}/24; reversal is automorphism: {rev}")
    stab = [t for t in tables if "A".translate(t) == "A"]
    assert len(stab) == 6

    # ---- C3 codebook
    code = cert["codebook"]
    ok3 = (len(code) == cert["lower_bound"] == len(set(code))
           and all(len(w) == N and set(w) <= set(ALPH) for w in code))
    worst = 99
    for a, b in itertools.combinations(code, 2):
        d = slcode.seqlev(tuple(ALPH.index(c) for c in a), tuple(ALPH.index(c) for c in b))
        worst = min(worst, d)
        if d < 3 or (adj[index[a]] >> index[b]) & 1:
            ok3 = False
    record("C3_codebook", ok3, f"{len(code)} distinct words, min pairwise d_SL = {worst} "
                               f"(slcode.seqlev) and no edge in the generated graph")

    # ---- C4 / C5 block A enumeration and covering
    A_idx = [i for i, w in enumerate(words) if w[0] == "A"]
    reps6 = {tuple(s) for s in ubc["six_set_reps"]}
    reps5 = {tuple(s) for s in ubc["five_set_reps"]}
    counts = [0] * 9
    uncovered = [0]

    def canon(s):
        ws = [words[v] for v in s]
        return min(tuple(sorted(index[w.translate(t)] for w in ws)) for t in stab)

    def enum(start, cand, cur):
        counts[len(cur)] += 1
        if len(cur) == 5 and canon(cur) not in reps5:
            uncovered[0] += 1
        if len(cur) == 6 and canon(cur) not in reps6:
            uncovered[0] += 1
        for pos in range(start, len(A_idx)):
            v = A_idx[pos]
            if (cand >> v) & 1:
                cur.append(v)
                enum(pos + 1, cand & ~adj[v], cur)
                cur.pop()

    enum(0, sum(1 << v for v in A_idx), [])
    record("C4_block_A", counts[7] == 0 and counts[6] > 0
           and counts[:8] == ubc["block_A_independent_set_counts_by_size"],
           f"independent sets of B_A by size {counts[:8]} (no 7-set); matches certificate: "
           f"{counts[:8] == ubc['block_A_independent_set_counts_by_size']}")
    reps_valid = all(len(s) == 6 and all(words[v][0] == "A" for v in s) for s in reps6) and \
        all(len(s) == 5 and all(words[v][0] == "A" for v in s) for s in reps5)
    record("C5_covering", uncovered[0] == 0 and reps_valid,
           f"independent 5-/6-sets of B_A not S_3-equivalent to a listed representative: "
           f"{uncovered[0]} (of {counts[5]} + {counts[6]}); listed: {len(reps5)} + {len(reps6)}")

    # ---- C6 / C7 exhaustive re-proof of every case with the independent decision procedure
    need6, need5 = target - 6, target - 5
    with mp.Pool(args.workers, initializer=_init) as pool:
        t6 = time.time()
        bad6, nodes6 = run(pool, sorted(reps6), need6)
        record("C6_six_set_cases", not bad6,
               f"{len(reps6)} cases, need {need6}: cases with an extension {len(bad6)}; "
               f"nodes {nodes6}; {time.time()-t6:.1f}s")
        t5 = time.time()
        bad5, nodes5 = run(pool, sorted(reps5), need5)
        record("C7_five_set_cases", not bad5,
               f"{len(reps5)} cases, need {need5}: cases with an extension {len(bad5)}; "
               f"nodes {nodes5}; {time.time()-t5:.1f}s")

    # ---- C8 positive control on the known 17-word code
    by_letter = {c: [w for w in code if w[0] == c] for c in ALPH}
    big = max(ALPH, key=lambda c: len(by_letter[c]))
    swap = str.maketrans("A" + big, big + "A") if big != "A" else str.maketrans("", "")
    moved = [w.translate(swap) for w in code]
    s = [index[w] for w in moved if w[0] == "A"]
    others = [index[w] for w in moved if w[0] != "A"]
    P = sum(1 << i for i, w in enumerate(words) if w[0] != "A")
    for v in s:
        P &= ~adj[v]
    in_resid = all((P >> v) & 1 for v in others)
    yes = has_independent_set(adj, P, len(others), [0])
    no = has_independent_set(adj, P, len(others) + 1, [0])
    record("C8_positive_control", in_resid and yes and not no and canon(s) in (reps5 | reps6),
           f"known code relabelled so block A holds {len(s)} words; its {len(others)} other words lie in "
           f"the residual: {in_resid}; decision procedure finds size {len(others)}: {yes}; "
           f"size {len(others)+1}: {no}")

    # ---- C9 arithmetic of the argument
    blk_alpha = max(k for k in range(8) if counts[k])
    ok9 = (target == 18 and -(-target // 4) == 5 and blk_alpha == 6 and need6 == 12 and need5 == 13
           and ubc["need_given_six_set"] == need6 and ubc["need_given_five_set"] == need5
           and cert["upper_bound"] == target - 1 and cert["lower_bound"] == 17)
    record("C9_arithmetic", ok9,
           f"target {target}: max block count in [ceil({target}/4), block alpha] = [5, {blk_alpha}]; "
           f"needs ({need6}, {need5}); certificate bounds [{cert['lower_bound']}, {cert['upper_bound']}]")

    all_ok = all(c["ok"] for c in checks.values())
    out = {"certificate": os.path.basename(args.cert), "ALL_OK": all_ok,
           "verified_statement": "alpha_SL(q=4,n=5,t=1) = 17" if all_ok else None,
           "checks": checks, "workers": args.workers,
           "elapsed_seconds": round(time.time() - t0, 2), "python": sys.version.split()[0]}
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    print(f"ALL_OK = {all_ok}   wall {out['elapsed_seconds']}s   -> {OUT}", flush=True)
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
