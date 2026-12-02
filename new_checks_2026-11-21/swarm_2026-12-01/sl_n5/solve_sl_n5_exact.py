#!/usr/bin/env python3
"""Exact alpha_SL(q=4, n=5, t=1), unconstrained, by first-letter decomposition.

Graph G: vertices {A,C,G,T}^5, edge u~v iff d_SL(u,v) <= 2.  alpha_SL = alpha(G).

Upper-bound argument (every step is exhaustive and re-checked by
check_sl_n5_certificate.py with independent code):

  Let I be an independent set with |I| >= TARGET (= 18).  Let c_x = |I n B_x|,
  B_x = words starting with letter x.  Some letter has c_x >= ceil(18/4) = 5.
  Alphabet permutations are automorphisms of G (verified here on the adjacency
  bitsets), so w.l.o.g. the block with the MAXIMUM count m is B_A, and the
  stabiliser S_3 of A (permutations of C,G,T) may still be applied.
    (i)   B_A has no independent 7-set (exhaustive enumeration), so m in {5,6}.
    (ii)  m = 6: I n B_A is one of the independent 6-sets of B_A (S_3-orbit
          representatives suffice); the other >= 12 words lie in
          R(s) = {v not in B_A : v non-adjacent to every word of s}.
    (iii) m = 5: I n B_A is an independent 5-set; the other >= 13 words lie in R(s).
  For every orbit representative s an exact branch-and-bound proves
  alpha(G[R(s)]) < need.  Hence no independent set of size 18 exists.

Pure Python 3.12 stdlib.  Writes result_sl_n5_exact.json next to this file.
"""
import argparse
import itertools
import json
import multiprocessing as mp
import os
import sys
import time

Q, N, T = 4, 5, 1
ALPH = "ACGT"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "result_sl_n5_exact.json")
PRIOR = os.path.join(HERE, "..", "..", "result_open_problems.json")


def seqlev(a, b):
    """Sequence-Levenshtein distance (trailing indels free), rolling-row DP."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    lastcol = [prev[lb]]
    for i in range(1, la + 1):
        cur = [i] + [0] * lb
        ai = a[i - 1]
        for j in range(1, lb + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ai != b[j - 1]))
        prev = cur
        lastcol.append(cur[lb])
    return min(min(prev), min(lastcol))


def build_graph():
    words = list(itertools.product(range(Q), repeat=N))
    n = len(words)
    adj = [0] * n
    for i in range(n):
        wi = words[i]
        for j in range(i + 1, n):
            if seqlev(wi, words[j]) <= 2 * T:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return words, adj


def is_automorphism(adj, pm):
    for v, a in enumerate(adj):
        img = 0
        while a:
            low = a & -a
            img |= 1 << pm[low.bit_length() - 1]
            a ^= low
        if img != adj[pm[v]]:
            return False
    return True


def mis_exceeds(adj, P, lb):
    """Exact search: return (best_size, best_set_or_None, nodes) where best_size
    is max(lb, alpha(G[P])) and best_set is given iff alpha(G[P]) > lb.
    Bound: sequential greedy clique cover of the candidate set."""
    best = [lb, None]
    nodes = [0]

    def rec(P, size, cur):
        nodes[0] += 1
        order = []
        k = 0
        R = P
        while R:
            k += 1
            C = R
            while C:
                v = (C & -C).bit_length() - 1
                R &= ~(1 << v)
                C &= adj[v]
                order.append((v, k))
        for v, k in reversed(order):
            if size + k <= best[0]:
                return
            cur.append(v)
            NP = P & ~adj[v] & ~(1 << v)
            if NP:
                rec(NP, size + 1, cur)
            elif size + 1 > best[0]:
                best[0] = size + 1
                best[1] = list(cur)
            cur.pop()
            P &= ~(1 << v)

    if P:
        rec(P, 0, [])
    return best[0], best[1], nodes[0]


_G = {}


def _init():
    words, adj = build_graph()
    _G["adj"] = adj
    _G["rest"] = ((1 << len(words)) - 1) & ~((1 << Q ** (N - 1)) - 1)


def _job(args):
    chunk, need = args
    adj, rest = _G["adj"], _G["rest"]
    out = []
    for s in chunk:
        P = rest
        for v in s:
            P &= ~adj[v]
        size, code, nodes = mis_exceeds(adj, P, need - 1)
        out.append((list(s), P.bit_count(), nodes, code))
    return out


def run_cases(pool, reps, need, chunk=64):
    jobs = [(reps[i:i + chunk], need) for i in range(0, len(reps), chunk)]
    res = []
    for part in pool.imap(_job, jobs):
        res.extend(part)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--target", type=int, default=18,
                    help="prove no independent set of this size exists")
    ap.add_argument("--no-control", action="store_true")
    ap.add_argument("--out", default=OUT)
    args = ap.parse_args()
    t_start = time.time()
    words, adj = build_graph()
    n = len(words)
    idx = {w: i for i, w in enumerate(words)}
    edges = sum(a.bit_count() for a in adj) // 2
    print(f"graph: {n} vertices, {edges} edges  ({time.time()-t_start:.1f}s)", flush=True)

    # --- symmetries: all 24 alphabet permutations; reversal must NOT be used
    perms = list(itertools.permutations(range(Q)))
    pmaps = {p: [idx[tuple(p[c] for c in w)] for w in words] for p in perms}
    sym_ok = all(is_automorphism(adj, pm) for pm in pmaps.values())
    rev_map = [idx[w[::-1]] for w in words]
    rev_is_aut = is_automorphism(adj, rev_map)
    print(f"all 24 alphabet permutations are automorphisms: {sym_ok}; "
          f"reversal is an automorphism: {rev_is_aut}", flush=True)
    assert sym_ok
    stab = [pmaps[p] for p in perms if p[0] == 0]  # S_3 fixing letter A

    # --- block B_A = indices 0..255 (words are in lexicographic order)
    nA = Q ** (N - 1)
    assert all((words[i][0] == 0) == (i < nA) for i in range(n))
    PA = (1 << nA) - 1
    counts = [0] * 9
    sets = {5: [], 6: [], 7: []}

    def rec(P, cur):
        counts[len(cur)] += 1
        if len(cur) >= 5:
            sets[min(len(cur), 7)].append(tuple(cur))
        while P:
            v = P.bit_length() - 1
            P &= ~(1 << v)
            cur.append(v)
            rec(P & ~adj[v], cur)
            cur.pop()

    rec(PA, [])
    assert not sets[7], "B_A has an independent 7-set"
    print(f"independent sets in B_A by size: {counts[:8]}", flush=True)

    def orbit_reps(L):
        seen, out = set(), []
        for s in L:
            c = min(tuple(sorted(pm[v] for v in s)) for pm in stab)
            if c not in seen:
                seen.add(c)
                out.append(c)
        return sorted(out)

    reps6, reps5 = orbit_reps(sets[6]), orbit_reps(sets[5])
    print(f"S_3-orbit representatives: {len(reps6)} six-sets, {len(reps5)} five-sets", flush=True)

    target = args.target
    need6, need5 = target - 6, target - 5
    t0 = time.time()
    with mp.Pool(args.workers, initializer=_init) as pool:
        r6 = run_cases(pool, reps6, need6)
        r5 = run_cases(pool, reps5, need5)
        t_search = time.time() - t0
        found = [(s, code) for s, _, _, code in r6 + r5 if code is not None]
        nodes6 = sum(x[2] for x in r6)
        nodes5 = sum(x[2] for x in r5)
        print(f"target {target}: m=6 cases {len(r6)} (need {need6}), nodes {nodes6}; "
              f"m=5 cases {len(r5)} (need {need5}), nodes {nodes5}; "
              f"extensions found: {len(found)}; search {t_search:.1f}s", flush=True)

        # --- positive control: same machinery with target-1 must FIND a code
        control = None
        if not args.no_control and not found:
            tc = time.time()
            c6 = run_cases(pool, reps6, need6 - 1)
            c5 = run_cases(pool, reps5[:2000], need5 - 1)
            hits6 = sum(1 for x in c6 if x[3] is not None)
            hits5 = sum(1 for x in c5 if x[3] is not None)
            ex = next(((s, code) for s, _, _, code in c6 + c5 if code is not None), None)
            control = {"target": target - 1, "six_set_cases_with_extension": hits6,
                       "five_set_cases_tested": len(c5),
                       "five_set_cases_with_extension": hits5,
                       "example_code": None, "elapsed_seconds": round(time.time() - tc, 2)}
            if ex:
                code = sorted(list(ex[0]) + ex[1])
                assert all(not (adj[u] >> v) & 1 for u in code for v in code if u != v)
                control["example_code"] = ["".join(ALPH[c] for c in words[v]) for v in code]
            print(f"positive control (target {target-1}): {hits6} six-set and {hits5} of "
                  f"{len(c5)} five-set cases extend; example size "
                  f"{len(control['example_code'] or [])}", flush=True)

    def tostr(v):
        return "".join(ALPH[c] for c in words[v])

    # --- lower bound codebook, re-verified by brute-force pairwise d_SL
    lb_code, lb_src = None, None
    if found:
        s, code = found[0]
        lb_code = sorted(tostr(v) for v in list(s) + code)
        lb_src = "this run (extension found)"
    else:
        try:
            with open(PRIOR) as f:
                lb_code = json.load(f)["task2_q4_open_problems"]["q4_n5_t1_unconstrained_sl"]["code"]
            lb_src = "new_checks_2026-11-21/result_open_problems.json : task2_q4_open_problems.q4_n5_t1_unconstrained_sl.code (read-only)"
        except Exception as e:
            print("could not read prior code:", e)
            if control and control["example_code"]:
                lb_code, lb_src = control["example_code"], "positive control of this run"
    lb, mind = 0, None
    if lb_code:
        wt = [tuple(ALPH.index(c) for c in w) for w in lb_code]
        assert len(set(wt)) == len(wt) and all(len(w) == N for w in wt)
        mind = min(seqlev(a, b) for a, b in itertools.combinations(wt, 2))
        assert mind >= 2 * T + 1, "codebook fails d_SL >= 3"
        lb = len(lb_code)
        print(f"lower bound {lb}: codebook from {lb_src}, min pairwise d_SL = {mind}", flush=True)

    ub = target - 1 if not found else None
    status = "CERTIFIED" if (ub is not None and ub == lb) else "BEST-FOUND"
    result = {
        "problem": {"q": Q, "n": N, "t": T, "constraint": "none",
                    "mode": "fullread / sequence-Levenshtein d_SL >= 3",
                    "ambient_size": n, "sl_conflict_edges": edges},
        "method": {"solver": "pure-Python first-letter decomposition + greedy-clique-cover BnB",
                   "script": "solve_sl_n5_exact.py", "workers": args.workers, "time_limit": None,
                   "time_limit_hit": False, "seed": None, "python": sys.version.split()[0]},
        "symmetry": {"alphabet_permutations_verified": 24, "all_automorphisms": sym_ok,
                     "reversal_is_automorphism": rev_is_aut,
                     "used": "S_4 (max-count block -> A), then stabiliser S_3 of A"},
        "status": status,
        "lower_bound": lb,
        "upper_bound": ub,
        "gap": None if ub is None else ub - lb,
        "codebook": lb_code,
        "codebook_source": lb_src,
        "codebook_min_dsl": mind,
        "upper_bound_certificate": {
            "target_excluded": target,
            "block_A_independent_set_counts_by_size": counts[:8],
            "block_A_alpha": max(k for k in range(8) if counts[k]),
            "need_given_six_set": need6,
            "need_given_five_set": need5,
            "num_six_set_orbits": len(reps6),
            "num_five_set_orbits": len(reps5),
            "nodes_six_set_cases": nodes6,
            "nodes_five_set_cases": nodes5,
            "max_residual_size": max(x[1] for x in r6 + r5),
            "extensions_found": len(found),
            "vertex_indexing": "base-4 lexicographic, A=0,C=1,G=2,T=3, first letter most significant",
            "six_set_reps": [list(s) for s in reps6],
            "six_set_residual_sizes": [x[1] for x in r6],
            "five_set_reps": [list(s) for s in reps5],
            "five_set_residual_sizes": [x[1] for x in r5],
        },
        "positive_control": control,
        "search_seconds": round(t_search, 2),
        "elapsed_seconds": round(time.time() - t_start, 2),
    }
    with open(args.out, "w") as f:
        json.dump(result, f)
    print(f"RESULT: {lb} <= alpha_SL(4,5,1) <= {ub}  status={status}  "
          f"wall {result['elapsed_seconds']}s  -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
