"""Driver: q-ary single-deletion 1/q vs 1/(q-1) gap -- small-n certified data.

Usage:  python3 run_qgap.py [--slow]
Writes result_qary_gap.json next to this file.  --slow additionally re-proves
chi(G_4(3)) > 10 (about 3-4 min) and the (3,7) LP (about 80 s).
Pure Python 3.12 stdlib.
"""
import itertools
import json
import os
import sys
import time
from fractions import Fraction

from qgap_core import (all_strings, bits, build_graph, build_graph_insertion, cosets, del_ball,
                       dvt_syndrome, exact_mis, idx, is_independent, runs, tenengolts_syndrome)
from qgap_color import k_colourable
from qgap_lp import nu_star

HERE = os.path.dirname(os.path.abspath(__file__))


def share_deletion_naive(u, v):
    """Independent check (no bitsets): do u, v share a length-(n-1) subsequence?"""
    n = len(u)
    for i in range(n):
        a = u[:i] + u[i + 1:]
        for j in range(n):
            if a == v[:j] + v[j + 1:]:
                return True
    return False


def naive_is_code(strs):
    return all(not share_deletion_naive(strs[i], strs[j])
               for i in range(len(strs)) for j in range(i + 1, len(strs)))


def symmetry_check(q, n, adj, S):
    """Alphabet permutations and reversal preserve adjacency of G_q(n) (plain deletion channel)."""
    gens = [lambda x: tuple((a + 1) % q for a in x),
            lambda x: tuple({0: 1, 1: 0}.get(a, a) for a in x),
            lambda x: x[::-1]]
    for g in gens:
        img = [idx(g(x), q) for x in S]
        for v in range(len(S)):
            m = 0
            for u in bits(adj[v]):
                m |= 1 << img[u]
            if m != adj[img[v]]:
                return False
    return True


def coset_stats(q, n, adj=None):
    out = {}
    for name, syn in (("tenengolts", tenengolts_syndrome), ("dvt", dvt_syndrome)):
        cs = cosets(q, n, syn)
        sizes = [len(c) for c in cs.values()]
        d = {"num_nonempty_cosets": len(cs), "qn": q * n, "max": max(sizes), "min_nonempty": min(sizes),
             "avg_over_qn": q ** n / (q * n)}
        if adj is not None:
            d["all_cosets_are_codes"] = all(is_independent(c, adj) for c in cs.values())
        out[name] = d
    return out


def sum_class_clique_check(q, n):
    """Lemma B check: #supersequences of y inside sum class a equals n - m_c(y), c = a - sum(y);
    max over y is exactly n (for q >= 3)."""
    worst = {a: 0 for a in range(q)}
    ok = True
    for y in all_strings(q, n - 1):
        sups = {}
        for i in range(n):
            for c in range(q):
                x = y[:i] + (c,) + y[i:]
                sups.setdefault(sum(x) % q, set()).add(x)
        for a in range(q):
            c = (a - sum(y)) % q
            k = len(sups.get(a, ()))
            ok &= (k == n - y.count(c))
            worst[a] = max(worst[a], k)
    return ok, worst


def sub_alpha(adj, cls, time_limit=120):
    im = {v: i for i, v in enumerate(cls)}
    mask = sum(1 << v for v in cls)
    sadj = [0] * len(cls)
    for v in cls:
        m = 0
        for u in bits(adj[v] & mask):
            m |= 1 << im[u]
        sadj[im[v]] = m
    order = sorted(range(len(cls)), key=lambda v: (sadj[v].bit_count(), v))
    s, proved, nodes = exact_mis(sadj, len(cls), order=order, time_limit=time_limit)
    return len(s), proved


def main():
    slow = "--slow" in sys.argv
    t_start = time.time()
    res = {"description": "q-ary single-deletion codes: exact small-n optima vs Tenengolts/D-VT cosets, "
                          "exact LP bounds, chromatic numbers, sum-class barrier checks",
           "cases": [], "chromatic": [], "lp": [], "coset_trend": [], "sum_class": [], "n2_chromatic": []}

    # ---------------- exact optima + equivalence/symmetry checks
    exact_cases = [(2, 3), (2, 4), (2, 5), (2, 6), (2, 7), (3, 2), (3, 3), (3, 4), (3, 5), (4, 2), (4, 3), (4, 4)]
    for q, n in exact_cases:
        t0 = time.time()
        S, adj, cl = build_graph(q, n)
        N = len(S)
        ins_eq = build_graph_insertion(q, n) == adj
        sym = symmetry_check(q, n, adj, S)
        omega_nat = max(m.bit_count() for m in cl.values())
        order = sorted(range(N), key=lambda v: (adj[v].bit_count(), v))
        sol, proved, nodes = exact_mis(adj, N, order=order)
        assert proved and is_independent(sol, adj)
        code = ["".join(map(str, S[v])) for v in sol]
        assert naive_is_code(code)
        # independent upper-bound certificate run: no independent set of size alpha+1
        s2, p2, nodes2 = exact_mis(adj, N, order=list(reversed(order)) if N <= 81 else order, fake_lb=len(sol))
        assert p2 and s2 == []
        cs = coset_stats(q, n, adj)
        A = len(sol)
        row = {"q": q, "n": n, "A_exact": A, "status": "CERTIFIED", "bnb_nodes": nodes, "ub_recheck_nodes": nodes2,
               "insertion_graph_equals_deletion_graph": ins_eq, "alphabet_perm_and_reversal_are_automorphisms": sym,
               "max_natural_clique": omega_nat, "(q-1)n+1": (q - 1) * n + 1,
               "cosets": cs, "optimal_code": code,
               "runs_hist": {str(r): sum(1 for v in sol if runs(S[v]) == r) for r in range(1, n + 1)},
               "covered_y": len(set().union(*[del_ball(S[v]) for v in sol])), "total_y": q ** (n - 1),
               "n*A/q^n": n * A / q ** n, "1/q": 1 / q, "1/(q-1)": 1 / (q - 1),
               "A/max_tenengolts": A / cs["tenengolts"]["max"],
               "A/(q^n/((q-1)n+1))": A * ((q - 1) * n + 1) / q ** n,
               "seconds": round(time.time() - t0, 2)}
        res["cases"].append(row)
        print(f"[exact] q={q} n={n} A={A} maxT={cs['tenengolts']['max']} maxDVT={cs['dvt']['max']} "
              f"ins==del:{ins_eq} sym:{sym} cosets_ok:{cs['tenengolts']['all_cosets_are_codes']},"
              f"{cs['dvt']['all_cosets_are_codes']} n*A/q^n={n*A/q**n:.4f} t={row['seconds']}", flush=True)

    # ---------------- best-found codes (local search), independently re-verified
    for q, n in [(3, 6), (3, 7), (4, 5), (4, 6)]:
        p = os.path.join(HERE, f"ls_code_q{q}_n{n}.json")
        if not os.path.exists(p):
            continue
        d = json.load(open(p))
        strs = [tuple(int(ch) for ch in s) for s in d["code"]]
        assert len(set(strs)) == len(strs) == d["size"] and all(len(s) == n and max(s) < q for s in strs)
        seen = set()
        ok = True
        for s in strs:                      # disjoint deletion balls <=> code
            b = del_ball(s)
            ok &= not (b & seen)
            seen |= b
        if d["size"] <= 400:
            ok &= naive_is_code(strs)
        assert ok
        cs = coset_stats(q, n)
        row = {"q": q, "n": n, "A_lower_best_found": d["size"], "status": "BEST-FOUND (lower bound verified)",
               "cosets": cs, "n*LB/q^n": n * d["size"] / q ** n, "1/q": 1 / q, "1/(q-1)": 1 / (q - 1),
               "LB/max_tenengolts": d["size"] / cs["tenengolts"]["max"]}
        res["cases"].append(row)
        print(f"[best-found] q={q} n={n} LB={d['size']} maxT={cs['tenengolts']['max']} maxDVT={cs['dvt']['max']} "
              f"n*LB/q^n={row['n*LB/q^n']:.4f}", flush=True)

    # ---------------- exact LP upper bounds
    lp_cases = [(3, 2), (3, 3), (3, 4), (3, 5), (3, 6), (4, 2), (4, 3), (4, 4), (4, 5), (4, 6), (2, 7), (2, 8)]
    if slow:
        lp_cases.append((3, 7))
    for q, n in lp_cases:
        r = nu_star(q, n)
        res["lp"].append(r)
        print(f"[lp] q={q} n={n} nu*={r['nu_star']} (~{r['nu_star_float']:.4f}) floor={r['floor_nu_star']} "
              f"KK-weight={r['kk_weight_bound_float']:.3f}", flush=True)

    # ---------------- Tenengolts / D-VT coset trend (enumeration)
    for q, n in [(3, k) for k in range(2, 11)] + [(4, k) for k in range(2, 9)]:
        cs = coset_stats(q, n)
        res["coset_trend"].append({"q": q, "n": n, **cs})
        print(f"[cosets] q={q} n={n} maxT={cs['tenengolts']['max']} maxDVT={cs['dvt']['max']} "
              f"avg={cs['tenengolts']['avg_over_qn']:.3f} maxT/avg={cs['tenengolts']['max']/cs['tenengolts']['avg_over_qn']:.4f}",
              flush=True)

    # ---------------- sum-class barrier (Lemma B) + max code inside a sum class
    for q, n in [(3, 3), (3, 4), (3, 5), (3, 6), (4, 3), (4, 4), (4, 5)]:
        ok, worst = sum_class_clique_check(q, n)
        row = {"q": q, "n": n, "supersequence_count_formula_ok": ok,
               "max_clique_from_one_y_per_class": worst, "equals_n": all(v == n for v in worst.values())}
        if (q, n) in [(3, 3), (3, 4), (3, 5), (4, 3), (4, 4)]:
            S, adj, cl = build_graph(q, n)
            al = {}
            for a in range(q):
                cls = [v for v in range(len(S)) if sum(S[v]) % q == a]
                k, proved = sub_alpha(adj, cls)
                assert proved
                al[str(a)] = k
            row["alpha_inside_sum_class"] = al
            row["q^(n-1)/n"] = q ** (n - 1) / n
        res["sum_class"].append(row)
        print(f"[sum-class] {row}", flush=True)

    # ---------------- chromatic numbers
    chrom = [(3, 2, 30), (3, 3, 30), (3, 4, 120), (4, 2, 30)]
    if slow:
        chrom.append((4, 3, 900))
    for q, n, tl in chrom:
        S, adj, cl = build_graph(q, n)
        N = len(S)
        omega = (q - 1) * n + 1
        pre = {v: i for i, v in enumerate(bits(cl[tuple([0] * (n - 1))]))}
        log = []
        chi = None
        for k in range(omega, q * n + 1):
            colr, proved, nodes = k_colourable(adj, N, k, tl, pre)
            if colr is not None:
                assert all(colr[v] != colr[u] for v in range(N) for u in bits(adj[v]))
                log.append({"k": k, "result": "colourable", "class_sizes": sorted((colr.count(c) for c in range(k)), reverse=True)})
                chi = k
                break
            log.append({"k": k, "result": "not colourable (exhaustive)" if proved else "undecided", "nodes": nodes})
            if not proved:
                break
        exact = chi is not None and all(e["result"] != "undecided" for e in log)
        row = {"q": q, "n": n, "omega_lower_bound": omega, "qn_tenengolts": q * n, "chi": chi if exact else None,
               "status": "CERTIFIED" if exact else "UNDECIDED", "log": log}
        res["chromatic"].append(row)
        print(f"[chromatic] q={q} n={n} omega={(q-1)*n+1} qn={q*n} chi={row['chi']} {row['status']}", flush=True)

    # ---------------- n = 2 family: chi(G_q(2)) = 2q (q odd), 2q-1 (q even)
    for q in (3, 4, 5, 6):
        S, adj, cl = build_graph(q, 2)
        N = len(S)
        pre = {v: i for i, v in enumerate(bits(cl[(0,)]))}
        chi = None
        for k in range(2 * q - 1, 2 * q + 1):
            colr, proved, nodes = k_colourable(adj, N, k, 120, pre)
            if colr is not None:
                chi = k
                break
            assert proved
        pred = 2 * q if q % 2 else 2 * q - 1
        res["n2_chromatic"].append({"q": q, "chi": chi, "predicted": pred, "match": chi == pred})
        print(f"[n=2] q={q} chi={chi} predicted={pred}", flush=True)

    res["elapsed_seconds"] = round(time.time() - t_start, 1)
    res["slow_mode"] = slow
    out = os.path.join(HERE, "result_qary_gap_slow.json" if slow else "result_qary_gap.json")
    json.dump(res, open(out, "w"), indent=1)
    print("wrote", out, "elapsed", res["elapsed_seconds"])


if __name__ == "__main__":
    main()
