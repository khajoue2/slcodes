#!/usr/bin/env python
"""SEARCH ONLY -- floating point, third-party solver (SciPy/HiGHS).  Run with .venv/bin/python.

Nothing in this file certifies a claim.  It is used by the referee to
  (a) cross-check the exact LP values on the FULL un-reduced hypergraph (no symmetry) in floating point,
  (b) cross-check claimed exact optima with an unrelated MILP solver, and look for larger codes in the cases the
      author left open; every code found is written to found_codes.json and is then re-verified from the
      definition by `python3 referee_qgap.py codebooks` (pure stdlib),
  (c) look for colourings with few colours (written to found_colourings_highs.json, verified by the caller).

Usage:  .venv/bin/python search_highs.py lp
        .venv/bin/python search_highs.py milp  q n seconds [a]      (a = restrict to sum class a)
        .venv/bin/python search_highs.py colour q n k seconds
"""
import itertools
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def words(q, n):
    return list(itertools.product(range(q), repeat=n))


def D1(x):
    return {x[:i] + x[i + 1:] for i in range(len(x))}


def incidence(q, n, X):
    import numpy as np
    from scipy.sparse import coo_matrix
    Y = words(q, n - 1)
    yi = {y: i for i, y in enumerate(Y)}
    rows, cols = [], []
    for j, x in enumerate(X):
        for y in D1(x):
            rows.append(yi[y])
            cols.append(j)
    return coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(Y), len(X))).tocsr()


def is_code(code):
    seen = set()
    for c in code:
        d = D1(c)
        if not seen.isdisjoint(d):
            return False
        seen |= d
    return len(set(code)) == len(code)


def run_lp():
    import numpy as np
    from scipy.optimize import linprog
    from fractions import Fraction
    claimed = {(3, 2): "3", (3, 3): "5", (3, 4): "12", (3, 5): "174/7", (3, 6): "18048/287",
               (3, 7): "15029450980671/97849382272", (4, 2): "4", (4, 3): "8", (4, 4): "25",
               (4, 5): "2852/41", (4, 6): "597394/2575", (2, 7): "343/20", (2, 8): "693519/22871"}
    out = []
    for (q, n), s in claimed.items():
        X = words(q, n)
        A = incidence(q, n, X)
        t0 = time.time()
        r = linprog(-np.ones(len(X)), A_ub=A, b_ub=np.ones(A.shape[0]), bounds=(0, None), method="highs")
        row = {"q": q, "n": n, "highs_lp_value": -r.fun, "report_exact": s, "report_float": float(Fraction(s)),
               "abs_diff": abs(-r.fun - float(Fraction(s))), "seconds": round(time.time() - t0, 2)}
        out.append(row)
        print("[float LP, full hypergraph, no symmetry]", row, flush=True)
    json.dump(out, open(os.path.join(HERE, "out_search_lp_float.json"), "w"), indent=1)


def run_milp(q, n, seconds, a=None):
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    X = words(q, n)
    if a is not None:
        X = [x for x in X if sum(x) % q == a]
    A = incidence(q, n, X)
    t0 = time.time()
    r = milp(-np.ones(len(X)), constraints=LinearConstraint(A, -np.inf, np.ones(A.shape[0])),
             integrality=np.ones(len(X)), bounds=Bounds(0, 1), options={"time_limit": seconds, "disp": False})
    row = {"q": q, "n": n, "sum_class": a, "status": int(r.status), "message": str(r.message),
           "seconds": round(time.time() - t0, 1)}
    if r.x is not None:
        code = [X[j] for j in range(len(X)) if r.x[j] > 0.5]
        row.update({"size": len(code), "is_code_quick_check": is_code(code),
                    "highs_dual_bound": -float(getattr(r, "mip_dual_bound", float("nan"))),
                    "mip_gap": float(getattr(r, "mip_gap", float("nan"))),
                    "nodes": int(getattr(r, "mip_node_count", -1))})
        if a is None and row["is_code_quick_check"]:
            path = os.path.join(HERE, "found_codes.json")
            store = json.load(open(path)) if os.path.exists(path) else {}
            key = f"{q},{n}"
            if key not in store or len(store[key]) < len(code):
                store[key] = sorted("".join(map(str, c)) for c in code)
                json.dump(store, open(path, "w"))
    print("[HiGHS MILP, search only]", row, flush=True)
    path = os.path.join(HERE, "out_search_milp.json")
    log = json.load(open(path)) if os.path.exists(path) else []
    log.append(row)
    json.dump(log, open(path, "w"), indent=1)


def run_colour(q, n, k, seconds):
    import numpy as np
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import coo_matrix
    X = words(q, n)
    Y = words(q, n - 1)
    N = len(X)
    ix = {x: i for i, x in enumerate(X)}
    cl = {y: [] for y in Y}
    for x in X:
        for y in D1(x):
            cl[y].append(ix[x])
    rows, cols = [], []
    r_ = 0
    for v in range(N):                       # every word gets exactly one colour
        for c in range(k):
            rows.append(r_)
            cols.append(v * k + c)
        r_ += 1
    n_eq = r_
    for y in Y:                              # every clique I_1(y) uses each colour at most once
        for c in range(k):
            for v in cl[y]:
                rows.append(r_)
                cols.append(v * k + c)
            r_ += 1
    A = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(r_, N * k)).tocsr()
    lo = np.concatenate([np.ones(n_eq), -np.inf * np.ones(r_ - n_eq)])
    hi = np.ones(r_)
    lb = np.zeros(N * k)
    ub = np.ones(N * k)
    pre = sorted(cl[tuple([0] * (n - 1))])   # symmetry breaking: the clique I_1(0^{n-1}) gets colours 0,1,2,...
    for i, v in enumerate(pre):
        if i < k:
            lb[v * k + i] = 1
    t0 = time.time()
    r = milp(np.zeros(N * k), constraints=LinearConstraint(A, lo, hi), integrality=np.ones(N * k),
             bounds=Bounds(lb, ub), options={"time_limit": seconds, "disp": False})
    row = {"q": q, "n": n, "k": k, "status": int(r.status), "message": str(r.message),
           "seconds": round(time.time() - t0, 1), "colouring_found": False}
    if r.x is not None and r.status == 0:
        col = [int(np.argmax(r.x[v * k:(v + 1) * k])) for v in range(N)]
        classes = [[X[v] for v in range(N) if col[v] == c] for c in range(k)]
        ok = all(is_code(c) for c in classes) and sum(len(c) for c in classes) == N
        row["colouring_found"] = ok
        row["class_sizes"] = sorted((len(c) for c in classes), reverse=True)
        if ok:
            path = os.path.join(HERE, "found_colourings_highs.json")
            store = json.load(open(path)) if os.path.exists(path) else {}
            store[f"{q},{n},{k}"] = [["".join(map(str, x)) for x in c] for c in classes]
            json.dump(store, open(path, "w"))
    print("[HiGHS colouring MILP, search only]", row, flush=True)
    path = os.path.join(HERE, "out_search_colour.json")
    log = json.load(open(path)) if os.path.exists(path) else []
    log.append(row)
    json.dump(log, open(path, "w"), indent=1)


if __name__ == "__main__":
    task = sys.argv[1] if len(sys.argv) > 1 else ""
    if task == "lp":
        run_lp()
    elif task == "milp":
        run_milp(int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else None)
    elif task == "colour":
        run_colour(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]))
    else:
        print(__doc__)
