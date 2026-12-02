"""SEARCH code (NOT a checker): scipy/HiGHS MILP for maximum single-deletion codes.

Run with the project venv:  .venv/bin/python search_milp_code.py q n seconds [min_size]
Model: max sum z_x  s.t.  sum_{x in I_1(y)} z_x <= 1 for every y in Sigma_q^{n-1},  z binary.
Any code it finds is written to ls_code_q{q}_n{n}.json ONLY if strictly larger than the stored one; the
code is then validated by the pure-stdlib checker check_artifacts.py.  The HiGHS dual bound / optimality
claim is recorded in milp_log_q{q}_n{n}.json and is NOT an independently certified upper bound.
"""
import json
import os
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix

from qgap_core import all_strings, del_ball, idx

if __name__ == "__main__":
    q, n, secs = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    S = all_strings(q, n)
    N = len(S)
    Y = {y: i for i, y in enumerate(all_strings(q, n - 1))}
    rows, cols = [], []
    for x in S:
        v = idx(x, q)
        for y in del_ball(x):
            rows.append(Y[y])
            cols.append(v)
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(Y), N))
    cons = [LinearConstraint(A, -np.inf, 1.0)]
    here = os.path.dirname(os.path.abspath(__file__))
    t0 = time.time()
    res = milp(c=-np.ones(N), constraints=cons, integrality=np.ones(N), bounds=Bounds(0, 1),
               options={"time_limit": secs, "disp": False, "presolve": True})
    el = time.time() - t0
    info = {"q": q, "n": n, "seconds": round(el, 1), "status": int(res.status), "message": str(res.message),
            "solver": "scipy.optimize.milp (HiGHS)", "note": "dual bound is solver-claimed, not stdlib-certified"}
    if res.x is not None:
        code = [v for v in range(N) if res.x[v] > 0.5]
        info["primal_size"] = len(code)
        info["mip_dual_bound"] = float(-res.mip_dual_bound) if getattr(res, "mip_dual_bound", None) is not None else None
        info["mip_gap"] = float(res.mip_gap) if getattr(res, "mip_gap", None) is not None else None
        path = os.path.join(here, f"ls_code_q{q}_n{n}.json")
        old = json.load(open(path))["size"] if os.path.exists(path) else 0
        if len(code) > old:
            json.dump({"q": q, "n": n, "size": len(code), "method": "scipy HiGHS MILP (CPU)", "seconds": secs,
                       "code": sorted("".join(map(str, S[v])) for v in code)}, open(path, "w"))
            info["wrote_code"] = True
    json.dump(info, open(os.path.join(here, f"milp_log_q{q}_n{n}.json"), "w"), indent=1)
    print(info, flush=True)
