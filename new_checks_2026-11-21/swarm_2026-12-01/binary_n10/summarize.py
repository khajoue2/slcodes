"""Collect the binary n=10, t=1 artefacts into result_binary_n10_t1.json (re-runs the independent checker)."""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def run(*args):
    p = subprocess.run([sys.executable, str(HERE / "check_certificates.py"), *args],
                       capture_output=True, text=True, cwd=HERE)
    return json.loads(p.stdout.strip().splitlines()[-1])


if __name__ == "__main__":
    out = {"problem": {"q": 2, "n": 10, "t": 1, "constraint": "none", "symmetry_used": "bit-complement only"}}
    for kind, name in (("ball", "alpha_ball"), ("sl", "alpha_SL")):
        code = run("code", kind, "seed_%s26.json" % kind)
        cert = run("cert", kind, "cert_%s_clique_lp.json" % kind)
        cj = json.loads((HERE / ("cert_%s_clique_lp.json" % kind)).read_text())
        srch = json.loads((HERE / ("code_%s_best.json.runlog.json" % kind)).read_text())
        assert code["VALID"] and cert["VALID"]
        out[name] = {
            "lower_bound": code["size"], "lower_bound_status": "BEST-FOUND (codebook re-verified by brute force; unchanged from result_open_problems.json)",
            "upper_bound": cert["CERTIFIED_UPPER_BOUND"], "upper_bound_status": "CERTIFIED (exact rational clique-weight dual, independent checker)",
            "exact_frac_upper_bound": cert["exact_frac_upper_bound"],
            "certificate_file": "cert_%s_clique_lp.json" % kind, "certificate_check": cert,
            "codebook_file": "seed_%s26.json" % kind, "codebook_check": code,
            "lp_method": cj["method"], "lp_elapsed_seconds": cj["elapsed_seconds"],
            "search_for_27": {"result": "not found", **srch},
        }
    out["separation_at_n10_decided"] = False
    out["status"] = "BEST-FOUND"
    (HERE / "result_binary_n10_t1.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: (v["lower_bound"], v["upper_bound"]) for k, v in out.items() if k.startswith("alpha")}))
