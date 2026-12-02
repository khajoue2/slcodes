"""Run the two independent checkers on the final artefacts and write result_ball_n6.json (summary checkpoint)."""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def run(args):
    t = time.perf_counter()
    p = subprocess.run([sys.executable] + args, cwd=HERE, capture_output=True, text=True)
    return {"command": "python3 " + " ".join(args), "exit_code": p.returncode,
            "stdout": p.stdout.strip().splitlines(), "seconds": round(time.perf_counter() - t, 2)}


def main():
    out = {"problem": {"q": 4, "n": 6, "t": 1, "mode": "windowed ball-disjoint (slcode.sl_ball)"}, "cases": {}}
    for case, max_h in (("unc", None), ("h2", 2)):
        code = json.load(open(os.path.join(HERE, "code_lb_%s.json" % case)))
        cert = json.load(open(os.path.join(HERE, "cert_ub_%s.json" % case)))
        v1 = run(["verify_codebook.py", "code_lb_%s.json" % case])
        v2 = run(["check_ub_certificate.py", "cert_ub_%s.json" % case])
        assert code["problem"]["max_h"] == max_h and cert["problem"]["max_h"] == max_h
        out["cases"]["unconstrained" if case == "unc" else "h_le_2"] = {
            "max_h": max_h,
            "lower_bound": code["lower_bound"] if v1["exit_code"] == 0 else None,
            "lower_bound_status": "BEST-FOUND (codebook independently verified)" if v1["exit_code"] == 0 else "UNVERIFIED",
            "lower_bound_file": "code_lb_%s.json" % case,
            "lower_bound_method": code["method"],
            "upper_bound": cert["upper_bound"] if v2["exit_code"] == 0 else None,
            "upper_bound_frac": cert["frac_upper_bound"],
            "upper_bound_status": "CERTIFIED (exact integer clique-cover certificate independently checked)" if v2["exit_code"] == 0 else "UNVERIFIED",
            "upper_bound_file": "cert_ub_%s.json" % case,
            "base_window_lp": cert["base_window_lp"],
            "status": "BEST-FOUND",
            "codebook_check": v1,
            "certificate_check": v2,
        }
    with open(os.path.join(HERE, "result_ball_n6.json"), "w") as f:
        json.dump(out, f, indent=1)
    for k, c in out["cases"].items():
        print(k, c["lower_bound"], "<= alpha_ball <=", c["upper_bound"], "| frac", round(c["upper_bound_frac"], 6))
        print("  ", c["codebook_check"]["stdout"][-1])
        print("  ", c["certificate_check"]["stdout"][-1])


if __name__ == "__main__":
    main()
