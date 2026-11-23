"""Workspace consistency, LaTeX static integrity, JSON-to-table parity, stale-claim,
and Python import-safety verifier for the `slcodes` project.

Pure Python 3.12 standard library, import-safe.
Writes machine-readable report to `result_workspace_consistency.json`.
"""
import json
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROJ = ROOT / "project_files"
CHECKS = ROOT / "new_checks_2026-11-21"


def check_latex_structure(tex_path: Path) -> dict:
    text = tex_path.read_text(encoding="utf-8")
    # Strip comments (unescaped %)
    lines_no_comment = []
    for line in text.splitlines():
        m = re.search(r"(?<!\\)%", line)
        lines_no_comment.append(line[: m.start()] if m else line)
    clean = "\n".join(lines_no_comment)

    labels = re.findall(r"\\label\{([^}]+)\}", clean)
    refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", clean)
    cites = re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", clean)
    bibitems = re.findall(r"\\bibitem\{([^}]+)\}", clean)

    dup_labels = sorted({l for l in labels if labels.count(l) > 1})
    undef_refs = sorted(set(refs) - set(labels))
    unused_labels = sorted(set(labels) - set(refs))
    cite_keys = [k.strip() for c in cites for k in c.split(",")]
    undef_cites = sorted(set(cite_keys) - set(bibitems))
    unused_bibitems = sorted(set(bibitems) - set(cite_keys))

    # Environment balance
    env_errors = []
    stack = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", clean):
        kind, env = m.group(1), m.group(2)
        if kind == "begin":
            stack.append(env)
        else:
            if not stack:
                env_errors.append(f"Unmatched \\end{{{env}}}")
            elif stack[-1] != env:
                env_errors.append(f"Mismatched \\end{{{env}}}, expected \\end{{{stack[-1]}}}")
                stack.pop()
            else:
                stack.pop()
    for env in stack:
        env_errors.append(f"Unclosed \\begin{{{env}}}")

    # Brace balance (excluding escaped \{ and \})
    brace_depth = 0
    min_brace = 0
    i = 0
    while i < len(clean):
        ch = clean[i]
        if ch == "\\" and i + 1 < len(clean):
            i += 2
            continue
        if ch == "{":
            brace_depth += 1
        elif ch == "}":
            brace_depth -= 1
            min_brace = min(min_brace, brace_depth)
        i += 1

    # Display math \[ \] balance
    open_dm = len(re.findall(r"(?<!\\)\\\[", clean))
    close_dm = len(re.findall(r"(?<!\\)\\\]", clean))

    ok = (
        not dup_labels
        and not undef_refs
        and not undef_cites
        and not unused_bibitems
        and not env_errors
        and brace_depth == 0
        and min_brace == 0
        and open_dm == close_dm
    )
    return {
        "ok": ok,
        "label_count": len(labels),
        "duplicate_labels": dup_labels,
        "undefined_refs": undef_refs,
        "unused_labels": unused_labels,
        "bibitem_count": len(bibitems),
        "undefined_cites": undef_cites,
        "unused_bibitems": unused_bibitems,
        "env_errors": env_errors,
        "brace_depth_end": brace_depth,
        "brace_depth_min": min_brace,
        "display_math_balanced": open_dm == close_dm,
    }


def check_json_table_parity(tex_path: Path) -> dict:
    tex = tex_path.read_text(encoding="utf-8")
    tex_norm = tex.replace("{,}", "").replace(",", "")

    opt = json.loads((CHECKS / "result_optima.json").read_text(encoding="utf-8"))
    aud = json.loads((CHECKS / "result_audits.json").read_text(encoding="utf-8"))
    ch = json.loads((CHECKS / "result_channel_theorems.json").read_text(encoding="utf-8"))
    con = json.loads((CHECKS / "result_constrained_bounds.json").read_text(encoding="utf-8"))

    checks = []

    def assert_in_tex(name: str, expected_substr: str, raw: bool = False):
        haystack = tex if raw else tex_norm
        needle = expected_substr if raw else expected_substr.replace(",", "")
        present = needle in haystack
        checks.append({"check": name, "expected": expected_substr, "ok": present})

    # 1. Optima: Table 2 & certified separations from result_optima.json
    grid_by_label = {r["label"]: r for r in opt["task1_certified_grid"]}
    for lbl in (
        "q=4,n=4,t=1",
        "q=4,n=4,t=1,h<=2",
        "q=4,n=5,t=1,h<=2,GC40-60",
        "q=3,n=6,t=1",
        "q=3,n=8,t=1,h<=1",
    ):
        r = grid_by_label[lbl]
        assert_in_tex(f"optima:{lbl}:ambient", str(r["ambient_size"]))
        assert_in_tex(f"optima:{lbl}:edges_ball", str(r["ball_conflict_edges"]))
        assert_in_tex(f"optima:{lbl}:edges_sl", str(r["sl_conflict_edges"]))
        assert_in_tex(f"optima:{lbl}:A_CF", str(r["A_CF"]["lb"]))
        assert_in_tex(f"optima:{lbl}:alpha_ball", str(r["alpha_ball"]["lb"]))
        assert_in_tex(f"optima:{lbl}:alpha_SL", str(r["alpha_SL"]["lb"]))

    n5 = opt["task2_three_tier_q4_t1"]["task2_n5"]
    for key in ("unconstrained", "h_le_2"):
        v = n5[key]
        assert_in_tex(f"n5:{key}:edges_ball", str(v["ball_conflict_edges"]))
        assert_in_tex(f"n5:{key}:edges_sl", str(v["sl_conflict_edges"]))
        assert_in_tex(f"n5:{key}:A_CF", str(v["A_CF"]["value"]))
        assert_in_tex(f"n5:{key}:ball_lb", str(v["alpha_ball"]["lower_bound"]))
        assert_in_tex(f"n5:{key}:ball_ub", str(v["alpha_ball"]["dual_lp_certified_ub"]))
        assert_in_tex(f"n5:{key}:sl_lb", str(v["alpha_SL"]["lower_bound"]))

    # Table 1 binary re-certified optima
    for r in opt["task3_binary_isolated_indel_table1"]:
        if (r["n"], r["t"]) in {(7, 1), (8, 1), (6, 2), (7, 2), (8, 2), (9, 2), (10, 2)}:
            assert_in_tex(f"table1:n{r['n']}t{r['t']}:lb", str(r["lower_bound"]))

    # 2. Channel theorems: key counts from result_channel_theorems.json
    regimes = {
        (r["q"], r["n"], r["t"]): r for r in ch["exhaustive_regimes"]
    }
    r451 = regimes[(4, 5, 1)]
    assert_in_tex("ch:(4,5,1):unsound", str(r451["sl_window_unsound_pairs"]))
    assert_in_tex("ch:(4,5,1):sl_ge_2t1", str(r451["sl_ge_2t1_pairs"]))
    assert_in_tex("ch:(4,5,1):ball_disj", str(r451["ball_disjoint_pairs"]))
    assert_in_tex("ch:(4,5,1):dbox", str(r451["dp_box_ge_2t1_pairs"]))
    assert_in_tex("ch:(4,5,1):dsl3t1", str(r451["sl_ge_3t1_pairs"]))
    assert_in_tex("ch:(4,5,1):dl4t1", str(r451["dl_ge_4t1_pairs"]))
    r441 = regimes[(4, 4, 1)]
    assert_in_tex("ch:(4,4,1):unsound", str(r441["sl_window_unsound_pairs"]))
    assert_in_tex("ch:(4,4,1):sl_ge_2t1", str(r441["sl_ge_2t1_pairs"]))

    # 3. Audits: Table 3 plate & t=2 numbers from result_audits.json
    plates = {(r["n"], r["target_plate_size"]): r for r in aud["part3_deployed_plate_benchmarks"]}
    for key in ((8, 96), (9, 384), (10, 96), (10, 384)):
        r = plates[key]
        assert_in_tex(f"audit:plate:{key}:coll", str(r["window_colliding_pairs"]))
        assert_in_tex(f"audit:plate:{key}:aff", str(r["affected_barcodes_window"]))
        assert_in_tex(f"audit:plate:{key}:pct", f"{r['affected_barcode_pct']:.1f}")
        assert r["fullread_colliding_pairs"] == 0

    t2_bio = {
        (r["n"], r["method"]): r
        for r in aud["part2_dnabarcodes_greedy_audits"]
        if r["t"] == 2 and r["filter"] != "unconstrained"
    }
    for key in ((8, "lex_greedy"), (8, "rand_greedy"), (10, "lex_greedy"), (10, "rand_greedy")):
        r = t2_bio[key]
        assert_in_tex(f"audit:t2:{key}:coll", str(r["window_colliding_pairs"]))
        assert_in_tex(f"audit:t2:{key}:pct", f"{r['affected_barcode_pct']:.1f}")
        assert r["fullread_colliding_pairs"] == 0

    # 4. Constrained bounds: C*_{4,2}, C*_{4,3}, ratios from result_constrained_bounds.json
    c_tbl = con["new_t1_theorems"]["parry_and_cramer"]
    c42 = c_tbl["q=4,h=2"]["parry"]
    c43 = c_tbl["q=4,h=3"]["parry"]
    assert_in_tex("con:q4_h2:C_star", f"{c42['C_star']:.4f}")
    assert_in_tex("con:q4_h2:ratio", f"{c42['C_star_over_tenengolts']:.3f}")
    assert_in_tex("con:q4_h3:C_star", f"{c43['C_star']:.4f}")
    assert_in_tex("con:q4_h3:ratio", f"{c43['C_star_over_tenengolts']:.3f}")

    failed = [c for c in checks if not c["ok"]]
    return {
        "ok": len(failed) == 0,
        "total_checks": len(checks),
        "failed_checks": failed,
    }


def check_stale_claims() -> dict:
    """Scan active docs & manuscript for unfixed stale patterns (allowing explicit erratum/history mentions)."""
    files = [
        PROJ / "slcodes.tex",
        PROJ / "CLAIMS.md",
        PROJ / "PROGRESS.md",
        PROJ / "THEORETICAL_PROBLEMS.md",
        ROOT / "WHAT_WE_LEARNED.md",
        ROOT / "README.md",
    ]
    # Patterns that must NEVER appear as active claims; lines mentioning 'correcting', 'replacing',
    # 'erroneous', 'wrong', 'stale', 'fixed', 'fixing', 'replaces', 'inverted', 'inaccurately',
    # 'retraction', 'Aug' are explicit historical correction notes.
    correction_words = (
        "correcting", "replacing", "replaces", "erroneous", "wrong", "stale",
        "fixed", "fixing", "inverted", "inaccurately", "retraction", "earlier",
        "former", "re-verified", "contradiction", "bug",
    )
    banned = [
        ("stale_2t_plus_3", re.compile(r"2t\s*\{\+\}\s*3|2t\s*\+\s*3")),
        ("stale_6_certified", re.compile(r"6,\s*certified", re.I)),
        ("stale_50_pct_cf", re.compile(r"by\s*\$?50\\%?\$?|\+50%")),
        ("stale_ge_128", re.compile(r"(?:>=|\\ge|≥)\s*1\.28")),
        ("overclaim_exact_comb", re.compile(r"nor has the windowed channel been given an exact combinatorial treatment", re.I)),
        ("m6_context_pullin", re.compile(r"insertion pushes .* pulls a context symbol in", re.I)),
        ("m6_different_edit", re.compile(r"different.*edit types on the two barcodes", re.I)),
        ("m5_subsum_bug", re.compile(r"sub-sum of an original satisfied constraint", re.I)),
    ]
    violations = []
    for fp in files:
        lines = fp.read_text(encoding="utf-8").splitlines()
        for idx, line in enumerate(lines):
            lineno = idx + 1
            prev_line = lines[idx - 1] if idx > 0 else ""
            ctx = (prev_line + " " + line).lower()
            for tag, pat in banned:
                if pat.search(line):
                    if any(w in ctx for w in correction_words):
                        continue
                    violations.append({
                        "file": str(fp.relative_to(ROOT)),
                        "line": lineno,
                        "tag": tag,
                        "text": line.strip(),
                    })
    return {"ok": len(violations) == 0, "violations": violations}


def check_claims_manifest() -> dict:
    claims_text = (PROJ / "CLAIMS.md").read_text(encoding="utf-8")
    valid_tags = {"PROVED", "VERIFIED", "CERTIFIED", "BEST-FOUND", "CONJECTURE", "TODO"}
    bad_tags = []
    missing_artifacts = []
    row_count = 0

    for lineno, line in enumerate(claims_text.splitlines(), 1):
        if not line.startswith("| **"):
            continue
        row_count += 1
        cols = [c.strip() for c in line.strip("|").split("|")]
        if len(cols) < 5:
            bad_tags.append({"line": lineno, "error": "fewer than 5 columns"})
            continue
        status = cols[2].strip("`")
        if status not in valid_tags:
            bad_tags.append({"line": lineno, "status": status})
        evidence = cols[4]
        for ref in re.findall(r"`([^`]+\.(?:py|json|md|tex|lean))`", evidence):
            # Skip known absent historical scripts mentioned in parenthetical caveats
            if ref in ("del_lp.py", "strengthen.py"):
                continue
            p = ROOT / ref
            if not p.exists():
                missing_artifacts.append({"line": lineno, "path": ref})

    return {
        "ok": row_count > 0 and not bad_tags and not missing_artifacts,
        "row_count": row_count,
        "bad_tags": bad_tags,
        "missing_artifacts": missing_artifacts,
    }


def check_python_import_safety() -> dict:
    py_files = sorted(list(PROJ.glob("*.py")) + list(CHECKS.glob("*.py")))
    results = []
    all_ok = True
    for fp in py_files:
        mod_dir = str(fp.parent)
        mod_name = fp.stem
        code = (
            f"import sys, time; sys.path.insert(0, {mod_dir!r}); "
            f"t0 = time.perf_counter(); __import__({mod_name!r}); "
            f"dt = time.perf_counter() - t0; print(f'OK {{dt:.4f}}')"
        )
        t0 = time.perf_counter()
        proc = subprocess.run(
            [sys.executable, "-c", code],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            timeout=10,
        )
        elapsed = time.perf_counter() - t0
        stdout_lines = [l for l in proc.stdout.strip().splitlines() if l]
        clean_stdout = len(stdout_lines) == 1 and stdout_lines[0].startswith("OK ")
        ok = proc.returncode == 0 and clean_stdout and not proc.stderr.strip() and elapsed < 2.0
        if not ok:
            all_ok = False
        results.append({
            "file": str(fp.relative_to(ROOT)),
            "ok": ok,
            "returncode": proc.returncode,
            "elapsed_s": round(elapsed, 4),
            "stdout": proc.stdout.strip(),
            "stderr": proc.stderr.strip(),
        })
    return {"ok": all_ok, "count": len(results), "modules": results}


def run_all() -> dict:
    report = {
        "latex_structure": check_latex_structure(PROJ / "slcodes.tex"),
        "json_table_parity": check_json_table_parity(PROJ / "slcodes.tex"),
        "stale_claims": check_stale_claims(),
        "claims_manifest": check_claims_manifest(),
        "python_import_safety": check_python_import_safety(),
    }
    report["all_ok"] = all(v["ok"] for v in report.values())
    return report


def main():
    report = run_all()
    out_path = CHECKS / "result_workspace_consistency.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
    print(f"ALL_OK = {report['all_ok']}")
    for k, v in report.items():
        if k == "all_ok":
            continue
        print(f"  {k}: ok={v['ok']}")
        if not v["ok"]:
            print("   DETAILS:", json.dumps(v, indent=2))
    if not report["all_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
