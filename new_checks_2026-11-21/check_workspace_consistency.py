"""Workspace consistency, LaTeX static integrity, JSON-to-table parity (Phases 1-4, all 10 checkpoints),
stale-claim / zero-TODO enforcement, and Python import-safety verifier for `slcodes`.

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
    hawk = json.loads((CHECKS / "result_hawkins_audit.json").read_text(encoding="utf-8"))
    asy = json.loads((CHECKS / "result_asymptotics.json").read_text(encoding="utf-8"))
    deep = json.loads((CHECKS / "result_deep_bounds.json").read_text(encoding="utf-8"))
    lev_ext = json.loads((CHECKS / "result_levenshtein_extensions.json").read_text(encoding="utf-8"))
    win_bnd = json.loads((CHECKS / "result_windowed_bounds.json").read_text(encoding="utf-8"))
    open_p = json.loads((CHECKS / "result_open_problems.json").read_text(encoding="utf-8"))

    checks = []

    def assert_in_tex(name: str, expected_substr: str, raw: bool = False):
        haystack = tex if raw else tex_norm
        needle = expected_substr if raw else expected_substr.replace(",", "")
        present = needle in haystack
        checks.append({"check": name, "expected": expected_substr, "ok": present})

    # 1. Optima: baseline Table 3 certified rows from result_optima.json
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

    # 2. Channel theorems from result_channel_theorems.json
    regimes = {(r["q"], r["n"], r["t"]): r for r in ch["exhaustive_regimes"]}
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

    # 3. Empirical greedy audits (Table 4) from result_audits.json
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

    # 4. Constrained bounds from result_constrained_bounds.json
    c_tbl = con["new_t1_theorems"]["parry_and_cramer"]
    c42 = c_tbl["q=4,h=2"]["parry"]
    c43 = c_tbl["q=4,h=3"]["parry"]
    assert_in_tex("con:q4_h2:C_star", f"{c42['C_star']:.4f}")
    assert_in_tex("con:q4_h2:ratio", f"{c42['C_star_over_tenengolts']:.3f}")
    assert_in_tex("con:q4_h3:C_star", f"{c43['C_star']:.4f}")
    assert_in_tex("con:q4_h3:ratio", f"{c43['C_star_over_tenengolts']:.3f}")

    # 5. Phase 3 — Hawkins published freebarcodes audit & Clarke-Ferreira LDD (result_hawkins_audit.json)
    all_lists = hawk["primary_lists"] + hawk["alt_lists"]
    tot_bc = sum(x["stats"]["count"] for x in all_lists)
    exact_pairs = sum(x["total_pairs"] for x in all_lists if x["audit_mode"].startswith("exact"))
    sampled_pairs = sum(x["pairs_checked_exact"] for x in all_lists if not x["audit_mode"].startswith("exact"))
    assert hawk["meta"]["total_window_collisions_found"] == 0
    assert hawk["meta"]["total_fullread_collisions_found"] == 0
    assert_in_tex("hawkins:total_lists", str(hawk["meta"]["total_lists_audited"]))
    assert_in_tex("hawkins:exact_lists", str(hawk["meta"]["exact_lists_count"]))
    assert_in_tex("hawkins:total_barcodes", str(tot_bc))
    assert_in_tex("hawkins:exact_pairs", str(exact_pairs))
    assert_in_tex("hawkins:sampled_pairs", str(sampled_pairs))
    b14 = next(x for x in hawk["primary_lists"] if x["filename"] == "barcodes14-2.txt")
    assert_in_tex("hawkins:b14_2:dl_le_8", str(b14["pairs_d_L_le_4t"]))
    assert_in_tex("hawkins:b14_2:dsl_eq_5", str(b14["pairs_d_SL_eq_2t1"]))
    cf_regs = {r["n"]: r for r in hawk["clarke_ferreira_ldd_verification"]["regimes"]}
    assert_in_tex("cf_ldd:n5:witness_w", cf_regs[5]["s2_ball_strict_inclusion_example"]["w"])
    assert_in_tex("cf_ldd:n5:witness_z", cf_regs[5]["s2_ball_strict_inclusion_example"]["z"])
    assert_in_tex("cf_ldd:n7:sep_pairs", str(cf_regs[7]["s2_pairs_rejected_by_LDd_ge_5_yet_B2_indel_disjoint"]))
    assert_in_tex("cf_ldd:n7:witness_u", cf_regs[7]["s2_pair_separation_example"]["u"])
    assert_in_tex("cf_ldd:n7:witness_v", cf_regs[7]["s2_pair_separation_example"]["v"])

    # 6. Phase 3 — Asymptotics, Theorems F-H, and 2x binary VT (result_asymptotics.json)
    assert asy["meta"]["all_assertions_passed"] is True
    tf_451 = next(r for r in asy["theorem_f_pair_comparison"]["regimes"] if (r["q"], r["n"], r["t"]) == (4, 5, 1))
    assert_in_tex("asy:thmF:(4,5,1):safe_pairs", str(tf_451["thm_F_prefix_dSL_2t1"]))
    gap_rows = {r["h"]: r for r in asy["p4_constrained_indel_bounds"]["binary_asymptotic_gap_table"]}
    assert_in_tex("asy:p4:h2_ratio", f"{gap_rows[2]['new_VT_ratio_Cstar']:.3f}")
    assert_in_tex("asy:p4:h3_ratio", f"{gap_rows[3]['new_VT_ratio_Cstar']:.3f}")
    assert_in_tex("asy:p4:h4_ratio", f"{gap_rows[4]['new_VT_ratio_Cstar']:.3f}")
    nb_q4h2_n12 = next(r for r in asy["p4_constrained_indel_bounds"]["nonbinary_tenengolts_tables"]["q=4,h=2"] if r["n"] == 12)
    assert_in_tex("asy:p4:q4h2_n12_max_over_avg", f"{nb_q4h2_n12['max_over_avg']:.4f}")

    # 7. Phase 3 — Deep exact bounds: Table 2 all 8 rows, q=2 n=12 t=2 refutation, q=4 n=5 exact (result_deep_bounds.json)
    for row in deep["task1_table2_binary_lp"]["table2_lp_certifications"]:
        assert row["full_hypergraph_verified"] is True
        assert_in_tex(f"deep:tab2:n{row['n']}t{row['t']}:nu", f"{row['nu_star']:.3f}")
        assert_in_tex(f"deep:tab2:n{row['n']}t{row['t']}:opt", str(row["known_integer_opt"]))
        assert_in_tex(f"deep:tab2:n{row['n']}t{row['t']}:ratio", f"{row['nu_star'] / row['known_integer_opt']:.3f}")
    n10_int = deep["task1_table2_binary_lp"]["n10_t2_integer_certification"]
    assert n10_int["status"] == "CERTIFIED" and n10_int["lower_bound"] == 16 and n10_int["proved_upper_bound"] == 16
    assert_in_tex("deep:n10_t2:nodes", str(n10_int["nodes"]))

    u12 = deep["task2_binary_coincidence"]["unconstrained_q2_n12_t2"]
    assert u12["certified_separation"] is True
    assert_in_tex("deep:q2_n12_t2:ambient", str(u12["ambient_size"]))
    assert_in_tex("deep:q2_n12_t2:edges_ball", str(u12["ball_conflict_edges"]))
    assert_in_tex("deep:q2_n12_t2:edges_sl", str(u12["sl_conflict_edges"]))
    assert_in_tex("deep:q2_n12_t2:ball_opt", str(u12["alpha_ball"]["lb"]))
    assert_in_tex("deep:q2_n12_t2:sl_opt", str(u12["alpha_SL"]["lb"]))

    for lbl in ("q=2,n=9,t=1,h<=3", "q=2,n=12,t=1,h<=2", "q=2,n=13,t=2,h<=2"):
        r = next(x for x in deep["task2_binary_coincidence"]["constrained_binary_grid"] if x["label"] == lbl)
        assert_in_tex(f"deep:{lbl}:ambient", str(r["ambient_size"]))
        assert_in_tex(f"deep:{lbl}:edges_ball", str(r["ball_conflict_edges"]))
        assert_in_tex(f"deep:{lbl}:edges_sl", str(r["sl_conflict_edges"]))
        assert_in_tex(f"deep:{lbl}:ball_opt", str(r["alpha_ball"]["lb"]))
        assert_in_tex(f"deep:{lbl}:sl_opt", str(r["alpha_SL"]["lb"]))

    t3_unc = deep["task3_q4_n5_t1"]["unconstrained"]
    assert t3_unc["alpha_ball"]["status"] == "CERTIFIED" and t3_unc["alpha_ball"]["lower_bound"] == 16
    assert_in_tex("deep:q4_n5_unc:ball_cert", str(t3_unc["alpha_ball"]["lower_bound"]))
    assert_in_tex("deep:q4_n5_unc:sl_lb", str(t3_unc["alpha_SL"]["lower_bound"]))
    assert_in_tex("deep:q4_n5_unc:sl_ub", str(t3_unc["alpha_SL"]["certified_upper_bound"]))

    t3_h2 = deep["task3_q4_n5_t1"]["h_le_2"]
    t4_h2 = deep["task4_double_cert_and_sl_exact"]["q4_n5_t1_h_le_2"]
    assert t3_h2["alpha_ball"]["status"] == "CERTIFIED" and t3_h2["alpha_ball"]["lower_bound"] == 13
    assert t4_h2["alpha_SL_bnb"]["status"] == "CERTIFIED" and t4_h2["alpha_SL_bnb"]["lower_bound"] == 15
    assert_in_tex("deep:q4_n5_h2:ball_cert", str(t3_h2["alpha_ball"]["lower_bound"]))
    assert_in_tex("deep:q4_n5_h2:sl_cert", str(t4_h2["alpha_SL_bnb"]["lower_bound"]))

    # 8. Phase 4 — General-t Constrained Levenshtein Extensions (result_levenshtein_extensions.json)
    s_tdel = lev_ext["safe_t_deletion_bounds"]
    assert s_tdel["status"] == "PASS"
    assert s_tdel["d3_injectivity_failures"] == 0 and s_tdel["d3_membership_failures"] == 0
    assert s_tdel["d3_numeric_failures"] == 0 and s_tdel["h1_d2_failures"] == 0
    assert s_tdel["elem_h_ge_2_failures"] == 0 and s_tdel["safe_t_del_upper_bound_failures"] == 0
    assert_in_tex("lev_ext:safe_t_del:checks", str(s_tdel["total_string_t_checks"]))
    assert_in_tex("lev_ext:d2_map_witness", s_tdel["d2_map_escapes_minimal_witnesses"][0]["x"])
    assert_in_tex("lev_ext:d2_num_witness", s_tdel["d2_numeric_ineq_minimal_witnesses"][0]["x"])

    t_ins = lev_ext["t_insertion_degrees_and_mh"]
    assert t_ins["status"] == "PASS" and t_ins["mh_stability_violations"] == 0
    assert t_ins["safe_deg_ub_violations"] == 0 and t_ins["merged_deg_ub_violations"] == 0
    assert_in_tex("lev_ext:mh_pairs", str(t_ins["mh_stability_pairs_checked"]))

    t2_lps = lev_ext["small_n_t2_constrained_lps"]
    assert t2_lps["status"] == "PASS" and t2_lps["num_cases"] == 26
    assert_in_tex("lev_ext:t2_lp_count", str(t2_lps["num_cases"]))

    gv_tbl = lev_ext["parry_mu_sub_and_gv_bounds"]
    assert gv_tbl["status"] == "PASS"
    gv_42 = next(r for r in gv_tbl["parry_and_gv_table"] if (r["q"], r["h"]) == (4, 2))
    assert_in_tex("lev_ext:q4_h2_t2_limit", f"{gv_42['bounds_by_t']['t=2']['lp_upper_const_t_fact_Cstar_t']:.4f}")

    dvt = lev_ext["dvt_constrained_audit"]
    assert dvt["status"] == "PASS"
    dvt_42_12 = next(r for r in dvt["constrained_dvt_cosets"] if (r["q"], r["h"], r["n"]) == (4, 2, 12))
    dvt_43_12 = next(r for r in dvt["constrained_dvt_cosets"] if (r["q"], r["h"], r["n"]) == (4, 3, 12))
    assert_in_tex("lev_ext:dvt_q4_h2_n12_ratio", f"{dvt_42_12['max_over_avg']:.6f}")
    assert_in_tex("lev_ext:dvt_q4_h2_n12_S", str(dvt_42_12["size_S"]))
    assert_in_tex("lev_ext:dvt_q4_h3_n12_ratio", f"{dvt_43_12['max_over_avg']:.6f}")

    # 9. Phase 4 — Windowed Sphere-Packing Bounds & Constrained Lifting (result_windowed_bounds.json)
    assert win_bnd["meta"]["all_assertions_passed"] is True
    sec1 = win_bnd["section1_b1_exact"]
    assert sec1["formula_violations"] == 0 and sec1["symmetry_violations"] == 0
    assert_in_tex("win_bnd:b1_checked", str(sec1["total_strings_checked"]))

    lp_u1 = next(r for r in win_bnd["section2_general_t_and_lp"]["lp_unconstrained_t1"] if (r["q"], r["n"]) == (4, 5))
    assert_in_tex("win_bnd:nu_ball_4_5_1", f"{lp_u1['nu_star_ball']:.6f}")

    parry_c = {(r["q"], r["h"]): r for r in win_bnd["section3_constrained_windowed"]["parry_constants"]}
    assert_in_tex("win_bnd:ub_q4_h2", f"{parry_c[(4, 2)]['best_windowed_ub_t1']:.4f}")
    assert_in_tex("win_bnd:ub_q3_h1", f"{parry_c[(3, 1)]['best_windowed_ub_t1']:.4f}")
    assert_in_tex("win_bnd:ub_q4_h1", f"{parry_c[(4, 1)]['best_windowed_ub_t1']:.4f}")
    lp_c425 = next(r for r in win_bnd["section3_constrained_windowed"]["lp_constrained_t1"] if (r["q"], r["h"], r["n"]) == (4, 2, 5))
    assert_in_tex("win_bnd:nu_ball_q4_h2_n5", f"{lp_c425['nu_star_all']:.3f}")

    sec4 = win_bnd["section4_constrained_lifting"]
    assert sec4["telescoping_lemma_q2_h2_violations"] == 0
    assert_in_tex("win_bnd:shortest_q3_h1_t2", sec4["shortest_t2_constrained_suffixes"]["q3_h1_t2"]["sample_witnesses"][0])
    assert_in_tex("win_bnd:shortest_q2_h2_t2", sec4["shortest_t2_constrained_suffixes"]["q2_h2_t2"]["sample_witnesses"][1])

    sec5 = win_bnd["section5_explicit_t1_codes"]
    assert all(r["violating_cosets"] == 0 for r in sec5["binary_adaptive_2bit_vt_unconstrained"])
    assert all(r["violating_cosets"] == 0 for r in sec5["binary_adaptive_2bit_vt_constrained"])
    c_b9 = next(r for r in sec5["binary_adaptive_2bit_vt_constrained"] if (r["h"], r["n"]) == (2, 9))
    c_b11 = next(r for r in sec5["binary_adaptive_2bit_vt_constrained"] if (r["h"], r["n"]) == (2, 11))
    assert c_b9["best_size"] == 6 and c_b11["best_size"] == 10

    # 10. Phase 4 — Open Problems: Cholesky SDPs, DNA q=4 n=6, DNA q=4 n=5 SL, Binary n=10 (result_open_problems.json)
    sdp = open_p["task1_lovasz_theta_p5"]
    for row in sdp["lovasz_theta"]:
        assert row["full_cholesky_verified"] is True
        if row["n"] == 6:
            assert_in_tex("open_p:theta:n6", f"{row['certified_dual_ub']:.3f}")
        else:
            assert_in_tex(f"open_p:theta:n{row['n']}:lb", f"{row['certified_primal_lb']:.3f}")
            assert_in_tex(f"open_p:theta:n{row['n']}:ub", f"{row['certified_dual_ub']:.3f}")
    for row in sdp["schrijver_theta_prime"]:
        assert row["full_cholesky_verified"] is True
        if row["n"] == 6:
            assert_in_tex("open_p:theta_p:n6", f"{row['certified_dual_ub']:.3f}")
        elif row["n"] == 7:
            assert_in_tex("open_p:theta_p:n7:lb", f"{row['certified_primal_lb']:.3f}")
        else:
            assert_in_tex(f"open_p:theta_p:n{row['n']}:lb", f"{row['certified_primal_lb']:.3f}")
            assert_in_tex(f"open_p:theta_p:n{row['n']}:ub", f"{row['certified_dual_ub']:.3f}")

    q4_n5_sl = open_p["task2_q4_open_problems"]["q4_n5_t1_unconstrained_sl"]
    assert q4_n5_sl["lp_cut_certificate"]["full_graph_verified"] is True
    assert_in_tex("open_p:q4_n5_sl:frac_ub", f"{q4_n5_sl['lp_cut_certificate']['final_dual_frac_ub']:.4f}")

    q4_n6 = open_p["task2_q4_open_problems"]["q4_n6_t1"]
    for reg in ("unconstrained", "h_le_2"):
        d = q4_n6[reg]
        assert d["A_CF"]["status"] == "CERTIFIED" and d["A_CF"]["lower_bound"] == 8 and d["A_CF"]["verified_cf"] is True
        assert d["alpha_ball"]["verified_ball"] is True and d["alpha_ball"]["lp_cut_certificate"]["full_graph_verified"] is True
        assert_in_tex(f"open_p:q4_n6_{reg}:ambient", str(d["ambient_size"]))
        assert_in_tex(f"open_p:q4_n6_{reg}:A_CF_nodes", str(d["A_CF"]["nodes"]))
        assert_in_tex(f"open_p:q4_n6_{reg}:ball_lb", str(d["alpha_ball"]["lower_bound"]))
        assert_in_tex(f"open_p:q4_n6_{reg}:ball_ub", str(d["alpha_ball"]["certified_upper_bound"]))
        assert_in_tex(f"open_p:q4_n6_{reg}:ratio", f"{d['alpha_ball']['lb_over_A_CF']:.3f}")
        assert_in_tex(f"open_p:q4_n6_{reg}:nu_star", f"{d['alpha_ball']['lp_cut_certificate']['base_lp_nu_star']:.3f}")
        assert_in_tex(f"open_p:q4_n6_{reg}:clique_ub", f"{d['alpha_ball']['lp_cut_certificate']['final_dual_frac_ub']:.3f}")

    bin10 = open_p["task3_binary_n10_t1"]
    assert bin10["s2_automorphism_verified"] is True
    assert bin10["alpha_ball"]["verified_ball"] is True and bin10["alpha_SL"]["verified_sl"] is True
    assert_in_tex("open_p:bin10:edges_ball", str(bin10["ball_conflict_edges"]))
    assert_in_tex("open_p:bin10:edges_sl", str(bin10["sl_conflict_edges"]))
    assert_in_tex("open_p:bin10:ball_lb", str(bin10["alpha_ball"]["lower_bound"]))
    assert_in_tex("open_p:bin10:ball_ub", str(bin10["alpha_ball"]["certified_upper_bound"]))
    assert_in_tex("open_p:bin10:ball_frac", f"{bin10['alpha_ball']['lp_cut_certificate']['final_dual_frac_ub']:.4f}")
    assert_in_tex("open_p:bin10:sl_lb", str(bin10["alpha_SL"]["lower_bound"]))
    assert_in_tex("open_p:bin10:sl_ub", str(bin10["alpha_SL"]["certified_upper_bound"]))
    assert_in_tex("open_p:bin10:sl_frac", f"{bin10['alpha_SL']['lp_cut_certificate']['final_dual_frac_ub']:.4f}")

    # 11. Dec 2026 Refereed Swarm Improvements (sl_n5, binary_n10, ball_n6, qary_gap, src design/audits)
    swarm = CHECKS / "swarm_2026-12-01"
    sl_n5 = json.loads((swarm / "sl_n5/result_sl_n5_exact.json").read_text(encoding="utf-8"))
    assert sl_n5["status"] == "CERTIFIED" and sl_n5["lower_bound"] == 17 and sl_n5["upper_bound"] == 17
    assert_in_tex("swarm:sl_n5:exact_17", str(sl_n5["upper_bound"]))

    bin10_ref = json.loads((swarm / "referee/binary_n10/result_referee_binary_n10.json").read_text(encoding="utf-8"))
    bin10_sum = json.loads((swarm / "binary_n10/result_binary_n10_t1.json").read_text(encoding="utf-8"))
    assert bin10_sum["separation_at_n10_decided"] is True
    assert bin10_sum["alpha_ball"]["lower_bound"] == 26 and bin10_sum["alpha_ball"]["upper_bound"] == 26
    assert bin10_sum["alpha_SL"]["lower_bound"] == 27 and bin10_sum["alpha_SL"]["upper_bound"] == 43
    assert_in_tex("swarm:bin10:ball_opt", str(bin10_sum["alpha_ball"]["upper_bound"]))
    assert_in_tex("swarm:bin10:sl_lb", str(bin10_sum["alpha_SL"]["lower_bound"]))
    assert_in_tex("swarm:bin10:sl_ub", str(bin10_sum["alpha_SL"]["upper_bound"]))
    assert_in_tex("swarm:bin10:bbmc_nodes", str(bin10_ref["cpu_certification_runs"]["bbmc_mcs_T27"]["total_nodes"]))
    assert_in_tex("swarm:bin10:gpu_nodes", str(bin10_ref["cpu_certification_runs"]["bbmc_mcs_T27"]["gpu_ball_T27_nodes"]))

    ball6_ref = json.loads((swarm / "referee/ball_n6/result_referee_ball_n6.json").read_text(encoding="utf-8"))
    assert ball6_ref["ALL_OK"] is True
    b6_u = ball6_ref["verdict_summary"]["unconstrained"]
    b6_h = ball6_ref["verdict_summary"]["h_le_2"]
    assert_in_tex("swarm:ball_n6_unc:lb", str(b6_u["lower_bound"]))
    assert_in_tex("swarm:ball_n6_unc:ub", str(b6_u["upper_bound"]))
    assert_in_tex("swarm:ball_n6_unc:ub_float", f"{b6_u['upper_bound_float']:.3f}")
    assert_in_tex("swarm:ball_n6_h2:lb", str(b6_h["lower_bound"]))
    assert_in_tex("swarm:ball_n6_h2:ub", str(b6_h["upper_bound"]))
    assert_in_tex("swarm:ball_n6_h2:ub_float", f"{b6_h['upper_bound_float']:.3f}")

    qgap = json.loads((swarm / "qary_gap/result_qary_gap_slow.json").read_text(encoding="utf-8"))
    qcases = {(c["q"], c["n"]): c for c in qgap["cases"]}
    qlps = {(l["q"], l["n"]): l for l in qgap["lp"]}
    assert qcases[(3, 5)]["A_exact"] == 24 and qcases[(4, 4)]["A_exact"] == 24
    assert_in_tex("swarm:qgap:q3_n7_ub", str(qlps[(3, 7)]["floor_nu_star"]))
    assert_in_tex("swarm:qgap:q4_n6_ub", str(qlps[(4, 6)]["floor_nu_star"]))

    d16 = json.loads((ROOT / "results/design_candidates_2026-12-01/summary_window_n16.json").read_text(encoding="utf-8"))
    assert d16[0]["verification"]["engine_colliding_pairs"] == 0
    assert_in_tex("src:design_n16:size", str(d16[0]["size"]))
    v2_full = json.loads((ROOT / "results/whitelist_audits_gpu/10x_v2_full/summary_report.json").read_text(encoding="utf-8"))
    assert_in_tex("src:10x_v2_full:total", str(v2_full["source"]["loaded_count"]))
    assert_in_tex("src:10x_v2_full:silent_pct", f"{v2_full['channel_audit_summary']['tier_summary']['silent_window_only']['affected_pct']:.2f}")

    # 12. Dec 3-4, 2026 Refereed Theory Swarm (guards, binary_n10_exact, qary_theory, GuardsAndBarriers.lean)
    swarm03 = CHECKS / "swarm_2026-12-03"
    guards_cp = json.loads((swarm03 / "guards/result_guard_characterization.json").read_text(encoding="utf-8"))
    guards_ref = json.loads((swarm03 / "referee/guards/result_referee_guards.json").read_text(encoding="utf-8"))
    assert guards_cp["ALL_OK"] is True and guards_ref["ALL_REFEREE_CHECKS_PASS"] is True
    assert_in_tex("swarm03:guards:t1_q4", str(guards_cp["t1_characterization"]["by_alphabet_q"]["4"]["L3_exact_universal_count_q2_qminus1"]))
    assert_in_tex("swarm03:guards:t2_q2", str(guards_cp["t2_characterization"]["exact_L5_counts_by_q"]["2"]["exact_universal_L5_guards"]))
    assert_in_tex("swarm03:guards:t2_q3", str(guards_cp["t2_characterization"]["exact_L5_counts_by_q"]["3"]["exact_universal_L5_guards"]))
    assert_in_tex("swarm03:guards:t2_q4", str(guards_cp["t2_characterization"]["exact_L5_counts_by_q"]["4"]["exact_universal_L5_guards"]))
    assert_in_tex("swarm03:guards:t2_q4_abcbd", str(guards_cp["t2_characterization"]["exact_L5_counts_by_q"]["4"]["extra_abcbd_non_disjoint_count"]))
    assert_in_tex("swarm03:guards:t2_q4_h1", str(guards_cp["t2_characterization"]["exact_L5_counts_by_q"]["4"]["h_le_1_valid_count"]))

    b10_ex = json.loads((swarm03 / "binary_n10_exact/result_binary_n10_exact.json").read_text(encoding="utf-8"))
    b10_ex_ref = json.loads((swarm03 / "referee/binary_n10_exact/result_referee_binary_n10_exact.json").read_text(encoding="utf-8"))
    assert b10_ex["status"] == "CERTIFIED" and b10_ex_ref["verdict"] == "ACCEPT"
    assert b10_ex["A_CF"]["upper_bound"] == 8 and b10_ex["alpha_SL"]["upper_bound"] == 27
    assert b10_ex_ref["independent_c99_T28_recertification"]["certified_upper_bound"] == 27
    assert_in_tex("swarm03:bin10:A_CF", str(b10_ex["A_CF"]["upper_bound"]))
    assert_in_tex("swarm03:bin10:cf_edges", str(b10_ex["problem"]["conflict_edges"]["CF"]))
    assert_in_tex("swarm03:bin10:sl_opt", str(b10_ex["alpha_SL"]["upper_bound"]))
    assert_in_tex("swarm03:bin10:sl_nodes_primary", str(b10_ex["alpha_SL"]["upper_bound_certifications"]["primary_T28_dyadic_mcs"]["total_nodes_deterministic"]))
    assert_in_tex("swarm03:bin10:sl_nodes_referee", str(b10_ex_ref["independent_c99_T28_recertification"]["total_nodes"]))

    qt = json.loads((swarm03 / "qary_theory/result_qary_theory.json").read_text(encoding="utf-8"))
    qt_ref = json.loads((swarm03 / "referee/qary_theory/result_referee_qary_theory.json").read_text(encoding="utf-8"))
    assert qt_ref["ALL_CORE_PROOFS_AND_CERTIFICATES_VERIFIED"] is True
    qt_map = {(r["q"], r["n"]): r for r in qt["track2_exact_computation"]["small_n_optima_summary"]}
    assert_in_tex("swarm03:qary:q3_n6_lb", str(qt_map[(3, 6)]["new_lb"]))
    assert_in_tex("swarm03:qary:q3_n6_ub", str(qt_map[(3, 6)]["new_ub"]))
    assert_in_tex("swarm03:qary:q3_n7_lb", str(qt_map[(3, 7)]["new_lb"]))
    assert_in_tex("swarm03:qary:q4_n5_lb", str(qt_map[(4, 5)]["new_lb"]))
    assert_in_tex("swarm03:qary:q4_n6_lb", str(qt_map[(4, 6)]["new_lb"]))
    assert_in_tex("swarm03:qary:a36_clq_nodes", str(qt["track2_exact_computation"]["double_certification_A3_6_le_61"]["solver_2"]["nodes"]))
    chi35 = qt["track2_exact_computation"]["chromatic_G3_5"]
    chif35 = chi35["fractional_chromatic_certificates"]
    assert_in_tex("swarm03:qary:chi_ub", str(chi35["upper_bound"]))
    assert_in_tex("swarm03:qary:chif_lb_num", chif35["c99_strengthened_lb_fraction"].split("/")[0])
    assert_in_tex("swarm03:qary:chif_ub_num", chif35["ub_exact_fraction"].split("/")[0])
    t1_mod = {(r["q"], r["n"]): r for r in qt["track1_linear_syndromes"]["t1_exhaustive_table"]}
    assert_in_tex("swarm03:qary:M44_cyc", str(t1_mod[(4, 4)]["M_min_cyclic"]))
    assert_in_tex("swarm03:qary:M45_cyc", str(t1_mod[(4, 5)]["M_min_cyclic"]))

    lean_ref = json.loads((swarm03 / "referee/lean/result_referee_lean.json").read_text(encoding="utf-8"))
    assert lean_ref["ALL_OK"] is True and (ROOT / "lean_proofs/GuardsAndBarriers.lean").exists()

    failed = [c for c in checks if not c["ok"]]
    return {
        "ok": len(failed) == 0,
        "total_checks": len(checks),
        "failed_checks": failed,
    }


def check_stale_claims() -> dict:
    """Scan active docs & manuscript for unfixed stale patterns or obsolete Phase 1-2 TODOs."""
    files = [
        PROJ / "slcodes.tex",
        PROJ / "CLAIMS.md",
        PROJ / "PROGRESS.md",
        PROJ / "THEORETICAL_PROBLEMS.md",
        ROOT / "WHAT_WE_LEARNED.md",
        ROOT / "README.md",
    ]
    correction_words = (
        "correcting", "replacing", "replaces", "erroneous", "wrong", "stale",
        "fixed", "fixing", "inverted", "inaccurately", "retraction", "earlier",
        "former", "re-verified", "contradiction", "bug", "eliminating", "no longer",
        "resolved", "refuting", "refuted", "zero",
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
        ("stale_n5_unc_ub31", re.compile(r"16\^?\\?\{?\\dagger\}?\s*\\?;?\s*\[31\]")),
        ("stale_n5_h2_ub26", re.compile(r"13\^?\\?\{?\\dagger\}?\s*\\?;?\s*\[26\]")),
        ("stale_n10_t2_lb16_ub19", re.compile(r"16\^?\\?\{?\\dagger\}?\s*\[19\]")),
        ("stale_aug_highs_col", re.compile(r"\(Aug\.\\?\s+HiGHS\)")),
        ("stale_hawkins_todo", re.compile(r"published.*freebarcodes.*remains.*TODO|not yet downloaded", re.I)),
        ("stale_cf_paywalled", re.compile(r"full texts remain paywalled|paywalled.*Clarke", re.I)),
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
    tex_text = (PROJ / "slcodes.tex").read_text(encoding="utf-8")
    valid_tags = {"PROVED", "VERIFIED", "CERTIFIED", "BEST-FOUND", "CONJECTURE", "TODO"}
    bad_tags = []
    todo_rows = []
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
        if status == "TODO":
            todo_rows.append({"line": lineno, "claim": cols[1]})
        evidence = cols[4]
        for ref in re.findall(r"`([^`]+\.(?:py|json|md|tex|lean))`", evidence):
            p = ROOT / ref
            if not p.exists():
                missing_artifacts.append({"line": lineno, "path": ref})

    # Verify zero TODO rows in slcodes.tex claim inventory table as well
    tex_todo_rows = re.findall(r"& \\texttt\{TODO\} &", tex_text)

    return {
        "ok": row_count > 0 and not bad_tags and not todo_rows and not tex_todo_rows and not missing_artifacts,
        "row_count": row_count,
        "bad_tags": bad_tags,
        "todo_rows": todo_rows,
        "tex_todo_rows": tex_todo_rows,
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
        extra = ""
        if k == "json_table_parity":
            extra = f" ({v['total_checks']} checks)"
        elif k == "claims_manifest":
            extra = f" ({v['row_count']} rows, {len(v['todo_rows'])} TODOs)"
        elif k == "python_import_safety":
            extra = f" ({v['count']} modules)"
        elif k == "latex_structure":
            extra = f" ({v['label_count']} labels, {v['bibitem_count']} bibitems)"
        print(f"  {k}: ok={v['ok']}{extra}")
        if not v["ok"]:
            print("   DETAILS:", json.dumps(v, indent=2))
    if not report["all_ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
