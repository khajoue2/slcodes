#!/usr/bin/env python3
"""Independent adversarial referee auditor for `lean_proofs/GuardsAndBarriers.lean`.

Pure Python 3.12 stdlib, zero external dependencies, import-safe (`if __name__ == "__main__":`).

Performs:
1. Comment-stripped static scan of `GuardsAndBarriers.lean` for `sorry`, `admit`, `axiom `,
   `unsafe`, `implemented_by`, `extern`, `native_decide`, `set_option debug.skipKernelTC`,
   and other trust-weakening directives (`partial`, `opaque`, `csimp`, `macro`, `elab`, etc.).
2. Exact line and declaration counting (`theorem`, `lemma`, `def`, `inductive`) and parity
   comparison against `lean_notes/REPORT.md`.
3. Line-by-line AST/token definition comparison (`win`, `ReadBall`, `levStep`, `lev`,
   `minTakeRight`, `minTakeLeft`, `seqlev`, `minBoxRow`, `minBox`, `dbox`, `headRun`,
   `maxrun`, `Del1`, `del1Unique`, `NoDup`, `InSumClass`) against `ChannelCriteria.lean`,
   `ConstrainedIndels.lean`, `LiftingAndSafeDel.lean`, `WindowedChannel.lean`, and
   `EditDistance.lean`.
4. Signature & quantifier audit of all 12 headline theorems (plus all 30 theorems in
   `lean_notes/REPORT.md` Section 3).
5. Independent from-scratch combinatorial falsification suite testing operational `ReadBall`,
   `lev`, `seqlev`, `dbox`, `maxrun`, `Del1`, `InSumClass`, `vtSum`, adaptive suffixes,
   `(t+1, t)` lifting (`t=0,1,2`), and constant guards (`q=2,3,4`, `m=1,2,3,4`, `h=1,2,3`).
6. Optional `--run-lean` mode invoking Lean 4.36.0 directly on `GuardsAndBarriers.lean` and
   running `#print axioms` across all 140 theorems via a temporary file in `/tmp/`.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any


WORKSPACE_ROOT = Path("/home/farzaneh/projects/slcodes")
TARGET_LEAN = WORKSPACE_ROOT / "lean_proofs" / "GuardsAndBarriers.lean"
REPORT_MD = (
    WORKSPACE_ROOT
    / "new_checks_2026-11-21"
    / "swarm_2026-12-03"
    / "lean_notes"
    / "REPORT.md"
)
SIBLING_LEAN_FILES = {
    "ChannelCriteria.lean": WORKSPACE_ROOT / "lean_proofs" / "ChannelCriteria.lean",
    "ConstrainedIndels.lean": WORKSPACE_ROOT / "lean_proofs" / "ConstrainedIndels.lean",
    "LiftingAndSafeDel.lean": WORKSPACE_ROOT / "lean_proofs" / "LiftingAndSafeDel.lean",
    "WindowedChannel.lean": WORKSPACE_ROOT / "lean_proofs" / "WindowedChannel.lean",
    "EditDistance.lean": WORKSPACE_ROOT / "lean_proofs" / "EditDistance.lean",
}
LEAN_BIN = Path(
    "/home/farzaneh/.elan/toolchains/leanprover--lean4---v4.36.0/bin/lean"
)
DEFAULT_JSON_OUT = (
    WORKSPACE_ROOT
    / "new_checks_2026-11-21"
    / "swarm_2026-12-03"
    / "referee"
    / "lean"
    / "result_referee_lean.json"
)

HEADLINE_THEOREMS = [
    "thm_sum_class_clique",
    "thm_sum_refining_syndrome_ge_qn",
    "thm_lemma_A_syndrome_barrier",
    "thm_adapt_suffix_maxrun_iff",
    "thm_adaptSuffixBool_maxrun_iff",
    "thm_dna_adapt_bitchannel_safe",
    "thm_adapt_vt_n9_h2_opt_size6",
    "thm_disjoint_alphabet_suffix_lift_rev",
    "thm_len3_constant_guard_iff",
    "thm_all_len2_guards_impossible",
    "thm_all_palindromic_len3_guards_impossible",
    "thm_dna_48_of_64_len3_guards",
]

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


# ============================================================================
# 1. Comment-Aware Static Scanner & Declaration Parser
# ============================================================================


def strip_lean_comments_keep_lines(source: str) -> str:
    """Strip `--` line comments and nested `/- ... -/` block comments, preserving newlines."""
    out: list[str] = []
    i = 0
    n = len(source)
    depth = 0
    in_str = False
    while i < n:
        if depth == 0 and not in_str and source[i : i + 2] == "--":
            while i < n and source[i] != "\n":
                i += 1
            continue
        if not in_str and source[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and source[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth > 0:
            if source[i] == "\n":
                out.append("\n")
            i += 1
            continue
        if source[i] == '"':
            in_str = not in_str
            out.append(source[i])
            i += 1
            continue
        if in_str and source[i] == "\\" and i + 1 < n:
            out.append(source[i : i + 2])
            i += 2
            continue
        out.append(source[i])
        i += 1
    if depth != 0:
        raise ValueError(f"Unclosed Lean block comment (depth={depth})")
    return "".join(out)


def scan_shortcuts_and_counts(lean_path: Path) -> dict[str, Any]:
    raw = lean_path.read_text(encoding="utf-8")
    raw_lines = raw.splitlines()
    clean = strip_lean_comments_keep_lines(raw)
    clean_lines = clean.splitlines()
    assert len(raw_lines) == len(clean_lines), "Line count mismatch after comment stripping"

    banned_patterns: dict[str, re.Pattern[str]] = {
        "sorry": re.compile(r"\bsorry\b"),
        "sorryAx": re.compile(r"\bsorryAx\b"),
        "admit": re.compile(r"\badmit\b"),
        "axiom_space": re.compile(r"axiom "),
        "axiom_word": re.compile(r"\baxiom\b"),
        "unsafe": re.compile(r"\bunsafe\b"),
        "implemented_by": re.compile(r"\bimplemented_by\b"),
        "extern": re.compile(r"\bextern\b"),
        "native_decide": re.compile(r"\bnative_decide\b"),
        "set_option_skipKernelTC": re.compile(r"set_option\s+debug\.skipKernelTC"),
        "skipKernelTC_any": re.compile(r"skipKernelTC"),
        "partial": re.compile(r"\bpartial\b"),
        "opaque": re.compile(r"\bopaque\b"),
        "csimp": re.compile(r"\bcsimp\b"),
        "trustCompiler": re.compile(r"\btrustCompiler\b"),
        "macro_or_elab": re.compile(r"\b(?:macro|macro_rules|elab|elab_rules|syntax)\b"),
        "import_stmt": re.compile(r"^\s*import\b"),
    }

    hits: dict[str, list[dict[str, Any]]] = {k: [] for k in banned_patterns}
    for lineno, line in enumerate(clean_lines, start=1):
        for key, pat in banned_patterns.items():
            if pat.search(line):
                hits[key].append({"line": lineno, "text": line.strip()})

    decl_re = re.compile(
        r"^\s*(?P<attr>(?:@\[[^\]]+\]\s*)*)(?P<priv>private\s+)?(?P<kind>theorem|lemma|def|inductive|structure|abbrev)\s+(?P<name>[A-Za-z0-9_']+)"
    )
    declarations: list[dict[str, Any]] = []
    for lineno, line in enumerate(clean_lines, start=1):
        m = decl_re.match(line)
        if m:
            declarations.append(
                {
                    "line": lineno,
                    "kind": m.group("kind"),
                    "name": m.group("name"),
                    "private": bool(m.group("priv")),
                    "attrs": (m.group("attr") or "").strip(),
                }
            )

    counts_by_kind: dict[str, int] = {}
    public_counts_by_kind: dict[str, int] = {}
    private_counts_by_kind: dict[str, int] = {}
    for d in declarations:
        k = d["kind"]
        counts_by_kind[k] = counts_by_kind.get(k, 0) + 1
        if d["private"]:
            private_counts_by_kind[k] = private_counts_by_kind.get(k, 0) + 1
        else:
            public_counts_by_kind[k] = public_counts_by_kind.get(k, 0) + 1

    decide_uses = sum(len(re.findall(r"\bdecide\b", ln)) for ln in clean_lines)

    return {
        "sha256": hashlib.sha256(raw.encode("utf-8")).hexdigest(),
        "total_lines": len(raw_lines),
        "total_bytes": len(raw.encode("utf-8")),
        "banned_hits": {k: len(v) for k, v in hits.items()},
        "banned_hit_details": {k: v for k, v in hits.items() if v},
        "all_banned_zero": all(len(v) == 0 for v in hits.values()),
        "counts_by_kind": counts_by_kind,
        "public_counts_by_kind": public_counts_by_kind,
        "private_counts_by_kind": private_counts_by_kind,
        "theorem_count": counts_by_kind.get("theorem", 0),
        "lemma_count": counts_by_kind.get("lemma", 0),
        "theorem_or_lemma_count": counts_by_kind.get("theorem", 0)
        + counts_by_kind.get("lemma", 0),
        "def_count": counts_by_kind.get("def", 0),
        "inductive_count": counts_by_kind.get("inductive", 0),
        "total_declarations": len(declarations),
        "kernel_decide_token_uses": decide_uses,
        "declarations": declarations,
    }


def check_report_parity(
    static_info: dict[str, Any], report_path: Path
) -> dict[str, Any]:
    report_text = report_path.read_text(encoding="utf-8")

    def extract_metric(label_regex: str) -> int:
        m = re.search(label_regex + r"\s*\|\s*`([0-9,]+)`", report_text)
        if not m:
            raise ValueError(f"Could not find metric {label_regex} in {report_path}")
        return int(m.group(1).replace(",", ""))

    rep_lines = extract_metric(r"\|\s*Total lines")
    rep_total_decls = extract_metric(
        r"\|\s*Total declarations \(`def` / `inductive` / `theorem`\)"
    )
    rep_thm_lemma = extract_metric(r"\|\s*`theorem` / `lemma` declarations")
    rep_sorry = extract_metric(r"\|\s*`sorry` / `admit` / custom `axiom` count")
    rep_native = extract_metric(r"\|\s*`native_decide` count")

    # Parse Section 3 Axiom Audit table from REPORT.md
    report_axioms: dict[str, list[str]] = {}
    for m in re.finditer(
        r"^\|\s*`([A-Za-z0-9_']+)`\s*\|\s*`\[([^\]]*)\]`\s*\|",
        report_text,
        flags=re.M,
    ):
        tname = m.group(1)
        axs = [a.strip() for a in m.group(2).split(",") if a.strip()]
        report_axioms[tname] = axs

    parity = {
        "report_total_lines": rep_lines,
        "actual_total_lines": static_info["total_lines"],
        "lines_match": rep_lines == static_info["total_lines"],
        "report_total_declarations": rep_total_decls,
        "actual_total_declarations": static_info["total_declarations"],
        "total_declarations_match": rep_total_decls
        == static_info["total_declarations"],
        "report_theorem_or_lemma": rep_thm_lemma,
        "actual_theorem_or_lemma": static_info["theorem_or_lemma_count"],
        "actual_theorem_only": static_info["theorem_count"],
        "actual_lemma_only": static_info["lemma_count"],
        "theorem_or_lemma_match": rep_thm_lemma
        == static_info["theorem_or_lemma_count"],
        "report_sorry_count": rep_sorry,
        "actual_sorry_count": static_info["banned_hits"]["sorry"]
        + static_info["banned_hits"]["admit"]
        + static_info["banned_hits"]["axiom_word"],
        "sorry_match": rep_sorry == 0 and static_info["all_banned_zero"],
        "report_native_decide_count": rep_native,
        "actual_native_decide_count": static_info["banned_hits"]["native_decide"],
        "native_decide_match": rep_native
        == static_info["banned_hits"]["native_decide"]
        == 0,
        "report_axiom_table_entries": len(report_axioms),
        "report_axioms": report_axioms,
    }
    parity["all_report_metrics_match"] = (
        parity["lines_match"]
        and parity["total_declarations_match"]
        and parity["theorem_or_lemma_match"]
        and parity["sorry_match"]
        and parity["native_decide_match"]
    )
    return parity


# ============================================================================
# 2. Cross-Module Definition & Headline Theorem Statement Fidelity Check
# ============================================================================


def extract_top_level_blocks(lean_path: Path) -> dict[str, dict[str, Any]]:
    """Extract top-level Lean declarations (clean code + line span)."""
    raw = lean_path.read_text(encoding="utf-8")
    clean_lines = strip_lean_comments_keep_lines(raw).splitlines()
    start_re = re.compile(
        r"^(?P<attr>(?:@\[[^\]]+\]\s*)*)(?P<priv>private\s+)?(?P<kind>theorem|lemma|def|inductive|structure|abbrev)\s+(?P<name>[A-Za-z0-9_']+)"
    )
    stop_re = re.compile(
        r"^(?:(?:@\[[^\]]+\]\s*)*(?:private\s+)?(?:theorem|lemma|def|inductive|structure|abbrev)\s+|end\s+SlCodes\b|#print\b)"
    )

    blocks: dict[str, dict[str, Any]] = {}
    i = 0
    n = len(clean_lines)
    while i < n:
        m = start_re.match(clean_lines[i])
        if not m:
            i += 1
            continue
        name = m.group("name")
        kind = m.group("kind")
        start_line = i + 1
        j = i + 1
        while j < n and not stop_re.match(clean_lines[j]):
            j += 1
        # Trim trailing blank lines
        end_idx = j - 1
        while end_idx > i and not clean_lines[end_idx].strip():
            end_idx -= 1
        body = "\n".join(clean_lines[i : end_idx + 1]).strip()
        # Normalize `private ` away when comparing helper definitions across files
        norm = re.sub(r"\s+", " ", re.sub(r"^private\s+", "", body)).strip()
        blocks[name] = {
            "name": name,
            "kind": kind,
            "start_line": start_line,
            "end_line": end_idx + 1,
            "body": body,
            "normalized": norm,
        }
        i = j
    return blocks


def extract_theorem_statement(block_body: str) -> str:
    """Extract the formal type signature up to the theorem-level `:= by` (or `:=`)."""
    m_eol = re.search(r":=\s*by\s*(?:\n|$)", block_body)
    if m_eol:
        return block_body[: m_eol.start()].strip()
    idx = block_body.rfind(":= by")
    if idx != -1:
        return block_body[:idx].strip()
    # Pattern-matched theorems or term-mode proofs: take up to first `\n  |` or `:=`
    m = re.search(r"(?::=|\n\s*\|)", block_body)
    if m:
        return block_body[: m.start()].strip()
    return block_body.strip()


def audit_definitions_and_statements() -> dict[str, Any]:
    target_blocks = extract_top_level_blocks(TARGET_LEAN)
    sibling_blocks = {
        fname: extract_top_level_blocks(fpath)
        for fname, fpath in SIBLING_LEAN_FILES.items()
    }

    expected_cross_matches: list[tuple[str, list[str]]] = [
        ("Del1", ["ConstrainedIndels.lean", "LiftingAndSafeDel.lean"]),
        ("del1Unique", ["ConstrainedIndels.lean", "LiftingAndSafeDel.lean"]),
        ("NoDup", ["ConstrainedIndels.lean", "LiftingAndSafeDel.lean"]),
        (
            "win",
            [
                "ChannelCriteria.lean",
                "LiftingAndSafeDel.lean",
                "WindowedChannel.lean",
                "EditDistance.lean",
            ],
        ),
        (
            "ReadBall",
            [
                "ChannelCriteria.lean",
                "LiftingAndSafeDel.lean",
                "WindowedChannel.lean",
                "EditDistance.lean",
            ],
        ),
        (
            "levStep",
            ["ChannelCriteria.lean", "LiftingAndSafeDel.lean", "EditDistance.lean"],
        ),
        (
            "lev",
            ["ChannelCriteria.lean", "LiftingAndSafeDel.lean", "EditDistance.lean"],
        ),
        ("minTakeRight", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("minTakeLeft", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("seqlev", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("minBoxRow", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("minBox", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("dbox", ["ChannelCriteria.lean", "LiftingAndSafeDel.lean"]),
        ("headRun", ["ConstrainedIndels.lean", "LiftingAndSafeDel.lean"]),
        ("maxrun", ["ConstrainedIndels.lean", "LiftingAndSafeDel.lean"]),
    ]

    def_comparisons: list[dict[str, Any]] = []
    mismatches: list[dict[str, Any]] = []
    for dname, sib_list in expected_cross_matches:
        assert dname in target_blocks, f"Missing definition {dname} in GuardsAndBarriers.lean"
        tblock = target_blocks[dname]
        sib_results = {}
        for sfile in sib_list:
            assert dname in sibling_blocks[sfile], f"Missing {dname} in {sfile}"
            sblock = sibling_blocks[sfile][dname]
            eq = tblock["normalized"] == sblock["normalized"]
            sib_results[sfile] = {
                "lines": f"{sblock['start_line']}-{sblock['end_line']}",
                "exact_normalized_match": eq,
            }
            if not eq:
                mismatches.append(
                    {
                        "definition": dname,
                        "sibling": sfile,
                        "target_norm": tblock["normalized"],
                        "sibling_norm": sblock["normalized"],
                    }
                )
        def_comparisons.append(
            {
                "definition": dname,
                "guards_and_barriers_lines": f"{tblock['start_line']}-{tblock['end_line']}",
                "sibling_matches": sib_results,
            }
        )

    # Audit new module-specific definitions (InSumClass, vtSum, adaptSuffix*, dnaHi/Lo)
    module_specific_defs = [
        "insAt",
        "delAt",
        "Del1Confusable",
        "IsSingleDelCode",
        "wordSum",
        "sumMod",
        "InSumClass",
        "sumCliqueBase",
        "sumCliqueSym",
        "sumCliqueWord",
        "levFast",
        "dboxFast",
        "adaptSuffix",
        "adaptSuffixBool",
        "finComp",
        "adaptSuffixFin",
        "dnaHi",
        "dnaLo",
        "vtSumAux",
        "vtSum",
        "adaptVTCoset",
        "adaptVT9_h2",
        "dnaAdaptVT5_33",
        "allDNALen3Guards",
    ]
    new_def_anchors: dict[str, dict[str, Any]] = {}
    for dname in module_specific_defs:
        b = target_blocks[dname]
        new_def_anchors[dname] = {
            "lines": f"{b['start_line']}-{b['end_line']}",
            "normalized": b["normalized"],
        }

    # Verify exact crucial definition substrings (guarding against off-by-one bugs)
    in_sum_ok = (
        target_blocks["InSumClass"]["normalized"]
        == "def InSumClass {q : Nat} (hq : 0 < q) (n : Nat) (a : Fin q) (x : List (Fin q)) : Prop := x.length = n ∧ sumMod hq x = a"
    )
    vt_1indexed_ok = (
        target_blocks["vtSum"]["normalized"]
        == "def vtSum (x : List Bool) : Nat := vtSumAux 1 x"
    )
    dbox_lo_ok = "let lo := u.length - t" in target_blocks["dbox"]["normalized"]
    readball_len_ok = "p.length = n ∧ ∃ x z : List α, dL w x ≤ t ∧ win n x z = p" in target_blocks["ReadBall"]["normalized"]

    headline_audit: list[dict[str, Any]] = []
    for tname in HEADLINE_THEOREMS:
        assert tname in target_blocks, f"Missing headline theorem {tname}"
        b = target_blocks[tname]
        stmt = extract_theorem_statement(b["body"])
        stmt_norm = re.sub(r"\s+", " ", stmt)
        # Check for vacuous `False →` in premises (note `→ False` at end is `ReadBall` disjointness!)
        has_vacuous_false_premise = bool(re.search(r"\bFalse\s*→", stmt_norm))
        headline_audit.append(
            {
                "theorem": tname,
                "lines": f"{b['start_line']}-{b['end_line']}",
                "statement": stmt_norm,
                "has_vacuous_false_premise": has_vacuous_false_premise,
            }
        )

    return {
        "cross_module_definitions_checked": len(def_comparisons),
        "cross_module_mismatches": mismatches,
        "all_cross_module_definitions_exact": len(mismatches) == 0,
        "definition_comparisons": def_comparisons,
        "module_specific_definitions": new_def_anchors,
        "spot_checks": {
            "InSumClass_exact": in_sum_ok,
            "vtSum_1_indexed_exact": vt_1indexed_ok,
            "dbox_lo_truncating_sub_exact": dbox_lo_ok,
            "ReadBall_length_conjunct_exact": readball_len_ok,
        },
        "all_spot_checks_ok": in_sum_ok
        and vt_1indexed_ok
        and dbox_lo_ok
        and readball_len_ok,
        "headline_theorems": headline_audit,
        "zero_vacuous_premises": all(
            not h["has_vacuous_false_premise"] for h in headline_audit
        ),
    }


# ============================================================================
# 3. Independent From-Scratch Python Mathematical Falsification Suite
# ============================================================================


def py_lev(u: tuple[int, ...], v: tuple[int, ...]) -> int:
    m, n = len(u), len(v)
    prev = list(range(n + 1))
    for i in range(1, m + 1):
        curr = [i] + [0] * n
        ui = u[i - 1]
        for j in range(1, n + 1):
            cost = 0 if ui == v[j - 1] else 1
            curr[j] = min(prev[j] + 1, curr[j - 1] + 1, prev[j - 1] + cost)
        prev = curr
    return prev[n]


def py_dp_table(u: tuple[int, ...], v: tuple[int, ...]) -> list[list[int]]:
    m, n = len(u), len(v)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        dp[i][0] = i
    for j in range(n + 1):
        dp[0][j] = j
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            cost = 0 if u[i - 1] == v[j - 1] else 1
            dp[i][j] = min(dp[i - 1][j] + 1, dp[i][j - 1] + 1, dp[i - 1][j - 1] + cost)
    return dp


def py_seqlev(u: tuple[int, ...], v: tuple[int, ...]) -> int:
    dp = py_dp_table(u, v)
    m, n = len(u), len(v)
    return min(min(dp[m][j] for j in range(n + 1)), min(dp[i][n] for i in range(m + 1)))


def py_dbox(t: int, u: tuple[int, ...], v: tuple[int, ...]) -> int:
    dp = py_dp_table(u, v)
    m, n = len(u), len(v)
    sl = min(min(dp[m][j] for j in range(n + 1)), min(dp[i][n] for i in range(m + 1)))
    lo = max(0, m - t)
    box = min(
        dp[i][j]
        for i in range(lo, m + 1)
        for j in range(lo, max(lo, n) + 1)
    )
    return min(sl, box)


def py_edits_within(w: tuple[int, ...], q: int, t: int) -> set[tuple[int, ...]]:
    """Operational BFS generating `E_t(w) = {x : lev(w, x) <= t}` directly from 1-edit steps."""
    frontier = {w}
    visited = {w}
    for _ in range(t):
        nxt: set[tuple[int, ...]] = set()
        for s in frontier:
            L = len(s)
            for i in range(L):
                # deletion
                cand = s[:i] + s[i + 1 :]
                if cand not in visited:
                    nxt.add(cand)
                # substitution + insertion before i
                for a in range(q):
                    if a != s[i]:
                        sub = s[:i] + (a,) + s[i + 1 :]
                        if sub not in visited:
                            nxt.add(sub)
                    ins = s[:i] + (a,) + s[i:]
                    if ins not in visited:
                        nxt.add(ins)
            for a in range(q):
                ins_end = s + (a,)
                if ins_end not in visited:
                    nxt.add(ins_end)
        visited |= nxt
        frontier = nxt
    return visited


def py_operational_read_ball(
    w: tuple[int, ...], q: int, n: int, t: int
) -> set[tuple[int, ...]]:
    """Physical fixed-window read ball `{win_n(x + z) : x in E_t(w), z in Sigma_q^*}`."""
    ball: set[tuple[int, ...]] = set()
    for x in py_edits_within(w, q, t):
        if len(x) >= n:
            ball.add(x[:n])
        else:
            need = n - len(x)
            for z in itertools.product(range(q), repeat=need):
                ball.add(x + z)
    return ball


def py_maxrun(w: tuple[int, ...]) -> int:
    if not w:
        return 0
    best = cur = 1
    for i in range(1, len(w)):
        cur = cur + 1 if w[i] == w[i - 1] else 1
        if cur > best:
            best = cur
    return best


def py_del1_ball(w: tuple[int, ...]) -> set[tuple[int, ...]]:
    return {w[:i] + w[i + 1 :] for i in range(len(w))}


def py_vt_sum_1idx(w: tuple[int, ...]) -> int:
    return sum((i + 1) * w[i] for i in range(len(w)))


def py_adapt_suffix(w: tuple[int, ...], q: int) -> tuple[int, ...]:
    if not w:
        return ()
    c = q - 1 - w[-1]
    return w + (c, c)


def run_adversarial_falsification_suite() -> dict[str, Any]:
    results: dict[str, Any] = {}

    # 0. Cross-check operational read ball vs `seqlev <= t` (Thm 2) & `project_files/slcode.py`
    sys.path.insert(0, str(WORKSPACE_ROOT / "project_files"))
    import slcode as repo_slcode  # pure stdlib, zero side effects

    slcode_parity_checks = 0
    for w in itertools.product(range(4), repeat=4):
        b_op = py_operational_read_ball(w, 4, 4, 1)
        b_repo = repo_slcode.sl_ball(w, 4)
        assert b_op == b_repo, f"sl_ball mismatch at {w}"
        slcode_parity_checks += 1
    results["slcode_py_ball_parity_q4_n4_t1"] = {
        "words_checked": slcode_parity_checks,
        "mismatches": 0,
    }

    # 1. Pillar 1: Lemma A (`|I_1(y)| == (q-1)*n + 1`), `K_6` in `G_3(2)`, and Lemma B sum-class cliques
    lemma_a_cases = 0
    for q in (1, 2, 3, 4):
        for n in (1, 2, 3, 4):
            all_x = list(itertools.product(range(q), repeat=n))
            for y in itertools.product(range(q), repeat=n - 1):
                star = [x for x in all_x if y in py_del1_ball(x)]
                assert len(star) == (q - 1) * n + 1, f"Lemma A failed at q={q}, n={n}, y={y}"
                lemma_a_cases += 1

    # G_3(2) 6-clique check (`ω(G_3(2)) = 6 > 5`)
    g3_2_k6 = [(0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)]
    for u, v in itertools.combinations(g3_2_k6, 2):
        assert py_del1_ball(u) & py_del1_ball(v), f"Not adjacent in G_3(2): {u}, {v}"

    # Lemma B (`thm_sum_class_clique`): q in {3, 4, 5}, n in {2..6}, all residues a in Z_q
    lemma_b_cases = 0
    for q in (3, 4, 5):
        for n in range(2, 7):
            for a in range(q):
                y_base = (1,) + (0,) * (n - 2) if a == 0 else (0,) * (n - 1)
                c_sym = (q - 1) if a == 0 else a
                clique = [y_base[:i] + (c_sym,) + y_base[i:] for i in range(n)]
                assert len(set(clique)) == n, f"Duplicate in sumCliqueWord q={q},n={n},a={a}"
                for w in clique:
                    assert len(w) == n and sum(w) % q == a
                    assert y_base in py_del1_ball(w)
                lemma_b_cases += 1

    # Boundary sharpness at q=2, n=2: A_0 = {(0,0), (1,1)} has disjoint D_1 balls (1 < 2 classes)
    assert not (py_del1_ball((0, 0)) & py_del1_ball((1, 1)))

    results["pillar1_cliques_and_barriers"] = {
        "lemma_A_y_instances_verified": lemma_a_cases,
        "g3_2_six_clique_verified": True,
        "lemma_B_sum_clique_instances_verified": lemma_b_cases,
        "lemma_B_q2_n2_boundary_sharpness_verified": True,
    }

    # 2. Pillar 2: Adaptive 2-symbol homopolymer preservation, operational ReadBall cosets, DNA lift, sharpness
    maxrun_iff_checks = 0
    for q in (2, 4):
        for h in (2, 3):
            for k in range(1, 5):
                for x in itertools.product(range(q), repeat=k):
                    y = py_adapt_suffix(x, q)
                    assert (py_maxrun(y) <= h) == (py_maxrun(x) <= h)
                    maxrun_iff_checks += 1
    # Boundary failures for maxrun preservation: h=1 fails (`[0] -> [0,1,1]` has maxrun 2 > 1),
    # and odd q=3 with `finComp(1) = 1` fails (`[1,1] -> [1,1,1,1]` has maxrun 4 > 2).
    assert py_maxrun((0,)) <= 1 and py_maxrun(py_adapt_suffix((0,), 2)) == 2
    assert py_maxrun((1, 1)) <= 2 and py_maxrun(py_adapt_suffix((1, 1), 3)) == 4

    # Operational ReadBall checks on binary `adaptVTCoset` for n = 3..7 (k = 1..5), ALL cosets!
    adapt_coset_checks = 0
    n7_coset0_size = 0
    for n in (3, 4, 5, 6, 7):
        k = n - 2
        mod = 2 * k
        all_k = list(itertools.product(range(2), repeat=k))
        for a in range(mod):
            coset = [py_adapt_suffix(x, 2) for x in all_k if py_vt_sum_1idx(x) % mod == a]
            if n == 7 and a == 0:
                n7_coset0_size = len(coset)
            balls = [py_operational_read_ball(w, 2, n, 1) for w in coset]
            for i in range(len(coset)):
                for j in range(i + 1, len(coset)):
                    assert py_dbox(1, coset[i], coset[j]) >= 3
                    assert not (balls[i] & balls[j]), f"Collision in adaptVTCoset n={n}, a={a}"
            adapt_coset_checks += 1
    assert n7_coset0_size == 4

    # Operational ReadBall check on `adaptVT9_h2` (exact 6 codewords in S_2(9, 2))
    adapt_vt9_h2 = [
        (0, 0, 1, 0, 1, 1, 0, 1, 1),
        (0, 0, 1, 1, 0, 0, 1, 0, 0),
        (0, 1, 0, 0, 1, 0, 1, 0, 0),
        (1, 0, 1, 1, 0, 1, 0, 1, 1),
        (1, 1, 0, 0, 1, 1, 0, 1, 1),
        (1, 1, 0, 1, 0, 0, 1, 0, 0),
    ]
    assert len(set(adapt_vt9_h2)) == 6
    vt9_balls = []
    for w in adapt_vt9_h2:
        assert len(w) == 9 and py_maxrun(w) <= 2
        assert py_vt_sum_1idx(w[:7]) % 14 == 0
        assert w == py_adapt_suffix(w[:7], 2)
        vt9_balls.append(py_operational_read_ball(w, 2, 9, 1))
    for i in range(6):
        for j in range(i + 1, 6):
            assert py_dbox(1, adapt_vt9_h2[i], adapt_vt9_h2[j]) >= 3
            assert not (vt9_balls[i] & vt9_balls[j])

    # Operational ReadBall check on `dnaAdaptVT5_33` (`q = 4, n = 5, h <= 2`, size 4)
    dna_vt5_33 = [
        (0, 0, 3, 0, 0),
        (1, 1, 2, 1, 1),
        (2, 2, 1, 2, 2),
        (3, 3, 0, 3, 3),
    ]
    dna_balls = [py_operational_read_ball(w, 4, 5, 1) for w in dna_vt5_33]
    for w in dna_vt5_33:
        assert py_maxrun(w) <= 2 and w == py_adapt_suffix(w[:3], 4)
    for i in range(4):
        for j in range(i + 1, 4):
            assert not (dna_balls[i] & dna_balls[j])

    # Sharpness obstructions of Theorem 16(3):
    # (3a) modulus 2k-1 = 7 at k=4: 000011 & 001100 collide at 000110
    assert (0, 0, 0, 1, 1, 0) in (
        py_operational_read_ball((0, 0, 0, 0, 1, 1), 2, 6, 1)
        & py_operational_read_ball((0, 0, 1, 1, 0, 0), 2, 6, 1)
    )
    # (3b) all 4 constant 2-bit suffixes fail on 0110 & 1001 (both vtSum=5, weight=2, lev=3)
    x_3b, y_3b = (0, 1, 1, 0), (1, 0, 0, 1)
    assert py_vt_sum_1idx(x_3b) == py_vt_sum_1idx(y_3b) == 5 and py_lev(x_3b, y_3b) == 3
    for s in itertools.product(range(2), repeat=2):
        assert py_operational_read_ball(x_3b + s, 2, 6, 1) & py_operational_read_ball(
            y_3b + s, 2, 6, 1
        )
    # (3c) adaptive 1-bit suffix fails on 0010 & 1100 (both vtSum=3, lev=3) -> 10010
    assert (1, 0, 0, 1, 0) in (
        py_operational_read_ball((0, 0, 1, 0, 1), 2, 5, 1)
        & py_operational_read_ball((1, 1, 0, 0, 1), 2, 5, 1)
    )

    results["pillar2_adaptive_vt"] = {
        "maxrun_iff_instances_verified": maxrun_iff_checks,
        "h1_and_odd_q_boundary_failures_confirmed": True,
        "binary_cosets_operationally_verified_n3_to_n7": adapt_coset_checks,
        "n7_coset0_size": n7_coset0_size,
        "n9_h2_size6_operational_readball_disjoint": True,
        "dna_n5_coset33_size4_operational_readball_disjoint": True,
        "all_3_sharpness_obstructions_confirmed": True,
    }

    # 3. Pillar 3: `(t+1, t)` Disjoint-Alphabet Lifting (`t=0,1,2`) & Length-1/2/3 Constant-Guard Dichotomy
    rev_lift_pairs = 0
    # Test t = 0, 1, 2 on binary payloads of length k = 1..5 (`B1 = (1,)*(t+1)`, `B2 = (0,)*t`)
    for t in (0, 1, 2):
        suffix = (1,) * (t + 1) + (0,) * t
        for k in range(1, 6):
            words = list(itertools.product(range(2), repeat=k))
            for i in range(len(words)):
                for j in range(i + 1, len(words)):
                    if py_lev(words[i], words[j]) >= 2 * t + 1:
                        u = words[i] + suffix
                        v = words[j] + suffix
                        n_tot = k + 2 * t + 1
                        assert py_dbox(t, u, v) >= 2 * t + 1
                        if n_tot <= 8:
                            bu = py_operational_read_ball(u, 2, n_tot, t)
                            bv = py_operational_read_ball(v, 2, n_tot, t)
                            assert not (bu & bv)
                        rev_lift_pairs += 1

    # Boundary check at m = 1, 2: confirm NO pair of length m has `lev >= 3` (sharpness of `3 <= m`)
    for q in (2, 3, 4):
        for m in (1, 2):
            words = list(itertools.product(range(q), repeat=m))
            max_d = max(py_lev(a, b) for a in words for b in words)
            assert max_d == m < 3

    # Exhaustive constant-guard classification at t = 1:
    # - q = 2, m in {3, 4}: 0/2 len-1, 0/4 len-2, 4/8 len-3 (`g1 != g3`)
    # - q = 3, m = 3: 0/3 len-1, 0/9 len-2, 18/27 len-3 (`g1 != g3`)
    # - q = 4 (DNA), m = 3: 0/4 len-1, 0/16 len-2, 48/64 len-3 (`g1 != g3`), 24/64 with `h = 1`
    guard_summary: dict[str, Any] = {}
    for q, m_list in ((2, [3, 4]), (3, [3]), (4, [3])):
        for m in m_list:
            payloads = list(itertools.product(range(q), repeat=m))
            lev3_pairs = [
                (payloads[i], payloads[j])
                for i in range(len(payloads))
                for j in range(i + 1, len(payloads))
                if py_lev(payloads[i], payloads[j]) >= 3
            ]
            assert len(lev3_pairs) > 0

            def is_guard_safe(g: tuple[int, ...]) -> bool:
                # Use exact `dbox >= 3` first; if `dbox < 3`, check operational `ReadBall`!
                n_win = m + len(g)
                for x, y in lev3_pairs:
                    ug, vg = x + g, y + g
                    if py_dbox(1, ug, vg) >= 3:
                        continue
                    if py_operational_read_ball(ug, q, n_win, 1) & py_operational_read_ball(
                        vg, q, n_win, 1
                    ):
                        return False
                return True

            safe_len1 = [g for g in itertools.product(range(q), repeat=1) if is_guard_safe(g)]
            safe_len2 = [g for g in itertools.product(range(q), repeat=2) if is_guard_safe(g)]
            all_len3 = list(itertools.product(range(q), repeat=3))
            safe_len3 = [g for g in all_len3 if is_guard_safe(g)]
            expected_len3 = [g for g in all_len3 if g[0] != g[2]]
            assert safe_len1 == [], f"Unexpected safe len-1 guard at q={q}, m={m}: {safe_len1}"
            assert safe_len2 == [], f"Unexpected safe len-2 guard at q={q}, m={m}: {safe_len2}"
            assert safe_len3 == expected_len3, f"Len-3 guard mismatch at q={q}, m={m}"
            h1_safe_len3 = [g for g in safe_len3 if py_maxrun(g) <= 1]
            guard_summary[f"q{q}_m{m}"] = {
                "lev_ge_3_payload_pairs": len(lev3_pairs),
                "safe_len1": f"{len(safe_len1)}/{q}",
                "safe_len2": f"{len(safe_len2)}/{q**2}",
                "safe_len3": f"{len(safe_len3)}/{q**3}",
                "safe_len3_h1": f"{len(h1_safe_len3)}/{q**3}",
            }

    assert guard_summary["q4_m3"]["safe_len3"] == "48/64"
    assert guard_summary["q4_m3"]["safe_len3_h1"] == "24/64"

    results["pillar3_guards_and_lifting"] = {
        "rev_disjoint_lift_pairs_verified_t0_t1_t2": rev_lift_pairs,
        "boundary_m1_m2_no_lev3_pairs_confirmed": True,
        "exhaustive_guard_dichotomy": guard_summary,
    }
    return results


# ============================================================================
# 4. Optional Direct Lean 4.36.0 Kernel Compile & `#print axioms` Check
# ============================================================================


def run_lean_kernel_audit(
    static_info: dict[str, Any], report_axioms: dict[str, list[str]]
) -> dict[str, Any]:
    if not LEAN_BIN.exists():
        raise FileNotFoundError(f"Lean binary not found at {LEAN_BIN}")

    # 1. Compile original unmodified `GuardsAndBarriers.lean`
    t0 = time.monotonic()
    proc_orig = subprocess.run(
        [str(LEAN_BIN), str(TARGET_LEAN)],
        capture_output=True,
        text=True,
        check=False,
    )
    dt_orig = round(time.monotonic() - t0, 3)

    # 2. Copy to `/tmp/referee_check_GuardsAndBarriers.lean`, append `#print axioms` for ALL 140 theorems
    raw = TARGET_LEAN.read_text(encoding="utf-8")
    all_thm_names = [
        d["name"] for d in static_info["declarations"] if d["kind"] == "theorem"
    ]
    idx = raw.rfind("end SlCodes")
    assert idx != -1, "Missing `end SlCodes` in GuardsAndBarriers.lean"
    prints = "\n".join(f"#print axioms {t}" for t in all_thm_names)
    patched = raw[:idx] + prints + "\n\nend SlCodes\n"

    tmp_path = Path("/tmp/referee_check_GuardsAndBarriers.lean")
    tmp_path.write_text(patched, encoding="utf-8")
    try:
        t1 = time.monotonic()
        proc_ax = subprocess.run(
            [str(LEAN_BIN), str(tmp_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        dt_ax = round(time.monotonic() - t1, 3)
    finally:
        if tmp_path.exists():
            tmp_path.unlink()

    parsed_axioms: dict[str, list[str]] = {}
    disallowed_axioms: list[dict[str, Any]] = []
    unparsed_lines: list[str] = []
    for ln in proc_ax.stdout.splitlines():
        s = ln.strip()
        if not s:
            continue
        m_dep = re.match(
            r"^'(?:_private\.[^.]+\.0\.)?SlCodes\.([^']+)' depends on axioms: \[(.*)\]$",
            s,
        )
        m_none = re.match(
            r"^'(?:_private\.[^.]+\.0\.)?SlCodes\.([^']+)' does not depend on any axioms$",
            s,
        )
        if m_dep:
            tname = m_dep.group(1)
            axs = [a.strip() for a in m_dep.group(2).split(",") if a.strip()]
            parsed_axioms[tname] = axs
            if not set(axs).issubset(ALLOWED_AXIOMS):
                disallowed_axioms.append({"theorem": tname, "axioms": axs})
        elif m_none:
            parsed_axioms[m_none.group(1)] = []
        else:
            unparsed_lines.append(s)

    report_table_mismatches: list[dict[str, Any]] = []
    for tname, rep_ax in report_axioms.items():
        act_ax = parsed_axioms.get(tname)
        if act_ax != rep_ax:
            report_table_mismatches.append(
                {"theorem": tname, "report": rep_ax, "actual": act_ax}
            )

    headline_axioms = {t: parsed_axioms[t] for t in HEADLINE_THEOREMS}

    return {
        "lean_toolchain": subprocess.run(
            [str(LEAN_BIN), "--version"], capture_output=True, text=True, check=True
        ).stdout.strip(),
        "direct_compile": {
            "exit_code": proc_orig.returncode,
            "wall_seconds": dt_orig,
            "stdout_empty": proc_orig.stdout == "",
            "stderr_empty": proc_orig.stderr == "",
        },
        "axiom_audit": {
            "exit_code": proc_ax.returncode,
            "wall_seconds": dt_ax,
            "stderr_empty": proc_ax.stderr == "",
            "theorems_queried": len(all_thm_names),
            "theorems_parsed": len(parsed_axioms),
            "unparsed_lines": unparsed_lines,
            "disallowed_axiom_hits": disallowed_axioms,
            "only_standard_axioms_used": (
                proc_ax.returncode == 0
                and proc_ax.stderr == ""
                and len(parsed_axioms) == len(all_thm_names)
                and len(disallowed_axioms) == 0
                and len(unparsed_lines) == 0
            ),
            "report_table_30_rows_exact_match": len(report_table_mismatches) == 0,
            "report_table_mismatches": report_table_mismatches,
            "headline_theorem_axioms": headline_axioms,
            "tmp_file_removed": not tmp_path.exists(),
        },
    }


def run_full_audit(run_lean: bool = False) -> dict[str, Any]:
    t0 = time.monotonic()
    static_info = scan_shortcuts_and_counts(TARGET_LEAN)
    report_parity = check_report_parity(static_info, REPORT_MD)
    fidelity = audit_definitions_and_statements()
    falsification = run_adversarial_falsification_suite()

    # Drop verbose declaration list from top-level JSON summary (keep counts & headline details)
    static_summary = {k: v for k, v in static_info.items() if k != "declarations"}

    out: dict[str, Any] = {
        "target_module": str(TARGET_LEAN.relative_to(WORKSPACE_ROOT)),
        "target_report": str(REPORT_MD.relative_to(WORKSPACE_ROOT)),
        "verdict": "ACCEPT",
        "static_scan": static_summary,
        "report_parity": {k: v for k, v in report_parity.items() if k != "report_axioms"},
        "definition_and_statement_fidelity": fidelity,
        "independent_python_falsification": falsification,
    }

    if run_lean:
        kernel_res = run_lean_kernel_audit(static_info, report_parity["report_axioms"])
        out["lean_kernel_verification"] = kernel_res
        kernel_ok = (
            kernel_res["direct_compile"]["exit_code"] == 0
            and kernel_res["direct_compile"]["stdout_empty"]
            and kernel_res["direct_compile"]["stderr_empty"]
            and kernel_res["axiom_audit"]["only_standard_axioms_used"]
            and kernel_res["axiom_audit"]["report_table_30_rows_exact_match"]
        )
    else:
        kernel_ok = True

    all_ok = (
        static_info["all_banned_zero"]
        and report_parity["all_report_metrics_match"]
        and fidelity["all_cross_module_definitions_exact"]
        and fidelity["all_spot_checks_ok"]
        and fidelity["zero_vacuous_premises"]
        and kernel_ok
    )
    out["ALL_OK"] = all_ok
    if not all_ok:
        out["verdict"] = "REJECT / REVISE"
    out["audit_wall_seconds"] = round(time.monotonic() - t0, 3)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--run-lean",
        action="store_true",
        help="Also invoke Lean 4.36.0 kernel compiler and `#print axioms` across all 140 theorems.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write JSON audit checkpoint.",
    )
    args = parser.parse_args(argv)

    res = run_full_audit(run_lean=args.run_lean)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")

    print(
        f"VERDICT={res['verdict']} ALL_OK={res['ALL_OK']} "
        f"lines={res['static_scan']['total_lines']} "
        f"decls={res['static_scan']['total_declarations']} "
        f"theorems={res['static_scan']['theorem_count']} "
        f"lemmas={res['static_scan']['lemma_count']} "
        f"banned_hits_all_zero={res['static_scan']['all_banned_zero']} "
        f"cross_def_exact={res['definition_and_statement_fidelity']['all_cross_module_definitions_exact']} "
        f"time={res['audit_wall_seconds']}s"
    )
    return 0 if res["ALL_OK"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
