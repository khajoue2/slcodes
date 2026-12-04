# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

`AGENTS.md` holds the binding workspace rules (errata guardrails, epistemic tagging, research discipline) and is not repeated here. Read it first; this file only adds commands and the cross-file architecture.

## Commands

The verified path is pure Python 3.12 stdlib: no `pip install`, no build step, no linter, no pytest. On this machine the interpreter is `python3` (there is no `python` on PATH; the README's `python ...` examples were written on Windows).

Installed user-level on this machine (2026-12-01): Lean via elan (`~/.elan/bin`, toolchain picked from `lean_proofs/lean-toolchain`), TinyTeX (`~/bin/pdflatex`), and an optional GPU virtualenv `.venv/` (gitignored; numpy, scipy, cupy-cuda12x on an 8 GB RTX 5060). `.venv/bin/python` is for acceleration and search only: anything that certifies or checks a result must also run under plain `python3`.

```bash
# Consistency gatekeeper: run after ANY edit to slcodes.tex, CLAIMS.md, a result_*.json, or a script in
# project_files/ or new_checks_2026-11-21/. Must print ALL_OK = True (exits 1 otherwise).
python3 new_checks_2026-11-21/check_workspace_consistency.py

# Whitelist toolkit test suite (<1 s)
python3 src/test_whitelist_audit.py

# Single test (the suite is plain functions called from main(), not pytest/unittest)
python3 -c "import sys; sys.path.insert(0,'src'); import test_whitelist_audit as t; t.test_dp_and_witnesses()"

# safeMux / Whitelist CLI (src/safemux.py is primary; src/whitelist_cli.py is a backward-compatible alias)
python3 src/safemux.py list-presets
python3 src/safemux.py repair bd-cls1 -o <out_dir> --bio-profile standard --target-channel windowed
python3 src/safemux.py check-pair AACAC ACGAA --t 1

# Optional accelerated backends (need .venv; default stays pure stdlib and gives identical pairs and counts)
.venv/bin/python src/safemux.py audit 10x-3p-v3 -o <out_dir> --sample 500000 --backend gpu     # or numpy
.venv/bin/python src/safemux.py summary 10x-3p-v2 -o <out_dir> --backend gpu                   # counts only, full list

# Design helpers
python3 src/verify_design_rules.py                                        # exhaustive t=1 checks of the decoder/guard rules
.venv/bin/python src/design_capacity_gpu.py --n 12 --verify --out-dir <dir>   # greedy fixed-window-safe whitelist

# Manuscript (two passes)
cd project_files && pdflatex -interaction=nonstopmode slcodes.tex && pdflatex -interaction=nonstopmode slcodes.tex
grep -iE "undefined|multiply|^!" slcodes.log || echo clean

# Lean (no Lake project: each file is checked standalone; seven of eight take under a minute in total, LiftingAndSafeDel.lean ~5m)
cd lean_proofs && lean GuardsAndBarriers.lean
```

The consistency checker rewrites `new_checks_2026-11-21/result_workspace_consistency.json` on every run with per-module timings and OS-specific path separators, so that file shows as modified after a run even when nothing substantive changed. Don't treat that diff as meaningful.

## Architecture

The repo is a math research archive on DNA barcode codes for the fixed-window insertion/deletion channel, plus one production tool derived from it. There are four layers that must agree with each other:

1. **Manuscript** — `project_files/slcodes.tex` is the single source paper. `project_files/CLAIMS.md` is a 40-row manifest mapped 1-to-1 to its theorems, each with a status tag and the evidence artifact (Lean module and/or JSON checkpoint).
2. **Verification and solver scripts** — `new_checks_2026-11-21/verify_*.py`, `solve_*.py`, `audit_*.py`, plus refereed multi-agent tracks in `swarm_2026-12-01/` and `swarm_2026-12-03/`. Each script, run directly, recomputes its results and writes a `result_*.json` checkpoint next to itself; each also has a companion prose report (`THEORY_*.md`, `*_REPORT.md`). The solvers (`solve_optima.py`, `solve_deep_bounds.py`, `solve_open_problems.py`) are long-running exact BnB/LP/SDP computations with `--task`, `--workers`, and time-limit flags (see each file's `argparse` block). Don't re-run them casually, since they overwrite checkpoints the manuscript depends on.
3. **Checkpoint → table parity** — `check_workspace_consistency.py` ties the layers together: it parses numbers out of the `.tex` tables and compares them against the `result_*.json`, refereed `swarm_2026-12-01/` + `swarm_2026-12-03/`, and `results/` files (223 checks), validates LaTeX labels/refs/cites/environments statically (57 labels, 43 bibitems), greps for known stale claims, checks the `CLAIMS.md` row count (40) and zero-`TODO` state, and imports every script in `project_files/` and `new_checks_2026-11-21/` in a subprocess (must import in <2 s with no stdout/stderr, hence the `__main__` guard rule). Changing a number in the paper means changing the JSON via its generating script, not editing either by hand. Adding a script, label, bibitem, or CLAIMS row changes counts the checker and `AGENTS.md`/`README.md` state explicitly.
4. **Lean 4** — `lean_proofs/*.lean` are eight independent Core-only files (no Mathlib, no imports between them, no lakefile), so shared definitions such as the Levenshtein DP are restated per file. `lean_proofs/README.md` maps each module to manuscript theorems.

### Core concepts used throughout the code

Four nested decoder models ("tiers"/"channels"), for equal-length `u, v` and radius `t`:

`d_H ≤ 2t ⇒ d_L ≤ 2t ⇒ d_SL ≤ 2t ⇒ B_t(u) ∩ B_t(v) ≠ ∅`

named `hamming`, `isolated`, `full-read`, `windowed` in code. `B_t(w)` is the read ball: all length-`n` windows obtainable from `w` by ≤ `t` edits followed by truncation/adversarial padding. The windowed collision graph therefore contains every weaker tier's collisions, and "silent window-only" pairs (`d_SL ≥ 2t+1` yet balls intersect) are the paper's central phenomenon. `S_q(n,h)` is the set of strings with homopolymer runs ≤ `h`.

### Three separate implementations of the channel primitives

They are intentionally independent (cross-checking), so a fix in one does not propagate:

- `slcode.py` — a 38-line `q=4`, `t=1` reference (`sl_ball`, `seqlev`, `maxrun`). It exists as two identical copies, in `project_files/` and `new_checks_2026-11-21/`, each imported by sibling scripts via `sys.path` insertion of their own directory. Keep the copies identical.
- `src/slcodes_lib.py` — general `(q, n, t)` library over integer-tuple words (balls, `lev`/`seqlev`, pairwise collision tests per channel, `S_q` canonicalization, `validate_code`). Used by `src/audit_deployed.py`, `src/generate_whitelists.py`, `src/certify_exact.py`, and `src/verify_t2.py`; outputs go to `results/*.json`.
- `src/whitelist_audit/engine.py` — the production engine on 2-bit packed ints, specialised for DNA.

Within `new_checks_2026-11-21/`, some scripts import helpers from others (`audit_hawkins_published.py` ← `verify_channel_theorems.py`; `verify_levenshtein_extensions.py` ← `verify_constrained_bounds.py`; `solve_open_problems.py` ← `solve_deep_bounds.py`), so signature changes there have downstream callers.

### `src/whitelist_audit/` package & `docs/`

`src/safemux.py` (with backward-compatible alias `src/whitelist_cli.py`) is a thin launcher that puts `src/` on `sys.path` and calls `whitelist_audit.cli.main`. Data flow:

`registry` (preset table of public assay whitelists, download + SHA-256 cache in `data/whitelist_cache/`, universal txt/tsv/csv/json/gz loader) → `bio_qc` (`BioPolicy` profiles `standard`/`10x`/`strict`/`none`; flags and a penalty score used as tie-breaker) → `engine.run_channel_audit` (finds the exact windowed collision graph, then `classify_pair` labels every edge with all four tiers) → `repair` (vertex cover per connected component: exact BnB up to 22 vertices, greedy above; then synthesizes replacement barcodes and independently re-verifies them) → `pipeline.export_artifacts` (`audit_report.json`, `collision_pairs.tsv`, `problematic_barcodes.tsv`, `replacement_mapping.tsv`, `patched_whitelist.txt`).

The engine has two regimes: at `t = 1` a prefix-partitioned exact `B_1` hash (windows bucketed by `k`-base prefix, parallelised over buckets with `ProcessPoolExecutor`) that scales to million-barcode lists; at `t ≥ 2` pairwise tests via the `d_L ≥ 4t+1` fast path, DP-box, and the exact `O(n·t³)` DP (`window_overlap_dp`). `repair` relies on the two-hop symmetry `B_1(u) ∩ B_1(v) ≠ ∅ ⇔ v ∈ B_1(B_1(u))`, which the test suite checks exhaustively at `n = 4`; the tests validate every fast path against brute force, so extend them when touching the engine.

`results/whitelist_audits/*/audit_report.json` are the source for the audit table in `README.md`. The 10x rows are 50K samples, not full whitelists. `results/whitelist_audits_gpu/` holds complete-whitelist counts from the array backends, and `results/design_candidates_2026-12-01/` holds generated candidate whitelists (greedy lower bounds, each re-verified by the stdlib engine). `src/whitelist_audit/accel.py` is the optional NumPy/CuPy backend; it is imported lazily, covers `t = 1` only, and must keep returning the same pair set as `engine.py` (the test suite compares them when NumPy/CuPy are present). `docs/` contains the GitHub Pages interactive report (`docs/index.html`, mirrored at `docs/report.html`, with `docs/.nojekyll`) and `docs/EXECUTIVE_SUMMARY.md`.

### Subagents

`.claude/agents/` defines four agents matching the ownership split in `AGENTS.md`: `slc-theory` (proofs, `verify_*.py`, Lean), `slc-solver` (`solve_*.py`, exact optima and bounds), `slc-auditor` (whitelist toolkit, literature, independent referee review), `slc-manuscript` (sole editor of `slcodes.tex`, `CLAIMS.md`, top-level docs; runs the consistency gate). Each file lists the paths that agent owns. When running several at once, give agents that edit files `isolation: "worktree"` or non-overlapping paths, route every manuscript/claims change through `slc-manuscript`, and have `slc-auditor` review a result from the artifact itself rather than from the producing agent's summary.

### Other

- `.agents/skills/` holds domain skills (proof patterns, LP/MILP bounds, Lean idioms, LaTeX/claims checklists) written for another agent harness; they are useful reference reading before theory, Lean, or manuscript work but are not auto-loaded as Claude Code skills.
- The prior-work papers the manuscript compares against (Buschmann–Bystrykh 2013, Clarke–Ferreira, Hawkins 2018, Schoeny 2017, Song 2022) are local-only PDFs. They are git-ignored (`*.pdf`, `*.PDF`, `reference_papers/`; only `project_files/slcodes.pdf` is tracked) and were purged from the public history on 2026-12-02 by a history rewrite. Never `git add -f` them, and never merge or push a pre-rewrite ref: if a clone still has old history, re-anchor it on `origin/<branch>` instead of pulling.
