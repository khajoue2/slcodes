# Swarm Handoff Briefing (`slcodes`, 2026-12-02)

> **Status (2026-12-03):** All referee and integration steps listed below are now **completed and merged into `main`**:
> - `referee/binary_n10/REFEREE_REPORT.md` certified $\alpha_{\mathrm{ball}}(2,10,1) = 26 < 27 \le \alpha_{\mathrm{SL}}(2,10,1) \le 43$;
> - `referee/ball_n6/REFEREE_REPORT.md` certified Schrijver $\vartheta'$ bounds $44 \le \alpha_{\mathrm{ball}}(4,6,1) \le 62$ unc. and $37 \le \alpha_{\mathrm{ball}}(4,6,1 \mid h\le 2) \le 54$;
> - `referee/qary_gap/REFEREE_REPORT.md` completed the `qary_gap` synthesis and literature audit (applied to `qary_gap/REPORT.md`);
> - `project_files/slcodes.tex`, `project_files/slcodes.pdf`, `project_files/CLAIMS.md`, `check_workspace_consistency.py`, and top-level docs have been updated and verified.

This document captures the historical state of the multi-agent research swarm under `new_checks_2026-11-21/swarm_2026-12-01/` after the previous Claude Code swarm session hit its spend limit (~12:28 CST, 2026-12-02), including background jobs that finished on disk after the session paused.

---

## 1. Environment, Git, & Operational Guardrails

- **Repo root:** `/home/farzaneh/projects/slcodes`
- **Current branch:** `swarm-setup-and-design-candidates` (HEAD `7d08ad1`, pushed to `origin/swarm-setup-and-design-candidates`; `main` is at `d9f5076`).
- **Binding rules:** Read `AGENTS.md` and `CLAUDE.md` first. All 9 domain skills are in `.agents/skills/`.
- **Verified toolchain (checked 2026-12-02):**
  - `python3` (3.12.3, stdlib — required for all checkers/certifiers and default CLI paths)
  - `.venv/bin/python` (NumPy 2.5.5, SciPy 1.18.1, CuPy 14.2.0 on RTX 5060 — search/acceleration only; gitignored)
  - `pdflatex` (TeX Live 2026 via TinyTeX; `project_files/slcodes.pdf` is clean & up to date)
  - `lean` 4.36.0 (`~/.elan/bin`; all 7 modules in `lean_proofs/` compile with 0 `sorry`)
  - Consistency gate `python3 new_checks_2026-11-21/check_workspace_consistency.py` passes (`ALL_OK = True`); `python3 src/test_whitelist_audit.py` passes under both `python3` and `.venv/bin/python`.
- **Manuscript & published checkpoints:** `project_files/slcodes.tex`, `project_files/CLAIMS.md`, and `new_checks_2026-11-21/result_*.json` are **untouched** since before the swarm started. Do not modify them until results pass independent referee verification.
- **Git / PDF rules:**
  - Third-party reference PDFs (`*.pdf`, `*.PDF`, `reference_papers/`) were purged from public history on 2026-12-02. Only `project_files/slcodes.pdf` is tracked. **Never** `git add -f` any reference PDF or merge pre-rewrite history.
  - Note: untracked Windows metadata files (`*:Zone.Identifier`) and `sloan2002.webp` sit in the repo root (alongside local ignored PDFs `kulkarni2013.pdf`, `sloan2002.pdf`, `tenengolts1984.pdf`). Do not commit them.
  - To push on this WSL machine, use:
    `git -c credential.helper= -c credential.helper='!gh auth git-credential' push -u origin <branch>`
- **No lingering processes:** Verified zero background Python/Lean jobs running as of handoff.

---

## 2. Workstream-by-Workstream Status

### A. `sl_n5` — $\alpha_{\mathrm{SL}}(q=4, n=5, t=1)$ (**COMPLETE & REFEREED**)
- **Path:** `new_checks_2026-11-21/swarm_2026-12-01/sl_n5/` and `referee/sl_n5/`
- **Result:** **$\alpha_{\mathrm{SL}}(4,5,1) = 17$ exact (`CERTIFIED`)**, closing `[17, 23]` → `[17, 17]`.
- **Verification:** Independently re-derived and accepted by `referee-sl-n5` (already committed in `20b5de4`).
- **Action needed:** None for solver/referee; ready for manuscript/claims update once the other streams conclude.

---

### B. `binary_n10` — Binary $n=10, t=1$ Separation ($\alpha_{\mathrm{ball}}$ vs. $\alpha_{\mathrm{SL}}$) (**MAJOR POST-CRASH RESULT ON DISK**)
- **Path:** `new_checks_2026-11-21/swarm_2026-12-01/binary_n10/`
- **Previously checked (commit `7d08ad1`, lead-checked in `referee/lead_check_certificates_output.json`):**
  - Clique-LP bounds: $\alpha_{\mathrm{ball}}(2,10,1) \in [26, 39]$ (`39.825`), $\alpha_{\mathrm{SL}}(2,10,1) \in [26, 43]$ (`43.821`).
- **Finished on disk *after* commit `7d08ad1` (uncommitted):**
  1. **`gpu_sl_T27.json` (NEW LB = 27 for `d_SL`):** Exhaustive GPU search found a **27-word binary length-10 `d_SL >= 3` code** (1735.8 s).
     - Independently spot-checked via `src/slcodes_lib.py`: **27 unique words, $\min d_{\mathrm{SL}} = 3$, 3 silent fixed-window ball collisions**.
  2. **`gpu_ball_T27.json` (CLAIMED UB = 26 for `ball`):** Exhaustive GPU search (`gpu_search.py`, CuPy `RawKernel`) completed with `exists_code_of_size_T: false, complete: true, time_limit_hit: false, total_nodes: 262875330447, pending_nodes_left: 0` in 312.9 s.
     - Also completed: `gpu_ball_T29.json` (13.0 s), `gpu_ball_T30.json` (11.6 s), `gpu_ball_T31.json` (1.5 s), all `false, complete: true`.
  3. **`check_ball_T31.json` (CPU stdlib verification):** Pure-Python `check_exhaustive.py` independently certified `T=31` infeasible (`certified_upper_bound: 30`, 114,141,999 nodes — exact node-count match with `gpu_ball_T31.json` — in 105.6 s on 2 workers).
  4. **Half-tables on disk:** `tables_ball_n10.json`, `tables_sl_n10.json`, `tables_ball_n9.json` (showing $\alpha(H_0) = \alpha(H_1) = 16$ for both `ball` and `sl`, `cap64 = [4]*8`).
- **Status & next step (HIGHEST PRIORITY):**
  - If `gpu_ball_T27` is independently verified/certified, this **resolves the open binary $t=1$ separation problem**:
    $$\alpha_{\mathrm{ball}}(2,10,1) = 26 \;<\; 27 \le \alpha_{\mathrm{SL}}(2,10,1).$$
  - **Required before claiming `CERTIFIED`:** Per `AGENTS.md`/`CLAUDE.md`, GPU code is search-only and cannot be the sole certificate. A referee must independently audit `gpu_search.py` + `half_tables.py` (exact graph construction, complement symmetry, `need0 = 14` soundness, pruning/bitmask logic, no overflow in GPU kernel) **and** design an independent CPU/stdlib verification or split-certificate proof of `T=27` (or cross-check `T=29, 30` and certify a proof tree / branch partition on CPU so no single GPU kernel is trusted).
  - Optional: check whether $\alpha_{\mathrm{SL}}(2,10,1) = 27$ or larger (only `T=27` was searched for `sl`).

---

### C. `ball_n6` — DNA $q=4, n=6, t=1$ Fixed-Window Bounds (Unconstrained & $h \le 2$)
- **Path:** `new_checks_2026-11-21/swarm_2026-12-01/ball_n6/`
- **Previously checked (commit `7d08ad1`, lead-checked in `referee/lead_check_certificates_output.json`):**
  - Unconstrained: `[44, 67]` (`BEST-FOUND` LB 44, `CERTIFIED` clique-LP UB `67.258`).
  - $h \le 2$: `[36, 59]` (`BEST-FOUND` LB 36, `CERTIFIED` clique-LP UB `59.293`).
- **Newer results on disk (not yet independently refereed):**
  - **New $h \le 2$ LB = 37:** `runs/code_h2_37.json` (and `runs/lbw_h2_none_s23.json`, `runs/lbw2_h2_none_s31.json`, `runs/lbw2_h2_none_s33.json`).
    - Independently spot-checked via `src/slcodes_lib.py`: **37 unique DNA 6-mers, 0 ball collisions, $\max\text{run} = 2$**.
  - **Unconstrained LB = 44** held across GPU tabu (`gpu_unc_none_k45.notfound.json`, `gpu_unc_z4_k12.notfound.json`, etc.) and CPU ILS (`lbw2_unc_none_s32/s34.json`).
  - **Interim Schrijver $\vartheta'$ UBs:** `theta_runs/cert_thetap_unc.json` (**62**) and `theta_runs/cert_thetap_h2.json` (**54**), checked so far only by the author's `check_theta_certificate.py`.
  - **In-progress exploratory scripts (uncommitted):** `kswap.py`, `gpu_tabu_lb.py`, `explore_branch_lp.py`.
- **Next steps:**
  1. Independently referee `theta_runs/cert_thetap_unc.json` (62) and `theta_runs/cert_thetap_h2.json` (54) with a separately written checker built from reference `sl_ball` (do not trust `check_theta_certificate.py` alone).
  2. Promote `runs/code_h2_37.json` to `code_lb_h2.json` (after independent verification), update `result_ball_n6.json`, and produce a clean final report (`[44, 62]` unc., `[37, 54]` $h \le 2$, unless stronger bounds emerge).
  3. Clean up scratch/notfound logs before committing.

---

### D. `qary_gap` & `referee/qary_gap` — $q$-ary Single-Deletion Constant Gap ($1/q$ vs. $1/(q-1)$)
- **Paths:** `new_checks_2026-11-21/swarm_2026-12-01/qary_gap/` and `referee/qary_gap/`
- **Theory agent (`theory-qary-gap`) completed:**
  - Full report in `qary_gap/REPORT.md` + checkpoints `result_qary_gap.json`, `result_qary_gap_slow.json`: exact small-$n$ optima (`(3,2)=3`, `(3,3)=5`, `(3,4)=11`, `(3,5)=24`, `(4,2)=4`, `(4,3)=8`, `(4,4)=24`), bounds for `(3,6)∈[56,62]`, `(3,7)∈[132,153]`, `(4,5)∈[64,69]`, `(4,6)∈[202,231]`, plus two barrier lemmas (Lemma A/B) and Proposition C.
  - Post-snapshot exploration: `explore_fam_exh.py` + `f1_exh_n7_10.out` (exhaustive scan of first-order position-linear syndrome family $F_1$ over $\mathbb{Z}_M$ for $q=3, n=7..10$ restricted to $\le 2$-run $y$-cliques: 0 valid weightings for $M < 3n$).
- **Referee (`referee-qary`) almost finished before spend limit hit:**
  - Independent verification outputs already written to disk in `referee/qary_gap/`:
    - `out_baselines.json`, `out_codebooks.json`, `out_exact.json`, `out_chromatic.json`, `out_chi35.json` (exhaustively proves $\chi(G_3(5)) \ge 12$ via all 2 perfect codes), `out_lemmas.json`, `out_lp.json`, `out_lpverify.json`, `out_search_lp_float.json`, `out_search_milp.json`, `out_tighten_q3_n6_t62.json`, `out_tighten_q4_n5_t69.json`.
  - **What was interrupted:**
    1. Final synthesis & written referee verdict (`REFEREE_REPORT.md` was not written yet; check `out_exact.json` where `(4,4)` KK-weight BnB timed out at 240 s and verify how `(3,4)=11` and `(4,4)=24` are independently certified).
    2. **Literature audit:** `referee-qary` had just started searching Cullina–Kiyavash–Kulkarni / Kulkarni–Kiyavash (2013) / Sloane (2002) / Tenengolts (1984). All downloaded reference PDFs have now been organized into `reference_papers/` and audited in `reference_papers/CATALOG.md` (with verified DOIs and page-level overlap notes against `qary_gap/REPORT.md` — notably `Nozaki (2020)` already closes `REPORT.md` §4's Tenengolts coset size open item, `Kulkarni & Kiyavash (2013)` Table I already has numerical `LP-UB`/`maxT`, while `REPORT.md`'s exact $q\ge 3$ optima, Lemma B, and Prop C / $\chi > \omega$ separation are genuinely new relative to the corpus).

---

## 3. Recommended Swarm Plan for Carbon (Orchestrator / Lead)

1. **Worker 1 — Referee `binary_n10` (`T=27` separation):** Audit `gpu_search.py`/`half_tables.py` and build an independent CPU/stdlib certificate (e.g., partitioned exact search or certified branch tree) for $\alpha_{\mathrm{ball}}(2,10,1) \le 26$ + re-verify `gpu_sl_T27.json` (27 words).
2. **Worker 2 — Referee `ball_n6` ($\vartheta'$ certificates & wrap-up):** Independently verify `cert_thetap_unc.json` (62) and `cert_thetap_h2.json` (54) from scratch against reference `sl_ball`, verify `code_h2_37.json` (37), and finalize `ball_n6` summary.
3. **Worker 3 — Finish Referee `qary_gap` (synthesis + literature audit):** Inspect all existing `referee/qary_gap/out_*.json`, close any remaining exact certification gap (e.g. `(4,4)=24`), audit `qary_gap/REPORT.md` against `kulkarni2013.pdf`, `sloan2002.pdf`, `tenengolts1984.pdf` (plus Cullina–Kiyavash–Kulkarni), and write the final referee verdict.
4. **Lead (Carbon) — Integration & Manuscript Gate:** Once all three referee verdicts are in, decide what goes into `project_files/slcodes.tex`, `project_files/CLAIMS.md`, `WHAT_WE_LEARNED.md`, and `README.md`, run `check_workspace_consistency.py` (`ALL_OK = True`), rebuild `slcodes.pdf` cleanly, and commit/push without any ignored PDFs or `:Zone.Identifier` files.
