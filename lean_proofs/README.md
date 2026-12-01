# `lean_proofs/` — Zero-`sorry` Lean 4.36.0 Core Formalization

This directory contains **seven standalone Lean 4 Core modules** (`4,743` lines, `190` `theorem`/`lemma` declarations) machine-checking the channel hierarchy, read-ball and full-read equivalences, counterexamples, tightness witnesses, universal necessity, constant-suffix lifting, and constrained safe-deletion bounds in `project_files/slcodes.tex`.

All seven files use **only Lean 4's built-in standard library (`Init`/`Std`)**—no Mathlib download or Lake cache is required—and verify with **zero `sorry`**, **zero `admit`**, **zero custom axioms**, and standard Lean axioms only (`propext`, `Classical.choice`, `Quot.sound`).

## Module Map

| Module | Lines | Theorems / Lemmas | Manuscript Coverage (`project_files/slcodes.tex`) | Typical Check Time |
|---|---:|---:|---|---|
| `WindowedChannel.lean` | 189 | 5 | Theorem 1 (`thm:ball`, $C \ne \emptyset$), window $\implies$ full-read ordering, abstract $d_L \ge 4t+1$ metric sandwich | `< 2s` |
| `EditDistance.lean` | 474 | 25 | Computable Levenshtein DP `lev`, reflexivity, symmetry, triangle inequality, concrete $d_L \ge 4t+1$ sufficiency (Theorem 6) | `< 3s` |
| `CounterexampleAndTightness.lean` | 541 | 29 | `AACAC`/`ACGAA` $\to$ `ACGA` witness, universal $d_L = 4t$ tightness (Theorem 6(2)), universal ternary $d_{\mathrm{SL}} = 3t$ tightness (Theorem 7(2)), minimal $q=2, n=6$ witness | `< 4s` |
| `Necessity.lean` | 474 | 23 | Theorem 4 (`thm:ordering`): universal necessity $\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \implies d_{\mathrm{SL}}(u,v) \ge 2t+1$ for all $(q, n, t)$ | `< 4s` |
| `ConstrainedIndels.lean` | 354 | 20 | Lemmas 2–4 (`lem:ballsize`, `lem:runcount`, `lem:merge`): $|D_1(x)| = r(x)$, $r(x) \ge \lceil n/h \rceil$, $y \in S_q(n{-}1, 2h)$, and $a^h b a^h$ tightness | `< 3s` |
| `ChannelCriteria.lean` | 1,145 | 45 | Theorem 2 (`thm:readball`), Theorem 3 & Corollary 1 (`thm:fullread`, `cor:bb-rehab`), Theorem 5 (`ACAC`/`CGAA`), Lemma 1 (`lem:fourbranch` + strict $|x_u|, |x_v| > n$), Theorem 7 (`thm:3t1` sufficiency), Theorem 8 (`thm:dpbox` sufficiency & dominance), Theorem 9(2) (`\delta_{\mathrm{win}}` strictness at $t=2$), Theorem 10 (`thm:prefix-pad`) | `~20s` |
| `LiftingAndSafeDel.lean` | 1,566 | 43 | `lev_reverse_eq`, `lev_append_right_cancel`, `lev_split_row`, Theorems 11 & 15(1) (`thm:suffix-lift`, `thm:constr-lift`: sharp $L = 2t+1$ disjoint-alphabet suffix lifting for all $t \ge 1$), Theorem 17 (`thm:safe-elem`: $r_{\mathrm{safe}}(x) \ge \lceil n/(h+2)\rceil$ for all $h \ge 2$) | `~5m` |

## Reproducing on a New Computer

1. **Install `elan` (Lean version manager):**
   - **macOS / Linux:**
     ```bash
     curl https://elan.lean-lang.org/elan-init.sh -sSf | sh -s -- -y --default-toolchain none
     export PATH="$HOME/.elan/bin:$PATH"
     ```
   - **Windows (PowerShell):**
     ```powershell
     curl.exe -O https://elan.lean-lang.org/elan-init.ps1
     powershell -ExecutionPolicy Bypass -File .\elan-init.ps1 -NoPrompt 1 --default-toolchain none
     Remove-Item .\elan-init.ps1
     $env:PATH = "$env:USERPROFILE\.elan\bin;$env:PATH"
     ```

2. **Type-check all 7 modules** (`elan` automatically reads `lean-toolchain` and fetches `leanprover/lean4:v4.36.0` on first run):
   - **macOS / Linux:**
     ```bash
     cd lean_proofs
     for f in WindowedChannel.lean EditDistance.lean CounterexampleAndTightness.lean Necessity.lean ConstrainedIndels.lean ChannelCriteria.lean LiftingAndSafeDel.lean; do
       echo "Checking $f..." && lean "$f"
     done
     ```
   - **Windows (PowerShell):**
     ```powershell
     Set-Location lean_proofs
     foreach ($f in @("WindowedChannel.lean","EditDistance.lean","CounterexampleAndTightness.lean","Necessity.lean","ConstrainedIndels.lean","ChannelCriteria.lean","LiftingAndSafeDel.lean")) {
       Write-Host "Checking $f..."
       lean $f
       if ($LASTEXITCODE -ne 0) { throw "Failed on $f" }
     }
     ```
