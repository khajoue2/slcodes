---
name: latex-paper-audit
description: >-
  Use this skill when editing, auditing, or compiling LaTeX mathematical
  manuscripts (such as slcodes.tex) to verify theorem numbering, cross-references,
  consistency with CLAIMS.md and JSON checkpoints, and clean PDF builds.
---

# LaTeX Paper & Claims Audit

## 1. Ground-Truth Reconciliation (Before Editing or Submitting)
1. **JSON beats prose.** For every numerical value in the abstract, prose, and tables, verify it directly against its backing JSON checkpoint. Flag any number without a backing artifact.
2. **Cross-check against `project_files/CLAIMS.md`.** Confirm every theorem, proposition, lemma, and table entry matches its recorded epistemic status (`PROVED`, `VERIFIED(<regime>)`, `CERTIFIED`, `BEST-FOUND`, `CONJECTURE`).
3. **Check known errata and regime scope:**
   - Ensure `t = 1` verified statements are not phrased as general `t` results without proof.
   - Check monotonicity across tables (e.g., unconstrained optima `≥` constrained optima for the same `(q, n, t)`).
   - Confirm prior-work attributions (e.g., Clarke–Ferreira, Buschmann–Bystrykh, Hawkins/FREE, Sloane) are accurate and no unverified novelty adjectives ("first", "new") remain.

## 2. Mathematical & Structural Hygiene
- Check theorem/lemma/proposition numbering and `\ref{...}` / `\eqref{...}` targets match the actual labels and statements.
- Ensure every symbol and channel semantic (`d_L`, `d_SL`, read ball `B_t(w)`, window vs. full-read decoder) is defined before first use and used consistently.
- Remove stale hedges (e.g., "we will compare with X before submission") only after the corresponding audit is actually completed.

## 3. Build & Log Verification
When `pdflatex` is available:
1. Run `pdflatex` **twice** in non-stop mode so references and citations resolve:
   ```powershell
   pdflatex -interaction=nonstopmode slcodes.tex
   pdflatex -interaction=nonstopmode slcodes.tex
   ```
2. Inspect the **second** `.log` file for:
   - `undefined` (undefined references/citations/control sequences)
   - `multiply` (multiply-defined labels)
   - `!` / `Error` (LaTeX compilation errors)
3. Report the exact count of warnings/errors and list any unresolved references before declaring the build clean.
