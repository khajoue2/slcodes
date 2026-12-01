# Claims & LaTeX Verification Checklist

## 1. Pre-Edit Sync Checks
- Read `CLAIMS.md` and `WHAT_WE_LEARNED.md` before modifying `slcodes.tex`.
- Confirm every number in abstract, body text, and tables matches a JSON checkpoint on disk.
- Confirm any claim marked `[NOTES]` in `WHAT_WE_LEARNED.md` is either re-proved/re-verified in files on disk or explicitly kept out of `PROVED` status.

## 2. Consistency Checks Specific to `slcodes.tex`
- [ ] **Abstract ↔ Tables ↔ Body:** Do all cited sizes (`n=4`, `n=5`, `h<=2`, greedy `d_L>=5`) agree everywhere?
- [ ] **Quantifiers & Arrows:** Is necessity written strictly as one-way implication ($\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset \implies d_{\mathrm{SL}}(u,v) \ge 2t+1$), never `iff`?
- [ ] **General-`t` Sufficiency:** Is `4t + 1` used consistently instead of `2t + 3`?
- [ ] **Decoder Framing:** Does the text clearly attribute the `d_SL` failure to fixed-window vs full-read decoder mismatch rather than claiming Buschmann–Bystrykh's simulations failed?
- [ ] **Novelty & Attribution:** Are Clarke–Ferreira (`d_L >= 4s+1` for pure indels & `LD_d` comparison in Prop. 1), Hawkins/FREE (`DecodeSphere = B_t`, `FreeDiv = d_SL`, 42 audited lists with 0 collisions), Buschmann–Bystrykh (`d_SL` full-read decoder), Nguyen–Cai–Siegel (`D-VT`), and Sloane's binary OEIS tables (`A000016`, `A057591`) accurately credited?
- [ ] **Complete Proofs & Automated Parity:** Are there `0` `[Proof sketch]` blocks in `slcodes.tex`, and does `python new_checks_2026-11-21/check_workspace_consistency.py` output `ALL_OK = True`?
- [ ] **Cross-references:** Preserve the 53 `\label{...}` keys (`Theorems 1–22`, `Lemmas 1–6`, `Propositions 1–4`, `Corollaries 1–2`, `Tables 1–4`) and check every `\ref{...}` target.

## 3. LaTeX Build & Log Hygiene (when `pdflatex` is available)
Run `pdflatex` **twice** so references stabilize, then inspect the `.log` file for errors or broken references:
```powershell
pdflatex -interaction=nonstopmode slcodes.tex
pdflatex -interaction=nonstopmode slcodes.tex
Select-String -Path slcodes.log -Pattern "undefined|multiply|error|!" -CaseSensitive:$false
```
Zero matches for `undefined`, `multiply`, or fatal errors are required before treating the PDF as clean.
