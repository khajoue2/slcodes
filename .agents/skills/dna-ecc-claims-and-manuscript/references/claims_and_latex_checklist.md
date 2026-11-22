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
- [ ] **Novelty Hedges:** Are Clarke–Ferreira (`d_L >= 5` and pending LDD check), Hawkins/FREE (unaudited published lists), and Sloane's binary tables accurately hedged?
- [ ] **Cross-references:** After renumbering theorems (e.g., adding Theorems A/B or Decoder Ordering), check every `\ref{...}` label.

## 3. LaTeX Build & Log Hygiene (when `pdflatex` is available)
Run `pdflatex` **twice** so references stabilize, then inspect the `.log` file for errors or broken references:
```powershell
pdflatex -interaction=nonstopmode slcodes.tex
pdflatex -interaction=nonstopmode slcodes.tex
Select-String -Path slcodes.log -Pattern "undefined|multiply|error|!" -CaseSensitive:$false
```
Zero matches for `undefined`, `multiply`, or fatal errors are required before treating the PDF as clean.
