# Coding-Theory & DNA Barcode Literature Checklist

Check each reference before making novelty or framing claims:

| Reference | Relevance | Known Status / Gate |
|---|---|---|
| **Levenshtein (1966)** | Classical isolated deletion/insertion codes; single-deletion ball size `|D_1(x)| = r(x)` | Foundational; cite for isolated channel & run-count ball size. |
| **Tenengolts (1984)** | Non-binary (`q`-ary) single-indel-correcting code partition | Basis of constrained pigeonhole lower bound `|C| >= |S_q(n,h)|/(qn)`. |
| **Clarke & Ferreira (2004, 2006)** | Fixed-length window decoding on synchronization channels; proved `d_L >= 5` sufficient for `t=1`; defined "Levenshtein decoding distance" (LDD) | **CRITICAL NOVELTY GATE:** Obtain full text and compare LDD vs exact ball-disjointness (`B_t(u) ∩ B_t(v) = ∅`). If LDD is exact, frame Theorem 1 as metric-free generalization + SL refutation + certified optima + quaternary constrained setting. |
| **Kulkarni & Kiyavash (2013); Cullina & Kiyavash; Fazeli–Vardy–Yaakobi** | Analytic sphere-packing upper bounds on deletion codes | All dominated by the exact fractional-matching LP (proved via dual feasibility). |
| **Buschmann & Bystrykh (2013); `DNABarcodes` (2017)** | Sequence–Levenshtein distance (`d_SL`), rule `d_SL >= 2t+1`, full-read decoder | **Resolved as decoder mismatch:** sound for full-read in tested regime (`0/356,238` at `n=5, t=1`), unsound for fixed-window extractors (STARsolo / UMI-tools). |
| **Hawkins et al. (PNAS 2018)** | Proved `d_SL` violates triangle inequality; introduced FREE divergence & published barcode lists | **Open audit:** Test their published lists under fixed-window semantics before claiming whether those lists fail. |
| **Sloane's Challenge Graphs / Classical Tables** | Exact maximum sizes of binary deletion/edit codes at small `n, t` | Binary `t=1, 2` values (`n <= 9`) likely reproduce published values—do not claim as new without checking. |
| **Schoeny et al. / Levenshtein Burst-Deletion Papers** | Burst-deletion + substitution/edit channels | **Open gate:** Audit `frame+edit` channel criteria against burst-deletion bounds before claiming novelty. |
