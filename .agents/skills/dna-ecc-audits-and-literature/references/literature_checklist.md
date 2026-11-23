# Coding-Theory & DNA Barcode Literature Checklist

Check each reference before making novelty or framing claims:

| Reference | Relevance | Known Status / Gate |
|---|---|---|
| **Levenshtein (1966)** | Classical isolated deletion/insertion codes; single-deletion ball size `|D_1(x)| = r(x)` | Foundational; cite for isolated channel & run-count ball size. |
| **Tenengolts (1984)** | Non-binary (`q`-ary) single-indel-correcting code partition | Basis of constrained pigeonhole lower bound `|C| >= |S_q(n,h)|/(qn)`. |
| **Clarke & Ferreira (ISIT 2004 p. 227; AFRICON 2004; SAIEE 2006)** | Fixed-length window decoding for pure indels (no substitutions); Prop. 3 proves `d_L >= 2(p+i+d)+1` (hence `4t+1` for indels, no tightness); step-by-step metric `LD_d` (Prop. 6) | **CLOSED (full texts read + verified in `results/verify_cf_ldd.json`):** `LD_d` omits substitutions, equals `B_1^indel` at `t=1`, and strictly over-approximates `B_t^indel` for `t >= 2` (18 forbidden decodable pairs at `q=2, n=7, t=2`). |
| **Kulkarni & Kiyavash (2013); Cullina & Kiyavash; Fazeli–Vardy–Yaakobi** | Analytic sphere-packing upper bounds on deletion codes | All dominated by the exact fractional-matching LP (proved via dual feasibility). |
| **Buschmann & Bystrykh (2013); `DNABarcodes` (2017)** | Sequence–Levenshtein distance (`d_SL`), rule `d_SL >= 2t+1`, full-read decoder | **Resolved as decoder mismatch:** sound for full-read in tested regime (`0/356,238` at `n=5, t=1`), unsound for fixed-window extractors (STARsolo / UMI-tools). |
| **Hawkins et al. (PNAS 2018)** | Proved `d_SL` violates triangle inequality; introduced FREE divergence & published barcode lists | **Open audit:** Test their published lists under fixed-window semantics before claiming whether those lists fail. |
| **Sloane's Challenge Graphs / Classical Tables** | Exact maximum sizes of binary deletion/edit codes at small `n, t` | Binary `t=1, 2` values (`n <= 9`) likely reproduce published values—do not claim as new without checking. |
| **Schoeny et al. / Levenshtein Burst-Deletion Papers** | Burst-deletion + substitution/edit channels | **Open gate:** Audit `frame+edit` channel criteria against burst-deletion bounds before claiming novelty. |
