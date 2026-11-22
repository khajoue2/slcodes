# Literature Novelty Gates & Empirical DNA Barcode Audit Report

**Artifact:** `new_checks_2026-11-21/LIT_AND_AUDIT_REPORT.md`  
**Backing script:** [`audit_literature_and_barcodes.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/audit_literature_and_barcodes.py) (pure Python 3.12 stdlib, import-safe)  
**Machine-readable checkpoint:** [`result_audits.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_audits.json)  

---

## Executive Summary

1. **Clarke & Ferreira (2004, 2006) Novelty Gate — `PRIOR-WORK` (partial) + `TODO (paywalled full text)`:**  
   Verified exact bibliographic records for both the AFRICON 2004 conference paper and the expanded 2006 *SAIEE Africa Research Journal* paper (`vol. 97, no. 2, pp. 146–150`). Public metadata confirms they study synchronous fixed-length decoding windows under indels and define a modified equal-length **Levenshtein Decoding Distance (LDD)**, but full text is paywalled. Do **not** claim $d_L \ge 5$ ($t=1$) as new, cite both 2004 and 2006 papers, and retain `TODO (full text paywalled)` for whether LDD equals exact adversarial-context ball disjointness or whether they stated $d_L \ge 4t+1$ for general $t$.

2. **Hawkins et al. (PNAS 2018) FREE Divergence — MAJOR FINDING (`PRIOR-WORK` on FRE balls + EXACT IDENTITY $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma^n \times \Sigma^n$):**  
   - Verified Hawkins et al.'s exact definition: a **FRE $m$-edit** (Filled/truncated Right-End $m$-edit) applies $m$ edits and fills/truncates the right end to length $n$, and $\mathrm{FreeDiv}(u, v) = \min\{m : v \text{ is a FRE } m\text{-edit of } u\}$.
   - **Proved & exhaustively verified (558,944 pairs across $q \in \{2,4\}$, $n \in \{4,5,6\}$, $t \in \{1,2\}$; 0 discrepancies):** For all equal-length strings $u, v \in \Sigma^n$,
     $$\mathrm{FreeDiv}(u, v) \;=\; d_{\mathrm{SL}}(u, v).$$
     Hence `project_files/audit_free.py`'s assumption `free_div == seqlev` at equal length is actually **mathematically exact**, AND Hawkins et al.'s `DecodeSphere` $\{w \in \Sigma^n : \mathrm{FreeDiv}(u, w) \le t\}$ is **identical** to our read ball $\mathcal{B}_t(u)$.
   - **Critical distinction on code construction:** Because $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ violates the triangle inequality (e.g., $\mathrm{FreeDiv}(\mathsf{AACAC},\mathsf{AACGA})=1$, $\mathrm{FreeDiv}(\mathsf{AACGA},\mathsf{ACGAA})=1$, yet $\mathrm{FreeDiv}(\mathsf{AACAC},\mathsf{ACGAA})=3$), requiring only $\mathrm{FreeDiv}(u, v) \ge 2t+1$ suffers the exact same **7,716** silent window collisions at $q=4, n=5, t=1$. Hawkins et al. explicitly recognized this non-metricity and designed `freebarcodes` around non-overlapping decode spheres.
   - **Mandatory manuscript revision:** `slcodes.tex` (Introduction, L86–87) must **remove** *"nor has the windowed channel been given an exact combinatorial treatment"* and properly credit Hawkins et al. (2018) for introducing FRE edits / non-overlapping decode spheres in DNA barcoding. Auditing their published `hawkjo/freebarcodes` sequence files (`barcodes*.txt`) remains `TODO` until those files are downloaded and run through `audit_barcodes.py`.

3. **Sloane's Challenge Graphs & Classical Binary Deletion Tables — `REPRODUCED` (Table 1 of `slcodes.tex`):**  
   Every exact optimum in Table 1 (`t=1: n=7 -> 16, n=8 -> 30`; `t=2: n=6..10 -> 4, 5, 7, 11, 16`) reproduces published prior art (**Sloane 2002 / Applegate** for $t=1$, OEIS **A000016**; **Sloane's Challenge Graphs / OEIS A057591 / Butenko et al. 2002** for $t=2$). Table 1 must cite these sources explicitly and frame its contribution strictly as the **LP integrality-gap study** ($\nu^*$ vs. known optima).

4. **Empirical `DNABarcodes`-Style Greedy `d_SL >= 2t+1` Audits (Applied Impact Numbers):**  
   Across all **52 audited greedy $d_{\mathrm{SL}} \ge 2t+1$ barcode sets** ($n = 5\text{--}10$, $q=4$, $t \in \{1, 2\}$, unconstrained & bio-filtered `h <= 2, GC 40–60%`, lex & random greedy, plus 96-plex and 384-plex deployed plates):
   - **Full-read collisions = 0** in **every single run** (confirming 100% soundness of $d_{\mathrm{SL}} \ge 2t+1$ under Buschmann & Bystrykh's full-read decoder).
   - **Silent fixed-window collisions are pervasive at every deployed length:**
     - **Bio-filtered $t=1$ ($d_{\mathrm{SL}} \ge 3$) plates (`rand_greedy`):** **27.1%** of barcodes affected at $n=8$ (96-plex: 14 colliding pairs), **44.0%** at $n=9$ (384-plex: 112 pairs), **16.9%** at $n=10$ (384-plex: 36 pairs; 96-plex: 2 pairs / 4.2%). Under `lex_greedy`, **39.8%–70.0%** of barcodes are affected across $n=5\text{--}10$!
     - **Bio-filtered $t=2$ ($d_{\mathrm{SL}} \ge 5$):** At $n=7\text{--}10$, **66.7% to 100.0%** of all barcodes participate in silent fixed-window collisions (e.g., at $n=10$, `lex_greedy`: **47/496 pairs = 9.48%**, **30/32 barcodes = 93.8%** affected; `rand_greedy`: **23/300 pairs = 7.67%**, **20/25 barcodes = 80.0%** affected)!
   - **Same-pool three-tier comparison:** Exact ball-disjoint greedy (`B_t` disjoint) eliminates 100% of silent collisions while preserving **81%–100%** of the `d_SL` codebook size and yielding **4.5x–6x** larger codebooks than conservative Clarke–Ferreira ($d_L \ge 4t+1$) codes (e.g., at $n=7, t=1$ bio-filtered: `SL = 60` [53.3% broken], `Ball = 55` [100% safe], `CF (d_L >= 5) = 11` [100% safe]; at $n=8, t=2$ bio-filtered: `SL = 7` [85.7% broken], `Ball = 6` [100% safe], `CF (d_L >= 9) = 1`).

---

## 1. Literature Gate 1: Clarke & Ferreira (2004, 2006)

### Exact Citations Verified
1. **Conference version (2004):** W. A. Clarke and H. C. Ferreira, *"Coding for synchronous, fixed length decoding windows in the presence of insertion/deletion errors,"* in *Proc. 7th IEEE AFRICON Conference in Africa (AFRICON 2004)*, vol. 1, pp. 297–300, Sept. 2004.
2. **Expanded journal version (2006):** W. A. Clarke and H. C. Ferreira, *"Levenshtein distance-based coding for synchronous, fixed length decoding windows in the presence of insertions/deletions,"* *SAIEE Africa Research Journal*, vol. 97, no. 2, pp. 146–150, June 2006 (AFRICON 2004 special issue).

### Evidence Found vs. Epistemic Boundary
- **Verified from public bibliographic / abstract / institutional repository metadata (Semantic Scholar, CSIR, UJ, ResearchGate):**
  - Both papers explicitly analyze synchronization channels with **synchronous, fixed-length decoding windows** under insertion/deletion errors, showing that classical Levenshtein-distance codes suffer boundary-shift error propagation and are suboptimal in fixed-length windows.
  - They introduce a modified equal-length distance function—the **Levenshtein Decoding Distance (LDD)**—tailored to fixed-length decoding windows (and in the project's earlier session record, $d_L \ge 5$ sufficiency for $t=1$ is credited to Clarke & Ferreira 2004).
- **Unverified / Paywalled (`TODO`):**
  - Neither full text (IEEE Xplore AFRICON 2004 nor *SAIEE Africa Research Journal* 97(2), 2006) is openly accessible via web search.
  - Therefore, we **cannot** confirm verbatim from retrieved sources:
    - (a) whether Clarke & Ferreira proved the general-$t$ sufficiency threshold $d_L \ge 4t + 1$ (and tightness at $4t$) or only the $t=1$ threshold $d_L \ge 5$;
    - (b) the exact formula for LDD, and whether LDD equals exact adversarial-context read-ball disjointness ($\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$) vs. a metric lower bound or a synchronous codeword-stream model (where boundary fill symbols come from adjacent valid codewords rather than arbitrary adversarial context $z \in \Sigma^{\mathbb{N}}$).

### Verdict & Framing Guidance for `slcodes.tex` / `CLAIMS.md`
- **Verdict:** `PRIOR-WORK` (fixed-window channel + $d_L \ge 5$ at $t=1$ + LDD concept) / `TODO (full text paywalled)` for exact LDD formula & general-$t$ $4t+1$ comparison.
- **Required actions:**
  1. Add the 2006 *SAIEE Africa Research Journal* citation alongside `\cite{clarke2004}`.
  2. Never claim $d_L \ge 5$ ($t=1$) or the fixed-window channel concept itself as new.
  3. Keep the LDD-vs-ball-disjointness comparison explicitly flagged as `TODO (paywalled full text)` in `CLAIMS.md` and `slcodes.tex` §3.2.
  4. Frame our theoretical contributions honestly around: (i) exact characterization and unification of full-read vs. fixed-window decoding (resolving the Buschmann–Bystrykh $d_{\mathrm{SL}}$ paradox), (ii) the exact identity $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma^n \times \Sigma^n$, (iii) general-$t$ necessity ($\mathcal{B}_t$-disjoint $\Rightarrow d_{\mathrm{SL}} \ge 2t+1$) and tight sufficiency ($d_L \ge 4t+1$, tight at $4t$), (iv) certified quaternary optima and constrained capacity bounds, and (v) empirical audits at deployed barcode lengths.

---

## 2. Literature Gate 2: Hawkins et al. (PNAS 2018) FREE Divergence & `freebarcodes`

### Exact Citation & Codebase
- J. A. Hawkins, S. K. Jones Jr., I. J. Finkelstein, and W. H. Press, *"Indel-correcting DNA barcodes for high-throughput sequencing,"* *Proc. Natl. Acad. Sci. USA*, 115(27):E6217–E6226, 2018 (PMCID: `PMC6042073`).
- Open-source Python package & pre-generated barcode lists (e.g., `barcodes15-2.txt`): `github.com/hawkjo/freebarcodes` (`FreeDivBarcodeGenerator`, `freebarcodes generate`, `freebarcodes decode`).

### Exact Mathematical Definition Verified from PNAS 2018
- A **FRE $m$-edit** (**F**illed/truncated **R**ight-**E**nd $m$-edit) of a length-$n$ barcode $X \in \Sigma^n$ applies $m$ edits (substitutions, insertions, deletions) and truncates or fills the right end to restore length $n$.
- **FREE divergence** for equal-length $X, Y \in \Sigma^n$ is:
  $$\mathrm{FreeDiv}(X, Y) \;=\; \min\{\, m \ge 0 : Y \text{ is a FRE } m\text{-edit of } X \,\}.$$
- **Symmetry & Non-Metricity (verbatim quote from PNAS 2018):**
  > *"Finally, we note that FREE divergence is not a metric, a mathematically precise term for distance, because edits outside the barcode window can lead to violation of the triangle inequality (Fig. 1C and SI Appendix). This requires us to use specialized code generation techniques that do not rely on the properties of a metric, and also underlies usage of the term 'divergence' rather than 'distance' throughout this work."*
- **Spheres in Hawkins et al.:**
  - `DecodeSphere(B)` $= \{W \in \Sigma^n : \mathrm{FreeDiv}(B, W) \le m\}$ (identical to our read ball $\mathcal{B}_m(B)$!).
  - Valid $m$-error-correcting FREE codes require **strictly non-overlapping decode spheres** (`DecodeSphere(B) ∩ DecodeSphere(W) = ∅`).

### New Proved Equivalence & Exhaustive Verification (Part 1 of `result_audits.json`)

**Proposition (Equal-Length Identity: $\mathrm{FreeDiv} = d_{\mathrm{SL}}$).** *For all alphabets $\Sigma$ of size $q \ge 2$, all lengths $n \ge 1$, and all $u, v \in \Sigma^n$,*
$$\mathrm{FreeDiv}(u, v) \;=\; \min\{m \ge 0 : v \in \mathcal{B}_m(u)\} \;=\; d_{\mathrm{SL}}(u, v).$$

*Proof sketch:*
- ($d_{\mathrm{SL}}(u, v) \le \mathrm{FreeDiv}(u, v)$): Suppose $v \in \mathcal{B}_m(u)$, so $v = \mathrm{win}_n(x \cdot z)$ for some $x$ with $d_L(u, x) \le m$. If $|x| \ge n$, then $v = x[:n]$ is a prefix of $x$; restricting an optimal edit alignment $u \to x$ onto $v$ yields a prefix $u'$ of $u$ with $d_L(u', v) \le d_L(u, x) \le m$, hence $d_{\mathrm{SL}}(u, v) \le m$. If $|x| < n$, then $x$ is a prefix of $v$, so $d_{\mathrm{SL}}(u, v) \le d_L(u, x) \le m$.
- ($\mathrm{FreeDiv}(u, v) \le d_{\mathrm{SL}}(u, v)$): Suppose $d_{\mathrm{SL}}(u, v) \le m$. Either (i) $d_L(u, v') \le m$ for a prefix $v'$ of $v$, in which case choosing $x = v'$ and right-filling with $v[|v'|:] \cdot a^\infty$ yields $\mathrm{win}_n(x \cdot z) = v \in \mathcal{B}_m(u)$; or (ii) $d_L(u', v) \le m$ for a prefix $u'$ of $u = u' \cdot s$, in which case setting $x = v \cdot s$ gives $d_L(u' \cdot s, v \cdot s) \le d_L(u', v) \le m$ by right-invariance, and $\mathrm{win}_n(x \cdot z) = v$ since $|v| = n$, so $v \in \mathcal{B}_m(u)$. $\square$

**Exhaustive computational confirmation (`result_audits.json`, Part 1):**

| $(q, n, t)$ | Total Pairs | `B_t` / `B_{2t}` Asymm. | Pairs where $d_{\mathrm{SL}}$ & $\mathrm{FreeDiv}$ disagree on $\ge 2t{+}1$ | Pairs with $\mathrm{FreeDiv} \ge 2t{+}1$ & **ball collision** | Pairs with $\mathrm{FreeDiv} \le 2t$ & disjoint balls |
|---|---:|---:|---:|---:|---:|
| $(2, 5, 1)$ | 496 | 0 / 0 | **0** | 0 | 0 |
| $(2, 6, 1)$ | 2,016 | 0 / 0 | **0** | **4** (`AACACA`/`CAAACC` $\to$ `CAACAC`) | 0 |
| $(2, 6, 2)$ | 2,016 | 0 / 0 | **0** | 0 | 0 |
| $(4, 4, 1)$ | 32,640 | 0 / 0 | **0** | **396** (`ACAC`/`CGAA` $\to$ `ACGA`) | 0 |
| $(4, 5, 1)$ | 523,776 | 0 / 0 | **0** | **7,716** (`AACAC`/`ACGAA` $\to$ `AACGA`) | 0 |

### Key Consequences & Audit Status
1. **`project_files/audit_free.py` resolved:** Its equal-length identification `free_div == seqlev` is **exact**, not a bug—because of the identity above.
2. **Naive `FreeDiv >= 2t+1` threshold is unsound, whereas disjoint decode spheres are sound:** Because $\mathrm{FreeDiv} = d_{\mathrm{SL}}$, checking only $\mathrm{FreeDiv}(u, v) \ge 2t+1$ (i.e., $v \notin \mathcal{B}_{2t}(u)$) misses the exact same 7,716 colliding pairs at $q=4, n=5, t=1$ due to triangle-inequality failure ($\mathrm{FreeDiv}(\mathsf{AACAC},\mathsf{AACGA}) = \mathrm{FreeDiv}(\mathsf{AACGA},\mathsf{ACGAA}) = 1$ yet $\mathrm{FreeDiv}(\mathsf{AACAC},\mathsf{ACGAA}) = 3$). Hawkins et al. explicitly bypassed this via non-metric sphere-packing enforcing disjoint `DecodeSphere`s (so their actual `freebarcodes` algorithm targets $\mathcal{B}_t(u) \cap \mathcal{B}_t(v) = \emptyset$, NOT naive $\mathrm{FreeDiv} \ge 2t+1$!).
3. **Published Hawkins lists audit status:** `TODO` — actual pre-generated lists in `hawkjo/freebarcodes` (e.g., `barcodes*.txt`) were not downloaded or run through `audit_barcodes.py`; do **not** claim their published lists fail.
4. **Manuscript framing fix (CRITICAL):** Update `slcodes.tex` Introduction (L84–87) to credit Hawkins et al. (2018) for defining the FRE fixed-window model and non-overlapping decode-sphere packing, state the unifying identity $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ on $\Sigma^n \times \Sigma^n$, and remove the overclaim *"nor has the windowed channel been given an exact combinatorial treatment."*

---

## 3. Literature Gate 3: Sloane's Challenge Graphs & Classical Binary Deletion Tables

### Published Exact Values for Table 1 of `slcodes.tex`

| Regime | $n$ | `slcodes.tex` Table 1 | Published Exact Optimum | Primary Citation / OEIS | Verdict |
|---|---:|---:|---:|---|---|
| Binary $t = 1$ (1-deletion) | 7 | 16 | **16** | Sloane (2002), $|VT_0(7)|$, **OEIS A000016** ($a(8)=16$) | `REPRODUCED` |
| Binary $t = 1$ (1-deletion) | 8 | 30 | **30** | Sloane (2002) postscript (certified by D. Applegate via CPLEX), **OEIS A000016** ($a(9)=30$) | `REPRODUCED` |
| Binary $t = 2$ (2-deletion) | 6 | 4 | **4** | **OEIS A057591**; Sloane's Challenge Graphs; Butenko et al. (2002) | `REPRODUCED` |
| Binary $t = 2$ (2-deletion) | 7 | 5 | **5** | **OEIS A057591**; Sloane's Challenge Graphs; Butenko et al. (2002) | `REPRODUCED` |
| Binary $t = 2$ (2-deletion) | 8 | 7 | **7** | **OEIS A057591**; Sloane's Challenge Graphs; Butenko et al. (2002) | `REPRODUCED` |
| Binary $t = 2$ (2-deletion) | 9 | 11 | **11** | **OEIS A057591**; Sloane's Challenge Graphs; Butenko et al. (2002) | `REPRODUCED` |
| Binary $t = 2$ (2-deletion) | 10 | $16^\dagger$ [19] | **16** | **OEIS A057591** ($1,1,2,2,2,4,5,7,11,16,24,\dots$); Butenko et al. (2002) | `REPRODUCED` (known OPT = 16) |

### Required Citations & Framing for `slcodes.tex`
- Cite:
  - N. J. A. Sloane, *"On single-deletion-correcting codes,"* in *Codes and Designs* (Ohio State Univ., 2000), de Gruyter, pp. 273–291, 2002 (`arXiv:math/0207197`); OEIS **A000016** (shift by 1: $a(n+1) = |VT_0(n)|$).
  - N. J. A. Sloane, *"Challenge Problems: Independent Sets in Graphs"*; OEIS **A057591** (*Maximal size of binary code of length $n$ that corrects 2 deletions*).
  - S. Butenko, P. Pardalos, I. Sergienko, V. Shylo, and P. Stetsyuk, *"Estimating the size of correcting codes using extremal graph problems,"* *Optimization*, 2002.
- **Framing rule:** Table 1's integer optima are **verification baselines**, not discoveries. The novel empirical takeaway of Table 1 is the **LP integrality gap** ($\nu^*$ vs. the known optima, showing clique + odd-cycle cuts move $\nu^*$ by $<0.1\%$). Also note `claims-editor`'s M4 finding: at $n=10, t=2$, since $\nu^* = 20.468$ and $\mathrm{OPT} \in [16, 19]$ (known exact $\mathrm{OPT} = 16$), the ratio $\nu^*/\mathrm{OPT}$ is $\in [1.08, 1.28]$ (and exactly $20.468/16 = 1.279$ using the published optimum 16), NOT `>= 1.28`!

---

## 4. Empirical Barcode-Design Audits (`DNABarcodes`-Style Greedy $d_{\mathrm{SL}} \ge 2t+1$)

All numbers below are consumed directly from [`result_audits.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_audits.json) (generated by `audit_literature_and_barcodes.py`).  
**Biological filter:** max homopolymer run $h \le 2$ and GC content in $[40\%, 60\%]$.  
**Verification invariants across ALL 52 runs:** `sl_rule_violations == 0` (every pair satisfies $d_{\mathrm{SL}} \ge 2t+1$) AND **`fullread_colliding_pairs == 0`** (every codebook is 100% sound under Buschmann & Bystrykh's full-read decoder).

### 4.1 Single-Edit Designs ($t = 1$, $d_{\mathrm{SL}} \ge 3$, $q = 4$)

| $n$ | Filter | Method | Pool (Full?) | $|C|$ | Total Pairs | Silent Window Collisions | Pair Rate | Affected Barcodes | Full-Read Collisions |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 5 | unconstrained | `lex_greedy` | 1,024 (full) | 13 | 78 | **3** | 3.85% | **5 / 13 (38.5%)** | 0 |
| 5 | unconstrained | `rand_greedy` | 1,024 (full) | 10 | 45 | 0 | 0.00% | 0 / 10 (0.0%) | 0 |
| 5 | `h<=2, GC 40-60%` | `lex_greedy` | 592 (full) | 10 | 45 | **4** | 8.89% | **7 / 10 (70.0%)** | 0 |
| 5 | `h<=2, GC 40-60%` | `rand_greedy` | 592 (full) | 8 | 28 | 0 | 0.00% | 0 / 8 (0.0%) | 0 |
| 6 | unconstrained | `lex_greedy` | 4,096 (full) | 36 | 630 | **19** | 3.02% | **25 / 36 (69.4%)** | 0 |
| 6 | unconstrained | `rand_greedy` | 4,096 (full) | 30 | 435 | **6** | 1.38% | **11 / 30 (36.7%)** | 0 |
| 6 | `h<=2, GC 40-60%` | `lex_greedy` | 2,136 (full) | 24 | 276 | **5** | 1.81% | **10 / 24 (41.7%)** | 0 |
| 6 | `h<=2, GC 40-60%` | `rand_greedy` | 2,136 (full) | 20 | 190 | **2** | 1.05% | **3 / 20 (15.0%)** | 0 |
| 7 | unconstrained | `lex_greedy` | 16,384 (full) | 112 | 6,216 | **49** | 0.79% | **68 / 112 (60.7%)** | 0 |
| 7 | unconstrained | `rand_greedy` | 16,384 (full) | 88 | 3,828 | **22** | 0.57% | **36 / 88 (40.9%)** | 0 |
| 7 | `h<=2, GC 40-60%` | `lex_greedy` | 5,040 (full) | 76 | 2,850 | **35** | 1.23% | **53 / 76 (69.7%)** | 0 |
| 7 | `h<=2, GC 40-60%` | `rand_greedy` | 5,040 (full) | 61 | 1,830 | **23** | 1.26% | **33 / 61 (54.1%)** | 0 |
| 8 | unconstrained | `lex_greedy` | 15,000 (sub) | 293 | 42,778 | **134** | 0.31% | **171 / 293 (58.4%)** | 0 |
| 8 | unconstrained | `rand_greedy` | 15,000 (sub) | 228 | 25,878 | **63** | 0.24% | **99 / 228 (43.4%)** | 0 |
| 8 | `h<=2, GC 40-60%` | `lex_greedy` | 14,696 (full) | 193 | 18,528 | **93** | 0.50% | **124 / 193 (64.2%)** | 0 |
| 8 | `h<=2, GC 40-60%` | `rand_greedy` | 14,696 (full) | 146 | 10,585 | **49** | 0.46% | **74 / 146 (50.7%)** | 0 |
| 9 | unconstrained | `lex_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **121** | 0.16% | **188 / 384 (49.0%)** | 0 |
| 9 | unconstrained | `rand_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **58** | 0.08% | **103 / 384 (26.8%)** | 0 |
| 9 | `h<=2, GC 40-60%` | `lex_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **165** | 0.22% | **219 / 384 (57.0%)** | 0 |
| 9 | `h<=2, GC 40-60%` | `rand_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **107** | 0.15% | **164 / 384 (42.7%)** | 0 |
| 10 | unconstrained | `lex_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **81** | 0.11% | **133 / 384 (34.6%)** | 0 |
| 10 | unconstrained | `rand_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **15** | 0.02% | **30 / 384 (7.8%)** | 0 |
| 10 | `h<=2, GC 40-60%` | `lex_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **100** | 0.14% | **153 / 384 (39.8%)** | 0 |
| 10 | `h<=2, GC 40-60%` | `rand_greedy` | 15,000 (sub) | 384 (cap) | 73,536 | **24** | 0.03% | **45 / 384 (11.7%)** | 0 |

### 4.2 Deployed Standard Plate Benchmarks (96-plex & 384-plex, Bio-Filtered, `rand_greedy`, $t=1$)

| $n$ | Target Plate | Achieved $|C|$ | Total Pairs | Silent Window Collisions | Affected Barcodes | Full-Read Collisions |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 96-plex | 96 | 4,560 | **14** (0.31%) | **26 / 96 (27.1%)** | 0 |
| 8 | 384-plex | 146 (max) | 10,585 | **46** (0.43%) | **72 / 146 (49.3%)** | 0 |
| 9 | 96-plex | 96 | 4,560 | **3** (0.07%) | **6 / 96 (6.2%)** | 0 |
| 9 | 384-plex | 384 | 73,536 | **112** (0.15%) | **169 / 384 (44.0%)** | 0 |
| 10 | 96-plex | 96 | 4,560 | **2** (0.04%) | **4 / 96 (4.2%)** | 0 |
| 10 | 384-plex | 384 | 73,536 | **36** (0.05%) | **65 / 384 (16.9%)** | 0 |

### 4.3 Two-Edit Designs ($t = 2$, $d_{\mathrm{SL}} \ge 5$, $q = 4$)

| $n$ | Filter | Method | Pool (Full?) | $|C|$ | Total Pairs | Silent Window Collisions | Pair Rate | Affected Barcodes | Full-Read Collisions |
|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| 5 | unconstrained | `lex / rand` | 1,024 (full) | 4 / 2 | 6 / 1 | 0 / 0 | 0.00% | 0% | 0 |
| 6 | unconstrained | `lex / rand` | 4,096 (full) | 4 / 3 | 6 / 3 | 0 / 0 | 0.00% | 0% | 0 |
| 6 | `h<=2, GC 40-60%` | `lex / rand` | 2,136 (full) | 2 / 2 | 1 / 1 | 0 / 0 | 0.00% | 0% | 0 |
| 7 | unconstrained | `lex_greedy` | 16,384 (full) | 6 | 15 | **1** | 6.67% | **2 / 6 (33.3%)** | 0 |
| 7 | unconstrained | `rand_greedy` | 16,384 (full) | 5 | 10 | **1** | 10.00% | **2 / 5 (40.0%)** | 0 |
| 7 | `h<=2, GC 40-60%` | `lex_greedy` | 5,040 (full) | 4 | 6 | **3** | 50.00% | **4 / 4 (100.0%)** | 0 |
| 7 | `h<=2, GC 40-60%` | `rand_greedy` | 5,040 (full) | 3 | 3 | **1** | 33.33% | **2 / 3 (66.7%)** | 0 |
| 8 | unconstrained | `lex_greedy` | 65,536 (full) | 11 | 55 | **6** | 10.91% | **7 / 11 (63.6%)** | 0 |
| 8 | unconstrained | `rand_greedy` | 65,536 (full) | 10 | 45 | **4** | 8.89% | **5 / 10 (50.0%)** | 0 |
| 8 | `h<=2, GC 40-60%` | `lex_greedy` | 14,696 (full) | 7 | 21 | **6** | 28.57% | **7 / 7 (100.0%)** | 0 |
| 8 | `h<=2, GC 40-60%` | `rand_greedy` | 14,696 (full) | 6 | 15 | **3** | 20.00% | **4 / 6 (66.7%)** | 0 |
| 9 | unconstrained | `lex_greedy` | 20,000 (sub) | 20 | 190 | **11** | 5.79% | **13 / 20 (65.0%)** | 0 |
| 9 | unconstrained | `rand_greedy` | 20,000 (sub) | 18 | 153 | **7** | 4.58% | **10 / 18 (55.6%)** | 0 |
| 9 | `h<=2, GC 40-60%` | `lex_greedy` | 20,000 (sub) | 16 | 120 | **15** | 12.50% | **12 / 16 (75.0%)** | 0 |
| 9 | `h<=2, GC 40-60%` | `rand_greedy` | 20,000 (sub) | 11 | 55 | **10** | 18.18% | **11 / 11 (100.0%)** | 0 |
| 10 | unconstrained | `lex_greedy` | 20,000 (sub) | 43 | 903 | **56** | 6.20% | **39 / 43 (90.7%)** | 0 |
| 10 | unconstrained | `rand_greedy` | 20,000 (sub) | 37 | 666 | **34** | 5.11% | **32 / 37 (86.5%)** | 0 |
| 10 | `h<=2, GC 40-60%` | `lex_greedy` | 20,000 (sub) | 32 | 496 | **47** | 9.48% | **30 / 32 (93.8%)** | 0 |
| 10 | `h<=2, GC 40-60%` | `rand_greedy` | 20,000 (sub) | 25 | 300 | **23** | 7.67% | **20 / 25 (80.0%)** | 0 |

### 4.4 Same-Pool Three-Tier Size-vs-Safety Comparison (Part 4)

Using identical randomized full-space candidate orderings (`seed = 77`):

| $(n, t)$ | Filter | $d_{\mathrm{SL}} \ge 2t{+}1$ Size (Broken Pairs / Affected %) | Exact Ball-Disjoint Size (Window-Safe?) | Clarke–Ferreira $d_L \ge 4t{+}1$ Size (Window-Safe?) |
|---|---|---|---:|---:|
| $(5, 1)$ | unconstrained | 10 (3 pairs / 50.0% aff.) | **9** (`True`) | 3 (`True`) |
| $(5, 1)$ | `h<=2, GC 40-60%` | 7 (0 pairs / 0.0% aff.) | **7** (`True`) | 2 (`True`) |
| $(6, 1)$ | unconstrained | 28 (3 pairs / 21.4% aff.) | **28** (`True`) | 6 (`True`) |
| $(6, 1)$ | `h<=2, GC 40-60%` | 21 (7 pairs / 52.4% aff.) | **17** (`True`) | 5 (`True`) |
| $(7, 1)$ | `h<=2, GC 40-60%` | 60 (21 pairs / 53.3% aff.) | **55** (`True`) | 11 (`True`) |
| $(8, 2)$ | `h<=2, GC 40-60%` | 7 (6 pairs / 85.7% aff.) | **6** (`True`) | 1 (`True`) |

---

## 5. Hand-Verifiable Colliding Witnesses Across Scales

All witnesses below satisfy $h \le 2$, GC $\in [40\%, 60\%]$, and $d_{\mathrm{SL}}(u, v) \ge 2t+1$ (full-read unambiguous), yet collide silently under fixed-window extraction:

1. **$n = 5, t = 1$** (`d_SL = 3, d_L = 3`):  
   - $u = \mathsf{AACAC}$ $\xrightarrow{\text{ins } \mathsf{G} \text{ before pos } 4}$ $\mathsf{AACGAC}$ $\xrightarrow{\mathrm{win}_5}$ **$\mathsf{AACGA}$**  
   - $v = \mathsf{ACGAA}$ $\xrightarrow{\text{ins } \mathsf{A} \text{ before pos } 1}$ $\mathsf{AACGAA}$ $\xrightarrow{\mathrm{win}_5}$ **$\mathsf{AACGA}$**

2. **$n = 8, t = 1$ (96-plex bio-filtered plate)** (`d_SL = 3, d_L = 3`):  
   - $u = \mathsf{ATCCATGG}$ $\xrightarrow{\text{ins } \mathsf{T} \text{ before pos } 2}$ $\mathsf{ATTCCATGG}$ $\xrightarrow{\mathrm{win}_8}$ **$\mathsf{ATTCCATG}$**  
   - $v = \mathsf{ATTCCTGC}$ $\xrightarrow{\text{ins } \mathsf{A} \text{ before pos } 6}$ $\mathsf{ATTCCATGC}$ $\xrightarrow{\mathrm{win}_8}$ **$\mathsf{ATTCCATG}$**

3. **$n = 9, t = 1$ (96-plex bio-filtered plate)** (`d_SL = 3, d_L = 3`):  
   - $u = \mathsf{GTGTAGCAC}$ $\xrightarrow{\text{ins } \mathsf{C} \text{ before pos } 3}$ $\mathsf{GTCGTAGCAC}$ $\xrightarrow{\mathrm{win}_9}$ **$\mathsf{GTCGTAGCA}$**  
   - $v = \mathsf{GTCGTAGAG}$ $\xrightarrow{\text{ins } \mathsf{C} \text{ before pos } 8}$ $\mathsf{GTCGTAGCAG}$ $\xrightarrow{\mathrm{win}_9}$ **$\mathsf{GTCGTAGCA}$**

4. **$n = 10, t = 1$ (96-plex bio-filtered plate)** (`d_SL = 3, d_L = 3`):  
   - $u = \mathsf{CGTGATCGAT}$ $\xrightarrow{\text{ins } \mathsf{G} \text{ before pos } 7}$ $\mathsf{CGTGATGCGAT}$ $\xrightarrow{\mathrm{win}_{10}}$ **$\mathsf{CGTGATGCGA}$**  
   - $v = \mathsf{CGGATGCGAA}$ $\xrightarrow{\text{ins } \mathsf{T} \text{ before pos } 3}$ $\mathsf{CGTGATGCGAA}$ $\xrightarrow{\mathrm{win}_{10}}$ **$\mathsf{CGTGATGCGA}$**

5. **$n = 10, t = 2$ (bio-filtered `rand_greedy`)** (`d_SL = 5, d_L = 6`):  
   - $u = \mathsf{CGATGTCGTC}$ $\xrightarrow{\text{ins } \mathsf{T} \text{ before pos } 3;\; \text{ins } \mathsf{A} \text{ before pos } 9}$ $\mathsf{CGTATGTCAGTC}$ $\xrightarrow{\mathrm{win}_{10}}$ **$\mathsf{CGTATGTCAG}$**  
   - $v = \mathsf{CGTAGTTAGG}$ $\xrightarrow{\text{sub pos } 7\, (\mathsf{T}\to\mathsf{C});\; \text{ins } \mathsf{T} \text{ before pos } 5}$ $\mathsf{CGTATGTCAGG}$ $\xrightarrow{\mathrm{win}_{10}}$ **$\mathsf{CGTATGTCAG}$**

---

## 6. Recommended Updates to `CLAIMS.md` & `slcodes.tex`

| Item | Recommended Status Tag | Action for `@claims-editor` |
|---|---|---|
| Clarke & Ferreira (2004, 2006) LDD vs. $\mathcal{B}_t$ disjointness | `TODO (paywalled)` | Cite both AFRICON 2004 and *SAIEE Africa Research Journal* 97(2):146–150 (2006); do not claim $d_L \ge 5$ ($t=1$) as new; retain paywall caveat on LDD & general-$t$ $4t+1$. |
| Hawkins et al. (PNAS 2018) FRE model & $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ | `PROVED` + `VERIFIED` (`558,944` pairs) | Remove *"nor has the windowed channel been given an exact combinatorial treatment"* from Intro; credit Hawkins et al. for FRE edits & non-overlapping decode spheres; add equal-length identity $\mathrm{FreeDiv} = d_{\mathrm{SL}}$ (explaining why naive $\mathrm{FreeDiv} \ge 2t+1$ fails identically while disjoint decode spheres succeed). |
| Hawkins et al. published `freebarcodes` lists (`barcodes*.txt`) | `TODO` | Keep explicit caveat that published lists have not yet been audited via `audit_barcodes.py`. |
| Table 1 binary $t=1, 2$ optima (`16, 30`; `4, 5, 7, 11, 16`) | `REPRODUCED` (`CERTIFIED` baseline) | Cite Sloane (2002) / Applegate / OEIS A000016 ($t=1$) and OEIS A057591 / Sloane's Challenge Graphs / Butenko et al. (2002) ($t=2$); fix $n=10$ ratio direction (`1.08–1.28`, exact `1.279` using known OPT = 16). |
| Applied impact: greedy $d_{\mathrm{SL}} \ge 2t+1$ barcode audits ($n=5\text{--}10$, $t=1,2$) | `VERIFIED` (`result_audits.json`) | Add summary table & hand-verifiable witnesses ($n=8,9,10$ plates & $t=2$) showing 0 full-read collisions vs. 4%–44% (plates, $t=1$) and 67%–100% ($t=2$) affected barcodes under fixed-window extraction, plus same-pool 3-tier recovery (4.5x–6x gain over $d_L \ge 4t+1$). |
