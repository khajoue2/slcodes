# Empirical Motivation, Slide Deck Numbers, & Verified LaTeX References

**Scope:** Verified, page-and-figure-anchored empirical motivation from `reference_papers/03_motivation_umi/` (7 PDFs) + `Tambe & Pachter (2019)` (`02_design_rules/tambe2019.pdf`), explicit Missing-Supplement guardrails, and ready-to-paste LaTeX `\bibitem` entries matching `project_files/slcodes.tex` (cross-checked against all 23 existing `\bibitem`s to prevent duplicates).

---

## 1. Slide-Ready Empirical Motivation Table

Every number below was verified directly on the PDFs in `reference_papers/`.

| Paper & Verified DOI | Assay / Tool | Barcode & UMI Format | Exact Error / Pipeline Facts (Verified Page & Figure) | Relevance to Fixed-Window ECC |
|---|---|---|---|---|
| **Zheng et al. (2017)**, *Nat. Commun.* 8:14049 (`10.1038/ncomms14049`) | 10x Chromium / GemCode (`Cell Ranger`) | 14-bp designed CB (~750,000 whitelist) + 10-bp random UMI (Fig. 1d,f pp. 2–3; 250k cells, 68k PBMCs) | **Methods p. 10:** CB correction checks **only Hamming distance 1** (posterior $\ge 0.975$ using base Q-scores + counts); UMI collapse checks **only Hamming distance 1** (higher-count winner). **Zero indel correction.** | Establishes that the dominant scRNA-seq platform uses fixed-length slicing + Hamming-1 only. |
| **Kaminow, Yunusov & Dobin (2021)**, *bioRxiv* (`10.1101/2021.05.05.442755`) | `STARsolo` | 2-bit packed CBs (up to 32-mer) + fixed-length UMIs | **Fig. 4A (p. 32) & p. 9–10:** Replicates Cell Ranger on 10X-pbmc-5k with Spearman **$R = 0.9999988$** (only 85/17M non-zero entries differ by 1 count, ~0.0005%) at **4.4×** speed. **Methods 5.1.4 & 5.1.6 (pp. 17–18):** `--soloCBmatchWLtype 1MM*` and `--soloUMIdedup 1MM_*` check **only 1-bp substitutions (Hamming $\le 1$)**. Even their benchmark simulation (Sec. 2.1 p. 4, Sec. 5.2 p. 21) omits CB/UMI indels. | Confirms modern production demultiplexers are hard-wired to fixed-window Hamming-1 extraction. |
| **Smith, Heger & Sudbery (2017)**, *Genome Res.* 27(3):491–499 (`10.1101/gr.209601.116`) | `UMI-tools` | Fixed-window UMI extraction + directional adjacency (`n_a >= 2 n_b - 1`, p. 8) | **p. 5 (ll. 57–60) & p. 17 (ll. 333–337):** Explicitly describes our exact boundary-shift failure: a 1-bp UMI deletion pulls genomic base $-1$ into the last UMI position and shifts alignment coordinates. **p. 6 (ll. 85–90):** Measured **25-fold** enrichment for 1-bp substitutions vs. **1.1-fold ($\pm 0.1$)** for 1-bp deletions in Illumina iCLIP, so deliberately omits indel correction (**p. 14, ll. 278–279**). *(Note: uses "edit distance" loosely for Hamming distance on p. 6 l. 79.)* | Direct empirical/mechanistic witness of fixed-window context pull-in, and why Illumina short-read tools ignored indels. |
| **Macosko et al. (2015)**, *Cell* 161(5):1202–1214 (`10.1016/j.cell.2015.05.002`) | Drop-seq | 12-bp split-pool bead CB ($4^{12} = 16.78\text{M}$) + 8-bp degenerate UMI ($4^8 = 65{,}536$) (Fig. 1B–D p. 1203; 44,808 mouse retinal cells) | **p. 1204:** Explicitly notes *"evidence that PCR and sequencing errors inflate the numbers of apparently unique UMIs (Table S1 and Supplemental Experimental Procedures)."* Direct on-bead phosphoramidite synthesis creates synthesis deletions. *(See Missing-Supplement warning in §3 below!)* | Motivated split-pool bead barcoding where chemical synthesis indels dominate sequencing substitutions. |
| **Tambe & Pachter (2019)**, *BMC Bioinformatics* 20:32 (`10.1186/s12859-019-2612-0`) | `Sircel` (Drop-seq & Seq-Well) | 12-bp random split-pool CB | **p. 1 (Background):** Verbatim: *"deletion errors are extremely prevalent; by some estimates **25%** of all barcode sequences observed contain at least one deletion [10]"* (ref. [10] = Macosko et al. 2015). **p. 5 & Fig. S4:** Real Drop-seq (`SRR1873277`) & Seq-Well (`SRR5250839`) reads systematically have Hamming distance $>$ Levenshtein distance. **p. 2:** Uses $-1 / 0 / +1$ circularized $k$-mer heuristic to rescue indels during *de novo* clustering. | Concrete, quotable anchor for the **~25%** Drop-seq deletion prevalence (always cite as *"Tambe & Pachter 2019, p. 1, citing Macosko et al. 2015"*). |
| **Rosenberg et al. (2018)**, *Science* 360(6385):176–182 (`10.1126/science.aam8999`) | SPLiT-seq | 4-round split-pool ligation combinatorial CBs: up to $96^3 \times 24 = 21.23\text{M}$ combinations ($48 \times 96 \times 96 \times 14 = 6.19\text{M}$ used; 156,049 CNS nuclei) | **Fig. 1–2, pp. 176–178:** Demonstrates massive combinatorial barcoding from small 96-well sub-barcode pools (0.1–0.2% species-mixing collision in 1,758 cells; ~2.5% expected at 150k nuclei). *(See Missing-Supplement warning in §3 below!)* | Real-world motivation for compact 96-/384-plex fixed-length sub-barcode rounds (matching our Table 4 96-/384-plex audits). |
| **Sun et al. (2024)**, *Nat. Methods* 21(3):401–405 (`10.1038/s41592-024-02168-y`) | Homotrimer UMIs/CBs vs. `UMI-tools` | 30-bp ground-truth CMI (10 homotrimer blocks `GGGAAACCCTTT...`, p. 8); 30–36 bp homotrimer UMIs/CBs | **Fig. 1d (p. 2):** Only **73.36% (Illumina)**, **68.08% (PacBio)**, and **89.95% (ONT kit14)** of raw CMIs are error-free (rising to 98.45%, 99.64%, 99.03% with homotrimers). **Fig. 1f (p. 3):** Miscounted genes climb to **~41% at 30 PCR cycles**. **Fig. 1i–j (p. 2):** **7.8%** discordant DE genes & **11%** discordant DE transcripts on ONT (**4.7%** DE genes on Illumina) vs. monomer `UMI-tools`. **Fig. 2c–e, i–j (pp. 2–4):** **50** false DE transcripts (10X + ONT) and **>300** false DE transcripts (Drop-seq + ONT, 20 vs. 25 PCR cycles) under `UMI-tools` vs. **0** with homotrimers; **+~15%** Drop-seq cell recovery with homotrimer CBs (Fig. 2h). **Cost:** **3× length overhead** (30–36 bp for 10–12 logical bases). | Strongest single-slide punchline: PCR/indel UMI errors cause 50–300+ false DE transcripts; existing indel-proof hardware fix pays **3× length**, whereas our fixed-window ECC pays **$O(1)$ bases** ($+1$ read base or $+3$-bp constant guard). |
| **Karst et al. (2021)**, *Nat. Methods* 18(2):165–169 (`10.1038/s41592-020-01041-y`) | Long-read UMI amplicon sequencing | Dual **18-bp patterned UMIs** `NNNYRNNNYRNNNYRNNN` ($1.2 \times 10^{18}$ pairs, Fig. 1a p. 166) | **Fig. 2b (p. 167):** Raw UMI read error rates of **7.91% ($\pm 5.23\%$)** ONT R10.3, **6.32% ($\pm 4.35\%$)** ONT R9.4.1, **13.01% ($\pm 3.84\%$)** PacBio subreads (0.58% PacBio CCS). **Fig. 2a–c (p. 167):** Residual >Q40 consensus errors are overwhelmingly **deletions in >4-bp C/G homopolymers** (PacBio CCS hp+ del 0.0229% vs. hp− 0.0005% [**46×**]; ONT R10.3 hp+ 0.0064% vs. hp− 0.0004% [**16×**]; systematic 10–50% deletions at specific loci). Requires exact length-18 extraction (`cutadapt -m 18 -M 18`) + edit-distance binning (`bwa aln -n 3`, up to 3 subs/indels, Methods p. 6). | Direct motivation for BOTH **homopolymer-constrained** code spaces $S_q(n,h)$ (Theorems 15 & 22) and multi-edit ($t \ge 1$) fixed-window indel correction on long reads. |

---

## 2. Slide-Ready 3-Beat Narrative Bullets

- **Beat 1 — Production pipelines slice fixed windows and assume substitutions only:**
  - `Cell Ranger` (`Zheng et al. 2017`) and `STARsolo` (`Kaminow et al. 2021`, $R = 0.9999988$ vs. Cell Ranger) slice fixed-length CBs/UMIs and correct **strictly Hamming $\le 1$** — zero indel correction.
  - `UMI-tools` (`Smith et al. 2017`) explicitly flags that a 1-bp UMI deletion pulls flanking base $-1$ into the fixed window, yet omits indel handling (calibrated to Illumina iCLIP where 1-bp substitutions were 25× enriched vs. 1.1× for deletions).
- **Beat 2 — Indels and homopolymers break Hamming-1 in synthesis, PCR, and long-read assays:**
  - **On-bead synthesis:** ~**25%** of Drop-seq barcodes contain at least one deletion (`Tambe & Pachter 2019, p. 1`, citing `Macosko et al. 2015`).
  - **PCR + long reads:** Ground-truth CMIs show only **68.1%–89.9%** raw error-free calls across PacBio/Illumina/ONT, driving **~41%** miscounted genes at 30 PCR cycles and **50 to >300 false DE transcripts** under monomer `UMI-tools` (`Sun et al. 2024`).
  - **Homopolymer deletions:** Long-read UMI sequencing faces **6.3%–13.0%** raw error rates and **16×–46×** deletion spikes inside $>4$-bp C/G homopolymers (`Karst et al. 2021`).
- **Beat 3 — Closing the gap without 3× hardware bloat:**
  - Today's brute-force indel fix—homotrimer blocks (`AAA`/`CCC`/`GGG`/`TTT`, `Sun et al. 2024`)—pays a **3× length penalty** (30–36 bp for 10–12 logical bases).
  - Standard indel barcode theory (`Buschmann 2017` $\SL \ge 2t+1$) is exact on **full reads**, yet silently breaks under **fixed windows** (4.2%–44.0% affected barcodes in 96-/384-plex $t=1$ plates).
  - Our fixed-window theory eliminates silent collisions at **$O(1)$ base cost** — either **+1 read base** (`m+1` window, Theorem 10) or a **3-base homopolymer-safe constant guard** (Theorems 11 & 15) — directly applicable to compact 96-/384-well combinatorial rounds (`Rosenberg et al. 2018`).

---

## 3. Missing Supplementary Materials Guardrail (CRITICAL)

Two PDFs in `reference_papers/03_motivation_umi/` are **main articles only** — their Supplementary Materials PDFs are **NOT on disk**:

1. **`Macosko et al. (2015)` (`03_motivation_umi/macosko2015.pdf`):**
   - **Verified on disk (safe to cite):** 12-bp split-pool bead CB + 8-bp UMI (Fig. 1B–D, p. 1203), 44,808 mouse retinal cells (p. 1202), and qualitative statement on p. 1204 that PCR/sequencing errors inflate unique UMIs (pointing to Table S1 and Supplemental Experimental Procedures).
   - **NOT on disk (do NOT cite directly to Macosko 2015 without the supplement):** Bead-synthesis deletion percentages, exact Drop-seq barcode repair/collapsing thresholds, and Table S1 error breakdowns. For the **~25% Drop-seq deletion figure**, cite **`Tambe & Pachter (2019, p. 1, citing Macosko et al. 2015)`** — which IS verified verbatim on disk.
2. **`Rosenberg et al. (2018)` (`03_motivation_umi/rosenberg2018.pdf`):**
   - **Verified on disk (safe to cite):** 4-round split-pool ligation combinatorial barcoding ($96^3 \times 24 = 21{,}233{,}664$ possible; $48 \times 96 \times 96 \times 14 = 6{,}193{,}152$ used; 156,049 CNS nuclei; 0.1–0.2% species-mixing collisions in 1,758 cells; ~2.5% expected at 150k nuclei; Figs. 1–2, pp. 176–178).
   - **NOT on disk (do NOT cite):** Exact SPLiT-seq sub-barcode nucleotide lengths (e.g., 8-bp), linker sequences, and barcode Hamming/indel error-correction rules (all live in Ref. 19 Supplementary Materials `science.aam8999.DC1`, absent from disk).

---

## 4. Bibliography Cross-Check (`slcodes.tex` Existing vs. Newly Verified)

### A. Already Present in `project_files/slcodes.tex` (23 `\bibitem` keys, lines 2880–2951)

| Key in `slcodes.tex` | Paper | Verified DOI (from `CATALOG.md`) | Status / Notes |
|---|---|---|---|
| `levenshtein1966` | Levenshtein (1966) | *(no DOI assigned)* | Present |
| `varshamov1965` | Varshamov & Tenengolts (1965) | — | Present |
| `lovasz1979` | Lovász (1979) | `10.1109/TIT.1979.1055985` | Present (no DOI printed) |
| `schrijver1979` | Schrijver (1979) | `10.1109/TIT.1979.1056072` | Present (no DOI printed) |
| `shearer1983` | Shearer (1983) | — | Present |
| `jiang2004` | Jiang & Vardy (2004) | — | Present |
| `cai2021` | Cai et al. (2021) | `10.1109/TIT.2021.3049627` | Present (no DOI printed) |
| `nguyencaisiegel2024` | Nguyen, Cai & Siegel (2024) | `10.1109/TIT.2024.3417894` | Present (`arXiv:2311.04578` printed) |
| `buschmann2013` | Buschmann & Bystrykh (2013) | `10.1186/1471-2105-14-272` | Present (no DOI printed) |
| `buschmann2017` | Buschmann (2017) | `10.1093/bioinformatics/btw759` | Present (no DOI printed) |
| `hawkins2018` | Hawkins et al. (2018) | `10.1073/pnas.1802640115` | Present (no DOI printed) |
| `tenengolts1984` | Tenengolts (1984) | `10.1109/TIT.1984.1056962` | Present (no DOI printed) |
| `kulkarni2013` | Kulkarni & Kiyavash (2013) | `10.1109/TIT.2013.2257917` | Present (no DOI printed) |
| `fazeli2015` | Fazeli, Vardy & Yaakobi (2015) | `10.1109/TIT.2015.2413418` | Present (no DOI printed) |
| `clarke2004isit` | Clarke & Ferreira (2004, ISIT) | *(no standalone DOI printed)* | Present |
| `clarke2004` | Clarke & Ferreira (2004, AFRICON) | *(no standalone DOI printed)* | Present |
| `clarke2006` | Clarke & Ferreira (2006) | `10.23919/saiee.2006.9488003` | Present (DOI printed) |
| `sloane2002` | Sloane (2002) | `10.48550/arXiv.math/0207197` | Present (`arXiv:math/0207197` printed) |
| `butenko2002` | Butenko et al. (**ERRATUM!**) | `10.1007/978-0-387-98096-6_12` (2009 ch.) | **CONFLATED ENTRY (line 2936):** mixes the 2009 Springer book chapter title (*"Estimating the size of correcting codes using extremal graph problems"*, pp. 227–243, 2009) with the 2002 ACM SAC paper (*"Finding maximum independent sets in graphs arising from coding theory"*, pp. 542–546, 2002). See corrected patch in §5B below. |
| `kaminow2021` | Kaminow, Yunusov & Dobin (2021) | `10.1101/2021.05.05.442755` | Present (no DOI printed) |
| `smith2017` | Smith, Heger & Sudbery (2017) | `10.1101/gr.209601.116` | Present (no DOI printed) |
| `schoeny2017` | Schoeny et al. (2017) | `10.1109/TIT.2017.2661747` | Present (no DOI printed) |
| `song2022` | Song et al. (2022) | `10.1109/TIT.2022.3177169` | Present (no DOI printed) |

### B. Newly Verified Papers NOT YET in `project_files/slcodes.tex` (14 New `\bibitem`s)

- **Design Rules (`02_design_rules/`, 4 new):** `faircloth2012`, `kracht2015`, `tambe2019`, `press2022` *(note `buschmann2017` and `cai2021` are already in `slcodes.tex`)*.
- **Motivation & UMI (`03_motivation_umi/`, 5 new):** `macosko2015`, `zheng2017`, `rosenberg2018`, `karst2021`, `sun2024` *(note `smith2017` and `kaminow2021` are already in `slcodes.tex`)*.
- **Single-Deletion & Graph Bounds (`01_single_deletion/` + `04_graph_bounds/`, 5 new):** `cullina2012`, `cullina2014`, `bibak2019`, `nozaki2020`, `haemers1979` *(note `tenengolts1984`, `sloane2002`, `kulkarni2013`, `fazeli2015`, `nguyencaisiegel2024`, `schrijver1979`, `lovasz1979`, `levenshtein1966` are already in `slcodes.tex`, and `butenko2002` needs correction to `butenko2009`)*.

---

## 5. Ready-to-Paste LaTeX `\bibitem` Entries

Formatted verbatim to match `project_files/slcodes.tex` (initials with `~`, sentence-case title in `` ``...'' ``, abbreviated `\emph{...}` venue, `vol(issue):pages`, year, and `(\texttt{DOI:...})`). **Zero duplicates** against existing `slcodes.tex` keys.

### A. New Entries to Append inside `\begin{thebibliography}{99}`

```latex
% --- Design rules & barcode literature (02_design_rules) ---
\bibitem{faircloth2012} B.~C. Faircloth and T.~C. Glenn, ``Not all sequence
tags are created equal: designing and validating sequence identification tags
robust to indels,'' \emph{PLoS ONE}, 7(8):e42543, 2012
(\texttt{DOI:10.1371/journal.pone.0042543}).
\bibitem{kracht2015} D.~Kracht and S.~Schober, ``Insertion and deletion
correcting DNA barcodes based on watermarks,'' \emph{BMC Bioinformatics},
16:50, 2015 (\texttt{DOI:10.1186/s12859-015-0482-7}).
\bibitem{tambe2019} A.~Tambe and L.~Pachter, ``Barcode identification for
single cell genomics,'' \emph{BMC Bioinformatics}, 20:32, 2019
(\texttt{DOI:10.1186/s12859-019-2612-0}).
\bibitem{press2022} W.~H. Press, ``Fast trimer statistics facilitate accurate
decoding of large random DNA barcode sets even at large sequencing error
rates,'' \emph{PNAS Nexus}, 1(5):pgac252, 2022
(\texttt{DOI:10.1093/pnasnexus/pgac252}).

% --- Empirical motivation & UMI pipelines (03_motivation_umi) ---
\bibitem{macosko2015} E.~Z. Macosko \emph{et~al.}, ``Highly parallel
genome-wide expression profiling of individual cells using nanoliter
droplets,'' \emph{Cell}, 161(5):1202--1214, May 2015
(\texttt{DOI:10.1016/j.cell.2015.05.002}).
\bibitem{zheng2017} G.~X.~Y. Zheng \emph{et~al.}, ``Massively parallel digital
transcriptional profiling of single cells,'' \emph{Nat.\ Commun.}, 8:14049,
Jan.\ 2017 (\texttt{DOI:10.1038/ncomms14049}).
\bibitem{rosenberg2018} A.~B. Rosenberg \emph{et~al.}, ``Single-cell profiling
of the developing mouse brain and spinal cord with split-pool barcoding,''
\emph{Science}, 360(6385):176--182, Apr.\ 2018
(\texttt{DOI:10.1126/science.aam8999}).
\bibitem{karst2021} S.~M. Karst, R.~M. Ziels, R.~H. Kirkegaard,
E.~A. S\o{}rensen, D.~McDonald, Q.~Zhu, R.~Knight, and M.~Albertsen,
``High-accuracy long-read amplicon sequences using unique molecular identifiers
with Nanopore or PacBio sequencing,'' \emph{Nat.\ Methods}, 18(2):165--169,
Feb.\ 2021 (\texttt{DOI:10.1038/s41592-020-01041-y}).
\bibitem{sun2024} J.~Sun \emph{et~al.}, ``Correcting PCR amplification errors
in unique molecular identifiers to generate accurate numbers of sequencing
molecules,'' \emph{Nat.\ Methods}, 21(3):401--405, Mar.\ 2024
(\texttt{DOI:10.1038/s41592-024-02168-y}).

% --- Single-deletion & graph-bound literature (01_single_deletion & 04_graph_bounds) ---
\bibitem{cullina2012} D.~Cullina, A.~A. Kulkarni, and N.~Kiyavash, ``A coloring
approach to constructing deletion correcting codes from constant weight
subgraphs,'' in \emph{Proc.\ IEEE Int.\ Symp.\ Inf.\ Theory (ISIT)},
pp.~513--517, July 2012 (\texttt{DOI:10.1109/ISIT.2012.6284100}).
\bibitem{cullina2014} D.~Cullina and N.~Kiyavash, ``An improvement to
Levenshtein's upper bound on the cardinality of deletion correcting codes,''
\emph{IEEE Trans.\ Inf.\ Theory}, 60(7):3862--3870, July 2014
(\texttt{DOI:10.1109/TIT.2014.2317698}).
\bibitem{bibak2019} K.~Bibak and O.~Milenkovic, ``Explicit formulas for the
weight enumerators of some classes of deletion correcting codes,'' \emph{IEEE
Trans.\ Commun.}, 67(3):1809--1816, Mar.\ 2019
(\texttt{DOI:10.1109/TCOMM.2018.2886354}).
\bibitem{nozaki2020} T.~Nozaki, ``Weight enumerators for number-theoretic codes
and cardinalities of Tenengolts' non-binary codes,'' in \emph{Proc.\ IEEE Int.\
Symp.\ Inf.\ Theory (ISIT)}, pp.~729--733, June 2020
(\texttt{DOI:10.1109/ISIT44484.2020.9173950}); extended version in \emph{IEEE
Trans.\ Inf.\ Theory}, 68(11):7165--7173, Nov.\ 2022
(\texttt{DOI:10.1109/TIT.2022.3184776}).
\bibitem{haemers1979} W.~Haemers, ``On some problems of Lov\'asz concerning the
Shannon capacity of a graph,'' \emph{IEEE Trans.\ Inf.\ Theory},
25(2):231--232, Mar.\ 1979 (\texttt{DOI:10.1109/TIT.1979.1056027}).
```

### B. Optional Correction Patch for Existing `\bibitem{butenko2002}` (`slcodes.tex` lines 2936–2938)

`slcodes.tex` line 2936 currently cites `"Estimating the size of correcting codes using extremal graph problems," \emph{Optimization}, 2002`, which conflates the 2009 Springer book chapter with the 2002 ACM SAC conference paper. Replace with the verified 2009 Springer chapter (on disk as `01_single_deletion/butenko2009.pdf`)—and optionally keep the 2002 ACM SAC conference paper separately if both are desired:

```latex
\bibitem{butenko2009} S.~Butenko, P.~Pardalos, I.~Sergienko, V.~Shylo, and
P.~Stetsyuk, ``Estimating the size of correcting codes using extremal graph
problems,'' in C.~Pearce and E.~Hunt, eds., \emph{Optimization: Structure and
Applications}, Springer Optimization and Its Applications, vol.~32,
pp.~227--243, 2009 (\texttt{DOI:10.1007/978-0-387-98096-6\_12}).
```
*(Note: updating the key from `butenko2002` to `butenko2009` also requires updating any `\cite{butenko2002}` calls in `slcodes.tex` — or keeping key `butenko2002` with the corrected 2009 bibliographic fields if you prefer zero citation-key churn.)*
