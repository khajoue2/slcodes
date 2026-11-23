# Hawkins et al. (PNAS 2018) Published Barcode Audit & Clarke–Ferreira (2004, 2006) Open-Access Resolution

**Report artifact:** `new_checks_2026-11-21/HAWKINS_AUDIT_REPORT.md`  
**Audit script:** [`audit_hawkins_published.py`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/audit_hawkins_published.py) (pure Python 3.12 stdlib, import-safe)  
**Machine-readable checkpoint:** [`result_hawkins_audit.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_hawkins_audit.json)  
**Downloaded lists & manifest:** [`hawkins_lists/manifest.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/hawkins_lists/manifest.json) (42 official files from `github.com/hawkjo/freebarcodes`, branch `master`, commit `2aa1e6f4c2b02d1e7dd99052ff10aea7c575d6d2`, fetched 2026-11-22)

---

## Executive Summary

Both previously open `TODO` gates in `project_files/CLAIMS.md` (`P6(a)` and `P2(b)`) are now **RESOLVED**:

1. **Hawkins et al. (PNAS 2018) Published `freebarcodes` Lists (`P6(a)`) — `VERIFIED`: `WINDOWED-SAFE (EXACT)`:**
   - Downloaded and audited **42 official published barcode lists** (**25 primary** `barcodes/*.txt` + **17 alternate** `barcodes/alt_lists/*.txt`, totaling **187,888 barcodes**; `0` duplicates, `0` invalid bases, `0` `GGC` motifs, `0` $\ge 3$ bp self-reverse-complements, global `max_homopolymer_run = 2`).
   - **38 of 42 lists audited 100% EXACTLY** across **1,781,477,196 unordered pairs** (`4,890,545` exact all-pairs DP checks across 35 lists up to `barcodes10-1.txt` [$|C|=1{,}903$] and `barcodes14-2.txt` [$|C|=1{,}156$], plus `1,776,586,651` exact pairs via integer-encoded $\mathcal{B}_1$-ball disjointness hashing across `barcodes11-1.txt` [$6{,}161$], `barcodes12-1.txt` [$17{,}214$], and `barcodes13-1.txt` [$56{,}736$]):
     - **Fixed-window collisions ($\mathcal{B}_t(u) \cap \mathcal{B}_t(v) \ne \emptyset$): `0` across ALL 38 exact lists.**
     - **Full-read collisions ($d_{\mathrm{SL}}(u, v) \le 2t$): `0` across ALL 38 exact lists.** (For the 3 hashed $t=1$ lists, 0 window collisions rigorously implies 0 full-read collisions by Theorem 4 / Necessity.)
   - **4 large $t = 2$ lists** (`barcodes15-2.txt` through `barcodes18-2.txt`, $|C| \in [3{,}183, 64{,}521]$) were audited over **1,387,285** lexicographic-neighbor and uniform-random pairs: **`0` window collisions and `0` full-read collisions found** (`NO-COLLISIONS-FOUND (SAMPLED)`).
   - **Why Hawkins's lists succeed while greedy $d_{\mathrm{SL}} \ge 2t+1$ fails:** Inspecting `hawkjo/freebarcodes` source confirms that `editmeasures.pyx` computes `free_divergence` via the exact $d_{\mathrm{SL}}$ zero-cost last-row/last-column recurrence, while `generate.py` (`FreeDivBarcodeGenerator`) explicitly avoids the triangle-inequality failure of $d_{\mathrm{SL}} \ge 2t+1$ by reserving radius-$t$ decode spheres ($\mathcal{B}_t(w)$, marked `2`) in memory and rejecting any candidate whose decode sphere intersects an existing `2`.
   - **Empirical validation of beating $d_L \ge 4t+1$ and sharpness of $d_{\mathrm{box},t}$:** Every nontrivial published list achieves $\min d_{\mathrm{SL}} = 2t+1$ and $\min d_L = 2t+1 < 4t+1$ (except `alt_lists/barcodes4-1.txt`, which has $\min d_L = 4 < 5$). For example, `barcodes14-2.txt` ($|C|=1{,}156$) has **293,240 pairs (43.9%)** with $d_L \le 8 < 4t+1 = 9$ and **41,509 pairs (6.2%)** sitting right on $d_{\mathrm{SL}} = 5$, yet **0 collisions**. Meanwhile, our $O(n^2)$ DP-box filter ($d_{\mathrm{box},t} \ge 2t+1$, Theorem 8) immediately certifies **99.89%** of pairs in `barcodes10-1.txt` and **99.20%** of pairs in `barcodes14-2.txt` without invoking the 3-way DP.

2. **Clarke & Ferreira (2004, 2006) Open-Access Full Text Retrieved (`P2(b)`) — `PRIOR-WORK` + `PROVED`/`VERIFIED` Exact Comparison (NO LONGER PAYWALLED!):**
   - Retrieved the official **open-access PDF** of W. A. Clarke & H. C. Ferreira, *"Leveinshtein [sic] distance-based coding for synchronous, fixed length decoding windows in the presence of insertions/deletions,"* *SAIEE Africa Research Journal*, vol. 97, no. 2, pp. 146–150, June 2006 (DOI: `10.23919/saiee.2006.9488003`; bronze OA on IEEE Xplore; footnote confirms reprint/expansion of AFRICON '04, Sept. 15–17, 2004; also IEEE ISIT 2004, DOI `10.1109/isit.2004.1365264`).
   - **Three crucial verbatim facts resolving every open question on `P2(b)`:**
     1. **Pure-indel channel only (no substitutions):** §2 (p. 146) states explicitly: *"This study assumes no additive errors are present."* Their classical $LD(x,y)$ is pure insertion/deletion distance (no substitutions), and their Proposition 9 gives only $d_H(Q) \ge s+1$ for an $s$-correcting $LD_d$ code.
     2. **General-$s$ pure-indel $4s+1$ bound already proved in Proposition 3 (p. 147, eq. (1)):** For $i$ insertions and $d$ deletions of Type I with net shift $p = |i-d|$, fixed-window framing introduces $p$ Type-II errors at the last $p$ positions (Props. 1, 2, 5), giving $LD(Q) \ge 2(p + i + d) + 1$ (worst case $p = i + d = s \implies 4s+1$; explicitly stated as $5$ at $s=1$). **Novelty calibration:** `slcodes.tex` must credit Clarke & Ferreira (2004, 2006) Proposition 3 for the general-$s$ pure-indel $2(|i-d|+i+d)+1 \le 4s+1$ sufficiency bound; our Theorem 6 extends this to **combined substitutions + indels** (full edit distance $d_L$, where substitutions cause zero Type-II boundary shifts), proves the exact metric sandwich $E_t(w)\cap\Sigma^n \subseteq \mathcal{B}_t(w) \subseteq E_{2t}(w)\cap\Sigma^n$, and establishes **universal tightness** at $\min(n, 4t)$.
     3. **Exact definition & relation of Levenshtein Decoding Distance ($LD_d$) to $\mathcal{B}_t$-disjointness:** On p. 148, Clarke & Ferreira define atomic *decoding insertions* ($I_d$: insert at pos $1..n$, delete pos $n$) and *decoding deletions* ($D_d$: delete at pos $1..n$, borrow arbitrary symbol at pos $n$), and define $LD_d(x, y)$ as the minimum number of $\{I_d, D_d\}$ operations transforming $x$ to $y$—proving $LD_d$ is a **true metric** (Lemmas 1–4, Prop. 6) and proposing $LD_d(Q) \ge 2s+1$ (Prop. 7). Because $LD_d$ truncates/pads **after every single edit** (forming the graph shortest-path metric closure of $\mathcal{B}_1^{\mathrm{indel}}$):
        - At **$s = 1$ (pure indels only)**: $LD_d(u, v) \ge 3 \iff \mathcal{B}_1^{\mathrm{indel}}(u) \cap \mathcal{B}_1^{\mathrm{indel}}(v) = \emptyset$ (**exact match**, verified with 0 mismatches for $q=2, n \in \{5,6,7\}$).
        - At **$s \ge 2$ (even for pure indels!)**: $\{z : LD_d(w, z) \le s\} = (\mathcal{B}_1^{\mathrm{indel}})^s(w) \supsetneq \mathcal{B}_s^{\mathrm{indel}}(w)$ **strictly over-approximates** the true single-window physical ball (witness at $q=2, n=5, s=2$: $LD_d(\mathsf{00010}, \mathsf{10011}) = 2$ yet $\mathsf{10011} \notin \mathcal{B}_2^{\mathrm{indel}}(\mathsf{00010})$), and $LD_d(u, v) \ge 2s+1$ is **strictly conservative** (at $q=2, n=7, s=2$, **18 binary pairs**—e.g., $\mathsf{0000010}$ vs. $\mathsf{1001111}$—have $LD_d = 4 < 5$ yet strictly disjoint physical balls $\mathcal{B}_2^{\mathrm{indel}}(u) \cap \mathcal{B}_2^{\mathrm{indel}}(v) = \emptyset$).

---

## 1. Independent Verifier Cross-Check (`dp_cross_check`)

Before auditing the full repository, `audit_hawkins_published.py` verified both the exact $O(n t^3)$ 3-way banded DP (`window_overlap_dp`) and the fast integer-encoded $t=1$ read-ball generator (`window_ball_t1_ints`) against explicit brute-force `window_ball` enumeration on 8 Hawkins lists (`barcodes3-1.txt`–`barcodes7-1.txt`, `barcodes5-2.txt`–`barcodes7-2.txt`, totaling **2,619 pairs**) plus 4 positive/boundary collision witnesses:

- **Brute-force vs. `window_overlap_dp` mismatches:** `0 / 2,619`
- **Brute-force vs. `window_ball_t1_ints` mismatches:** `0` across all 109 $t=1$ barcodes tested
- **Positive/boundary witness checks (all passed):**
  - `AACAC` vs. `ACGAA` ($t=1$): overlap `True`, reconstructed witness `AACGA` (`d_SL <= 1` to both), `B_1` hash `True`.
  - `ACAC` vs. `CGAA` ($t=1$): overlap `True`, reconstructed witness `ACGA`, `B_1` hash `True`.
  - `AAACAC` vs. `CGAGGG` ($t=2$, $\delta_{\mathrm{win}}=4$ boundary case): overlap `False` (correctly distinguished from additive $\delta_{\mathrm{win}} \le 2t$).
  - `CGATGTCGTC` vs. `CGTAGTTAGG` ($n=10, t=2$): overlap `True`, reconstructed witness `CGTATGTCAG` (`d_SL <= 2` to both).

---

## 2. Complete Audit Results: Primary Published Lists (`hawkjo/freebarcodes/barcodes/`)

Source: `https://raw.githubusercontent.com/hawkjo/freebarcodes/2aa1e6f4c2b02d1e7dd99052ff10aea7c575d6d2/barcodes/<file>`  
All numbers consumed directly from [`result_hawkins_audit.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_hawkins_audit.json).  
**Universal hygiene invariants across all 25 primary lists:** `duplicates = 0`, `invalid_alphabet_count = 0`, `max_homopolymer_run <= 2`, `GGC motifs = 0`, `3bp self-revcomp = 0`.

### 2.1 Single-Edit Lists ($t = 1$, $n = 3\text{--}13$) — ALL 11 Lists `WINDOWED-SAFE (EXACT)`

| File | $n$ | $|C|$ | GC Range | Audit Mode | Pairs Verified (Exact) | Window Coll. | Full-Read Coll. | $\min d_{\mathrm{SL}}$ | $\min d_L$ | Pairs $d_{\mathrm{SL}}=3$ | Pairs $d_L \le 4$ | Pairs $d_{\mathrm{box},1}\le 2$ | Verdict |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `barcodes3-1.txt` | 3 | 2 | 33.3–66.7% | `exact_all_pairs` | 1 | **0** | **0** | 3 | 3 | 1 | 1 | 1 | `WINDOWED-SAFE (EXACT)` |
| `barcodes4-1.txt` | 4 | 3 | 50.0–50.0% | `exact_all_pairs` | 3 | **0** | **0** | 3 | 3 | 3 | 3 | 2 | `WINDOWED-SAFE (EXACT)` |
| `barcodes5-1.txt` | 5 | 10 | 40.0–60.0% | `exact_all_pairs` | 45 | **0** | **0** | 3 | 3 | 40 | 36 | 10 | `WINDOWED-SAFE (EXACT)` |
| `barcodes6-1.txt` | 6 | 27 | 33.3–66.7% | `exact_all_pairs` | 351 | **0** | **0** | 3 | 3 | 242 | 228 | 25 | `WINDOWED-SAFE (EXACT)` |
| `barcodes7-1.txt` | 7 | 67 | 42.9–57.1% | `exact_all_pairs` | 2,211 | **0** | **0** | 3 | 3 | 936 | 930 | 64 | `WINDOWED-SAFE (EXACT)` |
| `barcodes8-1.txt` | 8 | 213 | 37.5–62.5% | `exact_all_pairs` | 22,578 | **0** | **0** | 3 | 3 | 4,781 | 5,221 | 227 | `WINDOWED-SAFE (EXACT)` |
| `barcodes9-1.txt` | 9 | 554 | 44.4–55.6% | `exact_all_pairs` | 153,181 | **0** | **0** | 3 | 3 | 15,398 | 18,854 | 529 | `WINDOWED-SAFE (EXACT)` |
| `barcodes10-1.txt` | 10 | 1,903 | 40.0–60.0% | `exact_all_pairs` | 1,809,753 | **0** | **0** | 3 | 3 | 72,682 | 101,114 | 2,073 | `WINDOWED-SAFE (EXACT)` |
| `barcodes11-1.txt` | 11 | 6,161 | 36.4–63.6% | `exact_ball_hash_t1` | 18,975,880 | **0** | **0** | 3* | 3* | 11,048* | 12,306* | 552* | `WINDOWED-SAFE (EXACT)` |
| `barcodes12-1.txt` | 12 | 17,214 | 41.7–58.3% | `exact_ball_hash_t1` | 148,152,291 | **0** | **0** | 3* | 3* | 9,429* | 10,699* | 420* | `WINDOWED-SAFE (EXACT)` |
| `barcodes13-1.txt` | 13 | 56,736 | 38.5–61.5% | `exact_ball_hash_t1` | 1,609,458,480 | **0** | **0** | 3* | 3* | 8,649* | 9,599* | 426* | `WINDOWED-SAFE (EXACT)` |

*\*For `barcodes11-1.txt`–`barcodes13-1.txt`, window and full-read collision counts (`0` / `0`) are **100% exact** across all $\binom{|C|}{2}$ pairs via exact integer-encoded $\mathcal{B}_1$-ball disjointness hashing (Theorem 4 proves `win_col == 0 => fr_col == 0`), while the auxiliary distance-bucket counts (`d_SL=3`, `d_L<=4`, `d_box<=2`) are measured over 100,000 neighbor+random diagnostic pairs.*

### 2.2 Two-Edit Lists ($t = 2$, $n = 5\text{--}18$) — 10 Exact (`n=5..14`) + 4 Sampled (`n=15..18`)

| File | $n$ | $|C|$ | GC Range | Audit Mode | Pairs Checked / Total | Window Coll. | Full-Read Coll. | $\min d_{\mathrm{SL}}$ | $\min d_L$ | Pairs $d_{\mathrm{SL}}=5$ | Pairs $d_{\mathrm{SL}}\le 6$ | Pairs $d_L \le 8$ | Pairs $d_{\mathrm{box},2}\le 4$ | Verdict |
|---|---:|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `barcodes5-2.txt` | 5 | 2 | 40.0–60.0% | `exact_all_pairs` | 1 / 1 | **0** | **0** | 5 | 5 | 1 | 1 | 1 | 1 | `WINDOWED-SAFE (EXACT)` |
| `barcodes6-2.txt` | 6 | 2 | 33.3–66.7% | `exact_all_pairs` | 1 / 1 | **0** | **0** | 5 | 5 | 1 | 1 | 1 | 1 | `WINDOWED-SAFE (EXACT)` |
| `barcodes7-2.txt` | 7 | 4 | 42.9–57.1% | `exact_all_pairs` | 6 / 6 | **0** | **0** | 5 | 5 | 6 | 6 | 6 | 5 | `WINDOWED-SAFE (EXACT)` |
| `barcodes8-2.txt` | 8 | 7 | 37.5–62.5% | `exact_all_pairs` | 21 / 21 | **0** | **0** | 5 | 5 | 18 | 20 | 21 | 11 | `WINDOWED-SAFE (EXACT)` |
| `barcodes9-2.txt` | 9 | 12 | 44.4–55.6% | `exact_all_pairs` | 66 / 66 | **0** | **0** | 5 | 5 | 57 | 63 | 63 | 27 | `WINDOWED-SAFE (EXACT)` |
| `barcodes10-2.txt` | 10 | 31 | 40.0–60.0% | `exact_all_pairs` | 465 / 465 | **0** | **0** | 5 | 5 | 292 | 424 | 449 | 103 | `WINDOWED-SAFE (EXACT)` |
| `barcodes11-2.txt` | 11 | 75 | 36.4–63.6% | `exact_all_pairs` | 2,775 / 2,775 | **0** | **0** | 5 | 5 | 1,117 | 2,248 | 2,489 | 278 | `WINDOWED-SAFE (EXACT)` |
| `barcodes12-2.txt` | 12 | 179 | 41.7–58.3% | `exact_all_pairs` | 15,931 / 15,931 | **0** | **0** | 5 | 5 | 3,872 | 10,135 | 12,188 | 700 | `WINDOWED-SAFE (EXACT)` |
| `barcodes13-2.txt` | 13 | 468 | 38.5–61.5% | `exact_all_pairs` | 109,278 / 109,278 | **0** | **0** | 5 | 5 | 13,609 | 46,998 | 65,987 | 2,105 | `WINDOWED-SAFE (EXACT)` |
| `barcodes14-2.txt` | 14 | 1,156 | 42.9–57.1% | `exact_all_pairs` | 667,590 / 667,590 | **0** | **0** | 5 | 5 | 41,509 | 178,824 | 293,240 | 5,352 | `WINDOWED-SAFE (EXACT)` |
| `barcodes15-2.txt` | 15 | 3,183 | 40.0–60.0% | `sampled_nbr+rand` | 289,150 / 5,064,153 | **0** | **0** | 5 | 5 | 30,524 | 103,400 | 147,436 | 4,645 | `NO-COLLISIONS-FOUND (SAMPLED)` |
| `barcodes16-2.txt` | 16 | 8,777 | 37.5–62.5% | `sampled_nbr+rand` | 345,350 / 38,513,476 | **0** | **0** | 5 | 5 | 45,331 | 138,191 | 184,676 | 7,383 | `NO-COLLISIONS-FOUND (SAMPLED)` |
| `barcodes17-2.txt` | 17 | 23,025 | 41.2–58.8% | `sampled_nbr+rand` | 330,195 / 265,063,800 | **0** | **0** | 5 | 5 | 55,786 | 148,796 | 185,059 | 9,569 | `NO-COLLISIONS-FOUND (SAMPLED)` |
| `barcodes18-2.txt` | 18 | 64,521 | 38.9–61.1% | `sampled_nbr+rand` | 422,590 / 2,081,447,460 | **0** | **0** | 5 | 5 | 88,491 | 219,444 | 261,516 | 16,025 | `NO-COLLISIONS-FOUND (SAMPLED)` |

### 2.3 Alternate Non-Intersecting Published Lists (`barcodes/alt_lists/`) — ALL 17 Lists `WINDOWED-SAFE (EXACT)`

All 17 downloaded `alt_lists/` files (`barcodes3-1.txt`–`barcodes10-1.txt`, $|C| \in [2, 1{,}896]$; `barcodes5-2.txt`–`barcodes13-2.txt`, $|C| \in [1, 466]$) were audited **100% exactly** (`exact_all_pairs`, totaling **2,106,288** pairs): **0 window collisions**, **0 full-read collisions**, `0` duplicates, `max_homopolymer_run <= 2`. Every nontrivial list again achieves $\min d_{\mathrm{SL}} = 2t+1$ and $\min d_L = 2t+1 < 4t+1$ (except `alt_lists/barcodes4-1.txt`, where $|C|=4$, $\min d_{\mathrm{SL}}=3$, $\min d_L=4 < 5$).

---

## 3. Direct Size Comparison Against Our `result_optima.json` Benchmarks

Hawkins's generator (`seqiters.py`) enforces **four** simultaneous biological filters—no triplet homopolymers ($h \le 2$), balanced GC, no Illumina `GGC` motif, and no $\ge 3$ bp self-reverse-complement—and packs greedily in lexicographic (Conway-closure) order. Comparing directly against our certified and best-found optima from [`result_optima.json`](file:///c:/Users/User/Downloads/slcodes_project_archive_2026-11-21/new_checks_2026-11-21/result_optima.json):

| $(n, t)$ | Hawkins Published (`barcodes*.txt`) | Our $A_{\mathrm{CF}}$ ($d_L \ge 4t+1$, $h \le 2$) | Hawkins / $A_{\mathrm{CF}}$ Gain | Our $\alpha_{\mathrm{ball}}$ ($h\le 2$, GC 40–60%) | Our $\alpha_{\mathrm{ball}}$ ($h \le 2$ only) | Our $\alpha_{\mathrm{ball}}$ (Unconstrained) |
|---|---:|---:|---:|---:|---:|---:|
| $(4, 1)$ | **3** (alt: **4**) [`SAFE`] | 1 (`CERTIFIED`) | **3.00x** (alt: 4.00x) | — | **5** (`CERTIFIED`) | **6** (`CERTIFIED`) |
| $(5, 1)$ | **10** [`SAFE`] | 4 (`CERTIFIED`) | **2.50x** | **12** (`CERTIFIED`) | $\ge$ **13** (LP UB 26) | $\ge$ **16** (LP UB 31) |
| $(6, 1)$ | **27** [`SAFE`] | $\ge$ 6 (`BEST-FOUND`) | **4.50x** | — | $\ge$ **33** (LP UB 84) | $\ge$ **39** (LP UB 109) |
| $(7, 1)$ | **67** [`SAFE`] | $\ge$ 13 (`BEST-FOUND`) | **5.15x** | — | $\ge$ **81** | $\ge$ **95** |
| $(5, 2)$ | **2** [`SAFE`] | 1 (unc., `CERTIFIED`) | **2.00x** | — | — | **4** (`CERTIFIED`) |

**Key takeaway:**
- Hawkins's published codes are **100% window-safe** and achieve **2.5x–5.15x** larger codebooks than Clarke–Ferreira ($d_L \ge 4t+1$) codes while operating at the tight $\min d_L = \min d_{\mathrm{SL}} = 2t+1$ frontier.
- At $n=5, t=1$, Hawkins's lexicographic greedy packing yields **10** barcodes—**83.3%** of our certified 12-word optimum on the ($h\le 2$, GC 40–60%) domain (even while also banning `GGC` and 3 bp hairpins), leaving measurable headroom for local search / ILP optimization when biological filters are fixed.

---

## 4. Resolution of Clarke & Ferreira (2004, 2006) (`P2(b)`): Verbatim Findings & Exact Relation to $\mathcal{B}_t$-Disjointness

### 4.1 Verified Bibliographic Records & Open-Access Source
1. **Conference versions (2004):**
   - W. A. Clarke and H. C. Ferreira, *"Coding for insertion/deletion error propagation effects associated with fixed length decoding windows,"* *Proc. IEEE Int. Symp. Information Theory (ISIT 2004)*, DOI: `10.1109/isit.2004.1365264`.
   - W. A. Clarke and H. C. Ferreira, *"Coding for synchronous, fixed length decoding windows in the presence of insertion/deletion errors,"* *Proc. 7th IEEE AFRICON Conference (AFRICON 2004)*, Gaborone, Botswana, Sept. 15–17, 2004, vol. 1, pp. 297–300, DOI: `10.1109/africon.2004.1406677`.
2. **Open-access journal version (2006 — FULL TEXT READ VERBATIM):**
   - W. A. Clarke and H. C. Ferreira, *"Leveinshtein [sic] distance-based coding for synchronous, fixed length decoding windows in the presence of insertions/deletions,"* *SAIEE Africa Research Journal*, vol. 97, no. 2, pp. 146–150, June 2006, DOI: `10.23919/saiee.2006.9488003` (open access via IEEE Xplore).

### 4.2 Verbatim Channel Model, Propositions, and Definitions in Clarke & Ferreira (2006)
- **No substitutions (pure indels only):** Page 146, §2: *"Let $s$ indicate the symbol insertion and/or deletion correcting ability of a codebook $Q$. In this paper, only block codes are considered with $n$ symbols per codeword $x$. **This study assumes no additive errors are present.**"*
- **Type I vs. Type II errors & general-$s$ bound (Propositions 1–3, 5, pp. 147–148):**
  - Channel indels are *Type I*; the $p = |i - d|$ borrowed/dropped symbols forced at the last $p$ positions by Rule 1 (fixed-length window of length $n$) are *Type II*.
  - **Proposition 3 (p. 147, eq. (1)):** A codebook $Q$ correcting $i$ insertions and $d$ deletions of Type I under a fixed-length window satisfies $LD(Q) \ge 2(p + i + d) + 1$ (since $p \le i + d = s$, worst case is $LD(Q) \ge 4s + 1$; explicitly stated on p. 147 as $LD \ge 5$ for $s = 1$).
- **Levenshtein Decoding Distance $LD_d$ (p. 148):**
  - *Decoding insertion ($I_d$):* random insertion at positions $1..n$ with subsequent deletion of position $n$.
  - *Decoding deletion ($D_d$):* random deletion at positions $1..n$ with subsequent insertion of an arbitrary symbol at position $n$.
  - *$LD_d(x, y)$:* minimum number of $I_d$ and/or $D_d$ operations transforming $x$ to $y$.
  - **Proposition 6 (p. 149):** $LD_d$ is a **true distance metric** (proved via Lemmas 1–4; example on p. 149: $x=\mathsf{000000}, y=\mathsf{001100}$ has $LD(x,y)=4$ and $LD_d(x,y)=2$, verified in `result_hawkins_audit.json`).
  - **Proposition 7 (p. 149):** Requires $LD_d(Q) \ge 2s + 1$ for $s$-indel correction under a fixed-length window.
  - **Proposition 9 (p. 149):** $LD_d(Q) \ge 2s+1 \implies d_{\min}(Q) \ge s + 1$ (confirming substitutions are *not* corrected at radius $s$).

### 4.3 Exact Mathematical Comparison: $LD_d$ vs. True Physical Window Balls $\mathcal{B}_t$

Let $\mathcal{B}_s^{\mathrm{indel}}(w) = \{\mathrm{win}_n(x \cdot z) : d_{\mathrm{indel}}(w, x) \le s,\; z \in \Sigma^{\mathbb{N}}\}$ be the true single-window pure-indel read ball (apply $\le s$ channel indels, then truncate/pad **once** at length $n$), and let $B_{LD_d}(w, s) = \{z \in \Sigma^n : LD_d(w, z) \le s\}$ be the radius-$s$ $LD_d$ ball (apply $\le s$ atomic $I_d/D_d$ operations, truncating/padding **after every single edit**).

1. **Always $\mathcal{B}_s^{\mathrm{indel}}(w) \subseteq B_{LD_d}(w, s)$ (3-line proof):** Given $d$ channel deletions and $i$ channel insertions ($i + d \le s$) producing $p = \mathrm{win}_n(x \cdot z)$, execute all $d$ decoding deletions $D_d$ *first* (borrowing the required tail symbols if $d > i$, or arbitrary dummy symbols if $d \le i$) and then execute all $i$ decoding insertions $I_d$ (dropping the excess rightmost symbols). This transforms $w$ to $p$ in $i + d \le s$ atomic $\{D_d, I_d\}$ steps.
2. **At $s = 1$ (pure indels):** $\mathcal{B}_1^{\mathrm{indel}}(w) = B_{LD_d}(w, 1)$ identically, so $LD_d(u, v) \ge 3 \iff \mathcal{B}_1^{\mathrm{indel}}(u) \cap \mathcal{B}_1^{\mathrm{indel}}(v) = \emptyset$ (**exact equivalence** for pure indels at $s=1$).
3. **At $s \ge 2$ (even for pure indels!):** $B_{LD_d}(w, s) = (\mathcal{B}_1^{\mathrm{indel}})^s(w) \supsetneq \mathcal{B}_s^{\mathrm{indel}}(w)$ is **strictly larger**, making $LD_d(u, v) \ge 2s+1$ **sufficient but strictly conservative (not necessary)** for true single-window $s$-indel decoding!

**Exhaustive verification (`result_hawkins_audit.json`, `clarke_ferreira_ldd_verification`):**

| $(q, n)$ | $B_{LD_d}(w,1) = \mathcal{B}_1^{\mathrm{indel}}(w)$ | $s=1$ Pair Mismatches | $s=2$ Extra Words in $B_{LD_d}\setminus\mathcal{B}_2^{\mathrm{indel}}$ | $s=2$ Extra Words in $\mathcal{B}_2^{\mathrm{indel}}\setminus B_{LD_d}$ | $s=2$ Ball Witness | $s=2$ Pairs: $LD_d \le 4$ yet $\mathcal{B}_2^{\mathrm{indel}}$-Disjoint | $s=2$ Pair Witness |
|---|---:|---:|---:|---:|---|---:|---|
| $(2, 5)$ | `True` | 0 | **16** | 0 | `00010` $\to$ `10011` ($LD_d=2$) | 0 | — |
| $(2, 6)$ | `True` | 0 | **108** | 0 | `000010` $\to$ `010011` ($LD_d=2$) | 0 | — |
| $(2, 7)$ | `True` | 0 | **476** | 0 | `0000010` $\to$ `0010011` ($LD_d=2$) | **18** | `0000010` vs. `1001111` ($LD_d=4$) |

**Why the gap occurs (hand-verifiable at $q=2, n=5, s=2$):**  
$\mathsf{00010} \xrightarrow{I_d:\,\text{ins }1\text{ at pos }1,\,\text{drop }0} \mathsf{10001} \xrightarrow{D_d:\,\text{del pos }4,\,\text{borrow }1} \mathsf{10011}$ takes 2 atomic steps ($LD_d = 2$), because step 1 discards the trailing `0` and step 2 borrows a fresh `1`—simulating an insertion + deletion + trailing substitution in 2 steps, which is impossible with 2 pure channel indels followed by a single length-$5$ window! The exact same metric-closure gap occurs if one adds substitutions to $\{I_d, D_d\}$: the resulting shortest-path metric $\mathrm{dist}_{\mathcal{B}_1}$ satisfies the triangle inequality, equals ball disjointness at $t=1$, and strictly over-approximates $\mathcal{B}_t$ for all $t \ge 2$.

---

## 5. Actionable Updates for `CLAIMS.md` and `slcodes.tex`

Both `TODO` rows in `project_files/CLAIMS.md` (lines 45–46) can now be closed:

| `CLAIMS.md` Item | Old Status | New Status | Required Text / Citation Update in `slcodes.tex` & `CLAIMS.md` |
|---|---|---|---|
| **Hawkins et al. (PNAS 2018) published `freebarcodes` lists (`P6(a)`)** | `TODO` | `VERIFIED` | Report that **all 38 exact-audited published lists** (primary $t=1, n=3\text{--}13$ up to 56,736 barcodes; primary $t=2, n=5\text{--}14$; plus all 17 `alt_lists/`, totaling $1.78 \times 10^9$ pairs) have **0 fixed-window and 0 full-read collisions** (`WINDOWED-SAFE (EXACT)`), and 4 larger $t=2$ lists ($n=15\text{--}18$) have 0 collisions across $1.39 \times 10^6$ sampled/neighbor pairs. Highlight that Hawkins's non-overlapping decode-sphere packing operates at $\min d_L = \min d_{\mathrm{SL}} = 2t+1$ (43.9% of pairs in `barcodes14-2.txt` violate $d_L \ge 9$), achieving 2.5x–5.15x over $A_{\mathrm{CF}}$ and 10/12 (83.3%) of our certified bio-filtered optimum at $n=5, t=1$. |
| **Clarke & Ferreira (2004, 2006) LDD & general-$t$ threshold (`P2(b)`)** | `TODO` | `PROVED` + `VERIFIED` (prior work resolved) | Cite ISIT 2004, AFRICON 2004, and open-access *SAIEE Africa Research Journal* 97(2):146–150 (2006, `DOI: 10.23919/saiee.2006.9488003`). Credit Prop. 3 explicitly for the general-$s$ pure-indel $LD(Q) \ge 2(|i-d|+i+d)+1 \le 4s+1$ bound (framing our Thm. 6 as the **full-edit extension with substitutions**, exact metric sandwich, and universal tightness at $\min(n,4t)$). State the exact LDD comparison: $LD_d$ omits substitutions, is exact for pure indels at $s=1$, and for $s \ge 2$ is the strictly conservative metric closure $(\mathcal{B}_1^{\mathrm{indel}})^s \supsetneq \mathcal{B}_s^{\mathrm{indel}}$ (18 strictly separated binary pairs at $n=7, s=2$, e.g. `0000010`/`1001111`). |
