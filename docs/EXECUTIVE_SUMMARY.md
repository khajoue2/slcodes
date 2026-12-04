# `safeMux`: Uncovering and Repairing Silent Fixed-Window Barcode Collisions in Sequencing Whitelists

*Plain-Language Executive Summary*

> **Interactive web version:** [**Open the live interactive report →**](https://khajoue2.github.io/slcodes/)  
> **Full technical paper:** [**Read the 46-page manuscript (PDF) →**](../project_files/slcodes.pdf)

*By Farzaneh Khajouei · Data Sciences Platform, Broad Institute of MIT and Harvard*

---

## The Problem in Plain English

In single-cell and high-throughput DNA sequencing, **DNA barcodes** act like tiny molecular name tags that sort millions of sequencing reads back to individual cells or samples.

Most real-world analysis tools (such as **STARsolo** and **UMI-tools**) decode barcodes by **slicing off a fixed-length window** from the start of each read—for example, taking the first 8, 9, or 16 letters—and matching that snippet against a whitelist.

**Here is the hidden trap:**
Imagine sorting mail by reading only the first 4 digits of a ZIP code. If a single extra letter is accidentally inserted near the front of a DNA barcode during sequencing, the final letter gets pushed out of the fixed window—and **two completely different barcodes can suddenly look identical**:

```mermaid
flowchart LR
    A1["Barcode A: ACAC"] -->|"Insert G after AC"| A2["ACGAC (5 bases)"]
    A2 -->|"4-base window cut (drops C)"| W["Observed Window: ACGA"]
    B1["Barcode B: CGAA"] -->|"Insert A at start"| B2["ACGAA (5 bases)"]
    B2 -->|"4-base window cut (drops A)"| W
```

Both `ACAC` and `CGAA` pass **every traditional 1-error check** (Hamming distance 3, Levenshtein edit distance 3, and sequence–Levenshtein distance 3). Yet a single routine insertion turns both into the exact same 4-base window `ACGA`, making unambiguous cell assignment impossible.

---

## Headline Findings at a Glance

| Metric | Finding |
|---|---|
| **Real Commercial Assays** | **49% – 100%** of barcodes in BD Rhapsody, SPLiT-seq, inDrop, and sampled 10x Genomics 3' v2–v4 whitelists participate in at least one 1-edit fixed-window collision |
| **Hidden "Silent" Risk** | **4% – 60%** of barcodes pass standard full-read sequence–Levenshtein checks yet *still* collide under fixed-window extraction |
| **Safe Design Proven at Scale** | **0 collisions** across **Quartz-Seq2** (1,536 barcodes) and all **42 published Hawkins `freebarcodes` lists** (187,888 barcodes; **1.78 billion** exact pairs checked) |
| **Capacity Without Compromise** | Exact fixed-window design packs **4× to 5×+ more safe barcodes** than conservative edit-distance rules—with zero loss of safety |
| **Mathematical Certainty** | **330 theorems & lemmas** machine-checked in Lean 4 (`0 sorry`), backed by **223 automated consistency checks** |

---

## How Popular Sequencing Platforms Compare (`t = 1` error)

Notice how **BD Rhapsody** and **SPLiT-seq** look **0.00% clean** under traditional substitution-only checks (Hamming), yet suffer **49.5%** and **88.5%** fixed-window collision rates once real insertions and deletions are accounted for:

| Platform / Whitelist | Barcodes Tested | Substitution Check (Hamming) | Silent Window-Only Collisions | Real Fixed-Window Collisions | Minimal-Churn Repair |
|---|---:|---:|---:|---:|---|
| **Hawkins `freebarcodes`** | 187,888 (42 lists) | `0.00%` | `0.00%` | **0.00%** (Safe) | No changes needed |
| **Quartz-Seq2** | 1,536 (15 bp) | `0.00%` | `0.00%` | **0.00%** (Safe) | 1,536 kept, 0 swaps |
| **BD Rhapsody (CLS1)** | 97 (9 bp) | `0.00%` | `4.12%` | **49.48%** | 71 kept + 26 verified swaps |
| **10x GEM-X 3' v4** | 50,000 sample (16 bp) | `29.91%` | `9.29%` | **63.57%** | 35,767 kept + 25/25 verified swaps |
| **10x Chromium 3' v3** | 50,000 sample (16 bp) | `28.30%` | `10.38%` | **69.66%** | 34,226 kept + 25/25 verified swaps |
| **SPLiT-seq (Round 1)** | 96 (8 bp) | `0.00%` | `10.42%` | **88.54%** | 55 kept + 41 verified swaps |
| **10x Chromium 3' v2** | 50,000 sample (16 bp) | `61.08%` | `17.69%` | **92.78%** | 26,220 kept + 25/25 verified swaps |
| **inDrop (Barcode 2)** | 384 (8 bp) | `46.09%` | `60.16%` | **100.00%** | 132 kept + 84 verified swaps |

---

## Real Verified Silent-Collision Examples

Every pair below passes standard Hamming, Levenshtein, and full-read checks, yet collides into the exact same fixed window after a single insertion:

| Assay | Barcode A | Barcode B | Identical Window Produced |
|---|---|---|---|
| **Classic 4-bp** *(Buschmann & Bystrykh Table 2)* | `ACAC` | `CGAA` | `ACGA` |
| **BD Rhapsody CLS1** *(9 bp)* | `AGCCCAATC` | `GAGCCAATA` | `GAGCCCAAT` |
| **SPLiT-seq Round 1** *(8 bp)* | `CAGATCTG` | `CAAGACTA` | `CAAGATCT` |
| **10x GEM-X 3' v4** *(16 bp)* | `ACAACTTAGGAGTACG` | `ACAACTTAGGGTCACT` | `ACAACTTAGGAGTCAC` |

---

## You Don't Have to Give Up Capacity to Stay Safe

A common workaround for fixed-window safety is forcing barcodes to be much farther apart (requiring Levenshtein distance `d_L ≥ 5` for 1 error). That prevents collisions, but wastes most of your barcode space. Exact window-safe design recovers **4× to 5×+ more barcodes** with zero loss of safety:

| DNA Benchmark (`t = 1` error) | Conservative Rule (`d_L ≥ 5`) | **Exact Window-Safe (This Work)** | Unsafe Full-Read Rule (`d_SL ≥ 3`) |
|---|---:|---:|---:|
| **5-bp DNA (All sequences)** | 4 barcodes | **16 barcodes** *(exact 4.0× gain)* | 17 *(exact; silently collides)* |
| **5-bp DNA (No ≥3 identical bases)** | 4 barcodes | **13 barcodes** *(exact 3.25× gain)* | 15 *(silently collides)* |
| **5-bp DNA (Bio-filtered, GC 40–60%)** | 4 barcodes | **12 barcodes** *(exact 3.0× gain)* | 13 *(silently collides)* |
| **6-bp DNA (All sequences)** | 8 barcodes | **44–62 barcodes** *(≥5.5× gain)* | — |
| **6-bp DNA (No ≥3 identical bases)** | 8 barcodes | **37–54 barcodes** *(≥4.625× gain)* | — |
| **10-bp Binary (`t = 1` error)** | 8 barcodes | **26 barcodes** *(exact 3.25× gain)* | 27 *(exact; silently collides)* |

And mathematically, we prove that this capacity advantage over conservative rules **grows without bound** as barcodes get longer.

---

## Three Practical Steps for Labs & Tool Builders

1. **Audit existing whitelists before sequencing** using our free, zero-dependency `safeMux` Python CLI:
   ```bash
   python3 src/safemux.py audit bd-cls1 -o results/my_audit
   ```
2. **Repair instead of rebuilding from scratch:** `safemux.py repair` removes the minimum number of colliding barcodes and generates independently verified safe drop-in replacements—preserving most of your existing oligos.
3. **Design window-safe from day one:** Use exact window-ball checks (or Hawkins `freebarcodes` lists), or raise the sequence–Levenshtein threshold from `2t + 1` to our proven safe drop-in threshold `3t + 1`.

---

## Three Layers of Independent Verification

- **Complete Mathematical Proofs:** 24 theorems, 6 lemmas, 4 propositions, 2 corollaries, and 32 self-contained proofs ([`project_files/slcodes.pdf`](../project_files/slcodes.pdf)).
- **Machine-Checked in Lean 4:** 8 standalone Lean 4.36.0 files (7,517 lines, **330 theorems & lemmas**) verified by computer with zero unproved gaps (`0 sorry`) and zero Mathlib dependency ([`lean_proofs/`](../lean_proofs/)).
- **Automated Open Reproducibility:** 223 automated JSON-to-table parity checks across all saved checkpoints using pure Python 3.12 standard library ([`project_files/CLAIMS.md`](../project_files/CLAIMS.md)).
