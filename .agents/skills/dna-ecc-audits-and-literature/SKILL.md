---
name: dna-ecc-audits-and-literature
description: >-
  Use this skill when auditing published or deployed DNA barcode sets (e.g.,
  DNABarcodes, Hawkins/FREE lists, STARsolo/UMI-tools whitelists) for silent
  windowed decoding failures, or when conducting mandatory coding-theory
  novelty and decoder-model literature checks before drafting claims.
---

# DNA Barcode Audits & Coding-Theory Literature Gate

This skill enforces the **audit-before-draft** workflow: `model audit → novelty audit → theorems → draft`.

## 1. Empirical Barcode Set Audit

Use [audit_barcodes.py](./scripts/audit_barcodes.py) to test any real-world or published DNA barcode list (plain text, one barcode per line, or JSON with a `"code"` array) against **both** windowed and full-read decoders simultaneously:

```powershell
# Audit a barcode list for t=1 silent window collisions vs full-read collisions
python .agents/skills/dna-ecc-audits-and-literature/scripts/audit_barcodes.py --input path/to/barcodes.txt --t 1 --out audit_report.json

# Quick spot-check of specific barcodes from the CLI
python .agents/skills/dna-ecc-audits-and-literature/scripts/audit_barcodes.py --barcodes AACAC ACGAA --t 1

# Full 4-tier commercial/custom assay audit + minimal-churn repair (22 built-in presets: 10x, BD, SPLiT-seq, inDrop, Quartz-Seq2, Hawkins, etc.)
python src/whitelist_cli.py audit 10x-3p-v4 -o results/whitelist_audits/check_v4 --bio-profile 10x --workers 4
```

### Reporting Rules for Audits
- **Separate decoder failure from channel error.** Always distinguish pairs that fail under fixed-window extraction (`B_t(u) ∩ B_t(v) ≠ ∅`) from pairs that fail under full-read matching (prefix-compatible `E_t(u), E_t(v)`).
- **Never prejudge unaudited lists.** For example, do not claim Hawkins et al. (PNAS 2018) published FREE-divergence lists are broken until the actual published sequences have been run through `audit_barcodes.py` and the exact colliding witnesses are saved to JSON.
- **Report both counts and concrete witnesses:** total pairs, pairs passing `d_SL ≥ 2t+1`, silently undecodable windowed pairs, fraction of affected barcodes, and at least one hand-verifiable colliding read witness `(u, v, p)`.

## 2. Mandatory Literature & Novelty Gate

Never use words like **"first"**, **"new"**, or **"novel"** for a theorem, distance threshold, or exact code size until every relevant item in [literature_checklist.md](./references/literature_checklist.md) has been checked:

1. **Clarke & Ferreira (2004, 2006) — CLOSED:** Prop. 3 proves pure-indel `d_L ≥ 2(p+i+d)+1` (`4s+1`); our Theorem 6 credits this and extends to full edits + universal tightness `min(n, 4t)`. Prop. 6 (`LD_d`) is exact for pure indels at `s = 1`, strictly conservative for `s ≥ 2` (`Proposition 1`, `result_hawkins_audit.json`), and omits substitutions.
2. **Buschmann & Bystrykh (2013) & `DNABarcodes` (2017) — CLOSED:** Clause-by-clause comparison resolved as a **decoder mismatch** (full-read vs fixed-window extraction; `Theorem 3` & `Corollary 1` rehabilitate their full-read decoder without metric axioms, while `d_SL ≥ 3t+1` in `Theorem 7` gives a one-line drop-in fix for fixed-window users).
3. **Hawkins et al. (PNAS 2018) — CLOSED:** `DecodeSphere_m = B_m` and `FreeDiv = d_SL` identically (`Theorem 2`). All 42 official `hawkjo/freebarcodes` lists (`187,888` barcodes; 38 exact across `1.78 × 10^9` pairs) have **0 fixed-window and 0 full-read collisions** (`result_hawkins_audit.json`).
4. **Sloane's challenge graphs, classical tables, & D-VT (2024) — CLOSED:** Binary `t = 1, 2` values (`n ≤ 10`) match OEIS `A000016` / `A057591` (`Table 2`), and Nguyen–Cai–Siegel (2024) D-VT cosets are audited on `S_q(n, h)` (`Remark 3`, `result_levenshtein_extensions.json`).
5. **Burst-deletion & systematic edit literature (Schoeny et al. 2017, Song et al. 2022) — CLOSED:** Both study isolated strings; cited appropriately. Re-check if extending to `frame+edit` channels.

## Validation Checklist

- [ ] Were both `windowed` and `full-read` semantics checked on the audited barcode set?
- [ ] Is every claimed failure backed by an explicit `(u, v, colliding_window)` witness in a saved JSON report?
- [ ] Have all novelty gates (Clarke–Ferreira LDD, published tables, burst-deletion prior work) been explicitly checked or marked `TODO`?
