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
```

### Reporting Rules for Audits
- **Separate decoder failure from channel error.** Always distinguish pairs that fail under fixed-window extraction (`B_t(u) ∩ B_t(v) ≠ ∅`) from pairs that fail under full-read matching (prefix-compatible `E_t(u), E_t(v)`).
- **Never prejudge unaudited lists.** For example, do not claim Hawkins et al. (PNAS 2018) published FREE-divergence lists are broken until the actual published sequences have been run through `audit_barcodes.py` and the exact colliding witnesses are saved to JSON.
- **Report both counts and concrete witnesses:** total pairs, pairs passing `d_SL ≥ 2t+1`, silently undecodable windowed pairs, fraction of affected barcodes, and at least one hand-verifiable colliding read witness `(u, v, p)`.

## 2. Mandatory Literature & Novelty Gate

Never use words like **"first"**, **"new"**, or **"novel"** for a theorem, distance threshold, or exact code size until every relevant item in [literature_checklist.md](./references/literature_checklist.md) has been checked:

1. **Clarke & Ferreira (2004, 2006):** Confirm whether their "Levenshtein decoding distance" (LDD) for fixed-length windows equals or merely lower-bounds the exact ball-disjointness criterion. (`d_L ≥ 5` sufficiency at `t = 1` is already theirs—cite, do not claim as new.)
2. **Buschmann & Bystrykh (2013) & `DNABarcodes` (2017):** Clause-by-clause comparison already resolved as a **decoder mismatch** (full-read vs fixed-window extraction). Do not frame as a refutation of their full-read simulations.
3. **Hawkins et al. (PNAS 2018):** Observed non-metricity of `d_SL` and proposed FREE divergence. Audit their published lists before making claims about their codes.
4. **Sloane's challenge graphs & classical deletion tables:** Always verify whether certified binary/quaternary classical Levenshtein optima (`t = 1, 2`) already appear in published tables before labeling them new.
5. **Burst-deletion literature (Levenshtein, Schoeny et al.):** Required before claiming novelty on `frame+edit` channels (contiguous frame deletion + edits).

## Validation Checklist

- [ ] Were both `windowed` and `full-read` semantics checked on the audited barcode set?
- [ ] Is every claimed failure backed by an explicit `(u, v, colliding_window)` witness in a saved JSON report?
- [ ] Have all novelty gates (Clarke–Ferreira LDD, published tables, burst-deletion prior work) been explicitly checked or marked `TODO`?
