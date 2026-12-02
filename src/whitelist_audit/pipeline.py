"""End-to-end audit & minimal-churn repair pipeline + commercial JSON/TSV/whitelist exporters."""
from __future__ import annotations

import csv
import gzip
import json
import os
import sys
import time
from typing import Dict, List, Optional, Sequence, Set, Tuple

from .bio_qc import BioPolicy, audit_bio_qc, gc_fraction, max_homopolymer_run, resolve_bio_policy
from .engine import CHANNELS, run_channel_audit
from .registry import load_source
from .repair import solve_minimal_removals, synthesize_replacements

_TIER_RANK = {"hamming": 0, "isolated": 1, "full-read": 2, "windowed": 3}


def _extract_clean_modal_barcodes(
    bio_result: Dict[str, object],
) -> Tuple[List[str], List[int], Dict[int, int]]:
    """Return (clean_barcodes, orig_idx_by_clean, clean_idx_by_orig) for unique valid modal-length seqs."""
    normalized: List[str] = bio_result["normalized"]  # type: ignore[assignment]
    modal_len: int = int(bio_result["modal_length"])
    dup_set: Set[int] = set(bio_result["duplicate_indices"])  # type: ignore[arg-type]
    inv_set: Set[int] = set(bio_result["invalid_indices"])  # type: ignore[arg-type]
    wlen_set: Set[int] = set(bio_result["wrong_length_indices"])  # type: ignore[arg-type]

    clean_barcodes: List[str] = []
    orig_by_clean: List[int] = []
    clean_by_orig: Dict[int, int] = {}

    for orig_idx, seq in enumerate(normalized):
        if orig_idx in dup_set or orig_idx in inv_set or orig_idx in wlen_set:
            continue
        if len(seq) != modal_len:
            continue
        cidx = len(clean_barcodes)
        clean_barcodes.append(seq)
        orig_by_clean.append(orig_idx)
        clean_by_orig[orig_idx] = cidx

    return clean_barcodes, orig_by_clean, clean_by_orig


def audit_and_repair_barcodes(
    raw_barcodes: Sequence[str],
    source_meta: Optional[Dict[str, object]] = None,
    t: int = 1,
    target_channel: str = "windowed",
    policy: Optional[BioPolicy] = None,
    workers: int = 1,
    hamming_only_fast: bool = False,
    do_repair: bool = True,
    repair_bio: bool = True,
    max_suggestions: Optional[int] = None,
    seed: int = 202611,
    max_witnesses_in_json: int = 50,
    backend: str = "cpu",
) -> Dict[str, object]:
    """Full library entry point: audit bio QC + 4-tier channel collisions + optional minimal-churn repair."""
    if target_channel not in CHANNELS:
        raise ValueError(f"Unsupported target_channel={target_channel!r}; expected one of {CHANNELS}")
    if policy is None:
        policy = resolve_bio_policy("standard")

    backend_note: Optional[str] = None
    if backend != "cpu":
        from . import accel  # lazy: numpy/cupy are only needed for non-default backends

        requested_backend = backend
        backend, backend_note = accel.resolve_backend(backend)
        if backend_note:
            print(f"[whitelist_audit] {backend_note}", file=sys.stderr)
    else:
        requested_backend = "cpu"

    t_start = time.perf_counter()

    # 1. Biological & structural QC across ALL raw entries
    bio_res = audit_bio_qc(raw_barcodes, policy)
    clean_barcodes, orig_by_clean, clean_by_orig = _extract_clean_modal_barcodes(bio_res)
    bio_flags_by_orig: Dict[int, List[str]] = bio_res["bio_flags_by_idx"]  # type: ignore[assignment]
    modal_len = int(bio_res["modal_length"])

    # 2. Exact multi-tier channel collision audit on unique valid modal-length barcodes
    chan_res = run_channel_audit(
        clean_barcodes,
        t=t,
        target_channel=target_channel,
        workers=workers,
        hamming_only_fast=hamming_only_fast,
        max_witnesses_in_json=max_witnesses_in_json,
        backend=backend,
    )

    pair_records: List[Dict[str, object]] = chan_res["pair_records"]  # type: ignore[assignment]
    target_edges: List[Tuple[int, int]] = chan_res["target_edges"]  # type: ignore[assignment]

    # Build per-clean-barcode collision telemetry
    per_clean_deg: Dict[int, int] = {}
    per_clean_worst_tier: Dict[int, str] = {}
    per_clean_min_d: Dict[int, Tuple[int, int, int]] = {}
    per_clean_example: Dict[int, Tuple[str, str]] = {}

    for rec in pair_records:
        ci = int(rec["i"])
        cj = int(rec["j"])
        dh = int(rec["d_H"])
        dl = int(rec["d_L"])
        dsl = int(rec["d_SL"])
        tiers: List[str] = rec["tiers"]  # type: ignore[assignment]
        worst = min(tiers, key=lambda x: _TIER_RANK[x]) if tiers else "windowed"
        wit = str(rec["colliding_window"] or "")

        for a, b_str in ((ci, str(rec["v"])), (cj, str(rec["u"]))):
            per_clean_deg[a] = per_clean_deg.get(a, 0) + 1
            prev_t = per_clean_worst_tier.get(a)
            if prev_t is None or _TIER_RANK[worst] < _TIER_RANK[prev_t]:
                per_clean_worst_tier[a] = worst
            prev_d = per_clean_min_d.get(a)
            if prev_d is None:
                per_clean_min_d[a] = (dh, dl, dsl)
            else:
                per_clean_min_d[a] = (min(prev_d[0], dh), min(prev_d[1], dl), min(prev_d[2], dsl))
            if a not in per_clean_example:
                per_clean_example[a] = (b_str, wit)

    # 3. Optional minimal-churn conflict removal + verified replacement synthesis
    repair_summary: Optional[Dict[str, object]] = None
    removed_orig_set: Set[int] = set()
    removed_reason_by_orig: Dict[int, List[str]] = {}
    replacement_by_orig: Dict[int, Dict[str, object]] = {}
    patched_barcodes: Optional[List[str]] = None

    if do_repair:
        # Structural failures (duplicates, invalid bases, wrong length) are always removed
        dup_set = set(bio_res["duplicate_indices"])  # type: ignore[arg-type]
        inv_set = set(bio_res["invalid_indices"])  # type: ignore[arg-type]
        wlen_set = set(bio_res["wrong_length_indices"])  # type: ignore[arg-type]
        for oidx in sorted(dup_set | inv_set | wlen_set):
            removed_orig_set.add(oidx)
            reasons = []
            if oidx in dup_set:
                reasons.append("duplicate")
            if oidx in inv_set:
                reasons.append("invalid_alphabet")
            if oidx in wlen_set:
                reasons.append("length_mismatch")
            removed_reason_by_orig[oidx] = reasons

        bio_flagged_clean: Set[int] = {
            clean_by_orig[oidx]
            for oidx in bio_flags_by_orig
            if oidx in clean_by_orig
        }

        vc_res = solve_minimal_removals(
            barcodes=clean_barcodes,
            conflict_edges=target_edges,
            bio_flagged_indices=bio_flagged_clean,
            policy=policy,
            repair_bio=repair_bio,
        )

        clean_removed_reason: Dict[int, List[str]] = vc_res["removed_reason"]  # type: ignore[assignment]
        for cidx in vc_res["removed_indices"]:  # type: ignore[union-attr]
            oidx = orig_by_clean[int(cidx)]
            removed_orig_set.add(oidx)
            removed_reason_by_orig[oidx] = list(clean_removed_reason.get(int(cidx), ["channel_collision"]))

        kept_clean_barcodes = [clean_barcodes[int(i)] for i in vc_res["kept_indices"]]  # type: ignore[union-attr]
        total_removed = len(removed_orig_set)
        num_to_synthesize = total_removed if max_suggestions is None else min(total_removed, max(0, max_suggestions))

        avoid_set = set(clean_barcodes)
        synth_res = synthesize_replacements(
            kept_barcodes=kept_clean_barcodes,
            n=modal_len,
            num_needed=num_to_synthesize,
            t=t,
            target_channel=target_channel,
            policy=policy,
            avoid_barcodes=avoid_set,
            seed=seed,
        )

        # Map synthesized replacements 1-to-1 onto removed slots in original order
        removed_orig_sorted = sorted(removed_orig_set)
        rep_details: List[Dict[str, object]] = synth_res["replacement_details"]  # type: ignore[assignment]
        for slot_i, rep_info in enumerate(rep_details):
            oidx = removed_orig_sorted[slot_i]
            replacement_by_orig[oidx] = rep_info

        # Construct order-preserving patched whitelist
        normalized: List[str] = bio_res["normalized"]  # type: ignore[assignment]
        patched_barcodes = []
        for oidx, seq in enumerate(normalized):
            if oidx not in removed_orig_set:
                patched_barcodes.append(seq)
            elif oidx in replacement_by_orig:
                patched_barcodes.append(str(replacement_by_orig[oidx]["barcode"]))

        repair_summary = {
            "target_channel": target_channel,
            "repair_bio": repair_bio,
            "input_total": len(raw_barcodes),
            "kept_count": len(kept_clean_barcodes),
            "removed_total": total_removed,
            "removed_structural": len(dup_set | inv_set | wlen_set),
            "removed_bio_only": vc_res["removed_for_bio_only"],
            "removed_bio_and_collision": vc_res["removed_for_bio_and_collision"],
            "removed_collision_only": vc_res["removed_for_collision_only"],
            "churn_pct": round(100.0 * total_removed / len(raw_barcodes), 4) if raw_barcodes else 0.0,
            "component_size_histogram": vc_res["component_size_histogram"],
            "exact_vc_components": vc_res["exact_vc_components"],
            "greedy_vc_components": vc_res["greedy_vc_components"],
            "vc_elapsed_sec": vc_res["elapsed_sec"],
            "replacements_requested": num_to_synthesize,
            "replacements_synthesized": synth_res["synthesized"],
            "replacements_shortfall": synth_res["shortfall"],
            "unreplaced_removed_slots": total_removed - int(synth_res["synthesized"]),
            "patched_whitelist_count": len(patched_barcodes),
            "replacement_backend": synth_res["backend"],
            "replacements_verified_safe": synth_res["verified_safe"],
            "replacement_verification_detail": synth_res["verification_detail"],
            "replacement_elapsed_sec": synth_res["elapsed_sec"],
            "sample_replacements": [
                {
                    "orig_index": oidx,
                    "removed_barcode": normalized[oidx],
                    "reasons": removed_reason_by_orig.get(oidx, []),
                    "suggested_replacement": replacement_by_orig[oidx]["barcode"],
                    "gc": replacement_by_orig[oidx]["gc"],
                    "max_run": replacement_by_orig[oidx]["max_run"],
                    "verified_safe": replacement_by_orig[oidx]["verified_safe"],
                }
                for oidx in removed_orig_sorted[: min(30, len(replacement_by_orig))]
                if oidx in replacement_by_orig
            ],
        }

    # Build problematic_barcodes rows (every barcode with any bio flag OR any channel collision)
    normalized_all: List[str] = bio_res["normalized"]  # type: ignore[assignment]
    problematic_rows: List[Dict[str, object]] = []
    for oidx, seq in enumerate(normalized_all):
        bflags = bio_flags_by_orig.get(oidx, [])
        cidx = clean_by_orig.get(oidx)
        deg = per_clean_deg.get(cidx, 0) if cidx is not None else 0
        if not bflags and deg == 0:
            continue
        action = "REMOVE_AND_REPLACE" if oidx in replacement_by_orig else ("REMOVE" if oidx in removed_orig_set else "KEEP")
        if not do_repair:
            action = "AUDIT_ONLY"
        min_d = per_clean_min_d.get(cidx) if cidx is not None else None
        ex_partner, ex_wit = per_clean_example.get(cidx, ("", "")) if cidx is not None else ("", "")
        problematic_rows.append({
            "orig_index": oidx,
            "barcode": seq,
            "action": action,
            "removal_reasons": ";".join(removed_reason_by_orig.get(oidx, [])),
            "bio_flags": ";".join(bflags),
            "conflict_degree": deg,
            "worst_channel_tier": per_clean_worst_tier.get(cidx, "") if cidx is not None else "",
            "min_d_H": min_d[0] if min_d else "",
            "min_d_L": min_d[1] if min_d else "",
            "min_d_SL": min_d[2] if min_d else "",
            "example_partner": ex_partner,
            "example_witness": ex_wit,
            "suggested_replacement": replacement_by_orig[oidx]["barcode"] if oidx in replacement_by_orig else "",
        })

    # Compact JSON-safe summary report
    report = {
        "schema_version": "1.0.0",
        "source": source_meta or {"source_type": "in_memory", "loaded_count": len(raw_barcodes)},
        "parameters": {
            "t": t,
            "target_channel": target_channel,
            "hamming_only_fast": hamming_only_fast,
            "bio_policy": policy.to_dict(),
            "do_repair": do_repair,
            "repair_bio": repair_bio,
            "max_suggestions": max_suggestions,
            "workers": workers,
            "seed": seed,
            "backend_requested": requested_backend,
            "backend": backend,
        },
        "bio_qc_summary": {
            k: v
            for k, v in bio_res.items()
            if k not in ("normalized", "bio_flags_by_idx", "duplicate_indices", "invalid_indices", "wrong_length_indices")
        },
        "channel_audit_summary": {
            k: v
            for k, v in chan_res.items()
            if k not in ("target_edges", "pair_records")
        },
        "problematic_barcode_count": len(problematic_rows),
        "problematic_barcode_pct": round(100.0 * len(problematic_rows) / len(raw_barcodes), 4) if raw_barcodes else 0.0,
        "repair_summary": repair_summary,
        "total_pipeline_elapsed_sec": round(time.perf_counter() - t_start, 3),
    }

    return {
        "report": report,
        "problematic_rows": problematic_rows,
        "pair_records": pair_records,
        "replacement_by_orig": replacement_by_orig,
        "removed_reason_by_orig": removed_reason_by_orig,
        "normalized": normalized_all,
        "patched_barcodes": patched_barcodes,
    }


def run_whitelist_pipeline(
    source: str,
    out_dir: Optional[str] = None,
    t: int = 1,
    target_channel: str = "windowed",
    bio_profile: str = "standard",
    max_run: Optional[int] = None,
    gc_min: Optional[float] = None,
    gc_max: Optional[float] = None,
    forbid_motifs: Optional[Sequence[str]] = None,
    self_revcomp_len: Optional[int] = None,
    left_flank: Optional[str] = None,
    right_flank: Optional[str] = None,
    max_flank_overlap: Optional[int] = None,
    workers: int = 1,
    hamming_only_fast: bool = False,
    do_repair: bool = True,
    repair_bio: bool = True,
    max_suggestions: Optional[int] = None,
    sample_size: Optional[int] = None,
    column: Optional[int] = None,
    has_header: Optional[bool] = None,
    cache_dir: Optional[str] = None,
    refresh: bool = False,
    seed: int = 202611,
    gzip_output: bool = False,
    max_pairs_tsv: int = 250_000,
    backend: str = "cpu",
) -> Dict[str, object]:
    """Load a whitelist from a preset/URL/file, run full audit (+ optional repair), and write outputs."""
    policy = resolve_bio_policy(
        profile=bio_profile,
        max_run=max_run,
        gc_min=gc_min,
        gc_max=gc_max,
        forbid_motifs=forbid_motifs,
        self_revcomp_len=self_revcomp_len,
        left_flank=left_flank,
        right_flank=right_flank,
        max_flank_overlap=max_flank_overlap,
    )
    barcodes, source_meta = load_source(
        source=source,
        cache_dir=cache_dir,
        refresh=refresh,
        column=column,
        has_header=has_header,
        sample_size=sample_size,
        seed=seed,
    )
    result = audit_and_repair_barcodes(
        raw_barcodes=barcodes,
        source_meta=source_meta,
        t=t,
        target_channel=target_channel,
        policy=policy,
        workers=workers,
        hamming_only_fast=hamming_only_fast,
        do_repair=do_repair,
        repair_bio=repair_bio,
        max_suggestions=max_suggestions,
        seed=seed,
        backend=backend,
    )
    if out_dir:
        written = export_artifacts(
            result=result,
            out_dir=out_dir,
            gzip_output=gzip_output,
            max_pairs_tsv=max_pairs_tsv,
        )
        result["written_files"] = written
    return result


def run_summary_pipeline(
    source: str,
    out_dir: Optional[str] = None,
    bio_profile: str = "none",
    backend: str = "auto",
    sample_size: Optional[int] = None,
    column: Optional[int] = None,
    has_header: Optional[bool] = None,
    cache_dir: Optional[str] = None,
    refresh: bool = False,
    seed: int = 202611,
) -> Dict[str, object]:
    """Counts-only exact t=1 four-tier audit for whitelists too large for per-pair records.

    Needs an array backend (numpy or gpu); writes `summary_report.json` (no pair TSV, no repair).
    """
    from . import accel  # lazy: numpy/cupy are only needed here

    effective, note = accel.resolve_backend(backend)
    if note:
        print(f"[whitelist_audit] {note}", file=sys.stderr)
    if effective == "cpu":
        raise RuntimeError(
            "The counts-only summary needs NumPy (or CuPy); neither is importable in this interpreter. "
            "Use the 'audit' command with --sample for the pure-stdlib path."
        )
    t_start = time.perf_counter()
    barcodes, source_meta = load_source(
        source=source,
        cache_dir=cache_dir,
        refresh=refresh,
        column=column,
        has_header=has_header,
        sample_size=sample_size,
        seed=seed,
    )
    policy = resolve_bio_policy(bio_profile)
    bio_res = audit_bio_qc(barcodes, policy)
    clean_barcodes, _orig_by_clean, _clean_by_orig = _extract_clean_modal_barcodes(bio_res)
    chan = accel.run_channel_summary(clean_barcodes, backend=effective)
    report = {
        "schema_version": "1.0.0-summary",
        "source": source_meta,
        "parameters": {"t": 1, "backend_requested": backend, "backend": effective, "seed": seed},
        "bio_qc_summary": {
            k: v
            for k, v in bio_res.items()
            if k not in ("normalized", "bio_flags_by_idx", "duplicate_indices", "invalid_indices", "wrong_length_indices")
        },
        "channel_audit_summary": chan,
        "total_pipeline_elapsed_sec": round(time.perf_counter() - t_start, 3),
    }
    result: Dict[str, object] = {"report": report}
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
        path = os.path.join(out_dir, "summary_report.json")
        with open(path, "w", encoding="utf-8") as f:
            json.dump(report, f, indent=2)
            f.write("\n")
        result["written_files"] = {"summary_report_json": os.path.abspath(path)}
    return result


def export_artifacts(
    result: Dict[str, object],
    out_dir: str,
    gzip_output: bool = False,
    max_pairs_tsv: int = 250_000,
) -> Dict[str, str]:
    """Write audit_report.json, problematic_barcodes.tsv, collision_pairs.tsv,
    and (if repaired) replacement_mapping.tsv + patched_whitelist.txt[.gz].
    """
    os.makedirs(out_dir, exist_ok=True)
    written: Dict[str, str] = {}

    # 1. audit_report.json
    report_path = os.path.join(out_dir, "audit_report.json")
    with open(report_path, "w", encoding="utf-8") as f:
        json.dump(result["report"], f, indent=2)
        f.write("\n")
    written["audit_report_json"] = os.path.abspath(report_path)

    # 2. problematic_barcodes.tsv
    prob_path = os.path.join(out_dir, "problematic_barcodes.tsv")
    prob_rows: List[Dict[str, object]] = result["problematic_rows"]  # type: ignore[assignment]
    prob_cols = [
        "orig_index",
        "barcode",
        "action",
        "removal_reasons",
        "bio_flags",
        "conflict_degree",
        "worst_channel_tier",
        "min_d_H",
        "min_d_L",
        "min_d_SL",
        "example_partner",
        "example_witness",
        "suggested_replacement",
    ]
    with open(prob_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=prob_cols, delimiter="\t")
        w.writeheader()
        for row in prob_rows:
            w.writerow(row)
    written["problematic_barcodes_tsv"] = os.path.abspath(prob_path)

    # 3. collision_pairs.tsv
    pairs_path = os.path.join(out_dir, "collision_pairs.tsv")
    pair_records: List[Dict[str, object]] = result["pair_records"]  # type: ignore[assignment]
    pair_cols = [
        "u",
        "v",
        "d_H",
        "d_L",
        "d_SL",
        "d_box",
        "tiers",
        "silent_window_only",
        "colliding_window",
        "edit_u_to_window",
        "edit_v_to_window",
    ]
    with open(pairs_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=pair_cols, delimiter="\t")
        w.writeheader()
        for rec in pair_records[:max_pairs_tsv]:
            w.writerow({
                "u": rec["u"],
                "v": rec["v"],
                "d_H": rec["d_H"],
                "d_L": rec["d_L"],
                "d_SL": rec["d_SL"],
                "d_box": rec["d_box"],
                "tiers": ";".join(rec["tiers"]),  # type: ignore[arg-type]
                "silent_window_only": rec["silent_window_only"],
                "colliding_window": rec["colliding_window"] or "",
                "edit_u_to_window": rec.get("edit_u_to_window", ""),
                "edit_v_to_window": rec.get("edit_v_to_window", ""),
            })
    written["collision_pairs_tsv"] = os.path.abspath(pairs_path)

    # 4 & 5. replacement_mapping.tsv + patched_whitelist.txt[.gz]
    patched: Optional[List[str]] = result.get("patched_barcodes")  # type: ignore[assignment]
    if patched is not None:
        rep_map_path = os.path.join(out_dir, "replacement_mapping.tsv")
        rep_by_orig: Dict[int, Dict[str, object]] = result["replacement_by_orig"]  # type: ignore[assignment]
        reasons_by_orig: Dict[int, List[str]] = result["removed_reason_by_orig"]  # type: ignore[assignment]
        normalized: List[str] = result["normalized"]  # type: ignore[assignment]

        with open(rep_map_path, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow([
                "orig_index",
                "removed_barcode",
                "removal_reasons",
                "suggested_replacement",
                "replacement_gc",
                "replacement_max_run",
                "replacement_bio_penalty",
                "verified_safe",
            ])
            for oidx in sorted(reasons_by_orig.keys()):
                rep = rep_by_orig.get(oidx)
                w.writerow([
                    oidx,
                    normalized[oidx],
                    ";".join(reasons_by_orig[oidx]),
                    rep["barcode"] if rep else "",
                    rep["gc"] if rep else "",
                    rep["max_run"] if rep else "",
                    rep["bio_penalty"] if rep else "",
                    rep["verified_safe"] if rep else "",
                ])
        written["replacement_mapping_tsv"] = os.path.abspath(rep_map_path)

        wl_name = "patched_whitelist.txt.gz" if gzip_output else "patched_whitelist.txt"
        wl_path = os.path.join(out_dir, wl_name)
        opener = gzip.open if gzip_output else open
        with opener(wl_path, "wt", encoding="utf-8", newline="\n") as f:
            for seq in patched:
                f.write(seq + "\n")
        written["patched_whitelist"] = os.path.abspath(wl_path)

    return written
