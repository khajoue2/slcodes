"""Command-line interface for DNA assay barcode whitelist auditing & minimal-churn repair."""
from __future__ import annotations

import argparse
import json
import os
import sys
from typing import List, Optional

from .bio_qc import BIO_PROFILES, check_barcode_bio, gc_fraction, max_homopolymer_run, resolve_bio_policy
from .engine import CHANNELS, classify_pair, window_overlap_dp
from .pipeline import run_summary_pipeline, run_whitelist_pipeline
from .registry import PRESET_ALIASES, fetch_preset, list_presets


def _add_common_source_and_bio_args(p: argparse.ArgumentParser) -> None:
    p.add_argument(
        "source",
        help="Built-in preset name (e.g. 10x-3p-v2, 10x-3p-v3, 10x-3p-v4, bd-cls1), URL, or local file path (.txt/.txt.gz/.tsv/.csv/.json).",
    )
    p.add_argument("--out-dir", "-o", required=True, help="Output directory for JSON/TSV reports (and patched whitelist).")
    p.add_argument("--t", type=int, default=1, help="Edit error-correction radius (default: 1).")
    p.add_argument(
        "--target-channel",
        choices=CHANNELS,
        default="windowed",
        help="Target channel defining conflict edges for repair (default: windowed). All 4 tiers are still audited.",
    )
    p.add_argument(
        "--hamming-only-fast",
        action="store_true",
        help="Fast substitution-only scan when --target-channel hamming (skips B_1 indel expansion).",
    )
    p.add_argument(
        "--bio-profile",
        choices=sorted(BIO_PROFILES.keys()),
        default="standard",
        help="Biological QC profile preset (default: standard; '10x' for 16bp Chromium assays; 'strict' for h<=2/no-GGC; 'none' for channel-only).",
    )
    p.add_argument("--max-run", type=int, default=None, help="Override max homopolymer run length (0 = disable).")
    p.add_argument("--gc-min", type=float, default=None, help="Override minimum GC fraction (0.0..1.0).")
    p.add_argument("--gc-max", type=float, default=None, help="Override maximum GC fraction (0.0..1.0).")
    p.add_argument("--forbid-motifs", type=str, default=None, help="Comma-separated forbidden DNA motifs (e.g. GGC,AAAA).")
    p.add_argument("--self-revcomp-len", type=int, default=None, help="Flag >=k bp separated self-revcomp stems (0 = disable).")
    p.add_argument("--left-flank", type=str, default=None, help="Known 5' flanking sequence immediately before barcode.")
    p.add_argument("--right-flank", type=str, default=None, help="Known 3' flanking sequence immediately after barcode (e.g. linker/poly-T).")
    p.add_argument("--max-flank-overlap", type=int, default=None, help="Flag barcodes sharing >=k bp with flanking boundary.")
    p.add_argument("--workers", "-j", type=int, default=max(1, min(4, os.cpu_count() or 1)), help="Parallel worker processes for large t=1 scans.")
    _add_backend_arg(p, default="cpu")
    p.add_argument("--sample", type=int, default=None, help="Optional reproducible random sample size for quick exploratory runs.")
    p.add_argument("--column", type=int, default=None, help="0-based column index for TSV/CSV/multi-column files.")
    p.add_argument("--has-header", action="store_true", default=None, help="Force treating first line as header.")
    p.add_argument("--cache-dir", type=str, default=None, help="Directory for caching downloaded public whitelists.")
    p.add_argument("--refresh", action="store_true", help="Re-download preset/URL even if cached locally.")
    p.add_argument("--seed", type=int, default=202611, help="Random seed for sampling and replacement synthesis.")
    p.add_argument("--max-pairs-tsv", type=int, default=250_000, help="Max rows written to collision_pairs.tsv.")


def _add_backend_arg(p: argparse.ArgumentParser, default: str) -> None:
    p.add_argument(
        "--backend",
        choices=("auto", "cpu", "numpy", "gpu"),
        default=default,
        help=(
            f"Engine for the t=1 window scan and pair distances (default: {default}). 'cpu' is the pure-stdlib "
            "engine; 'numpy' and 'gpu' (CuPy) need those packages and give the same pair set and tier counts; "
            "'auto' picks gpu, then numpy, then cpu. An unavailable backend falls back to cpu with a message."
        ),
    )


def _print_tier_lines(ch: dict) -> None:
    tiers = ch["tier_summary"]
    for tier_name in ("hamming", "isolated", "full-read", "windowed"):
        td = tiers[tier_name]
        status = "SAFE" if td["safe"] else "COLLISIONS"
        print(
            f"  {tier_name:10s}: {td['colliding_pairs']:>10,} pairs | "
            f"{td['affected_barcodes']:>9,} affected ({td['affected_pct']:>6.2f}%)  [{status}]"
        )
    sw = tiers["silent_window_only"]
    print(
        f"  silent-win: {sw['colliding_pairs']:>10,} pairs | "
        f"{sw['affected_barcodes']:>9,} affected ({sw['affected_pct']:>6.2f}%)  "
        f"[pass d_SL>={2*ch['t']+1}, FAIL fixed-window]"
    )


def _print_report_summary(report: dict, written: Optional[dict] = None) -> None:
    src = report["source"]
    bio = report["bio_qc_summary"]
    ch = report["channel_audit_summary"]

    print("=" * 76)
    label = src.get("preset") or src.get("local_path") or "in_memory"
    print(f"SAFEMUX WHITELIST AUDIT REPORT: {label}")
    if src.get("assay"):
        print(f"  Assay:      {src['assay']} — {src.get('chemistry', '')}")
    print(
        f"  Loaded:     {bio['total_barcodes']:,} barcodes (modal length n={bio['modal_length']}, "
        f"unique valid={bio['unique_valid_modal_count']:,}, duplicates={bio['duplicate_count']})"
    )
    print(f"  Scan mode:  {ch['scan_mode']} (t={ch['t']}, {ch['total_elapsed_sec']}s)")
    print("-" * 76)
    print("BIOLOGICAL & CHEMISTRY QC:")
    tel = bio["telemetry"]
    print(
        f"  Policy:     {bio['policy']['name']} (max_run={bio['policy']['max_run']}, "
        f"GC=[{bio['policy']['gc_min']}, {bio['policy']['gc_max']}])"
    )
    print(f"  Flagged:    {bio['bio_flagged_count']:,} ({bio['bio_flagged_pct']}%) | categories={bio['flag_category_counts']}")
    print(
        f"  Telemetry:  GC={tel['gc_min']}..{tel['gc_max']} (mean {tel['gc_mean']}) | "
        f"GGC={tel['ggc_motif_count']:,} ({tel['ggc_motif_pct']}%) | "
        f"run_hist={tel['homopolymer_run_histogram']}"
    )
    print("-" * 76)
    print("MULTI-TIER CHANNEL COLLISIONS:")
    _print_tier_lines(ch)
    if ch["sample_witnesses"]:
        w0 = ch["sample_witnesses"][0]
        print(
            f"  Example:    {w0['u']} vs {w0['v']} (d_H={w0['d_H']}, d_L={w0['d_L']}, d_SL={w0['d_SL']}) "
            f"-> window {w0['colliding_window']} "
            f"[{w0.get('edit_u_to_window', '')} | {w0.get('edit_v_to_window', '')}]"
        )

    rep = report.get("repair_summary")
    if rep:
        print("-" * 76)
        print(f"MINIMAL-CHURN REPAIR & REPLACEMENT SUGGESTIONS (target={rep['target_channel']}):")
        print(
            f"  Kept:       {rep['kept_count']:,} | Removed: {rep['removed_total']:,} ({rep['churn_pct']}% churn) "
            f"[bio_only={rep['removed_bio_only']:,}, bio+coll={rep['removed_bio_and_collision']:,}, "
            f"coll_only={rep['removed_collision_only']:,}]"
        )
        print(
            f"  Suggested:  {rep['replacements_synthesized']:,} / {rep['replacements_requested']:,} "
            f"(verified_safe={rep['replacements_verified_safe']}, backend={rep['replacement_backend']}, "
            f"{rep['replacement_elapsed_sec']}s)"
        )
        print(f"  Patched:    {rep['patched_whitelist_count']:,} total barcodes in patched whitelist")
        if rep["sample_replacements"]:
            print("  Sample drop-in swaps:")
            for sr in rep["sample_replacements"][:5]:
                print(
                    f"    - {sr['removed_barcode']} ({','.join(sr['reasons'])}) "
                    f"=> {sr['suggested_replacement']} (GC={sr['gc']}, max_run={sr['max_run']}, safe={sr['verified_safe']})"
                )

    if written:
        print("-" * 76)
        print("OUTPUT FILES:")
        for k, p in written.items():
            print(f"  {k:26s}: {p}")
    print("=" * 76)


def main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="safemux",
        description="safeMux: Uncover and repair silent fixed-window barcode collisions and biological QC issues in sequencing whitelists (10x v2/v3/v4, BD Rhapsody, SPLiT-seq, inDrop, custom).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # list-presets
    p_list = sub.add_parser("list-presets", help="List built-in public assay whitelist presets.")
    p_list.add_argument("--json", action="store_true", help="Output preset catalog as JSON.")

    # fetch
    p_fetch = sub.add_parser("fetch", help="Download and cache a public assay whitelist preset locally.")
    p_fetch.add_argument("preset", help="Preset key or alias (e.g. 10x-v2, 10x-v3, 10x-v4, bd-cls1).")
    p_fetch.add_argument("--cache-dir", type=str, default=None)
    p_fetch.add_argument("--refresh", action="store_true")

    # audit
    p_audit = sub.add_parser("audit", help="Audit a whitelist for biological QC and 4-tier channel collisions (no repair).")
    _add_common_source_and_bio_args(p_audit)

    # repair
    p_rep = sub.add_parser("repair", help="Audit a whitelist, compute minimal-churn removals, and synthesize verified drop-in replacements.")
    _add_common_source_and_bio_args(p_rep)
    p_rep.add_argument(
        "--no-repair-bio",
        action="store_true",
        help="Only remove/replace channel-colliding barcodes (keep bio-flagged barcodes if collision-free).",
    )
    p_rep.add_argument(
        "--max-suggestions",
        type=int,
        default=None,
        help="Optional cap on number of replacement barcodes to synthesize (default: replace all removed slots).",
    )
    p_rep.add_argument("--gzip-output", action="store_true", help="Write patched_whitelist.txt.gz instead of plain text.")

    # summary
    p_sum = sub.add_parser(
        "summary",
        help="Counts-only exact t=1 four-tier audit on an array backend (numpy/gpu) for very large whitelists; no pair TSV, no repair.",
    )
    p_sum.add_argument("source", help="Preset name, URL, or local file path.")
    p_sum.add_argument("--out-dir", "-o", required=True, help="Output directory for summary_report.json.")
    p_sum.add_argument("--bio-profile", choices=sorted(BIO_PROFILES.keys()), default="none")
    _add_backend_arg(p_sum, default="auto")
    p_sum.add_argument("--sample", type=int, default=None, help="Optional reproducible random sample size.")
    p_sum.add_argument("--column", type=int, default=None)
    p_sum.add_argument("--has-header", action="store_true", default=None)
    p_sum.add_argument("--cache-dir", type=str, default=None)
    p_sum.add_argument("--refresh", action="store_true")
    p_sum.add_argument("--seed", type=int, default=202611)

    # check-pair
    p_pair = sub.add_parser("check-pair", help="Forensic distance, window-collision, and bio-QC check on 2+ specific barcodes.")
    p_pair.add_argument("barcodes", nargs="+", help="Two or more DNA barcodes of equal length.")
    p_pair.add_argument("--t", type=int, default=1, help="Edit radius (default: 1).")
    p_pair.add_argument("--bio-profile", choices=sorted(BIO_PROFILES.keys()), default="standard")
    p_pair.add_argument("--json", action="store_true", help="Output JSON.")

    args = parser.parse_args(argv)

    if args.command == "list-presets":
        presets = list_presets()
        if args.json:
            print(json.dumps({"presets": presets, "aliases": PRESET_ALIASES}, indent=2))
        else:
            print(f"{'KEY':<20s} {'LEN':>4s} {'COUNT':>10s}  ASSAY / CHEMISTRY")
            print("-" * 80)
            for p in presets:
                cnt = f"{p['expected_count']:,}" if p["expected_count"] else "?"
                print(f"{p['key']:<20s} {p['expected_length']:>4d} {cnt:>10s}  {p['assay']} — {p['chemistry']}")
            print("\nAliases:", ", ".join(f"{k}->{v}" for k, v in sorted(PRESET_ALIASES.items())))
        return 0

    if args.command == "fetch":
        preset, path, meta = fetch_preset(args.preset, cache_dir=args.cache_dir, refresh=args.refresh)
        print(json.dumps(meta, indent=2))
        return 0

    if args.command == "check-pair":
        seqs = [s.strip().upper() for s in args.barcodes]
        if len(seqs) < 2:
            parser.error("Provide at least 2 barcodes.")
        if len({len(s) for s in seqs}) != 1:
            parser.error("All barcodes must have equal length.")
        policy = resolve_bio_policy(args.bio_profile)
        bio_rows = [
            {
                "barcode": s,
                "gc": round(gc_fraction(s), 4),
                "max_run": max_homopolymer_run(s),
                "bio_flags": check_barcode_bio(s, policy),
            }
            for s in seqs
        ]
        pair_rows = []
        for i in range(len(seqs)):
            for j in range(i + 1, len(seqs)):
                hit, wit = window_overlap_dp(seqs[i], seqs[j], args.t)
                pair_rows.append(classify_pair(seqs[i], seqs[j], args.t, wit if hit else None))
        payload = {"t": args.t, "barcodes": bio_rows, "pairs": pair_rows}
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            for b in bio_rows:
                print(f"  {b['barcode']}  GC={b['gc']}  max_run={b['max_run']}  bio_flags={b['bio_flags'] or 'OK'}")
            print("-" * 72)
            for pr in pair_rows:
                status = "SILENT-WINDOW-ONLY" if pr["silent_window_only"] else ("COLLISION" if pr["fails_windowed"] else "SAFE")
                print(
                    f"  {pr['u']} vs {pr['v']}  d_H={pr['d_H']} d_L={pr['d_L']} d_SL={pr['d_SL']} d_box={pr['d_box']}  "
                    f"[{status}] tiers={pr['tiers']}"
                )
                if pr["colliding_window"]:
                    print(
                        f"    witness window: {pr['colliding_window']}  "
                        f"({pr.get('edit_u_to_window', '')} | {pr.get('edit_v_to_window', '')})"
                    )
        return 0

    if args.command == "summary":
        try:
            res = run_summary_pipeline(
                source=args.source,
                out_dir=args.out_dir,
                bio_profile=args.bio_profile,
                backend=args.backend,
                sample_size=args.sample,
                column=args.column,
                has_header=args.has_header,
                cache_dir=args.cache_dir,
                refresh=args.refresh,
                seed=args.seed,
            )
        except RuntimeError as exc:
            print(f"error: {exc}", file=sys.stderr)
            return 2
        ch = res["report"]["channel_audit_summary"]
        print("=" * 76)
        print(
            f"WHITELIST SUMMARY: {ch['barcode_count']:,} barcodes (n={ch['n']}) | {ch['scan_mode']} | "
            f"{ch['total_elapsed_sec']}s {ch['backend_timings_sec']}"
        )
        _print_tier_lines(ch)
        for k, p in res.get("written_files", {}).items():
            print(f"  {k:26s}: {p}")
        print("=" * 76)
        return 0

    if args.command in ("audit", "repair"):
        motifs = [m.strip() for m in args.forbid_motifs.split(",")] if args.forbid_motifs else None
        res = run_whitelist_pipeline(
            source=args.source,
            out_dir=args.out_dir,
            t=args.t,
            target_channel=args.target_channel,
            bio_profile=args.bio_profile,
            max_run=args.max_run,
            gc_min=args.gc_min,
            gc_max=args.gc_max,
            forbid_motifs=motifs,
            self_revcomp_len=args.self_revcomp_len,
            left_flank=args.left_flank,
            right_flank=args.right_flank,
            max_flank_overlap=args.max_flank_overlap,
            workers=args.workers,
            hamming_only_fast=args.hamming_only_fast,
            do_repair=(args.command == "repair"),
            repair_bio=not getattr(args, "no_repair_bio", False),
            max_suggestions=getattr(args, "max_suggestions", None),
            sample_size=args.sample,
            column=args.column,
            has_header=args.has_header,
            cache_dir=args.cache_dir,
            refresh=args.refresh,
            seed=args.seed,
            gzip_output=getattr(args, "gzip_output", False),
            max_pairs_tsv=args.max_pairs_tsv,
            backend=args.backend,
        )
        _print_report_summary(res["report"], res.get("written_files"))
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
