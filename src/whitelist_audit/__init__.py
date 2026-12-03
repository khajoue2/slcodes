"""safeMux (`whitelist_audit`): DNA barcode whitelist auditing and minimal-churn repair toolkit.

Pure Python 3.12 standard library only. Zero external dependencies, zero import side effects.
"""
from __future__ import annotations

from .bio_qc import BIO_PROFILES, BioPolicy, audit_bio_qc, check_barcode_bio, resolve_bio_policy
from .engine import CHANNELS, classify_pair, dp_distances, run_channel_audit, window_overlap_dp
from .pipeline import audit_and_repair_barcodes, export_artifacts, run_whitelist_pipeline
from .registry import PRESETS, PRESET_ALIASES, fetch_preset, list_presets, load_barcodes_from_file, load_source
from .repair import solve_minimal_removals, synthesize_replacements, verify_replacements_independent

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "BIO_PROFILES",
    "BioPolicy",
    "CHANNELS",
    "PRESETS",
    "PRESET_ALIASES",
    "audit_and_repair_barcodes",
    "audit_bio_qc",
    "check_barcode_bio",
    "classify_pair",
    "dp_distances",
    "export_artifacts",
    "fetch_preset",
    "list_presets",
    "load_barcodes_from_file",
    "load_source",
    "resolve_bio_policy",
    "run_channel_audit",
    "run_whitelist_pipeline",
    "solve_minimal_removals",
    "synthesize_replacements",
    "verify_replacements_independent",
    "window_overlap_dp",
]
