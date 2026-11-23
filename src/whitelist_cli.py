"""Top-level CLI launcher for DNA assay whitelist auditing & minimal-churn repair.

Usage:
    python src/whitelist_cli.py list-presets
    python src/whitelist_cli.py audit 10x-3p-v2 -o results/audit_10x_v2 --bio-profile 10x
    python src/whitelist_cli.py repair bd-cls1 -o results/repair_bd_cls1 --bio-profile standard
    python src/whitelist_cli.py check-pair AACAC ACGAA --t 1
"""
from __future__ import annotations

import os
import sys

_SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

from whitelist_audit.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
