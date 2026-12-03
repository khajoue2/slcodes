"""Top-level CLI launcher for safeMux: DNA barcode whitelist auditing & minimal-churn repair.

Usage:
    python3 src/safemux.py list-presets
    python3 src/safemux.py check-pair ACAC CGAA --t 1
    python3 src/safemux.py audit bd-cls1 -o results/my_bd_audit --bio-profile standard
    python3 src/safemux.py repair 10x-3p-v4 -o results/my_10x_v4 --bio-profile 10x --target-channel windowed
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
