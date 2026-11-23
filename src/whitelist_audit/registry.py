"""Public assay whitelist preset registry, cached downloader, and universal file loader.

Supports:
- Built-in presets for 10x Genomics (3' v1, v2, v3, v4 GEM-X, 5' v3 GEM-X, ATAC, Multiome),
  BD Rhapsody, SPLiT-seq, inDrop, Quartz-Seq2, PIP-seq v2, and local Hawkins FREE lists.
- Arbitrary local files (.txt, .txt.gz, .tsv, .tsv.gz, .csv, .csv.gz, .json) and custom URLs.
- Automatic SHA-256 provenance tracking and local disk caching under data/whitelist_cache/.
"""
from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import gzip
import hashlib
import json
import os
import random
import urllib.request
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

_TEICHLAB_BASE = "https://raw.githubusercontent.com/Teichlab/scg_lib_structs/master/data"


@dataclass(frozen=True)
class WhitelistPreset:
    key: str
    assay: str
    chemistry: str
    expected_length: int
    expected_count: Optional[int]
    url: str
    fallback_urls: Tuple[str, ...] = ()
    file_format: str = "txt"  # txt | tsv | csv
    column: int = 0
    has_header: bool = False
    is_gzip: bool = False
    flank_notes: str = ""
    local_relpath: Optional[str] = None


PRESETS: Dict[str, WhitelistPreset] = {
    # 10x Genomics Chromium Single Cell assays
    "10x-3p-v1": WhitelistPreset(
        key="10x-3p-v1",
        assay="10x Genomics Chromium Single Cell 3'",
        chemistry="v1 (737K-april-2014_rc)",
        expected_length=14,
        expected_count=737_280,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/737K-april-2014_rc.txt.gz",
        is_gzip=True,
        flank_notes="14bp CB followed by 10bp UMI (arbitrary context) on index/R1 read.",
    ),
    "10x-3p-v2": WhitelistPreset(
        key="10x-3p-v2",
        assay="10x Genomics Chromium Single Cell 3' / 5'",
        chemistry="3' v2 / 5' v1-v2 (737K-august-2016)",
        expected_length=16,
        expected_count=737_280,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/737K-august-2016.txt.gz",
        fallback_urls=(
            "https://raw.githubusercontent.com/Lab-of-Adaptive-Immunity/cr_whitelists/main/737K-august-2016.txt",
        ),
        is_gzip=True,
        flank_notes="R1: [16bp CB][10bp UMI][poly-dT] — uncontrolled UMI bases sit immediately at the right window boundary.",
    ),
    "10x-3p-v3": WhitelistPreset(
        key="10x-3p-v3",
        assay="10x Genomics Chromium Single Cell 3'",
        chemistry="3' v3 / v3.1 (3M-february-2018)",
        expected_length=16,
        expected_count=6_794_880,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/3M-february-2018.txt.gz",
        fallback_urls=(
            "https://raw.githubusercontent.com/Lab-of-Adaptive-Immunity/cr_whitelists/main/3M-february-2018.txt.gz",
        ),
        is_gzip=True,
        flank_notes="R1: [16bp CB][12bp UMI][poly-dT] — uncontrolled UMI bases sit immediately at the right window boundary.",
    ),
    "10x-3p-v4": WhitelistPreset(
        key="10x-3p-v4",
        assay="10x Genomics Chromium GEM-X Single Cell 3'",
        chemistry="3' v4 GEM-X (3M-3pgex-may-2023)",
        expected_length=16,
        expected_count=3_686_400,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/3M-3pgex-may-2023.txt.gz",
        is_gzip=True,
        flank_notes="R1: [16bp CB][12bp UMI][poly-dT] — uncontrolled UMI bases sit immediately at the right window boundary.",
    ),
    "10x-5p-v3": WhitelistPreset(
        key="10x-5p-v3",
        assay="10x Genomics Chromium GEM-X Single Cell 5'",
        chemistry="5' v3 GEM-X (3M-5pgex-jan-2023)",
        expected_length=16,
        expected_count=3_686_400,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/3M-5pgex-jan-2023.txt.gz",
        is_gzip=True,
        flank_notes="R1: [16bp CB][10bp UMI][13bp TSO] — uncontrolled UMI bases sit immediately at the right window boundary.",
    ),
    "10x-atac-v1": WhitelistPreset(
        key="10x-atac-v1",
        assay="10x Genomics Chromium scATAC-seq",
        chemistry="ATAC v1 (737K-cratac-v1)",
        expected_length=16,
        expected_count=737_280,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/737K-cratac-v1.txt.gz",
        is_gzip=True,
        flank_notes="I2: 16bp cell barcode read directly.",
    ),
    "10x-multiome-gex": WhitelistPreset(
        key="10x-multiome-gex",
        assay="10x Genomics Chromium Multiome ATAC+GEX",
        chemistry="ARC v1 GEX (gex_737K-arc-v1)",
        expected_length=16,
        expected_count=736_320,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/gex_737K-arc-v1.txt.gz",
        is_gzip=True,
        flank_notes="R1: [16bp CB][12bp UMI][poly-dT].",
    ),
    "10x-multiome-atac": WhitelistPreset(
        key="10x-multiome-atac",
        assay="10x Genomics Chromium Multiome ATAC+GEX",
        chemistry="ARC v1 ATAC (atac_737K-arc-v1)",
        expected_length=16,
        expected_count=736_320,
        url=f"{_TEICHLAB_BASE}/10X-Genomics/atac_737K-arc-v1.txt.gz",
        is_gzip=True,
        flank_notes="I2: 16bp ATAC cell barcode.",
    ),
    # Other major single-cell assay whitelists
    "bd-cls1": WhitelistPreset(
        key="bd-cls1",
        assay="BD Rhapsody",
        chemistry="Cell Label Section 1 (CLS1)",
        expected_length=9,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/BD/BD_CLS1.txt",
        flank_notes="R1: [9bp CLS1][12bp Linker1][9bp CLS2][13bp Linker2][9bp CLS3][8bp UMI].",
    ),
    "bd-cls2": WhitelistPreset(
        key="bd-cls2",
        assay="BD Rhapsody",
        chemistry="Cell Label Section 2 (CLS2)",
        expected_length=9,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/BD/BD_CLS2.txt",
        flank_notes="Flanked by Linker1 and Linker2.",
    ),
    "bd-cls3": WhitelistPreset(
        key="bd-cls3",
        assay="BD Rhapsody",
        chemistry="Cell Label Section 3 (CLS3)",
        expected_length=9,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/BD/BD_CLS3.txt",
        flank_notes="Immediately followed by 8bp UMI (arbitrary context).",
    ),
    "splitseq-r1": WhitelistPreset(
        key="splitseq-r1",
        assay="SPLiT-seq / Parse-style combinatorial",
        chemistry="Round 1 RT barcodes",
        expected_length=8,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/SPLiT-seq/SPLiT-seq_Round1_bc.csv",
        file_format="csv",
        column=1,
        has_header=True,
        flank_notes="Split-pool combinatorial ligation barcode Round 1.",
    ),
    "splitseq-r2": WhitelistPreset(
        key="splitseq-r2",
        assay="SPLiT-seq / Parse-style combinatorial",
        chemistry="Round 2 ligation barcodes",
        expected_length=8,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/SPLiT-seq/SPLiT-seq_Round2_bc.csv",
        file_format="csv",
        column=1,
        has_header=True,
        flank_notes="Split-pool combinatorial ligation barcode Round 2.",
    ),
    "splitseq-r3": WhitelistPreset(
        key="splitseq-r3",
        assay="SPLiT-seq / Parse-style combinatorial",
        chemistry="Round 3 ligation barcodes",
        expected_length=8,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/SPLiT-seq/SPLiT-seq_Round3_bc.csv",
        file_format="csv",
        column=1,
        has_header=True,
        flank_notes="Split-pool combinatorial ligation barcode Round 3.",
    ),
    "indrop-bc1": WhitelistPreset(
        key="indrop-bc1",
        assay="inDrop (v1/v2/v3)",
        chemistry="Barcode 1 (variable/8-11bp)",
        expected_length=8,
        expected_count=384,
        url=f"{_TEICHLAB_BASE}/inDrop/inDrop_barcode1_list.txt",
        flank_notes="Followed by W1 linker.",
    ),
    "indrop-bc2": WhitelistPreset(
        key="indrop-bc2",
        assay="inDrop (v1/v2/v3)",
        chemistry="Barcode 2 (8bp)",
        expected_length=8,
        expected_count=384,
        url=f"{_TEICHLAB_BASE}/inDrop/inDrop_barcode2_list.txt",
        flank_notes="Immediately followed by 6bp UMI.",
    ),
    "quartzseq2": WhitelistPreset(
        key="quartzseq2",
        assay="Quartz-Seq2",
        chemistry="Cell barcodes (15bp)",
        expected_length=15,
        expected_count=384,
        url=f"{_TEICHLAB_BASE}/Quartz-seq2_cell_barcodes.txt",
        flank_notes="Followed by 8bp UMI.",
    ),
    "pipseq-v2-bc1": WhitelistPreset(
        key="pipseq-v2-bc1",
        assay="Fluent PIP-seq",
        chemistry="v2 Barcode 1",
        expected_length=8,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/PIP-seq/pip-seq_v2_bc1.tsv",
        file_format="tsv",
        flank_notes="Combinatorial bead barcode section 1.",
    ),
    "pipseq-v2-bc2": WhitelistPreset(
        key="pipseq-v2-bc2",
        assay="Fluent PIP-seq",
        chemistry="v2 Barcode 2",
        expected_length=6,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/PIP-seq/pip-seq_v2_bc2.tsv",
        file_format="tsv",
        flank_notes="Combinatorial bead barcode section 2.",
    ),
    "pipseq-v2-bc3": WhitelistPreset(
        key="pipseq-v2-bc3",
        assay="Fluent PIP-seq",
        chemistry="v2 Barcode 3",
        expected_length=6,
        expected_count=96,
        url=f"{_TEICHLAB_BASE}/PIP-seq/pip-seq_v2_bc3.tsv",
        file_format="tsv",
        flank_notes="Combinatorial bead barcode section 3.",
    ),
    # Local Hawkins et al. (PNAS 2018) FREE reference lists (bundled in workspace if present)
    "hawkins-10-1": WhitelistPreset(
        key="hawkins-10-1",
        assay="Hawkins et al. (PNAS 2018) FREE",
        chemistry="n=10, t=1 published list",
        expected_length=10,
        expected_count=1903,
        url="https://raw.githubusercontent.com/hawkjo/freebarcodes/master/barcodes/barcodes10-1.txt",
        local_relpath="new_checks_2026-11-21/hawkins_lists/barcodes10-1.txt",
        flank_notes="Designed via radius-1 decode sphere packing (windowed-safe reference).",
    ),
    "hawkins-12-1": WhitelistPreset(
        key="hawkins-12-1",
        assay="Hawkins et al. (PNAS 2018) FREE",
        chemistry="n=12, t=1 published list",
        expected_length=12,
        expected_count=17_214,
        url="https://raw.githubusercontent.com/hawkjo/freebarcodes/master/barcodes/barcodes12-1.txt",
        local_relpath="new_checks_2026-11-21/hawkins_lists/barcodes12-1.txt",
        flank_notes="Designed via radius-1 decode sphere packing (windowed-safe reference).",
    ),
}

# Convenient user aliases
PRESET_ALIASES: Dict[str, str] = {
    "10x-v1": "10x-3p-v1",
    "10x-v2": "10x-3p-v2",
    "10x-5p-v2": "10x-3p-v2",
    "10x-v3": "10x-3p-v3",
    "10x-v3.1": "10x-3p-v3",
    "10x-v4": "10x-3p-v4",
    "10x-gemx-3p": "10x-3p-v4",
    "10x-gemx-5p": "10x-5p-v3",
    "737k-v2": "10x-3p-v2",
    "3m-v3": "10x-3p-v3",
    "3m-v4": "10x-3p-v4",
}


def resolve_preset(name: str) -> Optional[WhitelistPreset]:
    key = name.strip().lower()
    key = PRESET_ALIASES.get(key, key)
    return PRESETS.get(key)


def list_presets() -> List[Dict[str, object]]:
    return [asdict(p) for p in PRESETS.values()]


def default_cache_dir() -> str:
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    return os.path.join(root, "data", "whitelist_cache")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def download_url(url: str, dest_path: str, timeout: int = 60) -> str:
    os.makedirs(os.path.dirname(os.path.abspath(dest_path)), exist_ok=True)
    tmp_path = dest_path + ".part"
    req = urllib.request.Request(url, headers={"User-Agent": "slcodes-whitelist-audit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp, open(tmp_path, "wb") as out:
            while True:
                chunk = resp.read(1 << 18)
                if not chunk:
                    break
                out.write(chunk)
        os.replace(tmp_path, dest_path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise
    return dest_path


def fetch_preset(
    preset_name: str,
    cache_dir: Optional[str] = None,
    refresh: bool = False,
    timeout: int = 90,
) -> Tuple[WhitelistPreset, str, Dict[str, object]]:
    """Resolve and cache a built-in public assay whitelist locally."""
    preset = resolve_preset(preset_name)
    if preset is None:
        known = ", ".join(sorted(PRESETS.keys()))
        raise ValueError(f"Unknown preset {preset_name!r}. Available presets: {known}")

    workspace_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    if preset.local_relpath and not refresh:
        bundled = os.path.join(workspace_root, preset.local_relpath)
        if os.path.isfile(bundled):
            meta = {
                "preset": preset.key,
                "source_type": "local_bundled",
                "source_url": preset.url,
                "local_path": bundled,
                "sha256": sha256_file(bundled),
                "size_bytes": os.path.getsize(bundled),
            }
            return preset, bundled, meta

    cdir = cache_dir or default_cache_dir()
    os.makedirs(cdir, exist_ok=True)
    filename = os.path.basename(preset.url)
    dest = os.path.join(cdir, f"{preset.key}__{filename}")

    used_url = preset.url
    if refresh or not os.path.isfile(dest):
        urls = [preset.url, *preset.fallback_urls]
        last_err: Optional[Exception] = None
        for u in urls:
            try:
                # Match gzip extension if fallback differs
                target = dest
                if u.endswith(".txt") and dest.endswith(".txt.gz"):
                    target = dest[:-3]
                download_url(u, target, timeout=timeout)
                dest = target
                used_url = u
                last_err = None
                break
            except Exception as exc:
                last_err = exc
        if last_err is not None:
            raise RuntimeError(f"Failed to download preset {preset.key!r} from {urls}: {last_err}") from last_err

    meta = {
        "preset": preset.key,
        "assay": preset.assay,
        "chemistry": preset.chemistry,
        "source_type": "public_repo_cached",
        "source_url": used_url,
        "local_path": dest,
        "sha256": sha256_file(dest),
        "size_bytes": os.path.getsize(dest),
        "flank_notes": preset.flank_notes,
    }
    return preset, dest, meta


def _is_dna_like(token: str) -> bool:
    t = token.strip().upper()
    return len(t) >= 3 and all(c in "ACGTUNRYSWKMBDHV" for c in t)


def load_barcodes_from_file(
    path: str,
    column: Optional[int] = None,
    has_header: Optional[bool] = None,
    file_format: Optional[str] = None,
    sample_size: Optional[int] = None,
    seed: int = 42,
) -> Tuple[List[str], Dict[str, object]]:
    """Load DNA barcodes from .txt/.tsv/.csv/.json (plain or .gz).

    Preserves exact input order (unless `sample_size` is provided, in which case
    a reproducible reservoir/random sample of distinct indices in original order is returned).
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"Whitelist file not found: {path}")

    lower = path.lower()
    is_gz = lower.endswith(".gz")
    stem = lower[:-3] if is_gz else lower

    if file_format is None:
        if stem.endswith(".json"):
            file_format = "json"
        elif stem.endswith(".csv"):
            file_format = "csv"
        elif stem.endswith(".tsv"):
            file_format = "tsv"
        else:
            file_format = "txt"

    raw_barcodes: List[str] = []

    if file_format == "json":
        opener = gzip.open if is_gz else open
        with opener(path, "rt", encoding="utf-8") as f:
            obj = json.load(f)
        if isinstance(obj, list):
            raw_barcodes = [str(x).strip() for x in obj if str(x).strip()]
        elif isinstance(obj, dict):
            for key in ("code", "barcodes", "whitelist"):
                if key in obj and isinstance(obj[key], list):
                    raw_barcodes = [str(x).strip() for x in obj[key] if str(x).strip()]
                    break
            else:
                raise ValueError(f"JSON file {path} does not contain a 'code', 'barcodes', or 'whitelist' list.")
        else:
            raise ValueError(f"Unsupported JSON structure in {path}")
    else:
        opener = gzip.open if is_gz else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as f:
            if file_format in ("csv", "tsv"):
                delim = "," if file_format == "csv" else "\t"
                reader = csv.reader(f, delimiter=delim)
                rows = []
                for row in reader:
                    if not row or all(not c.strip() for c in row):
                        continue
                    if row[0].lstrip().startswith("#"):
                        continue
                    rows.append(row)
                if rows:
                    col_idx = column
                    if col_idx is None:
                        # Auto-detect first column whose second row (or first row) looks like DNA
                        probe = rows[1] if len(rows) > 1 else rows[0]
                        col_idx = 0
                        for idx, cell in enumerate(probe):
                            if _is_dna_like(cell):
                                col_idx = idx
                                break
                    start_row = 0
                    if has_header is True:
                        start_row = 1
                    elif has_header is None and len(rows) > 1:
                        if not _is_dna_like(rows[0][col_idx]) and _is_dna_like(rows[1][col_idx]):
                            start_row = 1
                    for r in rows[start_row:]:
                        if col_idx < len(r):
                            tok = r[col_idx].strip()
                            if tok:
                                raw_barcodes.append(tok)
            else:
                col_idx = column if column is not None else 0
                first_nonempty = True
                for line in f:
                    s = line.strip()
                    if not s or s.startswith("#"):
                        continue
                    parts = s.split()
                    if col_idx >= len(parts):
                        continue
                    tok = parts[col_idx].strip()
                    if first_nonempty:
                        first_nonempty = False
                        if has_header is True:
                            continue
                        if has_header is None and not _is_dna_like(tok):
                            continue
                    raw_barcodes.append(tok)

    total_loaded = len(raw_barcodes)
    sampled = False
    if sample_size is not None and 0 < sample_size < total_loaded:
        rng = random.Random(seed)
        indices = sorted(rng.sample(range(total_loaded), sample_size))
        raw_barcodes = [raw_barcodes[i] for i in indices]
        sampled = True

    info = {
        "local_path": os.path.abspath(path),
        "file_format": file_format,
        "is_gzip": is_gz,
        "sha256": sha256_file(path),
        "total_in_file": total_loaded,
        "loaded_count": len(raw_barcodes),
        "sampled": sampled,
        "sample_seed": seed if sampled else None,
    }
    return raw_barcodes, info


def load_source(
    source: str,
    cache_dir: Optional[str] = None,
    refresh: bool = False,
    column: Optional[int] = None,
    has_header: Optional[bool] = None,
    sample_size: Optional[int] = None,
    seed: int = 42,
) -> Tuple[List[str], Dict[str, object]]:
    """Load a whitelist from a preset name, URL, or local file path."""
    preset = resolve_preset(source)
    if preset is not None:
        preset_obj, local_path, fetch_meta = fetch_preset(preset.key, cache_dir=cache_dir, refresh=refresh)
        barcodes, file_meta = load_barcodes_from_file(
            local_path,
            column=column if column is not None else preset_obj.column,
            has_header=has_header if has_header is not None else preset_obj.has_header,
            file_format=preset_obj.file_format,
            sample_size=sample_size,
            seed=seed,
        )
        merged = {**fetch_meta, **file_meta}
        return barcodes, merged

    if source.startswith(("http://", "https://")):
        cdir = cache_dir or default_cache_dir()
        os.makedirs(cdir, exist_ok=True)
        h = hashlib.sha256(source.encode("utf-8")).hexdigest()[:12]
        fname = os.path.basename(source.split("?")[0]) or "whitelist.txt"
        dest = os.path.join(cdir, f"url_{h}__{fname}")
        if refresh or not os.path.isfile(dest):
            download_url(source, dest)
        barcodes, file_meta = load_barcodes_from_file(
            dest, column=column, has_header=has_header, sample_size=sample_size, seed=seed
        )
        file_meta["source_type"] = "custom_url_cached"
        file_meta["source_url"] = source
        return barcodes, file_meta

    barcodes, file_meta = load_barcodes_from_file(
        source, column=column, has_header=has_header, sample_size=sample_size, seed=seed
    )
    file_meta["source_type"] = "local_file"
    return barcodes, file_meta
