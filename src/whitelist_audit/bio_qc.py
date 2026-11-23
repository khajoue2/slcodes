"""Biological and sequencing chemistry QC for DNA assay barcode whitelists.

Checks:
- Alphabet validity (strict A/C/G/T) & length uniformity
- Homopolymer run lengths (internal and across left/right flanking sequences)
- GC content bounds
- Error-prone sequencing motifs (e.g. Illumina 'GGC', custom forbidden motifs)
- Self-reverse-complement / hairpin risk (configurable stem length)
- Flanking adapter / poly-T / TSO bleed-through & suffix/prefix similarity
- Composite biological penalty score for tie-breaking during repair and replacement ranking
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Sequence, Tuple

_COMP = str.maketrans("ACGT", "TGCA")
_VALID_BASES = frozenset("ACGT")


@dataclass(frozen=True)
class BioPolicy:
    name: str = "standard"
    max_run: Optional[int] = 3
    gc_min: float = 0.25
    gc_max: float = 0.75
    forbid_motifs: Tuple[str, ...] = ()
    self_revcomp_len: int = 0  # 0 = disabled; e.g. 3 or 4 checks >=k bp separated self-revcomp
    left_flank: str = ""
    right_flank: str = ""
    max_flank_overlap: int = 0  # 0 = disabled; e.g. 5 flags barcodes ending with >=5bp of right_flank prefix

    def to_dict(self) -> Dict[str, object]:
        return asdict(self)


BIO_PROFILES: Dict[str, BioPolicy] = {
    "standard": BioPolicy(
        name="standard",
        max_run=3,
        gc_min=0.25,
        gc_max=0.75,
        forbid_motifs=(),
        self_revcomp_len=0,
    ),
    "strict": BioPolicy(
        name="strict",
        max_run=2,
        gc_min=0.35,
        gc_max=0.65,
        forbid_motifs=("GGC",),
        self_revcomp_len=3,
    ),
    "10x": BioPolicy(
        name="10x",
        max_run=4,
        gc_min=0.20,
        gc_max=0.80,
        forbid_motifs=(),
        self_revcomp_len=0,
    ),
    "none": BioPolicy(
        name="none",
        max_run=None,
        gc_min=0.0,
        gc_max=1.0,
        forbid_motifs=(),
        self_revcomp_len=0,
    ),
}


def resolve_bio_policy(
    profile: str = "standard",
    max_run: Optional[int] = None,
    gc_min: Optional[float] = None,
    gc_max: Optional[float] = None,
    forbid_motifs: Optional[Sequence[str]] = None,
    self_revcomp_len: Optional[int] = None,
    left_flank: Optional[str] = None,
    right_flank: Optional[str] = None,
    max_flank_overlap: Optional[int] = None,
) -> BioPolicy:
    key = profile.strip().lower()
    if key not in BIO_PROFILES:
        raise ValueError(f"Unknown bio profile {profile!r}. Choose from: {', '.join(sorted(BIO_PROFILES))}")
    base = BIO_PROFILES[key]
    return BioPolicy(
        name=base.name,
        max_run=base.max_run if max_run is None else (None if max_run <= 0 else max_run),
        gc_min=base.gc_min if gc_min is None else gc_min,
        gc_max=base.gc_max if gc_max is None else gc_max,
        forbid_motifs=base.forbid_motifs if forbid_motifs is None else tuple(m.strip().upper() for m in forbid_motifs if m.strip()),
        self_revcomp_len=base.self_revcomp_len if self_revcomp_len is None else self_revcomp_len,
        left_flank=(base.left_flank if left_flank is None else left_flank).strip().upper(),
        right_flank=(base.right_flank if right_flank is None else right_flank).strip().upper(),
        max_flank_overlap=base.max_flank_overlap if max_flank_overlap is None else max_flank_overlap,
    )


def rev_comp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def max_homopolymer_run(seq: str) -> int:
    if not seq:
        return 0
    best = 1
    cur = 1
    prev = seq[0]
    for c in seq[1:]:
        if c == prev:
            cur += 1
            if cur > best:
                best = cur
        else:
            prev = c
            cur = 1
    return best


def gc_fraction(seq: str) -> float:
    if not seq:
        return 0.0
    return (seq.count("C") + seq.count("G")) / len(seq)


def has_self_revcomp(seq: str, stem_len: int) -> bool:
    """Return True if `seq` contains a non-overlapping reverse-complement repeat of length `stem_len`."""
    if stem_len <= 0:
        return False
    n = len(seq)
    if n < 2 * stem_len:
        return False
    for i in range(n - 2 * stem_len + 1):
        rc = rev_comp(seq[i : i + stem_len])
        if rc in seq[i + stem_len :]:
            return True
    return False


def boundary_homopolymer_run(seq: str, left_flank: str = "", right_flank: str = "") -> int:
    """Return the max homopolymer run spanning the left or right junction with flanking sequences."""
    best = 0
    if left_flank and seq:
        base = seq[0]
        if left_flank[-1] == base:
            l_cnt = 0
            for c in reversed(left_flank):
                if c == base:
                    l_cnt += 1
                else:
                    break
            r_cnt = 0
            for c in seq:
                if c == base:
                    r_cnt += 1
                else:
                    break
            best = max(best, l_cnt + r_cnt)
    if right_flank and seq:
        base = seq[-1]
        if right_flank[0] == base:
            l_cnt = 0
            for c in reversed(seq):
                if c == base:
                    l_cnt += 1
                else:
                    break
            r_cnt = 0
            for c in right_flank:
                if c == base:
                    r_cnt += 1
                else:
                    break
            best = max(best, l_cnt + r_cnt)
    return best


def check_barcode_bio(seq: str, policy: BioPolicy) -> List[str]:
    """Return list of biological/chemistry failure tags for a single uppercase ACGT barcode."""
    flags: List[str] = []
    if not seq or any(c not in _VALID_BASES for c in seq):
        flags.append("invalid_alphabet")
        return flags

    run = max_homopolymer_run(seq)
    if policy.max_run is not None and run > policy.max_run:
        flags.append(f"homopolymer_run>{policy.max_run}(run={run})")

    if policy.max_run is not None and (policy.left_flank or policy.right_flank):
        b_run = boundary_homopolymer_run(seq, policy.left_flank, policy.right_flank)
        if b_run > policy.max_run:
            flags.append(f"flank_homopolymer>{policy.max_run}(run={b_run})")

    gc = gc_fraction(seq)
    if gc < policy.gc_min - 1e-12:
        flags.append(f"low_gc({gc:.3f}<{policy.gc_min})")
    elif gc > policy.gc_max + 1e-12:
        flags.append(f"high_gc({gc:.3f}>{policy.gc_max})")

    for motif in policy.forbid_motifs:
        if motif in seq:
            flags.append(f"forbidden_motif:{motif}")

    if policy.self_revcomp_len > 0 and has_self_revcomp(seq, policy.self_revcomp_len):
        flags.append(f"self_revcomp>={policy.self_revcomp_len}")

    if policy.max_flank_overlap > 0:
        k = policy.max_flank_overlap
        if policy.right_flank and len(policy.right_flank) >= k and seq.endswith(policy.right_flank[:k]):
            flags.append(f"right_flank_bleed({k}bp)")
        if policy.left_flank and len(policy.left_flank) >= k and seq.startswith(policy.left_flank[-k:]):
            flags.append(f"left_flank_bleed({k}bp)")

    return flags


def bio_penalty(seq: str, policy: BioPolicy) -> float:
    """Lower is better. Used to break ties in vertex-cover removal and rank replacement candidates."""
    if not seq or any(c not in _VALID_BASES for c in seq):
        return 1e6
    run = max_homopolymer_run(seq)
    gc = gc_fraction(seq)
    pen = abs(gc - 0.5) * 10.0 + max(0, run - 2) * 3.0
    if "GGC" in seq:
        pen += 1.0
    if policy.left_flank or policy.right_flank:
        b_run = boundary_homopolymer_run(seq, policy.left_flank, policy.right_flank)
        if b_run > 2:
            pen += (b_run - 2) * 2.0
    # Mild penalty for terminal homopolymer (risks shifting into UMI/linker)
    if len(seq) >= 2 and seq[-1] == seq[-2]:
        pen += 0.5
    if len(seq) >= 3 and seq[-1] == seq[-2] == seq[-3]:
        pen += 1.5
    return round(pen, 4)


def audit_bio_qc(
    raw_barcodes: Sequence[str],
    policy: BioPolicy,
) -> Dict[str, object]:
    """Run full biological & structural QC across a whitelist.

    Returns:
        Dictionary with clean canonical indices, duplicate/invalid/length diagnostics,
        policy flag map `{idx: [flag, ...]}`, and telemetry histograms (homopolymer runs,
        GC distribution, GGC prevalence, etc.).
    """
    n_total = len(raw_barcodes)
    length_counts: Dict[int, int] = {}
    run_hist: Dict[int, int] = {}
    gc_min_obs = 1.0
    gc_max_obs = 0.0
    gc_sum = 0.0
    valid_seq_count = 0
    ggc_count = 0
    revcomp4_count = 0

    seen_seq: Dict[str, int] = {}
    duplicate_indices: List[int] = []
    invalid_indices: List[int] = []
    wrong_length_indices: List[int] = []
    bio_flags_by_idx: Dict[int, List[str]] = {}
    flag_type_counts: Dict[str, int] = {}

    normalized: List[str] = []
    for s in raw_barcodes:
        u = s.strip().upper()
        normalized.append(u)
        length_counts[len(u)] = length_counts.get(len(u), 0) + 1

    modal_len = max(length_counts.items(), key=lambda kv: kv[1])[0] if length_counts else 0

    for idx, u in enumerate(normalized):
        flags: List[str] = []
        if u in seen_seq:
            duplicate_indices.append(idx)
            flags.append(f"duplicate_of_index:{seen_seq[u]}")
        else:
            seen_seq[u] = idx

        if len(u) != modal_len:
            wrong_length_indices.append(idx)
            flags.append(f"length_mismatch({len(u)}!={modal_len})")

        if not u or any(c not in _VALID_BASES for c in u):
            invalid_indices.append(idx)
            flags.append("invalid_alphabet")
        else:
            valid_seq_count += 1
            run = max_homopolymer_run(u)
            run_hist[run] = run_hist.get(run, 0) + 1
            gc = gc_fraction(u)
            gc_sum += gc
            if gc < gc_min_obs:
                gc_min_obs = gc
            if gc > gc_max_obs:
                gc_max_obs = gc
            if "GGC" in u:
                ggc_count += 1
            # Quick telemetry check for >=4bp self-revcomp (only on moderate sets or always fast for n<=20)
            if len(u) <= 24 and has_self_revcomp(u, 4):
                revcomp4_count += 1

            seq_flags = check_barcode_bio(u, policy)
            flags.extend(seq_flags)

        if flags:
            bio_flags_by_idx[idx] = flags
            for f in flags:
                cat = f.split("(")[0].split(":")[0]
                flag_type_counts[cat] = flag_type_counts.get(cat, 0) + 1

    return {
        "policy": policy.to_dict(),
        "total_barcodes": n_total,
        "modal_length": modal_len,
        "length_histogram": dict(sorted(length_counts.items())),
        "unique_valid_modal_count": sum(
            1
            for i, u in enumerate(normalized)
            if len(u) == modal_len and i == seen_seq.get(u) and bool(u) and all(c in _VALID_BASES for c in u)
        ),
        "duplicate_count": len(duplicate_indices),
        "invalid_alphabet_count": len(invalid_indices),
        "wrong_length_count": len(wrong_length_indices),
        "bio_flagged_count": len(bio_flags_by_idx),
        "bio_flagged_pct": round(100.0 * len(bio_flags_by_idx) / n_total, 4) if n_total else 0.0,
        "flag_category_counts": dict(sorted(flag_type_counts.items(), key=lambda kv: (-kv[1], kv[0]))),
        "telemetry": {
            "homopolymer_run_histogram": dict(sorted(run_hist.items())),
            "gc_min": round(gc_min_obs, 4) if valid_seq_count else None,
            "gc_max": round(gc_max_obs, 4) if valid_seq_count else None,
            "gc_mean": round(gc_sum / valid_seq_count, 4) if valid_seq_count else None,
            "ggc_motif_count": ggc_count,
            "ggc_motif_pct": round(100.0 * ggc_count / valid_seq_count, 2) if valid_seq_count else 0.0,
            "self_revcomp_4bp_count": revcomp4_count,
            "self_revcomp_4bp_pct": round(100.0 * revcomp4_count / valid_seq_count, 2) if valid_seq_count else 0.0,
        },
        "normalized": normalized,
        "bio_flags_by_idx": bio_flags_by_idx,
        "duplicate_indices": duplicate_indices,
        "invalid_indices": invalid_indices,
        "wrong_length_indices": wrong_length_indices,
    }
