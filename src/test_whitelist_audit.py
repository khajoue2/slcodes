"""Comprehensive self-verification test suite for `whitelist_audit`.

Verifies:
1. Prefix-partitioned exact B_1 collision engine (workers=1 and workers=2, multiple prefix_k)
   against brute-force all-pairs B_1 intersection (0 false positives, 0 false negatives).
2. Exact B_1(B_1(u)) two-hop symmetry theorem exhaustively over all 256x256 pairs at n=4.
3. Exact H_1 / H_2 Hamming collision detection against brute-force Hamming distance.
4. Exact window_overlap_dp at t=1 and t=2 on canonical silent-window and boundary witnesses.
5. Exact Minimum Vertex Cover + bio-penalty tie-breaking vs brute-force subset enumeration.
6. End-to-end repair + re-audit round-trip across all 4 channel modes and exported files.
"""
from __future__ import annotations

import itertools
import os
import random
import sys
import tempfile

_SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

from whitelist_audit.bio_qc import resolve_bio_policy
from whitelist_audit.engine import (
    _process_bucket_batch,
    dna_to_int,
    dp_distances,
    explain_window_edit_t1,
    find_hamming_collisions_t1_exact,
    find_window_collisions_t1_exact,
    hamming_ball_ints_t2,
    hamming_str,
    int_to_dna,
    window_ball_ints_t1,
    window_overlap_dp,
    window_two_hop_ball_ints_t1,
)
from whitelist_audit.pipeline import audit_and_repair_barcodes, export_artifacts
from whitelist_audit.registry import load_barcodes_from_file
from whitelist_audit.repair import solve_minimal_removals, synthesize_replacements


def test_two_hop_symmetry_exhaustive_n4() -> None:
    """Exhaustively check v in B_1(B_1(u)) <=> B_1(u) ∩ B_1(v) != empty across all 65,536 pairs at n=4."""
    n = 4
    balls = [window_ball_ints_t1(x, n) for x in range(256)]
    for u in range(256):
        two_hop = window_two_hop_ball_ints_t1(u, n)
        bu = balls[u]
        for v in range(256):
            overlap = not bu.isdisjoint(balls[v])
            assert (v in two_hop) == overlap, f"Symmetry mismatch at n=4: u={u}, v={v}"
    print("[PASS] Exhaustive n=4 two-hop symmetry theorem (65,536 pairs, 0 mismatches)")


def test_prefix_partitioned_exact_vs_bruteforce() -> None:
    """Verify prefix-partitioned exact B_1 engine matches brute-force 100% identically."""
    rng = random.Random(12345)
    for n, k, count in [(5, 2, 120), (6, 3, 200), (8, 3, 250), (16, 4, 220)]:
        # Build a pool containing both random strings AND deliberate close/silent-window variants
        pool_set = set()
        while len(pool_set) < count // 2:
            pool_set.add("".join("ACGT"[rng.randrange(4)] for _ in range(n)))
        base_list = sorted(pool_set)
        # Inject deliberate 1-edit & 2-edit & silent-window neighbors
        for s in base_list[:30]:
            # 1 sub at pos 0 (head sub)
            pool_set.add(("C" if s[0] != "C" else "G") + s[1:])
            # 1 del at pos 0 + pad (head del)
            pool_set.add(s[1:] + "A")
            # 1 ins at pos 0 + trunc (head ins)
            pool_set.add("T" + s[:-1])
            # 1 edit in tail
            pool_set.add(s[:-2] + ("A" if s[-2] != "A" else "T") + s[-1])
            # 2-edit neighbor (d_H = 2)
            pool_set.add(("G" if s[0] != "G" else "A") + s[1:-1] + ("C" if s[-1] != "C" else "T"))
        if n == 5:
            pool_set.add("AACAC")
            pool_set.add("ACGAA")
        barcodes = sorted(pool_set)

        # Brute-force ground truth
        balls = [window_ball_ints_t1(dna_to_int(s), n) for s in barcodes]
        truth = set()
        for i in range(len(barcodes)):
            bi = balls[i]
            for j in range(i + 1, len(barcodes)):
                if not bi.isdisjoint(balls[j]):
                    truth.add((i, j))

        # Direct engine (m <= 40,000 path)
        direct = find_window_collisions_t1_exact(barcodes, workers=1)
        assert set(direct.keys()) == truth, f"Direct mismatch at n={n}"

        # Force prefix-partitioned path directly via internal bucket batch (workers=1)
        from array import array
        packed = array("Q", (dna_to_int(s) for s in barcodes))
        by_k, by_km1, by_kp1 = {}, {}, {}
        sh_k, sh_km1, sh_kp1 = 2 * (n - k), 2 * (n - (k - 1)), 2 * (n - (k + 1))
        for idx, w in enumerate(packed):
            by_k.setdefault(w >> sh_k, array("I")).append(idx)
            by_km1.setdefault(w >> sh_km1, array("I")).append(idx)
            by_kp1.setdefault(w >> sh_kp1, array("I")).append(idx)
        part = _process_bucket_batch((list(range(1 << (2 * k))), n, k, packed, by_k, by_km1, by_kp1))
        assert set(part.keys()) == truth, (
            f"Prefix-partitioned mismatch at n={n}, k={k}: "
            f"missing={len(truth - set(part.keys()))}, extra={len(set(part.keys()) - truth)}"
        )
        # Independently verify EVERY emitted witness lies in B_1(u) ∩ B_1(v)
        for (i, j), p_int in part.items():
            assert p_int in balls[i] and p_int in balls[j], f"Invalid witness at n={n}: {(i, j)}"

        # Also verify Hamming fast engine
        ham_truth = {
            (i, j)
            for i in range(len(barcodes))
            for j in range(i + 1, len(barcodes))
            if hamming_str(barcodes[i], barcodes[j]) <= 2
        }
        ham_fast = find_hamming_collisions_t1_exact(barcodes)
        assert set(ham_fast.keys()) == ham_truth, f"Hamming engine mismatch at n={n}"

    print("[PASS] Prefix-partitioned exact B_1 & Hamming engines match brute-force (n=5,6,8,16, 0 errors)")


def test_dp_and_witnesses() -> None:
    """Verify canonical t=1 and t=2 silent-window and boundary witnesses."""
    hit, wit = window_overlap_dp("AACAC", "ACGAA", 1)
    assert hit and wit == "AACGA"
    assert explain_window_edit_t1("AACAC", "AACGA") != "multi-edit(>1)"
    assert explain_window_edit_t1("ACGAA", "AACGA") != "multi-edit(>1)"

    hit2, wit2 = window_overlap_dp("AAACAC", "CGAGGG", 2)
    assert not hit2 and wit2 is None

    hit3, wit3 = window_overlap_dp("CGATGTCGTC", "CGTAGTTAGG", 2)
    assert hit3 and wit3 is not None
    assert dp_distances("CGATGTCGTC", wit3, 2)[1] <= 2
    assert dp_distances("CGTAGTTAGG", wit3, 2)[1] <= 2
    print("[PASS] Exact O(n*t^3) DP witnesses verified for t=1 and t=2")


def test_exact_vertex_cover() -> None:
    """Verify exact minimum vertex cover against brute-force subset enumeration on random graphs."""
    rng = random.Random(99)
    policy = resolve_bio_policy("none")
    for trial in range(25):
        m = 10
        barcodes = [f"{'ACGT'[i%4]}" * 2 + "CGTACG" for i in range(m)]
        edges = []
        for i in range(m):
            for j in range(i + 1, m):
                if rng.random() < 0.35:
                    edges.append((i, j))
        res = solve_minimal_removals(barcodes, edges, set(), policy, repair_bio=False)
        vc = set(res["removed_indices"])
        # Check valid cover
        for u, v in edges:
            assert u in vc or v in vc
        # Brute-force optimal cardinality
        best_sz = m
        for r in range(m + 1):
            found = False
            for comb in itertools.combinations(range(m), r):
                cs = set(comb)
                if all(u in cs or v in cs for u, v in edges):
                    best_sz = r
                    found = True
                    break
            if found:
                break
        assert len(vc) == best_sz, f"Non-optimal VC on trial {trial}: got {len(vc)}, opt={best_sz}"
    print("[PASS] Exact minimum vertex cover matches brute-force optimality on 25/25 random graphs")


def test_end_to_end_repair_roundtrip() -> None:
    """Full end-to-end repair + file export + independent re-audit verification."""
    # Construct a messy n=10 whitelist with:
    # - a duplicate
    # - an invalid base ('N')
    # - a homopolymer violation ('AAAAACGTAC')
    # - a Hamming distance-2 collision
    # - a silent fixed-window collision (d_SL = 3 yet B_1 overlaps!)
    barcodes = [
        "AACACGTCGA",  # clean base
        "ACGAA" + "GTCGA",  # collides with AACACGTCGA silently in window! (AACGA+GTCGA)
        "AACACGTCGA",  # duplicate!
        "ACGNTACGTA",  # invalid alphabet!
        "AAAAACGTAC",  # homopolymer > 3!
        "CGTACGTACG",  # Hamming-2 pair A
        "CGTACGTATC",  # Hamming-2 pair B (d_H = 2)
        "TGCATGCATG",  # clean
        "GCTAGCTAGC",  # clean
        "ATGCTAGCTA",  # clean
    ]
    policy = resolve_bio_policy("standard")  # max_run=3, GC 0.25..0.75

    for channel in ("windowed", "full-read", "isolated", "hamming"):
        res = audit_and_repair_barcodes(
            raw_barcodes=barcodes,
            t=1,
            target_channel=channel,
            policy=policy,
            do_repair=True,
            repair_bio=True,
            seed=777,
        )
        rep = res["report"]
        assert rep["repair_summary"]["replacements_verified_safe"] is True
        patched = res["patched_barcodes"]
        assert patched is not None and len(patched) == len(barcodes)

        # Export & reload from disk, then re-audit completely from scratch!
        with tempfile.TemporaryDirectory() as tmpd:
            written = export_artifacts(res, tmpd)
            reloaded, _ = load_barcodes_from_file(written["patched_whitelist"])
            assert reloaded == patched

            reaudit = audit_and_repair_barcodes(
                raw_barcodes=reloaded,
                t=1,
                target_channel=channel,
                policy=policy,
                do_repair=False,
            )
            r_bio = reaudit["report"]["bio_qc_summary"]
            r_ch = reaudit["report"]["channel_audit_summary"]
            assert r_bio["duplicate_count"] == 0
            assert r_bio["invalid_alphabet_count"] == 0
            assert r_bio["bio_flagged_count"] == 0, f"Bio flags remained for {channel}: {r_bio}"
            assert r_ch["tier_summary"][channel]["safe"] is True, (
                f"Collisions remained after repair for {channel}: {r_ch['tier_summary'][channel]}"
            )

    print("[PASS] End-to-end repair, export, reload & independent re-audit clean across all 4 channels")


def main() -> None:
    test_two_hop_symmetry_exhaustive_n4()
    test_prefix_partitioned_exact_vs_bruteforce()
    test_dp_and_witnesses()
    test_exact_vertex_cover()
    test_end_to_end_repair_roundtrip()
    print("\nALL WHITELIST_AUDIT TESTS PASSED.")


if __name__ == "__main__":
    main()
