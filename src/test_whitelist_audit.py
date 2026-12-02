"""Comprehensive self-verification test suite for `whitelist_audit`.

Verifies:
1. Prefix-partitioned exact B_1 collision engine (workers=1 and workers=2, multiple prefix_k)
   against brute-force all-pairs B_1 intersection (0 false positives, 0 false negatives).
2. Exact B_1(B_1(u)) two-hop symmetry theorem exhaustively over all 256x256 pairs at n=4.
3. Exact H_1 / H_2 Hamming collision detection against brute-force Hamming distance.
4. Exact window_overlap_dp at t=1 and t=2 on canonical silent-window and boundary witnesses.
5. Exact Minimum Vertex Cover + bio-penalty tie-breaking vs brute-force subset enumeration.
6. End-to-end repair + re-audit round-trip across all 4 channel modes and exported files.
7. Optional array backends (`accel.py`: numpy, gpu/CuPy) against brute force, the stdlib engine and
   each other; printed as SKIP (not a failure) when numpy / CuPy are not installed.
"""
from __future__ import annotations

import itertools
import os
import random
import subprocess
import sys
import tempfile

_SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

from whitelist_audit.bio_qc import resolve_bio_policy
from whitelist_audit import accel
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
    run_channel_audit,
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


def _accel_test_pool(rng: random.Random, n: int, count: int) -> list:
    """Random barcodes plus deliberate head/tail 1-edit, 2-edit and silent-window neighbours."""
    pool_set = set()
    while len(pool_set) < count:
        pool_set.add("".join("ACGT"[rng.randrange(4)] for _ in range(n)))
    for s in sorted(pool_set)[: count // 3]:
        pool_set.add(("C" if s[0] != "C" else "G") + s[1:])
        pool_set.add(s[1:] + "A")
        pool_set.add("T" + s[:-1])
        pool_set.add(s[:-2] + ("A" if s[-2] != "A" else "T") + s[-1])
        pool_set.add(("G" if s[0] != "G" else "A") + s[1:-1] + ("C" if s[-1] != "C" else "T"))
        mid = n // 2
        pool_set.add(s[:mid] + s[mid + 1 :] + "G")
    if n == 5:
        pool_set.update(("AACAC", "ACGAA"))
    return sorted(pool_set)


def test_default_import_is_stdlib_only() -> None:
    """Importing the package (and running a default audit) must not import numpy or cupy."""
    code = (
        "import sys; sys.path.insert(0, %r); import whitelist_audit; "
        "from whitelist_audit.engine import run_channel_audit; "
        "run_channel_audit(['AACAC', 'ACGAA', 'TTTTT']); "
        "bad = [m for m in ('numpy', 'cupy') if m in sys.modules]; "
        "assert not bad, bad"
    ) % _SRC_DIR
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    print("[PASS] Default import + default audit path load neither numpy nor cupy")


def test_backend_fallback() -> None:
    """Unavailable array backends resolve to the stdlib engine with an explanatory message."""
    assert accel.resolve_backend("cpu") == ("cpu", None)
    for name in ("numpy", "gpu"):
        effective, note = accel.resolve_backend(name)
        if accel.backend_available(name):
            assert (effective, note) == (name, None)
        else:
            assert effective == "cpu" and note and name in note and "falling back" in note
    auto, auto_note = accel.resolve_backend("auto")
    assert auto in ("cpu", "numpy", "gpu") and auto_note is None
    if not accel.backend_available("numpy"):
        res = audit_and_repair_barcodes(["AACACGTCGA", "AACACGTCGT", "TGCATGCATG"], do_repair=False, backend="gpu")
        assert res["report"]["parameters"]["backend"] == "cpu"
        assert res["report"]["channel_audit_summary"]["tier_summary"]["windowed"]["colliding_pairs"] == 1
    print(f"[PASS] Backend resolution and clean fallback (auto -> {auto})")


def test_accel_backends_vs_bruteforce() -> None:
    """Array backends must reproduce the brute-force pair set, distances and tier counts exactly."""
    backends = [b for b in ("numpy", "gpu") if accel.backend_available(b)]
    for b in ("numpy", "gpu"):
        if b not in backends:
            print(f"[SKIP] accel backend '{b}' not available in this interpreter ({sys.executable})")
    if not backends:
        return

    rng = random.Random(2026_12_01)
    cases = 0
    # n=30..32 with enough barcodes forces the two-key lexsort path (2n + idx_bits > 64);
    # a tiny sort budget forces multi-partition scans (1, 4, 16, ... window-prefix partitions).
    for n, count in [(4, 60), (5, 150), (6, 200), (8, 250), (12, 250), (16, 300), (24, 200), (30, 200), (32, 200)]:
        barcodes = _accel_test_pool(rng, n, count)
        m = len(barcodes)
        ints = [dna_to_int(s) for s in barcodes]
        balls = [window_ball_ints_t1(w, n) for w in ints]
        truth = {
            (i, j)
            for i in range(m)
            for j in range(i + 1, m)
            if not balls[i].isdisjoint(balls[j])
        }
        stdlib_pairs = find_window_collisions_t1_exact(barcodes)
        assert set(stdlib_pairs) == truth
        cpu_audit = run_channel_audit(barcodes, t=1)

        per_backend = {}
        for b in backends:
            xp = accel._xp(b)
            packed = accel.pack_barcodes(barcodes)
            assert packed.tolist() == ints
            assert accel.unpack_to_strings(packed, n) == barcodes == [int_to_dna(w, n) for w in ints]
            # Vectorised ball generation == reference ball, row by row
            mat = accel._to_host(xp, accel.ball_windows_t1(xp, xp.asarray(packed), n))
            for r in range(m):
                assert set(mat[r].tolist()) == balls[r], f"ball mismatch backend={b} n={n} row={r}"

            ref_arrays = None
            for budget in (None, 24 * n * m // 3, 24 * n * m // 40):
                stats = {}
                i_arr, j_arr, win = accel.find_window_collisions_t1_arrays(
                    barcodes, backend=b, sort_budget=budget, chunk=97, stats=stats
                )
                got = list(zip(i_arr.tolist(), j_arr.tolist()))
                assert len(got) == len(set(got)) and got == sorted(got)
                assert set(got) == truth, (
                    f"pair-set mismatch backend={b} n={n} budget={budget}: "
                    f"missing={len(truth - set(got))} extra={len(set(got) - truth)}"
                )
                for (i, j), w in zip(got, win.tolist()):
                    assert w == min(balls[i] & balls[j]), f"witness not the minimal shared window ({b}, n={n})"
                if budget is not None and n >= 6:
                    assert stats["partitions"] > 1
                arrays = (i_arr.tolist(), j_arr.tolist(), win.tolist())
                assert ref_arrays is None or arrays == ref_arrays
                ref_arrays = arrays
                cases += 1
            assert accel.find_window_collisions_t1(barcodes, backend=b).keys() == truth

            i_arr, j_arr, win, dh, dl, dsl, dbox = accel.scan_and_classify_t1(barcodes, b)
            for k in range(len(i_arr)):
                u, v = barcodes[int(i_arr[k])], barcodes[int(j_arr[k])]
                assert int(dh[k]) == hamming_str(u, v)
                assert (int(dl[k]), int(dsl[k]), int(dbox[k])) == dp_distances(u, v, 1)
            # Distances on ALL pairs (not only colliding ones) and at t=2, small n only
            if n <= 8:
                all_i = [i for i in range(m) for j in range(i + 1, m)][:4000]
                all_j = [j for i in range(m) for j in range(i + 1, m)][:4000]
                for t in (1, 2):
                    d = accel.pair_distances(packed, n, accel._load_numpy().array(all_i), accel._load_numpy().array(all_j), t=t, backend=b)
                    for k in range(len(all_i)):
                        u, v = barcodes[all_i[k]], barcodes[all_j[k]]
                        assert int(d[0][k]) == hamming_str(u, v)
                        assert (int(d[1][k]), int(d[2][k]), int(d[3][k])) == dp_distances(u, v, t)

            summ = accel.tier_summary_from_arrays(m, i_arr, j_arr, dh, dl, dsl, t=1)
            assert summ["tier_summary"] == cpu_audit["tier_summary"], f"tier summary mismatch ({b}, n={n})"
            assert summ["min_observed_among_collisions"] == cpu_audit["min_observed_among_collisions"]
            assert accel.run_channel_summary(barcodes, backend=b)["tier_summary"] == cpu_audit["tier_summary"]

            acc_audit = run_channel_audit(barcodes, t=1, backend=b)
            assert acc_audit["tier_summary"] == cpu_audit["tier_summary"]
            assert sorted(acc_audit["target_edges"]) == sorted(cpu_audit["target_edges"])
            strip = lambda r: {k: v for k, v in r.items() if not k.startswith(("colliding_window", "edit_"))}
            assert sorted((strip(r) for r in acc_audit["pair_records"]), key=lambda r: (r["i"], r["j"])) == sorted(
                (strip(r) for r in cpu_audit["pair_records"]), key=lambda r: (r["i"], r["j"])
            )
            for r in acc_audit["pair_records"]:
                assert r["edit_u_to_window"] != "multi-edit(>1)" and r["edit_v_to_window"] != "multi-edit(>1)"
            per_backend[b] = (i_arr.tolist(), j_arr.tolist(), win.tolist(), dh.tolist(), dl.tolist(), dsl.tolist(), dbox.tolist())

        if len(per_backend) == 2:
            assert per_backend["numpy"] == per_backend["gpu"], f"numpy and gpu outputs differ at n={n}"

    # Degenerate sizes
    for b in backends:
        assert accel.find_window_collisions_t1([], backend=b) == {}
        assert accel.find_window_collisions_t1(["ACGT"], backend=b) == {}
        assert accel.run_channel_summary(["ACGTAC", "TGCATG"], backend=b)["tier_summary"]["windowed"]["safe"] is True

    # End-to-end pipeline: same removals/tier counts through the array backend
    barcodes = _accel_test_pool(random.Random(7), 10, 300)
    policy = resolve_bio_policy("none")
    base = audit_and_repair_barcodes(barcodes, policy=policy, max_suggestions=5, seed=5)
    for b in backends:
        other = audit_and_repair_barcodes(barcodes, policy=policy, max_suggestions=5, seed=5, backend=b)
        assert other["report"]["parameters"]["backend"] == b
        assert (
            other["report"]["channel_audit_summary"]["tier_summary"]
            == base["report"]["channel_audit_summary"]["tier_summary"]
        )
        assert other["report"]["repair_summary"]["replacements_verified_safe"] is True
        assert other["report"]["repair_summary"]["component_size_histogram"] == base["report"]["repair_summary"]["component_size_histogram"]

    print(
        f"[PASS] accel backends {backends} match brute force, stdlib engine and each other "
        f"(n=4..32, {cases} scan configurations incl. partitioned and lexsort paths, 0 errors)"
    )


def main() -> None:
    test_default_import_is_stdlib_only()
    test_backend_fallback()
    test_accel_backends_vs_bruteforce()
    test_two_hop_symmetry_exhaustive_n4()
    test_prefix_partitioned_exact_vs_bruteforce()
    test_dp_and_witnesses()
    test_exact_vertex_cover()
    test_end_to_end_repair_roundtrip()
    print("\nALL WHITELIST_AUDIT TESTS PASSED.")


if __name__ == "__main__":
    main()
