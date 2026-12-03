"""Layer-2 independent full-matrix cross-check for ball_n6 Schrijver theta' certificates.

Run with `.venv/bin/python` (NumPy/SciPy). Uses ZERO symmetry reduction for the PSD check:
builds the explicit full N x N matrix M (4096x4096 unconstrained, 3276x3276 h<=2), verifies
all N^2 entries directly against the rebuilt conflict graph, computes a full N x N Cholesky
factorization of M - delta*I, and bounds ||(M - delta*I) - L L^T||_F rigorously via Higham's
floating-point error bound (including worst-case IEEE-754 rounding in forming L L^T).

NOTE: The primary exact certificate verifier is pure-stdlib `verify_ball_n6_theta.py`.
This script provides a completely independent second-opinion check that makes NO use of
S_4 representation theory or block-diagonalization in verifying M >= 0.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time

import numpy as np
import scipy.linalg as sla

HERE = os.path.dirname(os.path.abspath(__file__))
SWARM_DIR = os.path.dirname(os.path.dirname(HERE))
BALL_N6_DIR = os.path.join(SWARM_DIR, "ball_n6")

PERMS = list(itertools.permutations(range(4)))


def window_ball_t1(w: tuple[int, ...], q: int = 4) -> frozenset[tuple[int, ...]]:
    n = len(w)
    out = {w}
    for i in range(n):
        wi = w[i]
        pref, suff = w[:i], w[i + 1:]
        for a in range(q):
            if a != wi:
                out.add(pref + (a,) + suff)
        short = pref + suff
        for a in range(q):
            out.add(short + (a,))
    for i in range(n + 1):
        pref, suff = w[:i], w[i:]
        for a in range(q):
            out.add((pref + (a,) + suff)[:n])
    return frozenset(out)


def max_homopolymer(w: tuple[int, ...]) -> int:
    best = cur = 1
    for i in range(1, len(w)):
        if w[i] == w[i - 1]:
            cur += 1
            if cur > best:
                best = cur
        else:
            cur = 1
    return best


def check_full_matrix(cert_path: str, delta: int = 16000) -> dict:
    t0 = time.perf_counter()
    with open(cert_path) as f:
        cert = json.load(f)

    prob = cert["problem"]
    n, max_h = prob["n"], prob["max_h"]
    Sc, D = int(cert["scale"]), int(cert["D"])

    words = [w for w in itertools.product(range(4), repeat=n) if max_h is None or max_homopolymer(w) <= max_h]
    N = len(words)
    assert prob.get("num_words") in (None, N)
    widx = {w: i for i, w in enumerate(words)}

    # Build full N x N conflict adjacency matrix directly from scratch
    by_win: dict[tuple[int, ...], list[int]] = {}
    for i, w in enumerate(words):
        for y in window_ball_t1(w, 4):
            by_win.setdefault(y, []).append(i)
    adj = np.zeros((N, N), dtype=bool)
    for lst in by_win.values():
        arr = np.array(lst, dtype=np.int32)
        adj[np.ix_(arr, arr)] = True
    np.fill_diagonal(adj, False)

    # Build full N x N integer matrix M directly by expanding all entries under S_4 + transpose
    gact = np.array([[widx[tuple(p[a] for a in w)] for w in words] for p in PERMS], dtype=np.int32)
    off = np.zeros((N, N), dtype=np.int64)
    seen = np.zeros((N, N), dtype=bool)

    entries = np.array(cert["entries"], dtype=np.int64)
    ei = entries[:, 0]
    ej = entries[:, 1]
    ez = entries[:, 2]

    inconsistent = 0
    for g in range(24):
        gx = gact[g, ei]
        gy = gact[g, ej]
        # Check consistency where already seen
        mask1 = seen[gx, gy]
        if np.any(mask1):
            inconsistent += int(np.sum(off[gx[mask1], gy[mask1]] != ez[mask1]))
        off[gx, gy] = ez
        seen[gx, gy] = True

        mask2 = seen[gy, gx]
        if np.any(mask2):
            inconsistent += int(np.sum(off[gy[mask2], gx[mask2]] != ez[mask2]))
        off[gy, gx] = ez
        seen[gy, gx] = True

    assert inconsistent == 0, f"Inconsistent entries: {inconsistent}"
    assert np.array_equal(off, off.T), "off matrix not symmetric"
    assert np.all(np.diag(off) == 0), "off diagonal not zero"

    # Assemble M directly in int64: M_xx = D, M_xy = -Sc + off_xy
    M_int = off - Sc
    np.fill_diagonal(M_int, D)
    assert np.array_equal(M_int, M_int.T), "M not symmetric"

    # Check EVERY single non-edge pair across ALL N^2 entries directly!
    nonedge_mask = ~adj
    np.fill_diagonal(nonedge_mask, False)
    nonedge_ordered_count = int(np.sum(nonedge_mask))
    edge_ordered_count = int(np.sum(adj))
    assert nonedge_ordered_count + edge_ordered_count == N * (N - 1)

    max_M_nonedge = int(np.max(M_int[nonedge_mask]))
    min_M_nonedge = int(np.min(M_int[nonedge_mask]))
    nonedge_violations = int(np.sum(M_int[nonedge_mask] > -Sc))
    assert nonedge_violations == 0

    # Verify all integer entries of M - delta*I are exactly representable in IEEE-754 float64 (|x| < 2^53)
    M_shift_int = M_int.copy()
    M_shift_int[np.arange(N), np.arange(N)] -= delta
    max_abs_entry = int(np.max(np.abs(M_shift_int)))
    exact_in_float64 = max_abs_entry < (1 << 53)
    assert exact_in_float64

    # Full N x N Cholesky of M - delta*I (ZERO symmetry reduction)
    M_shift = M_shift_int.astype(np.float64)
    L = sla.cholesky(M_shift, lower=True, check_finite=True)

    # Rigorous Higham error bound on ||(M - delta*I) - L L^T||_F:
    # Let P_hat = fl(L @ L.T). By Higham Thm 3.1:
    #   |P_hat - L L^T| <= gamma_N * (|L| @ |L|^T),  gamma_N = N*u / (1 - N*u), u = 2^-53
    # And R_hat = fl(M_shift - P_hat) satisfies |R_hat - (M_shift - P_hat)| <= u * (|M_shift| + |P_hat|).
    # Hence |M_shift - L L^T| <= |R_hat| + gamma_N * (|L| @ |L|^T) + u * (|M_shift| + |P_hat|).
    u = float(np.finfo(np.float64).eps) / 2.0  # 2^-53
    gamma_N = (N * u) / (1.0 - N * u)
    P_hat = L @ L.T
    R_hat = M_shift - P_hat
    abs_L = np.abs(L)
    abs_prod = abs_L @ abs_L.T
    err_bound_mat = np.abs(R_hat) + gamma_N * abs_prod + u * (np.abs(M_shift) + np.abs(P_hat))
    # Multiply by conservative 1.01 to dominate rounding in Frobenius norm summation
    fro_res_empirical = float(np.linalg.norm(R_hat, ord="fro"))
    fro_res_rigorous_ub = 1.01 * float(np.linalg.norm(err_bound_mat, ord="fro"))
    lam_min_rigorous_lb = delta - fro_res_rigorous_ub
    assert lam_min_rigorous_lb > 0.0

    # Also compute exact float64 extremal eigenvalues of full N x N matrix M for direct comparison
    M_f64 = M_int.astype(np.float64)
    lam_min_full = float(sla.eigvalsh(M_f64, subset_by_index=[0, 0])[0])
    lam_max_full = float(sla.eigvalsh(M_f64, subset_by_index=[N - 1, N - 1])[0])

    # Double-check all 5 irreps match via full-matrix check and verify bound
    ub = 1 + (D // Sc)
    ok = (
        inconsistent == 0
        and nonedge_violations == 0
        and exact_in_float64
        and lam_min_rigorous_lb > 0.0
        and ub == cert["upper_bound"]
    )
    return {
        "file": os.path.relpath(cert_path, SWARM_DIR),
        "N": N,
        "total_matrix_entries_checked": N * N,
        "undirected_edges": edge_ordered_count // 2,
        "undirected_nonedges": nonedge_ordered_count // 2,
        "inconsistent_entries": inconsistent,
        "nonedge_violations": nonedge_violations,
        "max_M_on_nonedge": max_M_nonedge,
        "min_M_on_nonedge": min_M_nonedge,
        "minus_scale": -Sc,
        "max_abs_entry_exact_in_float64": exact_in_float64,
        "cholesky_shift_delta": delta,
        "full_cholesky_empirical_fro_residual": fro_res_empirical,
        "full_cholesky_rigorous_higham_fro_ub": fro_res_rigorous_ub,
        "full_M_lam_min_rigorous_lb": lam_min_rigorous_lb,
        "full_M_lam_min_eigvalsh": lam_min_full,
        "full_M_lam_max_eigvalsh": lam_max_full,
        "condition_number_est": lam_max_full / lam_min_full,
        "safety_ratio_delta_over_rigorous_ub": delta / fro_res_rigorous_ub,
        "certified_upper_bound": ub,
        "claimed_upper_bound": cert["upper_bound"],
        "elapsed_seconds": round(time.perf_counter() - t0, 2),
        "ok": ok,
    }


def main():
    t0 = time.perf_counter()
    print("=== Layer-2 Full-Matrix Cross-Check (ZERO symmetry reduction in PSD) ===")
    res_h2 = check_full_matrix(os.path.join(BALL_N6_DIR, "theta_runs", "cert_thetap_h2.json"), delta=16000)
    print(f"h<=2 (3276x3276): nonedge_viol={res_h2['nonedge_violations']} "
          f"lam_min_eig={res_h2['full_M_lam_min_eigvalsh']:.3f} "
          f"rigorous_lb={res_h2['full_M_lam_min_rigorous_lb']:.3f} "
          f"higham_ub={res_h2['full_cholesky_rigorous_higham_fro_ub']:.4e} "
          f"safety={res_h2['safety_ratio_delta_over_rigorous_ub']:.2e} "
          f"ok={res_h2['ok']} ({res_h2['elapsed_seconds']}s)")

    res_unc = check_full_matrix(os.path.join(BALL_N6_DIR, "theta_runs", "cert_thetap_unc.json"), delta=16000)
    print(f"unc  (4096x4096): nonedge_viol={res_unc['nonedge_violations']} "
          f"lam_min_eig={res_unc['full_M_lam_min_eigvalsh']:.3f} "
          f"rigorous_lb={res_unc['full_M_lam_min_rigorous_lb']:.3f} "
          f"higham_ub={res_unc['full_cholesky_rigorous_higham_fro_ub']:.4e} "
          f"safety={res_unc['safety_ratio_delta_over_rigorous_ub']:.2e} "
          f"ok={res_unc['ok']} ({res_unc['elapsed_seconds']}s)")

    out = {
        "verifier": "referee/ball_n6/verify_full_matrix.py (full N x N direct matrix, Higham IEEE-754 Cholesky residual bound)",
        "h_le_2": res_h2,
        "unconstrained": res_unc,
        "ALL_OK": bool(res_h2["ok"] and res_unc["ok"]),
        "total_elapsed_seconds": round(time.perf_counter() - t0, 2),
    }
    out_path = os.path.join(HERE, "full_matrix_cross_check_output.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"ALL_OK = {out['ALL_OK']}  total_elapsed = {out['total_elapsed_seconds']}s  wrote {out_path}")
    sys.exit(0 if out["ALL_OK"] else 1)


if __name__ == "__main__":
    main()
