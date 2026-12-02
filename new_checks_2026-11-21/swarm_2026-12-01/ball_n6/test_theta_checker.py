"""Validation harness (numpy/scipy, run with the venv) for the pure-stdlib checker check_theta_certificate.py.

It does NOT certify anything; it checks that the checker's exact symmetry reduction agrees with dense linear
algebra on random S_4-invariant symmetric integer matrices (random offsets + random conditional terms + random row terms):
  (a) the generalized eigenvalues of (B_lambda, G_lambda), each repeated dim(lambda) times, reproduce the full
      spectrum of M (so the five blocks see every eigenvalue of M);
  (b) certify_psd accepts B_lambda + t*G_lambda just above the PSD threshold and rejects it just below, for
      every block separately.
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np
import scipy.linalg as sla

import check_theta_certificate as chk


def lower_to_full(B):
    m = len(B)
    A = np.zeros((m, m))
    for i in range(m):
        A[i, :i + 1] = B[i]
    return A + np.tril(A, -1).T


def run(n, max_h, seed):
    rng = np.random.default_rng(seed)
    words, balls, gact, reps, isrep, stabs = chk.setup(n, max_h)
    N = len(words)
    G = np.array(gact)
    Sc = 1 << 10
    # random invariant symmetric offsets: assign a random integer to each pair orbit met along random pairs
    off = {}
    Mfull = np.full((N, N), -float(Sc))
    seen = np.zeros((N, N), dtype=bool)
    for _ in range(40 * N):
        i, j = int(rng.integers(N)), int(rng.integers(N))
        if i == j or seen[i, j]:
            continue
        z = int(rng.integers(-3 * Sc, 3 * Sc))
        gi, gj = G[:, i], G[:, j]
        seen[gi, gj] = True
        seen[gj, gi] = True
        Mfull[gi, gj] = -Sc + z
        Mfull[gj, gi] = -Sc + z
        for g in range(24):
            x, y = int(gi[g]), int(gj[g])
            if isrep[x]:
                off[x * N + y] = z
            if isrep[y]:
                off[y * N + x] = z
    D = 7 * Sc
    np.fill_diagonal(Mfull, float(D))
    # random conditional terms  lam * sum_g K_{g i, g C}  (C need not be a clique for this linear-algebra test)
    dadj, cadd = {}, {}
    for _ in range(25):
        i = int(rng.integers(N))
        C = [int(j) for j in rng.choice(N, size=int(rng.integers(1, 12)), replace=False) if int(j) != i]
        lam = 2 * int(rng.integers(1, Sc))
        chk.cond_accumulate(i, C, lam, N, gact, isrep, dadj, cadd)
        for g in range(24):
            gi = int(G[g, i])
            Mfull[gi, gi] -= lam
            for j in C:
                gj = int(G[g, j])
                Mfull[gi, gj] += lam / 2
                Mfull[gj, gi] += lam / 2
    # random row terms  v_o * (1_o 1^T + 1 1_o^T - 2 T diag(1_o))
    target = 9
    orb = np.zeros(N, dtype=int)
    for o, r in enumerate(reps):
        orb[G[:, r]] = o
    vorb = [int(v) for v in rng.integers(-Sc // 8, Sc // 8, size=len(reps))]
    varr = np.array(vorb, dtype=float)[orb]
    Mfull += varr[:, None] + varr[None, :]
    Mfull[np.arange(N), np.arange(N)] -= 2 * target * varr
    assert np.array_equal(Mfull, Mfull.T)
    ev_full = np.linalg.eigvalsh(Mfull)

    ysym = chk.young_symmetrizers()
    assert chk.ideal_condition(ysym)
    fM = chk.f_table(D, Sc, off, N, reps, gact, dadj, cadd, vorb, target)
    fI = chk.f_table(1, 0, {}, N, reps, gact)
    ev_blocks = []
    info = {}
    worst_psd = True
    for nm, c in ysym.items():
        B, basis = chk.gram_block(c, fM, stabs)
        Gm, _ = chk.gram_block(c, fI, stabs)
        if not B:
            continue
        dim = len(chk.select_basis(c, (0,)))
        Bf, Gf = lower_to_full(B), lower_to_full(Gm)
        assert np.linalg.eigvalsh(Gf)[0] > 1e-9, "basis not independent"
        ev = sla.eigh(Bf, Gf, eigvals_only=True)
        ev_blocks.append(np.repeat(ev, dim))
        # (b) threshold behaviour of the exact PSD certifier for this block: M + t I  <->  B + t G
        lam = ev[0]
        gmax = np.linalg.eigvalsh(Gf)[-1]
        eps = 64.0
        res = []
        for sign in (+1, -1):
            t = int(np.ceil(-lam)) + sign * int(eps)
            Bt = [[B[i][j] + t * Gm[i][j] for j in range(i + 1)] for i in range(len(B))]
            res.append(chk.certify_psd(Bt) is not None)
        worst_psd = worst_psd and (res == [True, False])
        info[nm] = (len(B), dim, round(float(lam), 3), res)
    ev_blocks = np.sort(np.concatenate(ev_blocks))
    err = float(np.abs(ev_blocks - ev_full).max())
    ok = (len(ev_blocks) == N) and err < 1e-6 * max(1.0, abs(ev_full).max()) and worst_psd
    print("n=%d max_h=%s N=%d seed=%d: spectrum size %d, max |eig diff| = %.3e (scale %.3e); per block (size, dim, min eig, [accept above, accept below]) = %s  -> %s" % (
        n, max_h, N, seed, len(ev_blocks), err, abs(ev_full).max(), info, "OK" if ok else "MISMATCH"))
    return ok


if __name__ == "__main__":
    allok = True
    for (n, h, seed) in [(3, None, 1), (4, None, 2), (4, 2, 3), (5, 2, 4), (5, None, 5)]:
        allok = run(n, h, seed) and allok
    print("ALL_OK =", allok)
    sys.exit(0 if allok else 1)
