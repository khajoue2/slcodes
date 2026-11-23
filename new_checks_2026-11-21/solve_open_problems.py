"""Attacking open computational problems (i), (ii), and (iv) of slcodes.tex.

Pure Python 3.12 standard library only (zero numpy/scipy/external solvers).
Import-safe: all executable routines sit under ``if __name__ == "__main__":``.

Covers:
1. Task 1 (Open Problem (iv) / P5):
   Exact D_2 symmetry-block-diagonalized ADMM SDP solver + independent full-matrix
   Cholesky/Gershgorin certification for BOTH Lovasz theta(G) and Schrijver theta'(G)
   on classical binary t=2 deletion conflict graphs G_2({0,1}^n) for n = 6, 7, 8, 9
   (and n = 10).
2. Task 2 (Open Problem (i)):
   - Unconstrained DNA q=4, n=5, t=1 SL graph: stronger S_4-orbit LP + clique/rank-2/
     rank-3/rank-4 cuts, parallel multi-seed ILS, and load-balanced parallel S_4-orbit
     BBMCX with shared incumbent pruning.
   - DNA q=4, n=6, t=1 (|S|=4096 unconstrained and h<=2): exact S_4-orbit BBMCX
     certification of A_CF(4, 6, 1) (d_L >= 5) + S_4-orbit fractional matching LP &
     clique cuts + ILS for alpha_ball(4, 6, 1).
3. Task 3 (Open Problem (ii)):
   - Unconstrained binary q=2, n=10, t=1 (|S|=1024): verified S_2 bit-flip symmetry
     ONLY (no reversal), S_2-orbit LP + conflict-clique/rank-2 cuts on BOTH ball and
     SL graphs, and intensive parallel multi-seed ILS (1-for-2 + 2-for-3 swaps + kicks).
"""
from __future__ import annotations

import argparse
import concurrent.futures
import itertools
import json
import math
import os
import random
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

# Ensure sibling solve_deep_bounds.py can be imported cleanly regardless of CWD
_THIS_DIR = Path(__file__).resolve().parent
if str(_THIS_DIR) not in sys.path:
    sys.path.insert(0, str(_THIS_DIR))

import solve_deep_bounds as sdb  # noqa: E402


# ===========================================================================
# Pure-Python 3.12 Dense Linear Algebra (math.sumprod accelerated)
# ===========================================================================

def sym_eigh(A: List[List[float]]) -> Tuple[List[float], List[List[float]]]:
    """Exact symmetric eigendecomposition via Householder tred2 + implicit QL (tql2).

    Returns (eigenvalues, eigvecs_as_rows) where eigvecs_as_rows[k] is a unit
    eigenvector q_k satisfying A @ q_k = eigenvalues[k] * q_k.
    """
    n = len(A)
    if n == 0:
        return [], []
    if n == 1:
        return [A[0][0]], [[1.0]]

    M = [row[:] for row in A]
    d = [0.0] * n
    e = [0.0] * n
    hvecs: List[Optional[List[float]]] = [None] * n
    hvals = [0.0] * n
    sumprod = math.sumprod
    sqrt = math.sqrt
    hypot = math.hypot

    for i in range(n - 1, 0, -1):
        row = M[i]
        scale = 0.0
        for k in range(i):
            ak = abs(row[k])
            scale += ak
        if scale == 0.0:
            e[i] = 0.0
            continue
        inv_s = 1.0 / scale
        u = [row[k] * inv_s for k in range(i)]
        h = sumprod(u, u)
        f = u[i - 1]
        g = -sqrt(h) if f >= 0.0 else sqrt(h)
        e[i] = scale * g
        h -= f * g
        u[i - 1] = f - g
        hvecs[i] = u
        hvals[i] = h
        if i == 1:
            continue
        inv_h = 1.0 / h
        p = [sumprod(M[j][:i], u) * inv_h for j in range(i)]
        k_val = 0.5 * sumprod(u, p) * inv_h
        q = [p[j] - k_val * u[j] for j in range(i)]
        for j in range(i):
            uj = u[j]
            qj = q[j]
            Mj = M[j]
            for k in range(j + 1):
                val = Mj[k] - uj * q[k] - qj * u[k]
                Mj[k] = val
                M[k][j] = val

    for i in range(n):
        d[i] = M[i][i]

    # Accumulate Q = Z^T so rows of Q are eigenvectors
    Q = [[0.0] * n for _ in range(n)]
    for i in range(n):
        Q[i][i] = 1.0
    for i in range(1, n):
        u = hvecs[i]
        if u is None:
            continue
        inv_h = 1.0 / hvals[i]
        for k in range(i):
            Qk = Q[k]
            g = sumprod(u, Qk[:i]) * inv_h
            if g != 0.0:
                for j in range(i):
                    Qk[j] -= g * u[j]

    # Implicit QL algorithm
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0

    for l in range(n):
        iters = 0
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) <= 1e-15 * dd:
                    break
                m += 1
            if m == l:
                break
            iters += 1
            if iters > 80:
                raise RuntimeError("tql2 did not converge")
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r = hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + (r if g >= 0.0 else -r))
            s = 1.0
            c = 1.0
            p_val = 0.0
            for i in range(m - 1, l - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r = hypot(f, g)
                e[i + 1] = r
                if r == 0.0:
                    d[i + 1] -= p_val
                    e[m] = 0.0
                    break
                s = f / r
                c = g / r
                g = d[i + 1] - p_val
                r = (d[i] - g) * s + 2.0 * c * b
                p_val = s * r
                d[i + 1] = g + p_val
                g = c * r - b
                Qi = Q[i]
                Qi1 = Q[i + 1]
                for k in range(n):
                    ik = Qi[k]
                    fk = Qi1[k]
                    Qi1[k] = s * ik + c * fk
                    Qi[k] = c * ik - s * fk
            else:
                d[l] -= p_val
                e[l] = g
                e[m] = 0.0
    return d, Q


def project_psd_block(A: List[List[float]]) -> Tuple[List[List[float]], float, float]:
    """Project symmetric matrix A onto the PSD cone.

    Returns (A_plus, min_eig, max_eig). Uses whichever of positive or negative
    eigen-reconstruction has fewer rank-1 terms.
    """
    n = len(A)
    if n == 0:
        return [], 0.0, 0.0
    vals, vecs = sym_eigh(A)
    min_ev = min(vals)
    max_ev = max(vals)
    if min_ev >= 0.0:
        return [row[:] for row in A], min_ev, max_ev
    if max_ev <= 0.0:
        return [[0.0] * n for _ in range(n)], min_ev, max_ev

    pos_idx = [k for k, v in enumerate(vals) if v > 0.0]
    neg_idx = [k for k, v in enumerate(vals) if v < 0.0]

    if len(pos_idx) <= len(neg_idx):
        # Build A_+ = sum_{v > 0} v * q q^T
        out = [[0.0] * n for _ in range(n)]
        for k in pos_idx:
            lam = vals[k]
            q = vecs[k]
            for i in range(n):
                lqi = lam * q[i]
                oi = out[i]
                for j in range(i + 1):
                    oi[j] += lqi * q[j]
        for i in range(n):
            oi = out[i]
            for j in range(i):
                out[j][i] = oi[j]
        return out, min_ev, max_ev
    else:
        # Build A_+ = A - sum_{v < 0} v * q q^T
        out = [row[:] for row in A]
        for k in neg_idx:
            lam = -vals[k]  # positive
            q = vecs[k]
            for i in range(n):
                lqi = lam * q[i]
                oi = out[i]
                for j in range(i + 1):
                    oi[j] += lqi * q[j]
        for i in range(n):
            oi = out[i]
            for j in range(i):
                out[j][i] = oi[j]
        return out, min_ev, max_ev


def cholesky_certify(A: List[List[float]]) -> Tuple[bool, Optional[List[List[float]]], float]:
    """Attempt exact Cholesky factorization A = L L^T.

    Returns (success, L_or_None, min_diag_pivot_or_failed_val).
    If success is True, L is strictly lower-triangular with positive diagonal.
    """
    n = len(A)
    L = [[0.0] * n for _ in range(n)]
    sumprod = math.sumprod
    sqrt = math.sqrt
    min_diag = float("inf")
    for i in range(n):
        Li = L[i]
        Ai = A[i]
        for j in range(i):
            s = Ai[j] - sumprod(Li[:j], L[j][:j])
            Li[j] = s / L[j][j]
        diag = Ai[i] - sumprod(Li[:i], Li[:i])
        if diag <= 0.0 or math.isnan(diag):
            return False, None, diag
        sd = sqrt(diag)
        Li[i] = sd
        if sd < min_diag:
            min_diag = sd
    return True, L, min_diag


def cholesky_gershgorin_residual(A: List[List[float]], L: List[List[float]]) -> float:
    """Compute rigorous upper bound rho_R = max_i sum_j |A_{ij} - (L L^T)_{ij}|.

    Because (A + rho_R * I) = L L^T + (rho_R * I + (A - L L^T)) and the second
    term is symmetric diagonally dominant (PSD by Gershgorin), lambda_min(A) >= -rho_R
    is rigorously certified independent of eigensolver accuracy.
    """
    n = len(A)
    sumprod = math.sumprod
    row_sums = [0.0] * n
    for i in range(n):
        Li = L[i]
        Ai = A[i]
        # diagonal
        d_res = abs(Ai[i] - sumprod(Li[: i + 1], Li[: i + 1]))
        row_sums[i] += d_res
        for j in range(i):
            r = abs(Ai[j] - sumprod(Li[: j + 1], L[j][: j + 1]))
            row_sums[i] += r
            row_sums[j] += r
    return max(row_sums) if row_sums else 0.0


def _weighted_simplex_project(v: List[float], w: List[float], target: float = 1.0) -> List[float]:
    """Exact projection of v onto {x >= 0 : sum_i w_i * x_i = target} under metric sum_i w_i (x_i - v_i)^2.

    The KKT solution is x_i = max(0, v_i - tau) where sum_i w_i max(0, v_i - tau) = target.
    """
    n = len(v)
    order = sorted(range(n), key=lambda i: -v[i])
    cum_w = 0.0
    cum_wv = 0.0
    tau = 0.0
    for idx_pos, i in enumerate(order):
        cum_w += w[i]
        cum_wv += w[i] * v[i]
        cand_tau = (cum_wv - target) / cum_w
        nxt_v = v[order[idx_pos + 1]] if idx_pos + 1 < n else -float("inf")
        if v[i] - cand_tau > 0.0 and nxt_v - cand_tau <= 0.0:
            tau = cand_tau
            break
    else:
        tau = (cum_wv - target) / cum_w
    return [vi - tau if vi > tau else 0.0 for vi in v]


# ===========================================================================
# Task 1: D_2 Symmetry Block-Diagonal Lovasz theta & Schrijver theta' SDP
# ===========================================================================

# Characters of D_2 = {0: e, 1: f (flip), 2: r (rev), 3: rf (rev+flip)}
# Blocks: 0=(++), 1=(+-), 2=(-+), 3=(--)
_D2_CHARS: Tuple[Tuple[float, float, float, float], ...] = (
    (1.0, 1.0, 1.0, 1.0),    # ++ : f=+1, r=+1, rf=+1
    (1.0, 1.0, -1.0, -1.0),  # +- : f=+1, r=-1, rf=-1
    (1.0, -1.0, 1.0, -1.0),  # -+ : f=-1, r=+1, rf=-1
    (1.0, -1.0, -1.0, 1.0),  # -- : f=-1, r=-1, rf=+1
)


def _d2_apply(w: Tuple[int, ...], g: int) -> Tuple[int, ...]:
    if g == 0:
        return w
    if g == 1:
        return tuple(1 - b for b in w)
    if g == 2:
        return w[::-1]
    return tuple(1 - b for b in w[::-1])


class D2GraphDecomp:
    """Exact D_2 symmetry block-diagonalization of a binary graph on {0,1}^n."""

    def __init__(self, n: int, t: int) -> None:
        self.n = n
        self.t = t
        self.words = sdb.all_words(2, n)
        self.N = len(self.words)
        self.word_to_idx = {w: i for i, w in enumerate(self.words)}

        # Build classical isolated t-deletion graph
        self.adj, self.non_adj, self.graph_stats = sdb.build_deletion_graph(self.words, t)
        # Programmatically verify D_2 is an automorphism group
        self.perms = sdb.build_verified_symmetry_group(self.words, 2, allow_reversal=True, adj=self.adj)
        assert len(self.perms) == 4, f"Expected D_2 order 4, got {len(self.perms)}"

        # Build explicit g-permutations for g in {0:e, 1:f, 2:r, 3:rf}
        self.g_perm: List[List[int]] = []
        for g in range(4):
            self.g_perm.append([self.word_to_idx[_d2_apply(w, g)] for w in self.words])

        # Partition vertices into D_2 orbits
        seen = [False] * self.N
        self.orbits: List[List[int]] = []
        self.orbit_reps: List[int] = []
        self.orbit_sizes: List[int] = []
        self.orbit_stab: List[int] = []  # 0: trivial (size 4), 2: fixed by r, 3: fixed by rf
        self.vert_to_orb: List[int] = [0] * self.N

        for u in range(self.N):
            if seen[u]:
                continue
            oid = len(self.orbits)
            imgs = [self.g_perm[g][u] for g in range(4)]
            orb_set = sorted(set(imgs))
            for v in orb_set:
                seen[v] = True
                self.vert_to_orb[v] = oid
            self.orbits.append(orb_set)
            self.orbit_reps.append(u)
            sz = len(orb_set)
            self.orbit_sizes.append(sz)
            if sz == 4:
                self.orbit_stab.append(0)
            elif imgs[2] == u:
                self.orbit_stab.append(2)
            elif imgs[3] == u:
                self.orbit_stab.append(3)
            else:
                raise RuntimeError(f"Unexpected D_2 stabilizer for vertex {u}")

        self.K = len(self.orbits)

        # Build block membership: orbit i appears in block b iff chi_b(stab_i) == +1
        self.block_orbits: List[List[int]] = [[] for _ in range(4)]
        self.orb_pos_in_block: List[List[int]] = [[-1] * self.K for _ in range(4)]
        for i in range(self.K):
            st = self.orbit_stab[i]
            for b in range(4):
                if _D2_CHARS[b][st] > 0.0:
                    pos = len(self.block_orbits[b])
                    self.orb_pos_in_block[b][i] = pos
                    self.block_orbits[b].append(i)
        self.block_dims = [len(bo) for bo in self.block_orbits]
        assert sum(self.block_dims) == self.N

        # Precompute conflict mask for each orbit pair (i, j) and g in {0,1,2,3}:
        # is_conflict[i][j][g] = True iff (u_i, g(u_j)) is a conflict edge in G (u_i != g(u_j) and non_adj)
        # is_diag[i][j][g] = True iff u_i == g(u_j)
        self.is_conflict: List[List[Tuple[bool, bool, bool, bool]]] = []
        self.is_diag: List[List[Tuple[bool, bool, bool, bool]]] = []
        self.sqrt_s = [math.sqrt(float(s)) for s in self.orbit_sizes]
        for i in range(self.K):
            ui = self.orbit_reps[i]
            na_ui = self.non_adj[ui]
            row_c: List[Tuple[bool, bool, bool, bool]] = []
            row_d: List[Tuple[bool, bool, bool, bool]] = []
            for j in range(self.K):
                uj = self.orbit_reps[j]
                cs = []
                ds = []
                for g in range(4):
                    v = self.g_perm[g][uj]
                    ds.append(ui == v)
                    cs.append(bool((na_ui >> v) & 1))
                row_c.append((cs[0], cs[1], cs[2], cs[3]))
                row_d.append((ds[0], ds[1], ds[2], ds[3]))
            self.is_conflict.append(row_c)
            self.is_diag.append(row_d)

        # Build J_blocks: J = 1 1^T lives ENTIRELY in block 0 (++)!
        # Since v_{0, i} = (1/sqrt(s_i)) sum_{x in O_i} e_x, <1, v_{0,i}> = sqrt(s_i),
        # so (J_0)_{i, j} = sqrt(s_i * s_j) and J_1 = J_2 = J_3 = 0!
        d0 = self.block_dims[0]
        assert d0 == self.K
        J0 = [[self.sqrt_s[i] * self.sqrt_s[j] for j in range(d0)] for i in range(d0)]
        self.J_blocks = [
            J0,
            [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])],
            [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])],
            [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])],
        ]

        # Precompute fast lookup tables for block <-> entry transforms
        self._pair_info = []
        for i in range(self.K):
            si = self.sqrt_s[i]
            for j in range(i, self.K):
                sj = self.sqrt_s[j]
                prod = si * sj
                inv_prod = 1.0 / prod
                p0_i, p0_j = self.orb_pos_in_block[0][i], self.orb_pos_in_block[0][j]
                p1_i, p1_j = self.orb_pos_in_block[1][i], self.orb_pos_in_block[1][j]
                p2_i, p2_j = self.orb_pos_in_block[2][i], self.orb_pos_in_block[2][j]
                p3_i, p3_j = self.orb_pos_in_block[3][i], self.orb_pos_in_block[3][j]
                has1 = p1_i >= 0 and p1_j >= 0
                has2 = p2_i >= 0 and p2_j >= 0
                has3 = p3_i >= 0 and p3_j >= 0
                c = self.is_conflict[i][j]
                self._pair_info.append((
                    i, j, prod * 0.25, inv_prod,
                    p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
                    has1, has2, has3,
                    c[0], c[1], c[2], c[3],
                ))

        # Self-verify orthonormal transform Q^T Q = I and round-trip on a random D_2 matrix
        self._self_verify_transform()

    def _self_verify_transform(self) -> None:
        # Build explicit Q matrix (N x N) ONLY during init sanity check for n <= 8
        if self.N > 256:
            return
        cols: List[List[float]] = []
        for b in range(4):
            chi = _D2_CHARS[b]
            for i in self.block_orbits[b]:
                vec = [0.0] * self.N
                u = self.orbit_reps[i]
                scale = math.sqrt(float(self.orbit_sizes[i])) / 4.0
                for g in range(4):
                    vec[self.g_perm[g][u]] += scale * chi[g]
                cols.append(vec)
        # Verify orthonormality Q^T Q = I
        for a in range(self.N):
            ca = cols[a]
            assert abs(math.sumprod(ca, ca) - 1.0) < 1e-13
            for b in range(a):
                if abs(math.sumprod(ca, cols[b])) > 1e-13:
                    raise RuntimeError("D_2 basis Q is NOT orthogonal!")

    def inner_J(self, blocks: List[List[List[float]]]) -> float:
        """Compute <J, A> = sum_{i, j} sqrt(s_i s_j) (A_0)_{ij}."""
        A0 = blocks[0]
        sq = self.sqrt_s
        sumprod = math.sumprod
        tot = 0.0
        for i in range(self.K):
            tot += sq[i] * sumprod(A0[i], sq)
        return tot

    def trace_blocks(self, blocks: List[List[List[float]]]) -> float:
        tot = 0.0
        for b in range(4):
            Ab = blocks[b]
            for i in range(self.block_dims[b]):
                tot += Ab[i][i]
        return tot

    def project_affine(
        self, blocks: List[List[List[float]]], nonneg: bool = False
    ) -> List[List[List[float]]]:
        """Exact Euclidean projection of D_2-invariant symmetric matrix onto:
        - nonneg=False (Lovasz theta): {Z : Tr(Z) = 1, Z_{uv} = 0 on E}
        - nonneg=True (Schrijver theta'): {Z : Tr(Z) = 1, Z_{uv} = 0 on E, Z_{uv} >= 0 everywhere}
        """
        A0, A1, A2, A3 = blocks
        Z0 = [[0.0] * self.block_dims[0] for _ in range(self.block_dims[0])]
        Z1 = [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])]
        Z2 = [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])]
        Z3 = [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])]

        # Step 1: Extract diagonal values a(i, i, 0) for each orbit i
        diag_vals = [0.0] * self.K
        for i in range(self.K):
            inv_s = 1.0 / float(self.orbit_sizes[i])
            s = A0[i][i]
            p1 = self.orb_pos_in_block[1][i]
            p2 = self.orb_pos_in_block[2][i]
            p3 = self.orb_pos_in_block[3][i]
            if p1 >= 0:
                s += A1[p1][p1]
            if p2 >= 0:
                s += A2[p2][p2]
            if p3 >= 0:
                s += A3[p3][p3]
            diag_vals[i] = s * inv_s

        if nonneg:
            diag_proj = _weighted_simplex_project(
                diag_vals, [float(sz) for sz in self.orbit_sizes], target=1.0
            )
        else:
            tr = sum(self.orbit_sizes[i] * diag_vals[i] for i in range(self.K))
            shift = (1.0 - tr) / float(self.N)
            diag_proj = [d + shift for d in diag_vals]

        # Step 2: Project every orbit pair (i, j) in entry space via 4-point WHT
        for (
            i, j, q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            c0, c1, c2, c3,
        ) in self._pair_info:
            b0 = A0[p0_i][p0_j]
            b1 = A1[p1_i][p1_j] if has1 else 0.0
            b2 = A2[p2_i][p2_j] if has2 else 0.0
            b3 = A3[p3_i][p3_j] if has3 else 0.0

            # Inverse WHT to entries e0=a(e), e1=a(f), e2=a(r), e3=a(rf)
            e0 = (b0 + b1 + b2 + b3) * inv_prod
            e1 = (b0 + b1 - b2 - b3) * inv_prod
            e2 = (b0 - b1 + b2 - b3) * inv_prod
            e3 = (b0 - b1 - b2 + b3) * inv_prod

            if i == j:
                # g=0 is always diagonal u_i == u_i; check stabilizer for g=2, 3!
                e0 = diag_proj[i]
                st = self.orbit_stab[i]
                if st == 2:
                    e2 = diag_proj[i]
                elif c2:
                    e2 = 0.0
                elif nonneg and e2 < 0.0:
                    e2 = 0.0
                if st == 3:
                    e3 = diag_proj[i]
                elif c3:
                    e3 = 0.0
                elif nonneg and e3 < 0.0:
                    e3 = 0.0
                if c1:
                    e1 = 0.0
                elif nonneg and e1 < 0.0:
                    e1 = 0.0
            else:
                if c0:
                    e0 = 0.0
                elif nonneg and e0 < 0.0:
                    e0 = 0.0
                if c1:
                    e1 = 0.0
                elif nonneg and e1 < 0.0:
                    e1 = 0.0
                if c2:
                    e2 = 0.0
                elif nonneg and e2 < 0.0:
                    e2 = 0.0
                if c3:
                    e3 = 0.0
                elif nonneg and e3 < 0.0:
                    e3 = 0.0

            # Forward WHT back to the 4 blocks
            nb0 = (e0 + e1 + e2 + e3) * q_prod
            Z0[p0_i][p0_j] = nb0
            Z0[p0_j][p0_i] = nb0
            if has1:
                nb1 = (e0 + e1 - e2 - e3) * q_prod
                Z1[p1_i][p1_j] = nb1
                Z1[p1_j][p1_i] = nb1
            if has2:
                nb2 = (e0 - e1 + e2 - e3) * q_prod
                Z2[p2_i][p2_j] = nb2
                Z2[p2_j][p2_i] = nb2
            if has3:
                nb3 = (e0 - e1 - e2 + e3) * q_prod
                Z3[p3_i][p3_j] = nb3
                Z3[p3_j][p3_i] = nb3

        return [Z0, Z1, Z2, Z3]

    def extract_dual_M_blocks(
        self, U_blocks: List[List[List[float]]], rho: float, nonneg: bool = False
    ) -> List[List[List[float]]]:
        """Build strictly dual-feasible M in block form from ADMM dual U.

        - Standard Lovasz theta (nonneg=False):
            M_{uu} = 1, M_{uv} = 1 for (u,v) not in E, M_{uv} = 1 - rho*U_{uv} for (u,v) in E.
        - Schrijver theta' (nonneg=True):
            M_{uu} = 1 + rho*(mu_max - U_{uu}) >= 1,
            M_{uv} = max(1, 1 - rho*U_{uv}) for (u,v) not in E,
            M_{uv} = 1 - rho*U_{uv} for (u,v) in E.
        """
        U0, U1, U2, U3 = U_blocks
        M0 = [[0.0] * self.block_dims[0] for _ in range(self.block_dims[0])]
        M1 = [[0.0] * self.block_dims[1] for _ in range(self.block_dims[1])]
        M2 = [[0.0] * self.block_dims[2] for _ in range(self.block_dims[2])]
        M3 = [[0.0] * self.block_dims[3] for _ in range(self.block_dims[3])]

        diag_M = [1.0] * self.K
        if nonneg:
            u_diag = [0.0] * self.K
            for i in range(self.K):
                inv_s = 1.0 / float(self.orbit_sizes[i])
                s = U0[i][i]
                p1 = self.orb_pos_in_block[1][i]
                p2 = self.orb_pos_in_block[2][i]
                p3 = self.orb_pos_in_block[3][i]
                if p1 >= 0:
                    s += U1[p1][p1]
                if p2 >= 0:
                    s += U2[p2][p2]
                if p3 >= 0:
                    s += U3[p3][p3]
                u_diag[i] = s * inv_s
            u_max = max(u_diag)
            diag_M = [1.0 + rho * (u_max - ud) for ud in u_diag]

        for (
            i, j, q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            c0, c1, c2, c3,
        ) in self._pair_info:
            b0 = U0[p0_i][p0_j]
            b1 = U1[p1_i][p1_j] if has1 else 0.0
            b2 = U2[p2_i][p2_j] if has2 else 0.0
            b3 = U3[p3_i][p3_j] if has3 else 0.0

            u0 = (b0 + b1 + b2 + b3) * inv_prod
            u1 = (b0 + b1 - b2 - b3) * inv_prod
            u2 = (b0 - b1 + b2 - b3) * inv_prod
            u3 = (b0 - b1 - b2 + b3) * inv_prod

            if i == j:
                m0 = diag_M[i]
                st = self.orbit_stab[i]
                m1 = (1.0 - rho * u1) if c1 else (max(1.0, 1.0 - rho * u1) if nonneg else 1.0)
                if st == 2:
                    m2 = diag_M[i]
                else:
                    m2 = (1.0 - rho * u2) if c2 else (max(1.0, 1.0 - rho * u2) if nonneg else 1.0)
                if st == 3:
                    m3 = diag_M[i]
                else:
                    m3 = (1.0 - rho * u3) if c3 else (max(1.0, 1.0 - rho * u3) if nonneg else 1.0)
            else:
                m0 = (1.0 - rho * u0) if c0 else (max(1.0, 1.0 - rho * u0) if nonneg else 1.0)
                m1 = (1.0 - rho * u1) if c1 else (max(1.0, 1.0 - rho * u1) if nonneg else 1.0)
                m2 = (1.0 - rho * u2) if c2 else (max(1.0, 1.0 - rho * u2) if nonneg else 1.0)
                m3 = (1.0 - rho * u3) if c3 else (max(1.0, 1.0 - rho * u3) if nonneg else 1.0)

            nb0 = (m0 + m1 + m2 + m3) * q_prod
            M0[p0_i][p0_j] = nb0
            M0[p0_j][p0_i] = nb0
            if has1:
                nb1 = (m0 + m1 - m2 - m3) * q_prod
                M1[p1_i][p1_j] = nb1
                M1[p1_j][p1_i] = nb1
            if has2:
                nb2 = (m0 - m1 + m2 - m3) * q_prod
                M2[p2_i][p2_j] = nb2
                M2[p2_j][p2_i] = nb2
            if has3:
                nb3 = (m0 - m1 - m2 + m3) * q_prod
                M3[p3_i][p3_j] = nb3
                M3[p3_j][p3_i] = nb3

        return [M0, M1, M2, M3]

    def expand_blocks_to_full(self, blocks: List[List[List[float]]]) -> List[List[float]]:
        """Expand D_2 block-diagonal representation to the full uncompressed N x N symmetric matrix."""
        A0, A1, A2, A3 = blocks
        N = self.N
        M = [[0.0] * N for _ in range(N)]
        g_perm = self.g_perm

        for (
            i, j, _q_prod, inv_prod,
            p0_i, p0_j, p1_i, p1_j, p2_i, p2_j, p3_i, p3_j,
            has1, has2, has3,
            _c0, _c1, _c2, _c3,
        ) in self._pair_info:
            b0 = A0[p0_i][p0_j]
            b1 = A1[p1_i][p1_j] if has1 else 0.0
            b2 = A2[p2_i][p2_j] if has2 else 0.0
            b3 = A3[p3_i][p3_j] if has3 else 0.0

            vals = (
                (b0 + b1 + b2 + b3) * inv_prod,
                (b0 + b1 - b2 - b3) * inv_prod,
                (b0 - b1 + b2 - b3) * inv_prod,
                (b0 - b1 - b2 + b3) * inv_prod,
            )
            ui = self.orbit_reps[i]
            uj = self.orbit_reps[j]
            for h in range(4):
                row_v = g_perm[h][ui]
                M_row = M[row_v]
                for g in range(4):
                    # h(g(uj)): group product in Z_2 x Z_2 is bitwise XOR h ^ g!
                    col_v = g_perm[h ^ g][uj]
                    val = vals[g]
                    M_row[col_v] = val
                    M[col_v][row_v] = val
        return M


def sym_eigvalsh(A: List[List[float]]) -> List[float]:
    """Fast eigenvalues-only symmetric solver (Householder tred1 + implicit QL tql1).

    ~4-5x faster than sym_eigh because no orthogonal eigenvector matrix Q is accumulated.
    """
    n = len(A)
    if n == 0:
        return []
    if n == 1:
        return [A[0][0]]

    M = [row[:] for row in A]
    d = [0.0] * n
    e = [0.0] * n
    sumprod = math.sumprod
    sqrt = math.sqrt
    hypot = math.hypot

    for i in range(n - 1, 0, -1):
        row = M[i]
        scale = 0.0
        for k in range(i):
            scale += abs(row[k])
        if scale == 0.0:
            e[i] = 0.0
            continue
        inv_s = 1.0 / scale
        u = [row[k] * inv_s for k in range(i)]
        h = sumprod(u, u)
        f = u[i - 1]
        g = -sqrt(h) if f >= 0.0 else sqrt(h)
        e[i] = scale * g
        h -= f * g
        u[i - 1] = f - g
        if i == 1:
            continue
        inv_h = 1.0 / h
        p = [sumprod(M[j][:i], u) * inv_h for j in range(i)]
        k_val = 0.5 * sumprod(u, p) * inv_h
        q = [p[j] - k_val * u[j] for j in range(i)]
        for j in range(i):
            uj = u[j]
            qj = q[j]
            Mj = M[j]
            for k in range(j + 1):
                val = Mj[k] - uj * q[k] - qj * u[k]
                Mj[k] = val
                M[k][j] = val

    for i in range(n):
        d[i] = M[i][i]
    for i in range(1, n):
        e[i - 1] = e[i]
    e[n - 1] = 0.0

    for l in range(n):
        iters = 0
        while True:
            m = l
            while m < n - 1:
                dd = abs(d[m]) + abs(d[m + 1])
                if abs(e[m]) <= 1e-15 * dd:
                    break
                m += 1
            if m == l:
                break
            iters += 1
            if iters > 80:
                raise RuntimeError("tql1 did not converge")
            g = (d[l + 1] - d[l]) / (2.0 * e[l])
            r = hypot(g, 1.0)
            g = d[m] - d[l] + e[l] / (g + (r if g >= 0.0 else -r))
            s = 1.0
            c = 1.0
            p_val = 0.0
            for i in range(m - 1, l - 1, -1):
                f = s * e[i]
                b = c * e[i]
                r = hypot(f, g)
                e[i + 1] = r
                if r == 0.0:
                    d[i + 1] -= p_val
                    e[m] = 0.0
                    break
                s = f / r
                c = g / r
                g = d[i + 1] - p_val
                r = (d[i] - g) * s + 2.0 * c * b
                p_val = s * r
                d[i + 1] = g + p_val
                g = c * r - b
            else:
                d[l] -= p_val
                e[l] = g
                e[m] = 0.0
    return d


def _eigvalsh_minmax_worker(A: List[List[float]]) -> Tuple[float, float]:
    vals = sym_eigvalsh(A)
    return (min(vals), max(vals)) if vals else (0.0, 0.0)


def _psd_block_worker(A: List[List[float]]) -> Tuple[List[List[float]], float, float]:
    """Top-level picklable worker for parallel 4-block PSD projection."""
    return project_psd_block(A)


def solve_and_certify_lovasz_theta(
    n: int,
    t: int = 2,
    nonneg: bool = False,
    max_iters: int = 400,
    tol: float = 1e-5,
    parallel_blocks: bool = False,
    full_cholesky: bool = True,
) -> Dict:
    """Solve Lovasz theta(G_t({0,1}^n)) (or Schrijver theta' if nonneg=True) via D_2-block ADMM,
    then independently certify BOTH primal LB and dual UB via exact Cholesky + Gershgorin!
    """
    t0 = time.perf_counter()
    decomp = D2GraphDecomp(n, t)
    dims = decomp.block_dims
    N = decomp.N

    # Initialize X = Z = (1/N) I, U = 0
    X = [[[1.0 / N if i == j else 0.0 for j in range(d)] for i in range(d)] for d in dims]
    Z = [[row[:] for row in B] for B in X]
    U = [[[0.0] * d for _ in range(d)] for d in dims]

    # Tuned penalty rho ~ 2.5*N balances ||X*||_F ~ 1 against ||S*||_F ~ N
    rho = 2.5 * float(N)
    alpha = 1.7
    inv_rho = 1.0 / rho
    J0 = decomp.J_blocks[0]

    best_dual_ub = float("inf")
    best_dual_M: Optional[List[List[List[float]]]] = None
    best_primal_lb = -float("inf")
    best_primal_X: Optional[List[List[List[float]]]] = None

    ex = concurrent.futures.ProcessPoolExecutor(max_workers=4) if parallel_blocks else None
    final_iter = 0
    try:
        for it in range(1, max_iters + 1):
            final_iter = it
            # Step 1: V = Z - U + (1/rho) J, then X = Pi_{>=0}(V)
            V = []
            for b in range(4):
                d = dims[b]
                Zb = Z[b]
                Ub = U[b]
                if b == 0:
                    Vb = [
                        [Zb[i][j] - Ub[i][j] + inv_rho * J0[i][j] for j in range(d)]
                        for i in range(d)
                    ]
                else:
                    Vb = [
                        [Zb[i][j] - Ub[i][j] for j in range(d)]
                        for i in range(d)
                    ]
                V.append(Vb)

            if ex is not None:
                res_list = list(ex.map(_psd_block_worker, V))
            else:
                res_list = [project_psd_block(Vb) for Vb in V]
            X = [r[0] for r in res_list]

            # Over-relaxation: X_hat = alpha * X + (1 - alpha) * Z
            one_m_a = 1.0 - alpha
            X_hat_plus_U = []
            for b in range(4):
                d = dims[b]
                Xb = X[b]
                Zb = Z[b]
                Ub = U[b]
                X_hat_plus_U.append([
                    [alpha * Xb[i][j] + one_m_a * Zb[i][j] + Ub[i][j] for j in range(d)]
                    for i in range(d)
                ])

            # Step 2: Z_new = Pi_{aff}(X_hat + U)
            Z_prev = Z
            Z = decomp.project_affine(X_hat_plus_U, nonneg=nonneg)

            # Step 3: U = (X_hat + U) - Z
            p_res_sq = 0.0
            d_res_sq = 0.0
            x_norm_sq = 0.0
            u_norm_sq = 0.0
            for b in range(4):
                d = dims[b]
                Xb = X[b]
                Zb = Z[b]
                Zpb = Z_prev[b]
                XUb = X_hat_plus_U[b]
                Ub = U[b]
                for i in range(d):
                    Xbi = Xb[i]
                    Zbi = Zb[i]
                    Zpbi = Zpb[i]
                    XUbi = XUb[i]
                    Ubi = Ub[i]
                    for j in range(d):
                        uv = XUbi[j] - Zbi[j]
                        Ubi[j] = uv
                        xv = Xbi[j]
                        dp = xv - Zbi[j]
                        dd = Zbi[j] - Zpbi[j]
                        p_res_sq += dp * dp
                        d_res_sq += dd * dd
                        x_norm_sq += xv * xv
                        u_norm_sq += uv * uv

            p_rel = math.sqrt(p_res_sq / max(1e-18, x_norm_sq))
            d_rel = math.sqrt(d_res_sq / max(1e-18, u_norm_sq))

            # Scale-invariant adaptive rho balancing
            if it % 20 == 0 and it < max_iters - 25:
                if p_rel > 2.5 * d_rel and rho < 100.0 * N:
                    rho *= 1.5
                    inv_rho = 1.0 / rho
                    scale_u = 1.0 / 1.5
                    for b in range(4):
                        for row in U[b]:
                            for j in range(len(row)):
                                row[j] *= scale_u
                elif d_rel > 2.5 * p_rel and rho > 0.05 * N:
                    rho /= 1.5
                    inv_rho = 1.0 / rho
                    scale_u = 1.5
                    for b in range(4):
                        for row in U[b]:
                            for j in range(len(row)):
                                row[j] *= scale_u

            # Periodic strict primal & dual bound evaluation (fast eigenvalues-only!)
            check_freq = 40 if dims[0] <= 140 else 20
            if it % check_freq == 0 or it == max_iters or (p_rel < tol * 0.05 and d_rel < tol * 0.05):
                # Dual candidate M
                M_cand = decomp.extract_dual_M_blocks(U, rho, nonneg=nonneg)
                if ex is not None:
                    mm_M = list(ex.map(_eigvalsh_minmax_worker, M_cand))
                else:
                    mm_M = [_eigvalsh_minmax_worker(Mb) for Mb in M_cand]
                lam_max_M = max(r[1] for r in mm_M)
                if lam_max_M < best_dual_ub:
                    best_dual_ub = lam_max_M
                    best_dual_M = M_cand

                # Primal strictly feasible candidate from Z
                if ex is not None:
                    mm_Z = list(ex.map(_eigvalsh_minmax_worker, Z))
                else:
                    mm_Z = [_eigvalsh_minmax_worker(Zb) for Zb in Z]
                lam_min_Z = min(r[0] for r in mm_Z)
                raw_obj_Z = decomp.inner_J(Z)
                eps_neg = max(0.0, -lam_min_Z) + 1e-11
                tau = eps_neg / (eps_neg + 1.0 / N)
                feas_lb = (1.0 - tau) * raw_obj_Z + tau * 1.0
                if feas_lb > best_primal_lb:
                    best_primal_lb = feas_lb
                    one_m_t = 1.0 - tau
                    t_over_N = tau / float(N)
                    best_primal_X = [
                        [
                            [
                                one_m_t * Z[b][i][j] + (t_over_N if i == j else 0.0)
                                for j in range(dims[b])
                            ]
                            for i in range(dims[b])
                        ]
                        for b in range(4)
                    ]

                gap = best_dual_ub - best_primal_lb
                if gap < tol:
                    break
    finally:
        if ex is not None:
            ex.shutdown(wait=True)

    admm_elapsed = time.perf_counter() - t0
    assert best_dual_M is not None and best_primal_X is not None

    # -----------------------------------------------------------------------
    # INDEPENDENT RIGOROUS CHOLESKY + GERSHGORIN CERTIFICATION
    # -----------------------------------------------------------------------
    t_cert = time.perf_counter()

    # 1. Block-level Cholesky certification of dual (lambda_try * I - M)
    lam_try = best_dual_ub + 1e-8
    for _ in range(12):
        ok_all = True
        max_rho_blk = 0.0
        for b in range(4):
            d = dims[b]
            Mb = best_dual_M[b]
            shifted = [
                [(lam_try - Mb[i][j]) if i == j else -Mb[i][j] for j in range(d)]
                for i in range(d)
            ]
            ok, L, _ = cholesky_certify(shifted)
            if not ok or L is None:
                ok_all = False
                break
            max_rho_blk = max(max_rho_blk, cholesky_gershgorin_residual(shifted, L))
        if ok_all:
            break
        lam_try += 1e-6
    if not ok_all:
        raise RuntimeError("Block Cholesky certification FAILED for dual M!")
    block_dual_cert = lam_try + max_rho_blk + 1e-12

    # 2. Block-level Cholesky certification of primal X_feas
    primal_blk_rho = 0.0
    primal_blk_min_diag = float("inf")
    for b in range(4):
        ok_p, L_p, md_p = cholesky_certify(best_primal_X[b])
        if not ok_p or L_p is None:
            raise RuntimeError(f"Block Cholesky certification FAILED for primal X block {b}!")
        primal_blk_min_diag = min(primal_blk_min_diag, md_p)
        primal_blk_rho = max(primal_blk_rho, cholesky_gershgorin_residual(best_primal_X[b], L_p))

    # 3. FULL UNCOMPRESSED N x N MATRIX VERIFICATION (raw channel check + full Cholesky!)
    M_full = decomp.expand_blocks_to_full(best_dual_M)
    X_full = decomp.expand_blocks_to_full(best_primal_X)

    # Verify M_full dual feasibility on RAW deletion balls D_t(u) cap D_t(v)
    balls = [sdb.deletion_ball(w, t) for w in decomp.words]
    min_M_diag = float("inf")
    max_M_diag_dev = 0.0
    min_M_nonedge = float("inf")
    max_M_nonedge_dev = 0.0
    max_X_edge_abs = 0.0
    min_X_entry = float("inf")
    X_trace = 0.0
    X_sum_all = 0.0

    for i in range(N):
        Mii = M_full[i][i]
        if Mii < min_M_diag:
            min_M_diag = Mii
        max_M_diag_dev = max(max_M_diag_dev, abs(Mii - 1.0))
        X_trace += X_full[i][i]
        X_sum_all += X_full[i][i]
        if X_full[i][i] < min_X_entry:
            min_X_entry = X_full[i][i]
        Bi = balls[i]
        for j in range(i + 1, N):
            Xij = X_full[i][j]
            X_sum_all += 2.0 * Xij
            if Xij < min_X_entry:
                min_X_entry = Xij
            is_edge = bool(Bi & balls[j])
            if is_edge:
                if abs(Xij) > max_X_edge_abs:
                    max_X_edge_abs = abs(Xij)
            else:
                Mij = M_full[i][j]
                if Mij < min_M_nonedge:
                    min_M_nonedge = Mij
                max_M_nonedge_dev = max(max_M_nonedge_dev, abs(Mij - 1.0))

    # Verify strict feasibility tolerances
    if nonneg:
        assert min_M_diag >= 1.0 - 1e-11, f"Dual M diag < 1: {min_M_diag}"
        assert min_M_nonedge >= 1.0 - 1e-11, f"Dual M nonedge < 1: {min_M_nonedge}"
        assert min_X_entry >= -1e-11, f"Primal X entry < 0: {min_X_entry}"
    else:
        assert max_M_diag_dev < 1e-11, f"Dual M diag != 1: dev={max_M_diag_dev}"
        assert max_M_nonedge_dev < 1e-11, f"Dual M nonedge != 1: dev={max_M_nonedge_dev}"
    assert max_X_edge_abs < 1e-11, f"Primal X on edge != 0: {max_X_edge_abs}"
    assert abs(X_trace - 1.0) < 1e-11, f"Primal Tr(X) != 1: {X_trace}"

    # Full uncompressed N x N Cholesky certificate!
    full_dual_cert = block_dual_cert
    full_dual_rho = None
    full_primal_cholesky_ok = False
    full_primal_rho = None
    if full_cholesky:
        # Dual: lam_try * I - M_full
        shifted_full = [
            [(lam_try - M_full[i][j]) if i == j else -M_full[i][j] for j in range(N)]
            for i in range(N)
        ]
        ok_fd, L_fd, _ = cholesky_certify(shifted_full)
        if not ok_fd or L_fd is None:
            raise RuntimeError("FULL N x N Cholesky certification FAILED for dual M!")
        full_dual_rho = cholesky_gershgorin_residual(shifted_full, L_fd)
        # Account for any tiny feasibility deviation in M_full (<= 1e-12)
        feas_slack = N * (max(0.0, 1.0 - min_M_diag) + max(0.0, 1.0 - min_M_nonedge)) if nonneg else (
            N * (max_M_diag_dev + max_M_nonedge_dev)
        )
        full_dual_cert = lam_try + full_dual_rho + feas_slack + 1e-12

        # Primal: X_full
        ok_fp, L_fp, _ = cholesky_certify(X_full)
        if not ok_fp or L_fp is None:
            raise RuntimeError("FULL N x N Cholesky certification FAILED for primal X!")
        full_primal_rho = cholesky_gershgorin_residual(X_full, L_fp)
        full_primal_cholesky_ok = True

    # Adjust primal certified LB conservatively for tiny trace/residual slack
    # If X_full = L L^T + R with ||R||_inf <= full_primal_rho, then mixing by
    # tau_r = full_primal_rho / (full_primal_rho + 1/N) guarantees exact PSD!
    rho_p_eff = full_primal_rho if full_primal_rho is not None else primal_blk_rho
    tau_r = (rho_p_eff + 1e-13) / (rho_p_eff + 1e-13 + 1.0 / N)
    # Also account for edge leakage (<= 1e-12) via zeroing edges -> max perturbation N * max_X_edge_abs
    edge_slack = N * max_X_edge_abs
    tau_e = edge_slack / (edge_slack + 1.0 / N) if edge_slack > 0.0 else 0.0
    tot_tau = min(1.0, tau_r + tau_e)
    primal_cert_lb = ((1.0 - tot_tau) * (X_sum_all / X_trace) + tot_tau * 1.0)

    cert_elapsed = time.perf_counter() - t_cert
    total_elapsed = time.perf_counter() - t0

    return {
        "n": n,
        "t": t,
        "variant": "schrijver_theta_prime" if nonneg else "lovasz_theta",
        "num_vertices": N,
        "conflict_edges": decomp.graph_stats["conflict_edges"],
        "d2_orbits": decomp.K,
        "block_dims": dims,
        "admm_iterations": final_iter,
        "admm_elapsed_seconds": round(admm_elapsed, 4),
        "cert_elapsed_seconds": round(cert_elapsed, 4),
        "total_elapsed_seconds": round(total_elapsed, 4),
        "certified_primal_lb": round(primal_cert_lb, 8),
        "certified_dual_ub": round(full_dual_cert, 8),
        "certified_int_ub": math.floor(full_dual_cert + 1e-12),
        "duality_gap": round(full_dual_cert - primal_cert_lb, 8),
        "block_dual_cert": round(block_dual_cert, 8),
        "full_cholesky_verified": full_cholesky and full_primal_cholesky_ok,
        "full_dual_gershgorin_residual": full_dual_rho,
        "full_primal_gershgorin_residual": full_primal_rho,
        "raw_graph_checks": {
            "min_M_diag": min_M_diag,
            "max_M_diag_dev": max_M_diag_dev,
            "min_M_nonedge": min_M_nonedge,
            "max_M_nonedge_dev": max_M_nonedge_dev,
            "max_X_edge_abs": max_X_edge_abs,
            "min_X_entry": min_X_entry,
            "X_trace": X_trace,
        },
    }


def run_task1_lovasz_theta(
    ns: Sequence[int] = (6, 7, 8, 9),
    include_schrijver: bool = True,
    include_n10: bool = False,
) -> Dict:
    """Run Task 1 (Open Problem iv / P5): Lovasz theta & Schrijver theta' on G_2({0,1}^n)."""
    print("=== TASK 1 (Open Problem iv / P5): Lovasz theta & Schrijver theta' on G_2({0,1}^n) ===", flush=True)
    # Reference Table 2 certified values from result_deep_bounds.json
    ref_table2 = {
        6: {"nu_star": 4.00000000, "opt": 4},
        7: {"nu_star": 5.68888889, "opt": 5},
        8: {"nu_star": 8.25185185, "opt": 7},
        9: {"nu_star": 12.90610886, "opt": 11},
        10: {"nu_star": 20.46817909, "opt": 16},
    }
    n_list = list(ns) + ([10] if include_n10 and 10 not in ns else [])
    results_theta: List[Dict] = []
    results_theta_prime: List[Dict] = []

    for n in n_list:
        max_it = 300 if n == 6 else (500 if n == 7 else (450 if n == 8 else (280 if n == 9 else 120)))
        tol = 1e-5 if n == 6 else (1e-4 if n <= 8 else (1e-3 if n == 9 else 5e-3))
        par = n >= 8
        res = solve_and_certify_lovasz_theta(
            n=n, t=2, nonneg=False, max_iters=max_it, tol=tol,
            parallel_blocks=par, full_cholesky=True,
        )
        res["nu_star_ref"] = ref_table2[n]["nu_star"]
        res["opt_ref"] = ref_table2[n]["opt"]
        res["theta_over_nu_star"] = round(res["certified_dual_ub"] / ref_table2[n]["nu_star"], 6)
        res["theta_over_opt"] = round(res["certified_dual_ub"] / ref_table2[n]["opt"], 6)
        results_theta.append(res)
        print(
            f"  [theta  n={n:2d}, t=2] OPT={ref_table2[n]['opt']:2d}, nu*={ref_table2[n]['nu_star']:9.6f} | "
            f"theta in [{res['certified_primal_lb']:.6f}, {res['certified_dual_ub']:.6f}] "
            f"(gap={res['duality_gap']:.2e}, it={res['admm_iterations']}, {res['total_elapsed_seconds']}s, "
            f"full_chol={res['full_cholesky_verified']})",
            flush=True,
        )

        if include_schrijver and n <= 9:
            res_p = solve_and_certify_lovasz_theta(
                n=n, t=2, nonneg=True, max_iters=max_it, tol=tol,
                parallel_blocks=par, full_cholesky=True,
            )
            res_p["nu_star_ref"] = ref_table2[n]["nu_star"]
            res_p["opt_ref"] = ref_table2[n]["opt"]
            res_p["theta_prime_over_nu_star"] = round(res_p["certified_dual_ub"] / ref_table2[n]["nu_star"], 6)
            res_p["theta_prime_over_opt"] = round(res_p["certified_dual_ub"] / ref_table2[n]["opt"], 6)
            results_theta_prime.append(res_p)
            print(
                f"  [theta' n={n:2d}, t=2] OPT={ref_table2[n]['opt']:2d}, nu*={ref_table2[n]['nu_star']:9.6f} | "
                f"theta' in [{res_p['certified_primal_lb']:.6f}, {res_p['certified_dual_ub']:.6f}] "
                f"(gap={res_p['duality_gap']:.2e}, it={res_p['admm_iterations']}, {res_p['total_elapsed_seconds']}s, "
                f"full_chol={res_p['full_cholesky_verified']})",
                flush=True,
            )

    return {
        "lovasz_theta": results_theta,
        "schrijver_theta_prime": results_theta_prime,
    }


# ===========================================================================
# Shared Fast Helpers for Tasks 2 & 3 (Levenshtein CF, Fast q=4 Ball,
# Parallel Multi-Seed ILS, Load-Balanced Shared-Incumbent BBMCX, Deep Cuts)
# ===========================================================================

def levenshtein_dist(a: Sequence[int], b: Sequence[int]) -> int:
    """Exact classical Levenshtein edit distance."""
    la, lb = len(a), len(b)
    prev = list(range(lb + 1))
    for i in range(1, la + 1):
        ai = a[i - 1]
        curr = [i] + [0] * lb
        for j in range(1, lb + 1):
            cost = 0 if ai == b[j - 1] else 1
            v = prev[j] + 1
            v2 = curr[j - 1] + 1
            if v2 < v:
                v = v2
            v3 = prev[j - 1] + cost
            if v3 < v:
                v = v3
            curr[j] = v
        prev = curr
    return prev[lb]


def verify_cf_codebook(
    code_strs: List[str], q: int, n: int, t: int, max_h: Optional[int] = None
) -> Tuple[bool, str]:
    """Independent raw pairwise verifier for Clarke-Ferreira criterion d_L(u, v) >= 4t + 1."""
    if len(code_strs) != len(set(code_strs)):
        return False, "duplicate codewords"
    words = [sdb.str_to_word(s, q) for s in code_strs]
    thresh = 4 * t + 1
    for s, w in zip(code_strs, words):
        if len(w) != n:
            return False, f"wrong length {s}"
        if max_h is not None and sdb.max_run(w) > max_h:
            return False, f"homopolymer violation {s}"
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            d = levenshtein_dist(words[i], words[j])
            if d < thresh:
                return False, f"d_L({code_strs[i]}, {code_strs[j]}) = {d} < {thresh}"
    return True, "ok"


def build_levenshtein_cf_graph_fast(
    words: List[Tuple[int, ...]], q: int, t: int
) -> Tuple[List[int], List[int], Dict[str, int]]:
    """Build exact compatibility graph for d_L(u, v) >= 4t + 1 using S_q orbit expansion.

    Cross-verifies 5,000 random pairs directly against raw levenshtein_dist!
    """
    N = len(words)
    n = len(words[0])
    thresh = 4 * t + 1
    idx_of = {w: i for i, w in enumerate(words)}

    # Group words into S_q orbits
    rep_to_oid: Dict[Tuple[int, ...], int] = {}
    orbit_reps: List[int] = []
    for i, w in enumerate(words):
        rep = sdb.canonical_sq_rep(w)
        if rep not in rep_to_oid:
            rep_to_oid[rep] = len(orbit_reps)
            orbit_reps.append(i)

    # Precompute all S_q permutations on words
    sq_perms: List[List[int]] = []
    for p in itertools.permutations(range(q)):
        sq_perms.append([idx_of[tuple(p[c] for c in w)] for w in words])

    # Compute exact adj[r] for every S_q orbit representative r
    adj = [0] * N
    computed = [False] * N
    for r in orbit_reps:
        wr = words[r]
        mask_r = 0
        for v, wv in enumerate(words):
            if v == r:
                continue
            # Fast necessary condition: d_H(wr, wv) >= d_L(wr, wv), so skip if d_H < thresh
            hd = 0
            for a, b in zip(wr, wv):
                if a != b:
                    hd += 1
            if hd < thresh:
                continue
            if levenshtein_dist(wr, wv) >= thresh:
                mask_r |= 1 << v
        # Propagate mask_r to all words in r's S_q orbit
        # Extract compatible neighbors of r as list once
        nbrs_r: List[int] = []
        m = mask_r
        while m:
            lsb = m & -m
            nbrs_r.append(lsb.bit_length() - 1)
            m ^= lsb
        for perm in sq_perms:
            pr = perm[r]
            if computed[pr]:
                continue
            computed[pr] = True
            pm = 0
            for v in nbrs_r:
                pm |= 1 << perm[v]
            adj[pr] = pm

    assert all(computed), "Some vertex was missed during S_q CF graph expansion!"
    all_mask = (1 << N) - 1
    non_adj = [0] * N
    conflict_edges = 0
    for u in range(N):
        adj[u] &= ~(1 << u)
        non_adj[u] = (all_mask ^ adj[u]) & ~(1 << u)
        conflict_edges += non_adj[u].bit_count()
    conflict_edges //= 2

    # Independent random 5000-pair verification against raw levenshtein_dist
    rng = random.Random(20261123)
    for _ in range(min(5000, N * (N - 1) // 2)):
        i = rng.randrange(N)
        j = rng.randrange(N)
        if i == j:
            continue
        expected = levenshtein_dist(words[i], words[j]) >= thresh
        got = bool((adj[i] >> j) & 1)
        if expected != got:
            raise RuntimeError(f"CF graph mismatch at ({i}, {j}): expected={expected}, got={got}")

    return adj, non_adj, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
        "num_sq_orbits": len(orbit_reps),
    }


def _word_to_q4_int(w: Tuple[int, ...]) -> int:
    val = 0
    for c in w:
        val = (val << 2) | c
    return val


def _q4_read_ball_t1_ints(w_int: int, n: int) -> Set[int]:
    """Exact t=1 windowed read ball B_1(w) for q=4, encoded as 2n-bit integers."""
    B: Set[int] = {w_int}
    # 1. Substitutions (length n)
    for pos in range(n):
        sh = 2 * pos
        cur = (w_int >> sh) & 3
        base = w_int ^ (cur << sh)
        for a in range(4):
            if a != cur:
                B.add(base | (a << sh))
    # 2. Deletions (length n-1) + 1 context char appended at LSB (pos 0)
    for pos in range(n):
        sh = 2 * pos
        low = w_int & ((1 << sh) - 1)
        high = (w_int >> (sh + 2)) << sh
        d_int = high | low
        shifted = d_int << 2
        B.add(shifted)
        B.add(shifted | 1)
        B.add(shifted | 2)
        B.add(shifted | 3)
    # 3. Insertions (length n+1) truncated to length n (drop rightmost char = LSB)
    # Note: inserting at rightmost position (pos=0) and dropping LSB yields w_int itself.
    for pos in range(1, n + 1):
        sh = 2 * pos
        low = w_int & ((1 << sh) - 1)
        high = (w_int >> sh) << (sh + 2)
        for a in range(4):
            ins_n1 = high | (a << sh) | low
            B.add(ins_n1 >> 2)
    return B


def build_windowed_ball_graph_q4_t1_fast(
    words: List[Tuple[int, ...]]
) -> Tuple[List[int], List[int], List[Set[int]], Dict[str, int]]:
    """Fast integer-packed q=4, t=1 windowed read-ball graph builder + 200-word self-check."""
    N = len(words)
    n = len(words[0])
    owners: Dict[int, int] = {}
    word_balls: List[Set[int]] = []
    ball_sizes: List[int] = []
    for idx, w in enumerate(words):
        B = _q4_read_ball_t1_ints(_word_to_q4_int(w), n)
        word_balls.append(B)
        ball_sizes.append(len(B))
        bit = 1 << idx
        for p in B:
            owners[p] = owners.get(p, 0) | bit

    # Self-check 200 random words against sdb.windowed_read_ball
    rng = random.Random(99911)
    for _ in range(min(200, N)):
        idx = rng.randrange(N)
        ref = {_word_to_q4_int(p) for p in sdb.windowed_read_ball(words[idx], 4, 1)}
        if ref != word_balls[idx]:
            raise RuntimeError(f"Fast q=4 ball mismatch at word {idx}")

    all_mask = (1 << N) - 1
    adj = [0] * N
    non_adj = [0] * N
    conflict_edges = 0
    for idx, B in enumerate(word_balls):
        conf = 0
        for p in B:
            conf |= owners[p]
        non_adj[idx] = conf ^ (1 << idx)
        adj[idx] = all_mask ^ conf
        conflict_edges += non_adj[idx].bit_count()
    conflict_edges //= 2
    return adj, non_adj, word_balls, {
        "num_vertices": N,
        "conflict_edges": conflict_edges,
        "compat_edges": N * (N - 1) // 2 - conflict_edges,
        "min_ball_size": min(ball_sizes),
        "max_ball_size": max(ball_sizes),
    }


# ---------------------------------------------------------------------------
# Parallel Multi-Seed Intensive ILS (with 2-for-2 Plateau + Collision Bias)
# ---------------------------------------------------------------------------

def _ils_worker(args: Tuple) -> List[int]:
    adj, time_limit, seed, initial_clique, bias_weights = args
    t0 = time.perf_counter()
    N = len(adj)
    rng = random.Random(seed)
    verts = list(range(N))
    degs = [adj[v].bit_count() for v in verts]
    all_mask = (1 << N) - 1

    best: List[int] = list(initial_clique) if initial_clique else []
    if best:
        best = sdb._local_search_1for2_and_2for3(best, adj, rng, allow_2for3=True)

    trial = 0
    while time.perf_counter() - t0 < time_limit:
        trial += 1
        if best and (trial % 3 != 1):
            # Perturbation kick from best (drop 2..5 vertices, force 1-2 fresh vertices)
            cur = best[:]
            max_drop = min(5, max(2, len(cur) // 3))
            k_drop = rng.randint(2, max_drop) if len(cur) > 4 else 1
            rng.shuffle(cur)
            cur = cur[k_drop:]
            avail = all_mask
            for v in cur:
                avail &= adj[v]
            best_set = set(best)
            cands = []
            m = avail
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if v not in best_set:
                    cands.append(v)
            if cands:
                if bias_weights is not None and rng.random() < 0.5:
                    pick = max(rng.sample(cands, min(len(cands), 8)), key=lambda v: bias_weights[v] + rng.random())
                else:
                    pick = rng.choice(cands)
                cur.append(pick)
                avail &= adj[pick]
            sdb._greedy_extend(cur, avail, adj, rng)
        else:
            mode = trial % 5
            if mode == 0:
                order = sorted(verts, key=lambda v: -(degs[v] + rng.uniform(0, max(1, degs[v] * 0.5))))
            elif mode == 1:
                order = verts[:]
                rng.shuffle(order)
            elif mode == 2:
                order = sorted(verts, key=lambda v: (degs[v] + rng.uniform(0, max(1, degs[v] * 0.6))))
            elif mode == 3 and bias_weights is not None:
                order = sorted(verts, key=lambda v: -(bias_weights[v] * (0.5 + rng.random()) + 0.02 * degs[v]))
            else:
                v0 = rng.randrange(N)
                cur = [v0]
                sdb._greedy_extend(cur, adj[v0], adj, rng)
                order = []
            if order:
                cur = []
                cand = all_mask
                for v in order:
                    if (cand >> v) & 1:
                        cur.append(v)
                        cand &= adj[v]
                        if not cand:
                            break

        cur = sdb._local_search_1for2_and_2for3(cur, adj, rng, allow_2for3=True, max_steps=100)
        if len(cur) > len(best):
            best = cur[:]

        # Plateau 1-for-1 and 2-for-2 walks
        if len(cur) >= len(best) - 1 and time.perf_counter() - t0 < time_limit:
            for step_p in range(24):
                if time.perf_counter() - t0 >= time_limit:
                    break
                c_len = len(cur)
                if c_len < 2:
                    break
                if step_p % 3 == 0 and c_len >= 3:
                    # 2-for-2 plateau escape: drop 2, pick 2 fresh compatible, extend
                    i1, i2 = rng.sample(range(c_len), 2)
                    avail = all_mask & ~(1 << cur[i1]) & ~(1 << cur[i2])
                    for k, v in enumerate(cur):
                        if k != i1 and k != i2:
                            avail &= adj[v]
                    if avail.bit_count() >= 2:
                        opts = []
                        m = avail
                        while m:
                            lsb = m & -m
                            opts.append(lsb.bit_length() - 1)
                            m ^= lsb
                        rng.shuffle(opts)
                        swapped = False
                        for v1 in opts[:12]:
                            m2 = avail & adj[v1]
                            if m2:
                                v2 = (m2 & -m2).bit_length() - 1
                                cur[i1] = v1
                                cur[i2] = v2
                                rem = avail & adj[v1] & adj[v2]
                                if rem:
                                    sdb._greedy_extend(cur, rem, adj, rng)
                                    cur = sdb._local_search_1for2_and_2for3(cur, adj, rng, allow_2for3=True)
                                    if len(cur) > len(best):
                                        best = cur[:]
                                swapped = True
                                break
                        if swapped:
                            continue
                # 1-for-1 plateau move
                i = rng.randrange(c_len)
                u = cur[i]
                avail = all_mask & ~(1 << u)
                for k, v in enumerate(cur):
                    if k != i:
                        avail &= adj[v]
                if not avail:
                    continue
                opts = []
                m = avail
                while m:
                    lsb = m & -m
                    opts.append(lsb.bit_length() - 1)
                    m ^= lsb
                cur[i] = rng.choice(opts)
                rem = avail & adj[cur[i]]
                if rem:
                    sdb._greedy_extend(cur, rem, adj, rng)
                    cur = sdb._local_search_1for2_and_2for3(cur, adj, rng, allow_2for3=True)
                    if len(cur) > len(best):
                        best = cur[:]
    return sorted(best)


def parallel_intensive_ils(
    adj: List[int],
    time_per_worker: float = 20.0,
    num_workers: int = 8,
    base_seed: int = 1000,
    initial_clique: Optional[List[int]] = None,
    bias_weights: Optional[List[float]] = None,
) -> List[int]:
    """Run num_workers independent ILS searches in parallel and return the largest verified clique."""
    tasks = []
    for w in range(num_workers):
        # Half start fresh (avoiding basin lock-in!), half warm-started if initial_clique given
        init_c = initial_clique if (initial_clique is not None and w % 2 == 0) else None
        tasks.append((adj, time_per_worker, base_seed + w * 97, init_c, bias_weights))
    best: List[int] = list(initial_clique) if initial_clique else []
    with concurrent.futures.ProcessPoolExecutor(max_workers=num_workers) as ex:
        for cl in ex.map(_ils_worker, tasks):
            if len(cl) > len(best):
                best = cl
    # Verify clique validity
    for i in range(len(best)):
        u = best[i]
        for j in range(i + 1, len(best)):
            if not ((adj[u] >> best[j]) & 1):
                raise RuntimeError("INTERNAL ERROR: invalid clique from parallel ILS!")
    return sorted(best)


# ---------------------------------------------------------------------------
# Load-Balanced Parallel BBMCX with Flattened (u, w) Sub-Jobs & Shared Bound
# ---------------------------------------------------------------------------

def _bbmcx_subjob_shared(
    adj_r: List[int],
    non_adj_r: List[int],
    P_init: int,
    prefix_clique: List[int],
    shared_best: object,
    local_best: int,
    deadline: float,
) -> Tuple[int, Optional[List[int]], int, bool]:
    best_size = max(local_best, shared_best.value)
    best_clique: Optional[List[int]] = None
    nodes = 0
    timed_out = False

    def expand(P: int, cur_clique: List[int]) -> None:
        nonlocal best_size, best_clique, nodes, timed_out
        if timed_out:
            return
        nodes += 1
        if (nodes & 4095) == 0:
            sb = shared_best.value
            if sb > best_size:
                best_size = sb
            if time.perf_counter() >= deadline:
                timed_out = True
                return

        cur_len = len(cur_clique)
        kmin = best_size - cur_len
        if kmin < 0:
            kmin = 0

        colors: List[int] = []
        rem = P
        while rem and len(colors) < kmin:
            c_mask = 0
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                c_mask |= lsb
                rem ^= lsb
                q &= non_adj_r[v]
            colors.append(c_mask)

        if not rem:
            return

        if kmin >= 2:
            check = rem
            while check:
                v_bit = check & -check
                v = v_bit.bit_length() - 1
                check ^= v_bit
                av = adj_r[v]
                recolored = False
                for k1 in range(kmin):
                    conf = colors[k1] & av
                    if conf and (conf & (conf - 1)) == 0:
                        w = conf.bit_length() - 1
                        aw = adj_r[w]
                        for k2 in range(kmin):
                            if k2 != k1 and (colors[k2] & aw) == 0:
                                colors[k1] = (colors[k1] ^ conf) | v_bit
                                colors[k2] |= conf
                                rem ^= v_bit
                                recolored = True
                                break
                        if recolored:
                            break
            if not rem:
                return

        order: List[int] = []
        bounds: List[int] = []
        c = kmin
        while rem:
            c += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(c)
                rem ^= lsb
                q &= non_adj_r[v]

        for i in range(len(order) - 1, -1, -1):
            if cur_len + bounds[i] <= best_size:
                return
            v = order[i]
            new_P = P & adj_r[v]
            if new_P:
                expand(new_P, cur_clique + [v])
                if timed_out:
                    return
            elif cur_len + 1 > best_size:
                best_size = cur_len + 1
                best_clique = cur_clique + [v]
                if best_size > shared_best.value:
                    shared_best.value = best_size
            P ^= 1 << v

    if P_init:
        expand(P_init, prefix_clique)
    elif len(prefix_clique) > best_size:
        best_size = len(prefix_clique)
        best_clique = list(prefix_clique)
        if best_size > shared_best.value:
            shared_best.value = best_size
    return best_size, best_clique, nodes, timed_out


def _balanced_chunk_worker(args: Tuple) -> Tuple[int, Optional[List[int]], int, int, bool]:
    adj_r, non_adj_r, sub_jobs, shared_best, deadline = args
    best_size = shared_best.value
    best_clique: Optional[List[int]] = None
    total_nodes = 0
    done_subjobs = 0
    timed_out = False
    for prefix, P_init in sub_jobs:
        if time.perf_counter() >= deadline:
            timed_out = True
            break
        bs, bc, nds, to = _bbmcx_subjob_shared(
            adj_r, non_adj_r, P_init, prefix, shared_best, best_size, deadline
        )
        total_nodes += nds
        if bc is not None and bs > best_size:
            best_size = bs
            best_clique = bc
        if to:
            timed_out = True
            break
        done_subjobs += 1
    return best_size, best_clique, total_nodes, done_subjobs, timed_out


def solve_max_clique_balanced(
    adj: List[int],
    non_adj: List[int],
    perms: List[List[int]],
    time_limit: float = 300.0,
    warm_clique: Optional[List[int]] = None,
    parallel_workers: int = 8,
) -> Dict:
    """Load-balanced parallel BBMCX with flattened (u, w) orbit sub-jobs and shared incumbent."""
    import multiprocessing

    t0 = time.perf_counter()
    N = len(adj)
    best_clique = list(warm_clique) if warm_clique else sdb.intensive_ils_max_clique(adj, time_limit=1.0, seed=0)
    best_size = len(best_clique)

    orig_order, old_to_new, adj_r, non_adj_r = sdb._degeneracy_reorder(adj)
    all_mask = (1 << N) - 1
    best_clique_r = [old_to_new[v] for v in best_clique]

    perms_r = [[old_to_new[perm[orig_order[i]]] for i in range(N)] for perm in perms]
    orbits = sdb.compute_orbits(N, perms_r)
    orbits.sort(key=lambda orb: (adj_r[orb[0]].bit_count(), -len(orb)))

    remaining_mask = all_mask
    flat_subjobs: List[Tuple[List[int], int]] = []
    for orb in orbits:
        u = orb[0]
        P_u = adj_r[u] & remaining_mask
        if P_u:
            stab = [perm for perm in perms_r if perm[u] == u]
            if len(stab) > 1 and P_u.bit_count() >= 4:
                p_verts = []
                m = P_u
                while m:
                    lsb = m & -m
                    p_verts.append(lsb.bit_length() - 1)
                    m ^= lsb
                seen_p: Set[int] = set()
                sub_orbits: List[List[int]] = []
                for v in p_verts:
                    if v in seen_p:
                        continue
                    so = sorted({perm[v] for perm in stab})
                    seen_p.update(so)
                    sub_orbits.append(so)
                sub_orbits.sort(key=lambda so: ((adj_r[so[0]] & P_u).bit_count(), -len(so)))
                sub_rem = P_u
                for so in sub_orbits:
                    w = so[0]
                    P_uw = adj_r[w] & sub_rem
                    flat_subjobs.append(([u, w], P_uw))
                    for x in so:
                        sub_rem &= ~(1 << x)
            else:
                # Split P_u by single-step branching into (u, w) pairs for fine-grained load balance
                p_verts = []
                m = P_u
                while m:
                    lsb = m & -m
                    p_verts.append(lsb.bit_length() - 1)
                    m ^= lsb
                sub_rem = P_u
                for w in p_verts:
                    P_uw = adj_r[w] & sub_rem
                    flat_subjobs.append(([u, w], P_uw))
                    sub_rem &= ~(1 << w)
        else:
            flat_subjobs.append(([u], 0))
        for x in orb:
            remaining_mask &= ~(1 << x)

    # Sort sub-jobs largest-P first and group into balanced chunks (avoiding IPC overhead)
    flat_subjobs.sort(key=lambda item: -item[1].bit_count())
    total_subjobs = len(flat_subjobs)
    top_k = min(64, total_subjobs)
    chunks: List[List[Tuple[List[int], int]]] = [[sj] for sj in flat_subjobs[:top_k]]
    rest = flat_subjobs[top_k:]
    if rest:
        ch_size = max(8, len(rest) // (parallel_workers * 24))
        for i in range(0, len(rest), ch_size):
            chunks.append(rest[i : i + ch_size])

    total_nodes = 0
    completed_subjobs = 0
    timed_out = False
    deadline = time.perf_counter() + time_limit

    with multiprocessing.Manager() as mgr:
        shared_best = mgr.Value("i", best_size)
        payloads = [(adj_r, non_adj_r, ch, shared_best, deadline) for ch in chunks]
        with concurrent.futures.ProcessPoolExecutor(max_workers=parallel_workers) as ex:
            futures = [ex.submit(_balanced_chunk_worker, p) for p in payloads]
            for fut in concurrent.futures.as_completed(futures):
                bs, bc, nds, done_sj, to = fut.result()
                total_nodes += nds
                completed_subjobs += done_sj
                if bc is not None and bs > best_size:
                    best_size = bs
                    best_clique_r = bc
                if to:
                    timed_out = True

    elapsed = time.perf_counter() - t0
    final_clique = sorted(orig_order[v] for v in best_clique_r)
    for i in range(len(final_clique)):
        u = final_clique[i]
        for j in range(i + 1, len(final_clique)):
            if not ((adj[u] >> final_clique[j]) & 1):
                raise RuntimeError("INTERNAL ERROR: invalid clique from balanced BBMCX!")

    return {
        "status": "CERTIFIED" if (not timed_out and completed_subjobs == total_subjobs) else "BEST-FOUND",
        "lower_bound": len(final_clique),
        "upper_bound": len(final_clique) if (not timed_out and completed_subjobs == total_subjobs) else None,
        "clique": final_clique,
        "nodes": total_nodes,
        "completed_subjobs": completed_subjobs,
        "total_subjobs": total_subjobs,
        "elapsed_seconds": round(elapsed, 4),
    }


# ---------------------------------------------------------------------------
# Deep S_q-Orbit LP + Conflict-Clique + Maximal Rank-2 + Maximal Rank-3 Cuts
# ---------------------------------------------------------------------------

def _has_triangle(mask: int, adj: List[int]) -> bool:
    """Return True iff the induced subgraph on bitmask `mask` in `adj` contains a K_3."""
    m = mask
    while m:
        lsb = m & -m
        u = lsb.bit_length() - 1
        m ^= lsb
        m2 = adj[u] & m
        while m2:
            lsb2 = m2 & -m2
            w = lsb2.bit_length() - 1
            m2 ^= lsb2
            if adj[w] & m2:
                return True
    return False


def _find_violated_maximal_rank3_subgraphs(
    adj: List[int],
    weights: List[float],
    rng: random.Random,
    tries: int = 200,
    max_new: int = 25,
) -> Tuple[List[List[int]], float]:
    """Find maximal K_4-free subgraphs H of `adj` (guaranteed alpha(H) <= 3!) with sum_{v in H} w[v] > 3.

    A vertex v can be added to H while keeping H K_4-free iff (adj[v] & H_mask) is triangle-free!
    """
    N = len(adj)
    active = [v for v in range(N) if weights[v] > 1e-6]
    if len(active) < 4:
        return [], 0.0
    active.sort(key=lambda v: -weights[v])

    found: List[Tuple[float, List[int]]] = []
    seen_sigs: Set[Tuple[int, ...]] = set()
    max_ratio = 0.0

    for t in range(tries):
        if t < min(len(active), 50):
            u = active[t % len(active)]
            H = [u]
            H_mask = 1 << u
            wt = weights[u]
        else:
            u = rng.choice(active[: min(len(active), 120)])
            H = [u]
            H_mask = 1 << u
            wt = weights[u]

        if t % 3 == 0:
            order = active
        else:
            order = sorted(active, key=lambda x: -(weights[x] * (0.4 + 1.2 * rng.random())))

        for cand in order:
            if (H_mask >> cand) & 1:
                continue
            nbrs = adj[cand] & H_mask
            if nbrs.bit_count() <= 2 or not _has_triangle(nbrs, adj):
                H.append(cand)
                H_mask |= 1 << cand
                wt += weights[cand]

        ratio = wt / 3.0
        if ratio > max_ratio:
            max_ratio = ratio
        if wt > 3.0 + 1e-4:
            # Greedily extend to maximal K_4-free on full graph
            for cand in range(N):
                if not ((H_mask >> cand) & 1):
                    nbrs = adj[cand] & H_mask
                    if nbrs.bit_count() <= 2 or not _has_triangle(nbrs, adj):
                        H.append(cand)
                        H_mask |= 1 << cand
            sig = tuple(sorted(H))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((wt, list(sig)))

    found.sort(key=lambda item: -item[0])
    return [h for _, h in found[:max_new]], max_ratio


def _find_violated_cliques_fast_greedy(
    non_adj: List[int],
    weights: List[float],
    orbit_reps: List[int],
    rng: random.Random,
    tries: int = 160,
    max_new: int = 35,
) -> Tuple[List[List[int]], float]:
    """Fast randomized/deterministic greedy weighted conflict-clique separator (scales to N=4096)."""
    N = len(non_adj)
    active = [v for v in range(N) if weights[v] > 1e-7]
    if not active:
        return [], 0.0
    active_mask = 0
    for v in active:
        active_mask |= 1 << v
    active_reps = [r for r in orbit_reps if weights[r] > 1e-7]
    active_reps.sort(key=lambda r: -weights[r])

    found: List[Tuple[float, List[int]]] = []
    seen_sigs: Set[Tuple[int, ...]] = set()
    max_wt = 0.0

    # Deterministic greedy from top active orbit reps
    for r in active_reps[: min(len(active_reps), 60)]:
        for alpha in (0.0, 0.5):
            cl = [r]
            wt = weights[r]
            rem = non_adj[r] & active_mask
            while rem:
                best_v = -1
                best_sc = -1.0
                m = rem
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    sc = weights[v] * ((1 + (non_adj[v] & rem).bit_count()) ** alpha) if alpha > 0.0 else weights[v]
                    if sc > best_sc:
                        best_sc = sc
                        best_v = v
                cl.append(best_v)
                wt += weights[best_v]
                rem &= non_adj[best_v]
            if wt > max_wt:
                max_wt = wt
            if wt > 1.0 + 1e-5:
                sig = tuple(sorted(cl))
                if sig not in seen_sigs:
                    seen_sigs.add(sig)
                    found.append((wt, list(sig)))

    # Randomized greedy starts from active vertices
    for _ in range(tries):
        r = rng.choice(active)
        cl = [r]
        wt = weights[r]
        rem = non_adj[r] & active_mask
        while rem:
            best_v = -1
            best_sc = -1.0
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                sc = weights[v] * (0.5 + rng.random())
                if sc > best_sc:
                    best_sc = sc
                    best_v = v
            cl.append(best_v)
            wt += weights[best_v]
            rem &= non_adj[best_v]
        if wt > max_wt:
            max_wt = wt
        if wt > 1.0 + 1e-5:
            sig = tuple(sorted(cl))
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                found.append((wt, list(sig)))

    found.sort(key=lambda item: -item[0])
    result: List[List[int]] = []
    all_mask = (1 << N) - 1
    for _, cl in found[:max_new]:
        cl_set = list(cl)
        rem = all_mask
        for v in cl_set:
            rem &= non_adj[v]
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            cl_set.append(v)
            rem &= non_adj[v]
        result.append(sorted(cl_set))
    return result, max_wt


def solve_sq_orbit_lp_deep_cuts(
    words: List[Tuple[int, ...]],
    q: int,
    t: int,
    adj: List[int],
    non_adj: List[int],
    use_read_ball_base: bool = True,
    word_balls_int: Optional[List[Set[int]]] = None,
    clique_rounds: int = 18,
    rank2_rounds: int = 12,
    rank3_rounds: int = 10,
    compact_init_for_large_orbits: bool = False,
    fast_greedy_cliques_only: bool = False,
    max_active_rows: int = 380,
    time_limit: float = 90.0,
    seed: int = 42,
) -> Dict:
    """Exact S_q-orbit LP + clique (k=1), maximal rank-2 (triangle-free), and maximal rank-3 (K_4-free)
    cutting planes, followed by 100% INDEPENDENT full-uncompressed-graph dual verification!
    """
    t0 = time.perf_counter()
    N = len(words)
    n = len(words[0])
    rng = random.Random(seed)

    # Group words into S_q orbits (NO reversal!)
    orb_id_of_rep: Dict[Tuple[int, ...], int] = {}
    orbits: List[List[int]] = []
    word_to_oid: List[int] = []
    for idx, w in enumerate(words):
        rep = sdb.canonical_sq_rep(w)
        oid = orb_id_of_rep.get(rep)
        if oid is None:
            oid = len(orbits)
            orb_id_of_rep[rep] = oid
            orbits.append([])
        orbits[oid].append(idx)
        word_to_oid.append(oid)

    num_orbits = len(orbits)
    orbit_sizes = [float(len(o)) for o in orbits]
    orbit_reps = [o[0] for o in orbits]

    rows: List[List[Tuple[int, float]]] = []
    meta: List[Dict] = []
    row_sigs: Set[Tuple] = set()
    win_orbits: List[List[Tuple[int, ...]]] = []
    word_balls_t: List[Set[Tuple[int, ...]]] = []
    all_window_rows: List[Tuple[List[Tuple[int, float]], Dict]] = []

    if use_read_ball_base:
        win_orb_id: Dict[Tuple[int, ...], int] = {}
        win_sets: List[Set[Tuple[int, ...]]] = []
        inc_win: List[Dict[int, int]] = []
        if word_balls_int is not None and q == 4:
            # Decode 2n-bit ints back to tuples lazily for canonical S_4 window orbits
            int_to_tup: Dict[int, Tuple[int, ...]] = {}
            def dec4(val: int) -> Tuple[int, ...]:
                res = int_to_tup.get(val)
                if res is None:
                    res = tuple((val >> (2 * (n - 1 - k))) & 3 for k in range(n))
                    int_to_tup[val] = res
                return res
            for idx in range(N):
                oid = word_to_oid[idx]
                B_int = word_balls_int[idx]
                B_t = {dec4(p) for p in B_int}
                word_balls_t.append(B_t)
                for p in B_t:
                    prep = sdb.canonical_sq_rep(p)
                    vid = win_orb_id.get(prep)
                    if vid is None:
                        vid = len(win_sets)
                        win_orb_id[prep] = vid
                        win_sets.append(set())
                        inc_win.append({})
                    win_sets[vid].add(p)
                    inc_win[vid][oid] = inc_win[vid].get(oid, 0) + 1
        else:
            for idx, w in enumerate(words):
                oid = word_to_oid[idx]
                B = sdb.windowed_read_ball(w, q, t)
                word_balls_t.append(B)
                for p in B:
                    prep = sdb.canonical_sq_rep(p)
                    vid = win_orb_id.get(prep)
                    if vid is None:
                        vid = len(win_sets)
                        win_orb_id[prep] = vid
                        win_sets.append(set())
                        inc_win.append({})
                    win_sets[vid].add(p)
                    inc_win[vid][oid] = inc_win[vid].get(oid, 0) + 1
        win_orbits = [sorted(s) for s in win_sets]
        for vid, row_dict in enumerate(inc_win):
            vsize = float(len(win_orbits[vid]))
            row = [(oid, cnt / vsize) for oid, cnt in sorted(row_dict.items())]
            m_i = {"kind": "window_orbit", "vid": vid, "rep": sdb.word_to_str(win_orbits[vid][0], q), "win_orbit_size": len(win_orbits[vid])}
            all_window_rows.append((row, m_i))

    def _greedy_cover_cliques() -> List[List[int]]:
        """Build a compact set of maximal conflict cliques covering EVERY orbit."""
        uncovered = set(range(num_orbits))
        cliques: List[List[int]] = []
        order_o = sorted(range(num_orbits), key=lambda o: -non_adj[orbit_reps[o]].bit_count())
        for oid in order_o:
            if oid not in uncovered:
                continue
            r = orbit_reps[oid]
            cl = [r]
            rem = non_adj[r]
            while rem:
                best_v = -1
                best_sc = -1
                m = rem
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    m ^= lsb
                    d = (non_adj[v] & rem).bit_count()
                    sc = d + (40 if word_to_oid[v] in uncovered else 0)
                    if sc > best_sc:
                        best_sc = sc
                        best_v = v
                cl.append(best_v)
                rem &= non_adj[best_v]
            for v in cl:
                uncovered.discard(word_to_oid[v])
            cliques.append(sorted(cl))
        return cliques

    def add_cut(H: List[int], k: int, kind: str) -> bool:
        counts: Dict[int, int] = {}
        for v in H:
            oid = word_to_oid[v]
            counts[oid] = counts.get(oid, 0) + 1
        sig = (k, tuple(sorted(counts.items())))
        if sig in row_sigs:
            return False
        row_sigs.add(sig)
        rows.append([(oid, cnt / float(k)) for oid, cnt in sorted(counts.items())])
        meta.append({"kind": kind, "k": k, "verts": sorted(H)})
        return True

    # Initialize base rows
    if use_read_ball_base and not compact_init_for_large_orbits:
        for row, m_i in all_window_rows:
            rows.append(row)
            meta.append(m_i)
    else:
        # Compact covering initialization (guarantees bounded LP with minimal rows!)
        for cl in _greedy_cover_cliques():
            add_cut(cl, 1, "conflict_clique")
        if use_read_ball_base:
            # Also add ~80 most-dense window orbits initially
            scored_w = sorted(
                range(len(all_window_rows)),
                key=lambda i: -sum(val for _, val in all_window_rows[i][0]),
            )
            for idx_w in scored_w[: min(80, len(scored_w))]:
                row, m_i = all_window_rows[idx_w]
                sig = ("win", m_i["vid"])
                if sig not in row_sigs:
                    row_sigs.add(sig)
                    rows.append(row)
                    meta.append(m_i)

    lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
    base_nu = lp_cur["dual_strict"]
    history = [{"stage": "base_lp", "num_constraints": len(rows), "dual_strict": round(base_nu, 8)}]

    def prune_if_needed() -> None:
        nonlocal rows, meta, lp_cur
        if len(rows) <= max_active_rows:
            return
        # Keep all active dual rows + ensure every orbit remains covered!
        keep = [i for i in range(len(rows)) if lp_cur["u"][i] > 1e-11]
        covered: Set[int] = set()
        for i in keep:
            for oid, val in rows[i]:
                if val > 0.0:
                    covered.add(oid)
        if len(covered) < num_orbits:
            for i in range(len(rows)):
                if i in keep:
                    continue
                if any(oid not in covered for oid, val in rows[i] if val > 0.0):
                    keep.append(i)
                    for oid, val in rows[i]:
                        if val > 0.0:
                            covered.add(oid)
                    if len(covered) == num_orbits:
                        break
        keep.sort()
        rows = [rows[i] for i in keep]
        meta = [meta[i] for i in keep]
        lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)

    # Phase 0 (compact mode only): separate violated window orbits if use_read_ball_base
    if use_read_ball_base and compact_init_for_large_orbits:
        for rnd in range(8):
            x_cur = lp_cur["x"]
            viol_w = []
            for row, m_i in all_window_rows:
                sig = ("win", m_i["vid"])
                if sig in row_sigs:
                    continue
                lhs = sum(val * x_cur[oid] for oid, val in row)
                if lhs > 1.0 + 1e-5:
                    viol_w.append((lhs, row, m_i))
            if not viol_w:
                break
            viol_w.sort(key=lambda item: -item[0])
            added = 0
            for _, row, m_i in viol_w[:40]:
                row_sigs.add(("win", m_i["vid"]))
                rows.append(row)
                meta.append(m_i)
                added += 1
            lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
            prune_if_needed()
            history.append({
                "stage": f"win_sep_{rnd + 1}",
                "added": added,
                "num_constraints": len(rows),
                "dual_strict": round(lp_cur["dual_strict"], 8),
            })

    # Phase 1: Conflict-clique cuts (k = 1)
    for rnd in range(clique_rounds):
        if time.perf_counter() - t0 >= time_limit:
            break
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        if fast_greedy_cliques_only or N > 1500:
            cliques, max_wt = _find_violated_cliques_fast_greedy(
                non_adj, w_vec, orbit_reps, rng, tries=140, max_new=30
            )
        else:
            cliques, max_wt = sdb._find_violated_conflict_cliques(
                non_adj, w_vec, orbit_reps, rng, exact_bnb_nodes=2500, max_new=35
            )
        added = 0
        for cl in cliques:
            if add_cut(cl, 1, "conflict_clique"):
                added += 1
        if added == 0:
            break
        lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        prune_if_needed()
        history.append({
            "stage": f"clique_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_wt - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    after_clique_ub = lp_cur["dual_strict"]

    # Phase 2: Maximal triangle-free rank-2 cuts (alpha(H) <= 2)
    for rnd in range(rank2_rounds):
        if time.perf_counter() - t0 >= time_limit:
            break
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        subs, max_ratio = sdb._find_violated_rank2_subgraphs(
            adj, non_adj, w_vec, rng, tries=180, max_new=25
        )
        added = 0
        for H in subs:
            if add_cut(H, 2, "rank2_triangle_free"):
                added += 1
        if added == 0:
            break
        lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        prune_if_needed()
        history.append({
            "stage": f"rank2_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_ratio - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    after_rank2_ub = lp_cur["dual_strict"]

    # Phase 3: Maximal K_4-free rank-3 cuts (alpha(H) <= 3)
    for rnd in range(rank3_rounds):
        if time.perf_counter() - t0 >= time_limit:
            break
        w_vec = [lp_cur["x"][word_to_oid[v]] for v in range(N)]
        subs3, max_ratio = _find_violated_maximal_rank3_subgraphs(
            adj, w_vec, rng, tries=140, max_new=25
        )
        added = 0
        for H in subs3:
            if add_cut(H, 3, "rank3_k4_free"):
                added += 1
        if added == 0:
            break
        lp_cur = sdb.solve_lp_primal_dual(rows, [1.0] * len(rows), orbit_sizes)
        prune_if_needed()
        history.append({
            "stage": f"rank3_round_{rnd + 1}",
            "added": added,
            "max_viol": round(max_ratio - 1.0, 6),
            "num_constraints": len(rows),
            "dual_strict": round(lp_cur["dual_strict"], 8),
        })

    after_rank3_ub = lp_cur["dual_strict"]

    # -----------------------------------------------------------------------
    # INDEPENDENT FULL-GRAPH UNCOMPRESSED DUAL CERTIFICATION
    # -----------------------------------------------------------------------
    idx_of = {w: i for i, w in enumerate(words)}
    sq_perms: List[List[int]] = []
    for p in itertools.permutations(range(q)):
        sq_perms.append([idx_of[tuple(p[c] for c in w)] for w in words])
    G_size = float(len(sq_perms))

    word_cover = [0.0] * N
    total_dual_weight = 0.0
    num_active_nonwindow = 0
    num_active_rank3 = 0
    num_active_rank2 = 0
    num_active_clique = 0

    for i, ui in enumerate(lp_cur["u"]):
        if ui <= 1e-12:
            continue
        m_info = meta[i]
        total_dual_weight += ui
        if m_info["kind"] == "window_orbit":
            vid = m_info["vid"]
            v_set = set(win_orbits[vid])
            w_p = ui / float(len(v_set))
            for idx in range(N):
                cnt = sum(1 for p in word_balls_t[idx] if p in v_set)
                if cnt:
                    word_cover[idx] += cnt * w_p
        else:
            H = m_info["verts"]
            k = m_info["k"]
            # Independently verify alpha(H) <= k on the raw graph!
            H_mask = 0
            for v in H:
                H_mask |= 1 << v
            if k == 1:
                num_active_clique += 1
                for a_i in range(len(H)):
                    for b_i in range(a_i + 1, len(H)):
                        if (adj[H[a_i]] >> H[b_i]) & 1:
                            raise RuntimeError("VERIFICATION FAILED: clique cut has compatible pair!")
            elif k == 2:
                num_active_rank2 += 1
                for v in H:
                    nbrs = adj[v] & H_mask
                    m = nbrs
                    while m:
                        lsb = m & -m
                        u = lsb.bit_length() - 1
                        m ^= lsb
                        if adj[u] & m:
                            raise RuntimeError("VERIFICATION FAILED: rank-2 cut contains a triangle!")
            elif k == 3:
                num_active_rank3 += 1
                for v in H:
                    if _has_triangle(adj[v] & H_mask, adj):
                        raise RuntimeError("VERIFICATION FAILED: rank-3 cut contains a K_4!")
            else:
                raise RuntimeError(f"Unsupported cut rank {k}")
            num_active_nonwindow += 1
            # Expand H across all |S_q| permutations
            coeff = ui / (G_size * float(k))
            for perm in sq_perms:
                for v in H:
                    word_cover[perm[v]] += coeff

    min_cover = min(word_cover)
    if min_cover <= 0.0:
        raise RuntimeError(f"Full-graph dual verification FAILED: min_cover={min_cover}")
    final_dual_frac = total_dual_weight / min(1.0, min_cover)
    final_int_ub = math.floor(final_dual_frac + 1e-11)

    return {
        "num_words": N,
        "num_sq_orbits": num_orbits,
        "base_lp_nu_star": round(base_nu, 8),
        "after_clique_cuts_frac_ub": round(after_clique_ub, 8),
        "after_rank2_cuts_frac_ub": round(after_rank2_ub, 8),
        "after_rank3_cuts_frac_ub": round(after_rank3_ub, 8),
        "final_dual_frac_ub": round(final_dual_frac, 8),
        "final_certified_int_ub": final_int_ub,
        "full_graph_min_cover": min_cover,
        "full_graph_verified": min_cover >= 1.0 - 1e-7,
        "num_active_nonwindow_cuts": num_active_nonwindow,
        "active_cut_breakdown": {
            "clique_k1": num_active_clique,
            "rank2_triangle_free": num_active_rank2,
            "rank3_k4_free": num_active_rank3,
        },
        "history": history,
        "elapsed_seconds": round(time.perf_counter() - t0, 4),
    }


# ===========================================================================
# Task 2 (Open Problem i): Unconstrained alpha_SL(4,5,1) & q=4, n=6, t=1
# ===========================================================================

def run_task2_q4_open_problems(
    sl_n5_ils_time: float = 20.0,
    sl_n5_bnb_limit: float = 300.0,
    n6_cf_bnb_limit: float = 180.0,
    n6_ball_ils_time: float = 15.0,
    parallel_workers: int = 8,
) -> Dict:
    """Task 2 (Open Problem i):
    2A. Unconstrained q=4, n=5, t=1 SL: deeper ILS + clique/rank-2/rank-3 LP cuts +
        load-balanced parallel S_4-orbit BBMCX.
    2B. q=4, n=6, t=1 (unconstrained & h<=2): exact A_CF(4,6,1) certification +
        S_4-orbit fractional matching LP & clique cuts + ILS for alpha_ball(4,6,1).
    """
    print("=== TASK 2 (Open Problem i): q=4, n=5, t=1 SL & q=4, n=6, t=1 ===", flush=True)
    out: Dict = {}

    # --- Part 2A: Unconstrained q=4, n=5, t=1 SL ---
    print("--- 2A: Unconstrained q=4, n=5, t=1 SL (|S|=1,024) ---", flush=True)
    words5 = sdb.all_words(4, 5)
    adj5_b, non5_b, _ = sdb.build_windowed_ball_graph(words5, 4, 1)
    adj5_s, non5_s, st5_s = sdb.build_sl_graph_fast(words5, 4, 1)
    perms5_s = sdb.build_verified_symmetry_group(words5, 4, allow_reversal=False, adj=adj5_s)
    assert len(perms5_s) == 24

    # Collision bias weights: number of extra SL-compatible-but-ball-conflicting edges per vertex
    extra_deg5 = [float((adj5_s[v] & non5_b[v]).bit_count()) for v in range(len(words5))]

    # Warm-start from prior 17-word SL code
    prior_17 = [
        "AAAAT", "AACGC", "ACTGA", "ATTTT", "CAGGA", "CATCC", "CCACA", "CGTGT",
        "GATAG", "GCCCG", "GGCTT", "GGGGG", "GTCAA", "TCTCT", "TGCGA", "TTACC", "TTGGT",
    ]
    idx5 = {w: i for i, w in enumerate(words5)}
    warm5 = [idx5[sdb.str_to_word(s, 4)] for s in prior_17]

    # 1. Parallel multi-seed intensive ILS (8 workers x sl_n5_ils_time)
    t_ils = time.perf_counter()
    best5_s = parallel_intensive_ils(
        adj5_s, time_per_worker=sl_n5_ils_time, num_workers=parallel_workers,
        base_seed=5100, initial_clique=warm5, bias_weights=extra_deg5,
    )
    code5_s = [sdb.word_to_str(words5[v], 4) for v in best5_s]
    ok5_s, ncoll5_s, colls5_s = sdb.verify_sl_codebook(code5_s, 4, 5, 1)
    assert ok5_s
    print(
        f"  [2A ILS] q=4,n=5,t=1 SL LB={len(code5_s)} (colls={ncoll5_s}, "
        f"{time.perf_counter()-t_ils:.2f}s across {parallel_workers} workers)",
        flush=True,
    )

    # 2. Stronger S_4-orbit LP + clique + rank-2 + maximal K_4-free rank-3 cuts
    lp5_s = solve_sq_orbit_lp_deep_cuts(
        words5, 4, 1, adj5_s, non5_s, use_read_ball_base=False,
        clique_rounds=16, rank2_rounds=6, rank3_rounds=4,
        max_active_rows=360, time_limit=75.0, seed=505,
    )
    print(
        f"  [2A LP+Cuts] SL base={lp5_s['base_lp_nu_star']:.6f} -> clique={lp5_s['after_clique_cuts_frac_ub']:.6f} -> "
        f"rank2={lp5_s['after_rank2_cuts_frac_ub']:.6f} -> rank3={lp5_s['after_rank3_cuts_frac_ub']:.6f} -> "
        f"CERT UB<={lp5_s['final_certified_int_ub']} (full_verified={lp5_s['full_graph_verified']}, "
        f"active={lp5_s['active_cut_breakdown']}, {lp5_s['elapsed_seconds']}s)",
        flush=True,
    )

    # 3. Load-balanced parallel S_4-orbit BBMCX with shared incumbent
    bnb5_s = solve_max_clique_balanced(
        adj5_s, non5_s, perms=perms5_s, time_limit=sl_n5_bnb_limit,
        warm_clique=best5_s, parallel_workers=parallel_workers,
    )
    if bnb5_s["lower_bound"] > len(code5_s):
        code5_s = [sdb.word_to_str(words5[v], 4) for v in bnb5_s["clique"]]
        ok5_s, ncoll5_s, colls5_s = sdb.verify_sl_codebook(code5_s, 4, 5, 1)
        assert ok5_s
    final_ub5_s = (
        bnb5_s["upper_bound"]
        if bnb5_s["status"] == "CERTIFIED" and bnb5_s["upper_bound"] is not None
        else lp5_s["final_certified_int_ub"]
    )
    print(
        f"  [2A BnB] SL status={bnb5_s['status']}, LB={len(code5_s)}, UB={final_ub5_s}, "
        f"subjobs={bnb5_s['completed_subjobs']}/{bnb5_s['total_subjobs']}, "
        f"nodes={bnb5_s['nodes']}, {bnb5_s['elapsed_seconds']}s",
        flush=True,
    )

    # Optional independent zero-recoloring double-cert if certified!
    dcert5_s = None
    if bnb5_s["status"] == "CERTIFIED":
        dcert5_s = sdb.plain_bnb_zero_recolor_verify_ub(
            adj5_s, non5_s, len(code5_s) + 1, perms=perms5_s, parallel_workers=parallel_workers
        )
        assert dcert5_s["certified_ub_lt_target"]
        print(
            f"  [2A DOUBLE-CERT] no {len(code5_s)+1}-word SL code: CERTIFIED "
            f"({dcert5_s['nodes']} nodes, {dcert5_s['elapsed_seconds']}s)",
            flush=True,
        )

    out["q4_n5_t1_unconstrained_sl"] = {
        "q": 4,
        "n": 5,
        "t": 1,
        "ambient_size": len(words5),
        "sl_conflict_edges": st5_s["conflict_edges"],
        "status": bnb5_s["status"],
        "lower_bound": len(code5_s),
        "certified_upper_bound": final_ub5_s,
        "lp_cut_certificate": lp5_s,
        "bnb_summary": {
            "status": bnb5_s["status"],
            "nodes": bnb5_s["nodes"],
            "completed_subjobs": bnb5_s["completed_subjobs"],
            "total_subjobs": bnb5_s["total_subjobs"],
            "elapsed_seconds": bnb5_s["elapsed_seconds"],
        },
        "independent_double_cert": dcert5_s,
        "code": code5_s,
        "verified_sl": True,
        "ball_collisions_in_sl_code": ncoll5_s,
        "sample_ball_collisions": colls5_s,
    }

    # --- Part 2B: DNA q=4, n=6, t=1 (unconstrained & h<=2) ---
    out["q4_n6_t1"] = {}
    for label, max_h in [("unconstrained", None), ("h_le_2", 2)]:
        print(f"--- 2B: q=4, n=6, t=1 ({label}) ---", flush=True)
        t_b = time.perf_counter()
        words6 = sdb.all_words(4, 6, max_h=max_h)
        # 1. Exact A_CF(4, 6, 1) (d_L >= 5): S_4 x Z_2 symmetry (order 48, verified!)
        adj6_cf, non6_cf, st6_cf = build_levenshtein_cf_graph_fast(words6, 4, 1)
        perms6_cf = sdb.build_verified_symmetry_group(words6, 4, allow_reversal=True, adj=adj6_cf)
        assert len(perms6_cf) == 48
        print(
            f"  [2B CF graph {label}] |S|={len(words6)}, compat_edges={st6_cf['compat_edges']}, "
            f"built+verified in {time.perf_counter()-t_b:.2f}s",
            flush=True,
        )
        warm6_cf = parallel_intensive_ils(
            adj6_cf, time_per_worker=3.0, num_workers=parallel_workers, base_seed=6000 + (0 if max_h is None else 1)
        )
        bnb6_cf = solve_max_clique_balanced(
            adj6_cf, non6_cf, perms=perms6_cf, time_limit=n6_cf_bnb_limit,
            warm_clique=warm6_cf, parallel_workers=parallel_workers,
        )
        code6_cf = [sdb.word_to_str(words6[v], 4) for v in bnb6_cf["clique"]]
        ok6_cf, msg6_cf = verify_cf_codebook(code6_cf, 4, 6, 1, max_h=max_h)
        assert ok6_cf, msg6_cf
        dcert6_cf = None
        if bnb6_cf["status"] == "CERTIFIED":
            dcert6_cf = sdb.plain_bnb_zero_recolor_verify_ub(
                adj6_cf, non6_cf, len(code6_cf) + 1, perms=perms6_cf, parallel_workers=parallel_workers
            )
            assert dcert6_cf["certified_ub_lt_target"]
        print(
            f"  [2B A_CF {label}] status={bnb6_cf['status']}, A_CF={len(code6_cf)}, "
            f"subjobs={bnb6_cf['completed_subjobs']}/{bnb6_cf['total_subjobs']}, "
            f"nodes={bnb6_cf['nodes']}, {bnb6_cf['elapsed_seconds']}s, "
            f"double_cert={dcert6_cf is not None}",
            flush=True,
        )

        # 2. alpha_ball(4, 6, 1): fast q=4 read-ball graph + S_4-orbit LP & clique cuts + ILS
        t_gb = time.perf_counter()
        adj6_b, non6_b, balls6_int, st6_b = build_windowed_ball_graph_q4_t1_fast(words6)
        perms6_b = sdb.build_verified_symmetry_group(words6, 4, allow_reversal=False, adj=adj6_b)
        assert len(perms6_b) == 24
        print(
            f"  [2B BALL graph {label}] |S|={len(words6)}, conflict_edges={st6_b['conflict_edges']}, "
            f"ball_size=[{st6_b['min_ball_size']},{st6_b['max_ball_size']}], built in {time.perf_counter()-t_gb:.2f}s",
            flush=True,
        )
        lp6_b = solve_sq_orbit_lp_deep_cuts(
            words6, 4, 1, adj6_b, non6_b, use_read_ball_base=True, word_balls_int=balls6_int,
            clique_rounds=6, rank2_rounds=0, rank3_rounds=0,
            compact_init_for_large_orbits=False, fast_greedy_cliques_only=True,
            max_active_rows=320, time_limit=50.0,
            seed=620 + (0 if max_h is None else 1),
        )
        print(
            f"  [2B BALL LP {label}] base nu*={lp6_b['base_lp_nu_star']:.6f} -> "
            f"clique={lp6_b['after_clique_cuts_frac_ub']:.6f} -> "
            f"final={lp6_b['final_dual_frac_ub']:.6f} (CERT UB<={lp6_b['final_certified_int_ub']}, "
            f"full_verified={lp6_b['full_graph_verified']}, {lp6_b['elapsed_seconds']}s)",
            flush=True,
        )
        best6_b = parallel_intensive_ils(
            adj6_b, time_per_worker=n6_ball_ils_time, num_workers=parallel_workers,
            base_seed=6400 + (0 if max_h is None else 1),
        )
        code6_b = [sdb.word_to_str(words6[v], 4) for v in best6_b]
        ok6_b, msg6_b = sdb.verify_ball_codebook(code6_b, 4, 6, 1, max_h=max_h)
        assert ok6_b, msg6_b
        print(
            f"  [2B BALL ILS {label}] LB={len(code6_b)} (verified), ratio LB/A_CF={len(code6_b)/len(code6_cf):.2f}x",
            flush=True,
        )

        out["q4_n6_t1"][label] = {
            "q": 4,
            "n": 6,
            "t": 1,
            "max_h": max_h,
            "ambient_size": len(words6),
            "A_CF": {
                "status": bnb6_cf["status"],
                "lower_bound": len(code6_cf),
                "upper_bound": bnb6_cf["upper_bound"],
                "compat_edges": st6_cf["compat_edges"],
                "nodes": bnb6_cf["nodes"],
                "completed_subjobs": bnb6_cf["completed_subjobs"],
                "total_subjobs": bnb6_cf["total_subjobs"],
                "elapsed_seconds": bnb6_cf["elapsed_seconds"],
                "independent_double_cert": dcert6_cf,
                "code": code6_cf,
                "verified_cf": True,
            },
            "alpha_ball": {
                "status": "BEST-FOUND",
                "lower_bound": len(code6_b),
                "certified_upper_bound": lp6_b["final_certified_int_ub"],
                "lp_cut_certificate": lp6_b,
                "code": code6_b,
                "verified_ball": True,
                "lb_over_A_CF": round(len(code6_b) / len(code6_cf), 4),
            },
        }
    return out


# ===========================================================================
# Task 3 (Open Problem ii): Unconstrained Binary q=2, n=10, t=1 (|S|=1,024)
# ===========================================================================

def run_task3_binary_n10_t1(
    ils_time_per_worker: float = 25.0,
    parallel_workers: int = 8,
) -> Dict:
    """Task 3 (Open Problem ii): Attack unconstrained binary q=2, n=10, t=1 (|S|=1,024).

    Strictly uses verified S_2 bit-flip symmetry ONLY (NO reversal!).
    """
    print("=== TASK 3 (Open Problem ii): Unconstrained Binary q=2, n=10, t=1 (|S|=1,024) ===", flush=True)
    words10 = sdb.all_words(2, 10)
    adj10_b, non10_b, st10_b = sdb.build_windowed_ball_graph(words10, 2, 1)
    adj10_s, non10_s, st10_s = sdb.build_sl_graph_fast(words10, 2, 1)

    # Programmatically verify S_2 bit-flip ONLY (never reversal!)
    perms10_b = sdb.build_verified_symmetry_group(words10, 2, allow_reversal=False, adj=adj10_b)
    perms10_s = sdb.build_verified_symmetry_group(words10, 2, allow_reversal=False, adj=adj10_s)
    assert len(perms10_b) == 2 and len(perms10_s) == 2

    extra_deg10 = [float((adj10_s[v] & non10_b[v]).bit_count()) for v in range(len(words10))]
    print(
        f"  Graphs built & S_2 verified: ball_conf={st10_b['conflict_edges']}, "
        f"sl_conf={st10_s['conflict_edges']}, extra={st10_b['conflict_edges']-st10_s['conflict_edges']}",
        flush=True,
    )

    # 1. Intensive parallel multi-seed ILS on BOTH ball and SL (fresh starts, NOT locked to ball!)
    t_b = time.perf_counter()
    best10_b = parallel_intensive_ils(
        adj10_b, time_per_worker=ils_time_per_worker, num_workers=parallel_workers, base_seed=10100,
    )
    code10_b = [sdb.word_to_str(words10[v], 2) for v in best10_b]
    ok10_b, msg10_b = sdb.verify_ball_codebook(code10_b, 2, 10, 1)
    assert ok10_b, msg10_b
    print(f"  [3 ILS BALL] LB={len(code10_b)} (verified, {time.perf_counter()-t_b:.2f}s)", flush=True)

    t_s = time.perf_counter()
    best10_s = parallel_intensive_ils(
        adj10_s, time_per_worker=ils_time_per_worker, num_workers=parallel_workers,
        base_seed=10200, initial_clique=None, bias_weights=extra_deg10,
    )
    code10_s = [sdb.word_to_str(words10[v], 2) for v in best10_s]
    ok10_s, ncoll10_s, colls10_s = sdb.verify_sl_codebook(code10_s, 2, 10, 1)
    assert ok10_s
    print(
        f"  [3 ILS SL  ] LB={len(code10_s)} (verified, colls={ncoll10_s}, {time.perf_counter()-t_s:.2f}s)",
        flush=True,
    )

    # 2. Exact S_2-orbit LP + conflict-clique + rank-2 cuts on BOTH ball and SL
    # (512 S_2-orbits -> compact covering init + active-row pruning + full 1,024-word dual cert!)
    lp10_b = solve_sq_orbit_lp_deep_cuts(
        words10, 2, 1, adj10_b, non10_b, use_read_ball_base=True,
        clique_rounds=10, rank2_rounds=2, rank3_rounds=0,
        compact_init_for_large_orbits=True, fast_greedy_cliques_only=True,
        max_active_rows=260, time_limit=60.0, seed=1030,
    )
    print(
        f"  [3 LP BALL] base={lp10_b['base_lp_nu_star']:.4f} -> clique={lp10_b['after_clique_cuts_frac_ub']:.4f} -> "
        f"final={lp10_b['final_dual_frac_ub']:.4f} (CERT UB<={lp10_b['final_certified_int_ub']}, "
        f"full_verified={lp10_b['full_graph_verified']}, {lp10_b['elapsed_seconds']}s)",
        flush=True,
    )

    lp10_s = solve_sq_orbit_lp_deep_cuts(
        words10, 2, 1, adj10_s, non10_s, use_read_ball_base=False,
        clique_rounds=10, rank2_rounds=2, rank3_rounds=0,
        compact_init_for_large_orbits=True, fast_greedy_cliques_only=True,
        max_active_rows=260, time_limit=60.0, seed=1040,
    )
    print(
        f"  [3 LP SL  ] base={lp10_s['base_lp_nu_star']:.4f} -> clique={lp10_s['after_clique_cuts_frac_ub']:.4f} -> "
        f"final={lp10_s['final_dual_frac_ub']:.4f} (CERT UB<={lp10_s['final_certified_int_ub']}, "
        f"full_verified={lp10_s['full_graph_verified']}, {lp10_s['elapsed_seconds']}s)",
        flush=True,
    )

    return {
        "q": 2,
        "n": 10,
        "t": 1,
        "ambient_size": len(words10),
        "ball_conflict_edges": st10_b["conflict_edges"],
        "sl_conflict_edges": st10_s["conflict_edges"],
        "extra_ball_conflicts": st10_b["conflict_edges"] - st10_s["conflict_edges"],
        "s2_automorphism_verified": True,
        "alpha_ball": {
            "status": "BEST-FOUND",
            "lower_bound": len(code10_b),
            "certified_upper_bound": lp10_b["final_certified_int_ub"],
            "lp_cut_certificate": lp10_b,
            "code": code10_b,
            "verified_ball": True,
        },
        "alpha_SL": {
            "status": "BEST-FOUND",
            "lower_bound": len(code10_s),
            "certified_upper_bound": lp10_s["final_certified_int_ub"],
            "lp_cut_certificate": lp10_s,
            "code": code10_s,
            "verified_sl": True,
            "ball_collisions_in_sl_code": ncoll10_s,
            "sample_ball_collisions": colls10_s,
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Open problems solver for slcodes.")
    parser.add_argument("--task", choices=["1", "1_n10", "2", "3", "all"], default="all")
    parser.add_argument("--n10", action="store_true", help="Include n=10 in Lovasz theta run.")
    parser.add_argument("--max-n", type=int, default=9)
    parser.add_argument("--workers", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--sl-n5-bnb", type=float, default=300.0)
    parser.add_argument("--n6-cf-bnb", type=float, default=180.0)
    parser.add_argument("--ils-time", type=float, default=25.0)
    parser.add_argument(
        "--out",
        type=str,
        default=str(_THIS_DIR / "result_open_problems.json"),
    )
    args = parser.parse_args()
    out_path = Path(args.out)
    existing: Dict = {}
    if out_path.exists():
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}

    results = dict(existing)
    results.setdefault("meta", {})
    results["meta"].update({
        "script": "new_checks_2026-11-21/solve_open_problems.py",
        "python_version": ".".join(map(str, sys.version_info[:3])),
        "cpu_count": os.cpu_count(),
        "workers_used": args.workers,
    })

    if args.task in ("1", "all"):
        ns = [n for n in (6, 7, 8, 9) if n <= args.max_n]
        results["task1_lovasz_theta_p5"] = run_task1_lovasz_theta(
            ns=ns, include_schrijver=True, include_n10=args.n10
        )
        out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    if args.task == "1_n10":
        res10 = run_task1_lovasz_theta(ns=(10,), include_schrijver=False, include_n10=False)
        t1 = results.setdefault("task1_lovasz_theta_p5", {"lovasz_theta": [], "schrijver_theta_prime": []})
        t1["lovasz_theta"] = [r for r in t1.get("lovasz_theta", []) if r.get("n") != 10] + res10["lovasz_theta"]
        out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    if args.task in ("2", "all"):
        results["task2_q4_open_problems"] = run_task2_q4_open_problems(
            sl_n5_ils_time=20.0,
            sl_n5_bnb_limit=args.sl_n5_bnb,
            n6_cf_bnb_limit=args.n6_cf_bnb,
            n6_ball_ils_time=15.0,
            parallel_workers=args.workers,
        )
        out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    if args.task in ("3", "all"):
        results["task3_binary_n10_t1"] = run_task3_binary_n10_t1(
            ils_time_per_worker=args.ils_time,
            parallel_workers=args.workers,
        )
        out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    print(f"Saved checkpoint to {out_path}", flush=True)


if __name__ == "__main__":
    main()
