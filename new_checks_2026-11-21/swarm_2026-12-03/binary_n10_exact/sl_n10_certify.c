/*
 * sl_n10_certify.c — Self-contained C99 exact solver & certifier for:
 *   - Task A: Exact A_CF(2, n, 1) (d_L >= 5) for n = 6..10 and h <= 2, 3 at n = 10
 *   - Task B: Exact alpha_SL(2, 10, 1) (d_SL >= 3 on {0,1}^10, 1024 vertices, 102,523 edges)
 *             plus small-n sanity controls alpha_SL(2, n, 1) for n = 6..9 and multi-restart
 *             Tabu / Iterated Local Search heuristic lower-bound finder.
 *
 * Exact pruning architecture for Task B (100% self-certified from first principles, zero external tables):
 *   1. Builds G_SL(2,10,1), G_CF(2,10,1), and G_ball(2,10,1) directly from exact DP / read-ball definitions.
 *   2. Programmatically verifies on all 1024x1024 pairs that bit-complement (x ^ 1023, S_2) IS an
 *      automorphism of G_SL(2,10,1) (and verifies string reversal is NOT an automorphism and is never used).
 *   3. Self-certifies from scratch via exact Tomita MCS BBMC (zero symmetry assumed):
 *        - exact 16-subcube subset DP tables alpha16_orig[64][65536]
 *        - exact dyadic prefix-subcube capacities: cap32[32], cap64[16], cap128[8], cap256[4]
 *        - exact half-space capacities: alpha(H0) = 16, alpha(H1) = 16
 *   4. Uses S_2 involution (H0 <-> H1) so WLOG |C cap H0| >= need0 = ceil(T / 2).
 *   5. Combines O(1) hierarchical dyadic-subcube tree bounds (on both H0 and H1, plus saturated
 *      dyadic subcube masking) with Tomita MCS greedy clique-cover + single-swap re-coloring
 *      (color_half_mcs, half_cc_ub, full_cc_mcs_lt).
 *   6. Includes --verify-cliques runtime clique-validity assertions and --test-controls (200 random
 *      subgraph fuzz tests vs unpruned brute-force DFS + hidden 27-word SL code positive control
 *      + n=6..9 exact controls).
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>

#define N_BITS 10
#define N_VERTS 1024
#define W 16
#define HW 8
#define HALF 512

typedef uint64_t u64;

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline void set_bit(u64 *arr, int idx) { arr[idx >> 6] |= (1ULL << (idx & 63)); }
static inline int get_bit(const u64 *arr, int idx) { return (int)((arr[idx >> 6] >> (idx & 63)) & 1ULL); }

/* -------------------------------------------------------------------------
 * First-principles Levenshtein (d_L), Sequence-Levenshtein (d_SL), & B_1
 * ------------------------------------------------------------------------- */
static void lev_and_sl_bits(int u, int v, int n, int *d_lev, int *d_sl) {
    int a[16], b[16];
    for (int i = 0; i < n; i++) {
        a[i] = (u >> (n - 1 - i)) & 1;
        b[i] = (v >> (n - 1 - i)) & 1;
    }
    int dp[16][16];
    for (int i = 0; i <= n; i++) dp[i][0] = i;
    for (int j = 0; j <= n; j++) dp[0][j] = j;
    for (int i = 1; i <= n; i++) {
        for (int j = 1; j <= n; j++) {
            int sub = dp[i - 1][j - 1] + (a[i - 1] != b[j - 1]);
            int del = dp[i - 1][j] + 1;
            int ins = dp[i][j - 1] + 1;
            int m = (sub < del) ? sub : del;
            dp[i][j] = (m < ins) ? m : ins;
        }
    }
    *d_lev = dp[n][n];
    int best = dp[n][n];
    for (int j = 0; j <= n; j++) if (dp[n][j] < best) best = dp[n][j];
    for (int i = 0; i <= n; i++) if (dp[i][n] < best) best = dp[i][n];
    *d_sl = best;
}

static int max_run_bits(int u, int n) {
    int best = 1, cur = 1;
    int prev = (u >> (n - 1)) & 1;
    for (int i = 1; i < n; i++) {
        int c = (u >> (n - 1 - i)) & 1;
        if (c == prev) {
            cur++;
            if (cur > best) best = cur;
        } else {
            prev = c;
            cur = 1;
        }
    }
    return best;
}

static void build_graphs_n(int n, u64 g_cf[][W], u64 g_ball[][W], u64 g_sl[][W]) {
    int N = 1 << n;
    int nw = (N + 63) >> 6;
    for (int i = 0; i < N; i++) {
        memset(g_cf[i], 0, (size_t)nw * sizeof(u64));
        memset(g_ball[i], 0, (size_t)nw * sizeof(u64));
        memset(g_sl[i], 0, (size_t)nw * sizeof(u64));
    }
    for (int i = 0; i < N; i++) {
        for (int j = i + 1; j < N; j++) {
            int dl, dsl;
            lev_and_sl_bits(i, j, n, &dl, &dsl);
            if (dl <= 4) { set_bit(g_cf[i], j); set_bit(g_cf[j], i); }
            if (dsl <= 2) { set_bit(g_sl[i], j); set_bit(g_sl[j], i); }
        }
    }
    static u64 owners[N_VERTS][W];
    for (int i = 0; i < N; i++) memset(owners[i], 0, (size_t)nw * sizeof(u64));
    for (int u = 0; u < N; u++) {
        set_bit(owners[u], u);
        for (int p = 0; p < n; p++) set_bit(owners[u ^ (1 << p)], u);
        for (int s = 0; s < n; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = u & ((1 << s) - 1);
            int base = hi | (lo << 1);
            set_bit(owners[base], u);
            set_bit(owners[base | 1], u);
        }
        for (int s = 0; s < n; s++) {
            int hi = (u >> (s + 1)) << (s + 1);
            int lo = (u & ((1 << (s + 1)) - 1)) >> 1;
            int base = hi | lo;
            set_bit(owners[base], u);
            set_bit(owners[base | (1 << s)], u);
        }
    }
    for (int y = 0; y < N; y++) {
        int list[64], cnt = 0;
        for (int w = 0; w < nw; w++) {
            u64 m = owners[y][w];
            while (m) {
                int b = __builtin_ctzll(m);
                list[cnt++] = (w << 6) | b;
                m &= m - 1;
            }
        }
        for (int a = 0; a < cnt; a++) {
            int u = list[a];
            for (int w = 0; w < nw; w++) g_ball[u][w] |= owners[y][w];
        }
    }
    for (int u = 0; u < N; u++) g_ball[u][u >> 6] &= ~(1ULL << (u & 63));
}

static u64 graph_fnv1a_n(const u64 g[][W], int N, int *edges_out) {
    int nw = (N + 63) >> 6;
    u64 h = 14695981039346656037ULL;
    int e = 0;
    for (int i = 0; i < N; i++) {
        for (int w = 0; w < nw; w++) {
            e += __builtin_popcountll(g[i][w]);
            h ^= g[i][w];
            h *= 1099511628211ULL;
        }
    }
    *edges_out = e / 2;
    return h;
}

static int check_perm_aut(const u64 g[][W], int N, const int *perm) {
    for (int i = 0; i < N; i++) {
        int pi = perm[i];
        for (int j = 0; j < N; j++) {
            if (get_bit(g[i], j) != get_bit(g[pi], perm[j])) return 0;
        }
    }
    return 1;
}

/* -------------------------------------------------------------------------
 * Generic zero-symmetry Tomita MCS exact MIS solver (for Task A, subcube
 * capacity self-certification, and n=6..9 sanity controls)
 * ------------------------------------------------------------------------- */
typedef struct {
    int N, nw;
    int perm_to_orig[N_VERTS];
    u64 adj[N_VERTS][W];
    u64 nonadj[N_VERTS][W];
    int best_sz;
    int best_sol[64];
    int cur_sol[64];
    u64 nodes;
} GenericBBMC;

static void gbbmc_init(GenericBBMC *E, const u64 orig_g[][W], const int *verts, int nverts) {
    E->N = nverts;
    E->nw = (nverts + 63) >> 6;
    int used[N_VERTS];
    int deg[N_VERTS];
    memset(used, 0, (size_t)nverts * sizeof(int));
    for (int i = 0; i < nverts; i++) {
        int d = 0;
        for (int j = 0; j < nverts; j++)
            if (i != j && get_bit(orig_g[verts[i]], verts[j])) d++;
        deg[i] = d;
    }
    for (int pos = nverts - 1; pos >= 0; pos--) {
        int best = -1, best_d = -1;
        for (int i = 0; i < nverts; i++) {
            if (!used[i] && deg[i] > best_d) { best_d = deg[i]; best = i; }
        }
        used[best] = 1;
        E->perm_to_orig[pos] = verts[best];
        for (int i = 0; i < nverts; i++) {
            if (!used[i] && get_bit(orig_g[verts[best]], verts[i])) deg[i]--;
        }
    }
    for (int i = 0; i < nverts; i++) {
        memset(E->adj[i], 0, (size_t)E->nw * sizeof(u64));
        memset(E->nonadj[i], 0, (size_t)E->nw * sizeof(u64));
        int oi = E->perm_to_orig[i];
        for (int j = 0; j < nverts; j++) {
            if (i == j) continue;
            int oj = E->perm_to_orig[j];
            if (get_bit(orig_g[oi], oj)) set_bit(E->adj[i], j);
            else set_bit(E->nonadj[i], j);
        }
    }
    E->best_sz = 0;
    E->nodes = 0;
}

static void gbbmc_dfs(GenericBBMC *E, const u64 *P_in, int depth) {
    E->nodes++;
    int nw = E->nw;
    int min_need = E->best_sz + 1 - depth;
    if (min_need <= 0) {
        E->best_sz = depth;
        memcpy(E->best_sol, E->cur_sol, (size_t)depth * sizeof(int));
        return;
    }
    u64 rem[W];
    int first_w = nw, pop = 0;
    for (int w = 0; w < nw; w++) {
        rem[w] = P_in[w];
        pop += __builtin_popcountll(rem[w]);
        if (rem[w] && first_w == nw) first_w = w;
    }
    if (pop < min_need) return;

    int limit = min_need - 1;
    if (limit > 32) limit = 32;
    u64 Q[32][W];
    int k = 0;
    while (k < limit && first_w < nw) {
        memset(Q[k], 0, (size_t)nw * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = (first_w << 6) | b;
        rem[first_w] ^= (1ULL << b);
        Q[k][first_w] |= (1ULL << b);
        u64 cand[W];
        int has = 0;
        for (int w = first_w; w < nw; w++) {
            cand[w] = rem[w] & E->adj[v][w];
            if (cand[w]) has = 1;
        }
        while (has) {
            int cw = first_w;
            while (cw < nw && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = (cw << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            Q[k][cw] |= (1ULL << cb);
            has = 0;
            for (int w = cw; w < nw; w++) {
                cand[w] &= E->adj[u][w];
                if (cand[w]) has = 1;
            }
        }
        k++;
        while (first_w < nw && !rem[first_w]) first_w++;
    }
    if (first_w == nw) return;

    if (limit >= 2) {
        for (int rw = first_w; rw < nw; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = (rw << 6) | rb;
                int placed = 0;
                for (int c1 = 0; c1 < limit && !placed; c1++) {
                    int bad_cnt = 0, bw = -1, bb = -1;
                    for (int w = 0; w < nw; w++) {
                        u64 inter = Q[c1][w] & E->nonadj[v][w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) { bad_cnt = 2; break; }
                            bad_cnt = 1; bw = w; bb = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        int u = (bw << 6) | bb;
                        for (int c2 = 0; c2 < limit; c2++) {
                            if (c2 == c1) continue;
                            u64 conf = 0;
                            for (int w = 0; w < nw; w++) conf |= (Q[c2][w] & E->nonadj[u][w]);
                            if (!conf) {
                                Q[c1][bw] ^= (1ULL << bb);
                                Q[c2][bw] |= (1ULL << bb);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
            }
        }
        while (first_w < nw && !rem[first_w]) first_w++;
        if (first_w == nw) return;
    }

    int verts[N_VERTS], cols[N_VERTS], cnt = 0;
    while (first_w < nw) {
        k++;
        int b = __builtin_ctzll(rem[first_w]);
        int v = (first_w << 6) | b;
        rem[first_w] ^= (1ULL << b);
        verts[cnt] = v; cols[cnt] = k; cnt++;
        u64 cand[W];
        int has = 0;
        for (int w = first_w; w < nw; w++) {
            cand[w] = rem[w] & E->adj[v][w];
            if (cand[w]) has = 1;
        }
        while (has) {
            int cw = first_w;
            while (cw < nw && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = (cw << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            verts[cnt] = u; cols[cnt] = k; cnt++;
            has = 0;
            for (int w = cw; w < nw; w++) {
                cand[w] &= E->adj[u][w];
                if (cand[w]) has = 1;
            }
        }
        while (first_w < nw && !rem[first_w]) first_w++;
    }

    u64 P[W];
    memcpy(P, P_in, (size_t)nw * sizeof(u64));
    for (int i = cnt - 1; i >= 0; i--) {
        if (depth + cols[i] <= E->best_sz) return;
        int v = verts[i];
        P[v >> 6] ^= (1ULL << (v & 63));
        E->cur_sol[depth] = v;
        if (depth + 1 > E->best_sz) {
            E->best_sz = depth + 1;
            memcpy(E->best_sol, E->cur_sol, (size_t)(depth + 1) * sizeof(int));
        }
        u64 Pnext[W];
        int any = 0;
        for (int w = 0; w < nw; w++) {
            Pnext[w] = P[w] & E->nonadj[v][w];
            if (Pnext[w]) any = 1;
        }
        if (any) gbbmc_dfs(E, Pnext, depth + 1);
    }
}

static int solve_generic_mis(GenericBBMC *E, const u64 orig_g[][W], const int *verts, int nverts, int *out_orig) {
    gbbmc_init(E, orig_g, verts, nverts);
    u64 rootP[W];
    memset(rootP, 0, sizeof(rootP));
    for (int i = 0; i < nverts; i++) set_bit(rootP, i);
    gbbmc_dfs(E, rootP, 0);
    if (out_orig) {
        for (int i = 0; i < E->best_sz; i++) out_orig[i] = E->perm_to_orig[E->best_sol[i]];
    }
    return E->best_sz;
}

/* -------------------------------------------------------------------------
 * Task B: Exact Half-Split + Dyadic-Subcube + Tomita MCS Solver on n = 10
 * ------------------------------------------------------------------------- */
static u64 orig_adj[N_VERTS][W];
static u64 orig_nonadj[N_VERTS][W];
static u64 aux_cf_adj[N_VERTS][W];
static u64 aux_ball_adj[N_VERTS][W];

static int perm_to_orig[N_VERTS];
static int orig_to_perm[N_VERTS];
static u64 adj[N_VERTS][W];
static u64 nonadj[N_VERTS][W];

/* Self-certified dyadic subcube capacities (computed from scratch at startup) */
static uint8_t alpha16_orig[64][65536];
static int cap32[32];
static int cap64[16];
static int cap128[8];
static int cap256[4];
static int g_alpha_h0 = 16;
static int g_alpha_h1 = 16;

/* Permuted bitmasks of dyadic blocks in H0 for instant saturated-block clearing */
static u64 mask64_perm[8][HW];
static u64 mask128_perm[4][HW];
static u64 mask256_perm[2][HW];

static int g_verify_cliques = 0;
static int g_order_mode = 0; /* 0 = internal H0 degeneracy ordering (default), 1 = cross-boosted */

static void build_n10_ordered_and_dyadic(GenericBBMC *E, u64 *subcube_nodes_out) {
    for (int i = 0; i < N_VERTS; i++) {
        memset(orig_nonadj[i], 0, sizeof(orig_nonadj[i]));
        for (int j = 0; j < N_VERTS; j++) {
            if (i != j && !get_bit(orig_adj[i], j)) set_bit(orig_nonadj[i], j);
        }
    }

    for (int half = 0; half < 2; half++) {
        int base = half * HALF;
        int used[HALF];
        memset(used, 0, sizeof(used));
        int score[HALF];
        for (int i = 0; i < HALF; i++) {
            int d_in = 0, d_cross = 0, u = base + i;
            for (int j = 0; j < HALF; j++) {
                if (get_bit(orig_adj[u], base + j)) d_in++;
                if (get_bit(orig_adj[u], (HALF - base) + j)) d_cross++;
            }
            score[i] = (half == 0 && g_order_mode == 1) ? (4 * d_in + 3 * d_cross) : d_in;
        }
        for (int pos = HALF - 1; pos >= 0; pos--) {
            int best = -1, best_s = -1;
            for (int i = 0; i < HALF; i++) {
                if (!used[i] && score[i] > best_s) {
                    best_s = score[i];
                    best = i;
                }
            }
            used[best] = 1;
            perm_to_orig[base + pos] = base + best;
            orig_to_perm[base + best] = base + pos;
            int u = base + best;
            int dec = (half == 0 && g_order_mode == 1) ? 4 : 1;
            for (int i = 0; i < HALF; i++) {
                if (!used[i] && get_bit(orig_adj[u], base + i)) score[i] -= dec;
            }
        }
    }

    memset(adj, 0, sizeof(adj));
    memset(nonadj, 0, sizeof(nonadj));
    for (int i = 0; i < N_VERTS; i++) {
        int oi = perm_to_orig[i];
        for (int j = 0; j < N_VERTS; j++) {
            if (i == j) continue;
            int oj = perm_to_orig[j];
            if (get_bit(orig_adj[oi], oj)) set_bit(adj[i], j);
            else set_bit(nonadj[i], j);
        }
    }

    /* Precompute permuted masks for H0 dyadic subcubes */
    memset(mask64_perm, 0, sizeof(mask64_perm));
    memset(mask128_perm, 0, sizeof(mask128_perm));
    memset(mask256_perm, 0, sizeof(mask256_perm));
    for (int oi = 0; oi < HALF; oi++) {
        int pi = orig_to_perm[oi];
        set_bit(mask64_perm[oi >> 6], pi);
        set_bit(mask128_perm[oi >> 7], pi);
        set_bit(mask256_perm[oi >> 8], pi);
    }

    /* Exact 16-subcube subset DP tables (64 blocks x 65536 masks) */
    for (int blk = 0; blk < 64; blk++) {
        int base = blk * 16;
        uint16_t lcomp[16];
        for (int i = 0; i < 16; i++) {
            uint16_t mask = 0;
            for (int j = i + 1; j < 16; j++) {
                if (!get_bit(orig_adj[base + i], base + j)) mask |= (uint16_t)(1u << j);
            }
            lcomp[i] = mask;
        }
        alpha16_orig[blk][0] = 0;
        for (uint32_t m = 1; m < 65536; m++) {
            int v = __builtin_ctz(m);
            uint32_t m_wo = m ^ (1u << v);
            uint8_t a = alpha16_orig[blk][m_wo];
            uint8_t b = (uint8_t)(1 + alpha16_orig[blk][m_wo & lcomp[v]]);
            alpha16_orig[blk][m] = (b > a) ? b : a;
        }
    }

    /* Self-certify exact capacities of all 32-, 64-, 128-, and 256-subcubes from scratch */
    u64 sub_nodes = 0;
    int vs[256];
    for (int b = 0; b < 32; b++) {
        for (int i = 0; i < 32; i++) vs[i] = b * 32 + i;
        cap32[b] = solve_generic_mis(E, orig_adj, vs, 32, NULL);
        sub_nodes += E->nodes;
    }
    for (int b = 0; b < 16; b++) {
        for (int i = 0; i < 64; i++) vs[i] = b * 64 + i;
        cap64[b] = solve_generic_mis(E, orig_adj, vs, 64, NULL);
        sub_nodes += E->nodes;
    }
    for (int b = 0; b < 8; b++) {
        for (int i = 0; i < 128; i++) vs[i] = b * 128 + i;
        cap128[b] = solve_generic_mis(E, orig_adj, vs, 128, NULL);
        sub_nodes += E->nodes;
    }
    for (int b = 0; b < 4; b++) {
        for (int i = 0; i < 256; i++) vs[i] = b * 256 + i;
        cap256[b] = solve_generic_mis(E, orig_adj, vs, 256, NULL);
        sub_nodes += E->nodes;
    }
    if (subcube_nodes_out) *subcube_nodes_out = sub_nodes;
}

/* Fast O(1) exact dyadic tree upper bound on alpha(G[P_orig cap H1]) */
static inline int dyadic_ub_h1(const u64 *P_orig) {
    int c64[8];
    for (int w = 0; w < 8; w++) {
        u64 m = P_orig[8 + w];
        int blk = 32 + (w << 2);
        int a0 = alpha16_orig[blk + 0][(uint16_t)m];
        int a1 = alpha16_orig[blk + 1][(uint16_t)(m >> 16)];
        int a2 = alpha16_orig[blk + 2][(uint16_t)(m >> 32)];
        int a3 = alpha16_orig[blk + 3][(uint16_t)(m >> 48)];
        int b32_base = 16 + (w << 1);
        int s0 = a0 + a1; if (s0 > cap32[b32_base + 0]) s0 = cap32[b32_base + 0];
        int s1 = a2 + a3; if (s1 > cap32[b32_base + 1]) s1 = cap32[b32_base + 1];
        int cw = s0 + s1; if (cw > cap64[8 + w]) cw = cap64[8 + w];
        c64[w] = cw;
    }
    int o0 = c64[0] + c64[1]; if (o0 > cap128[4]) o0 = cap128[4];
    int o1 = c64[2] + c64[3]; if (o1 > cap128[5]) o1 = cap128[5];
    int o2 = c64[4] + c64[5]; if (o2 > cap128[6]) o2 = cap128[6];
    int o3 = c64[6] + c64[7]; if (o3 > cap128[7]) o3 = cap128[7];
    int q0 = o0 + o1; if (q0 > cap256[2]) q0 = cap256[2];
    int q1 = o2 + o3; if (q1 > cap256[3]) q1 = cap256[3];
    int tot = q0 + q1; if (tot > g_alpha_h1) tot = g_alpha_h1;
    return tot;
}

typedef struct {
    uint8_t c16[32];
    uint8_t c32[16];
    uint8_t c64[8];
    uint8_t c128[4];
    uint8_t c256[2];
} H0Counts;

/* Fast O(1) exact dyadic tree upper bound on ADDITIONAL vertices A0 subseteq P_orig cap H0
 * given already-chosen independent set S0 subseteq H0 with block counts `hc`. */
static inline int dyadic_ub_h0(const u64 *P_orig, const H0Counts *hc, int s0) {
    int c64[8];
    for (int w = 0; w < 8; w++) {
        int rem64 = cap64[w] - hc->c64[w];
        if (rem64 <= 0) { c64[w] = 0; continue; }
        u64 m = P_orig[w];
        int blk = w << 2;
        int a0 = alpha16_orig[blk + 0][(uint16_t)m];
        int r16_0 = alpha16_orig[blk + 0][65535] - hc->c16[blk + 0];
        if (a0 > r16_0) a0 = r16_0;

        int a1 = alpha16_orig[blk + 1][(uint16_t)(m >> 16)];
        int r16_1 = alpha16_orig[blk + 1][65535] - hc->c16[blk + 1];
        if (a1 > r16_1) a1 = r16_1;

        int a2 = alpha16_orig[blk + 2][(uint16_t)(m >> 32)];
        int r16_2 = alpha16_orig[blk + 2][65535] - hc->c16[blk + 2];
        if (a2 > r16_2) a2 = r16_2;

        int a3 = alpha16_orig[blk + 3][(uint16_t)(m >> 48)];
        int r16_3 = alpha16_orig[blk + 3][65535] - hc->c16[blk + 3];
        if (a3 > r16_3) a3 = r16_3;

        int b32 = w << 1;
        int u0 = a0 + a1;
        int r32_0 = cap32[b32 + 0] - hc->c32[b32 + 0];
        if (u0 > r32_0) u0 = r32_0;

        int u1 = a2 + a3;
        int r32_1 = cap32[b32 + 1] - hc->c32[b32 + 1];
        if (u1 > r32_1) u1 = r32_1;

        int cw = u0 + u1;
        if (cw > rem64) cw = rem64;
        c64[w] = cw;
    }
    int o0 = c64[0] + c64[1]; if (o0 > cap128[0] - hc->c128[0]) o0 = cap128[0] - hc->c128[0];
    int o1 = c64[2] + c64[3]; if (o1 > cap128[1] - hc->c128[1]) o1 = cap128[1] - hc->c128[1];
    int o2 = c64[4] + c64[5]; if (o2 > cap128[2] - hc->c128[2]) o2 = cap128[2] - hc->c128[2];
    int o3 = c64[6] + c64[7]; if (o3 > cap128[3] - hc->c128[3]) o3 = cap128[3] - hc->c128[3];
    int q0 = o0 + o1; if (q0 > cap256[0] - hc->c256[0]) q0 = cap256[0] - hc->c256[0];
    int q1 = o2 + o3; if (q1 > cap256[1] - hc->c256[1]) q1 = cap256[1] - hc->c256[1];
    int tot = q0 + q1;
    if (tot > g_alpha_h0 - s0) tot = g_alpha_h0 - s0;
    return tot;
}

static void assert_cliques_valid(u64 Q[][W], int num_q, int w_lo, int nw) {
    for (int c = 0; c < num_q; c++) {
        int vs[128], n = 0;
        for (int w = 0; w < nw; w++) {
            u64 m = Q[c][w];
            while (m) {
                int b = __builtin_ctzll(m);
                vs[n++] = ((w_lo + w) << 6) | b;
                m &= m - 1;
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                if (!get_bit(adj[vs[i]], vs[j])) {
                    fprintf(stderr, "FATAL: invalid clique! %d and %d not adjacent\n", vs[i], vs[j]);
                    abort();
                }
            }
        }
    }
}

static int color_half_mcs(const u64 *P_in, int w_lo, int min_need,
                          int *verts, int *cols, int *cnt_out) {
    int limit = min_need - 1;
    if (limit < 0) limit = 0;
    if (limit > 32) limit = 32;

    u64 rem[HW];
    int first_w = HW;
    for (int w = 0; w < HW; w++) {
        rem[w] = P_in[w_lo + w];
        if (rem[w] && first_w == HW) first_w = w;
    }
    if (first_w == HW) { *cnt_out = 0; return 0; }

    u64 Q[32][W];
    int k = 0;
    while (k < limit && first_w < HW) {
        u64 *qc = Q[k];
        memset(qc, 0, HW * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        qc[first_w] |= (1ULL << b);
        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            qc[cw] |= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        k++;
        while (first_w < HW && !rem[first_w]) first_w++;
    }

    if (first_w == HW) {
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo, HW);
        *cnt_out = 0;
        return k;
    }

    if (limit >= 2) {
        for (int rw = first_w; rw < HW; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = ((w_lo + rw) << 6) | rb;
                const u64 *nv = nonadj[v] + w_lo;
                int placed = 0;
                for (int c1 = 0; c1 < limit && !placed; c1++) {
                    int bad_cnt = 0, bad_w = -1, bad_b = -1;
                    for (int w = 0; w < HW; w++) {
                        u64 inter = Q[c1][w] & nv[w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) { bad_cnt = 2; break; }
                            bad_cnt = 1; bad_w = w; bad_b = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        int u = ((w_lo + bad_w) << 6) | bad_b;
                        const u64 *nu = nonadj[u] + w_lo;
                        for (int c2 = 0; c2 < limit; c2++) {
                            if (c2 == c1) continue;
                            u64 conflict = 0;
                            for (int w = 0; w < HW; w++) conflict |= (Q[c2][w] & nu[w]);
                            if (!conflict) {
                                Q[c1][bad_w] ^= (1ULL << bad_b);
                                Q[c2][bad_w] |= (1ULL << bad_b);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
            }
        }
        while (first_w < HW && !rem[first_w]) first_w++;
    }

    if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo, HW);
    if (first_w == HW) { *cnt_out = 0; return k; }

    int cnt = 0;
    while (first_w < HW) {
        k++;
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        verts[cnt] = v; cols[cnt] = k; cnt++;
        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            verts[cnt] = u; cols[cnt] = k; cnt++;
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        while (first_w < HW && !rem[first_w]) first_w++;
    }
    *cnt_out = cnt;
    return k;
}

static int half_cc_ub(const u64 *P_in, int w_lo, int max_cliques) {
    if (max_cliques <= 0) {
        for (int w = 0; w < HW; w++) if (P_in[w_lo + w]) return 1;
        return 0;
    }
    int limit = max_cliques;
    if (limit > 32) limit = 32;
    u64 rem[HW];
    int first_w = HW;
    for (int w = 0; w < HW; w++) {
        rem[w] = P_in[w_lo + w];
        if (rem[w] && first_w == HW) first_w = w;
    }
    if (first_w == HW) return 0;

    u64 Q[32][W];
    int k = 0;
    while (k < limit && first_w < HW) {
        u64 *qc = Q[k];
        memset(qc, 0, HW * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = ((w_lo + first_w) << 6) | b;
        rem[first_w] ^= (1ULL << b);
        qc[first_w] |= (1ULL << b);
        u64 cand[HW];
        int has_cand = 0;
        for (int w = first_w; w < HW; w++) {
            cand[w] = rem[w] & adj[v][w_lo + w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < HW && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = ((w_lo + cw) << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            qc[cw] |= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < HW; w++) {
                cand[w] &= adj[u][w_lo + w];
                if (cand[w]) has_cand = 1;
            }
        }
        k++;
        while (first_w < HW && !rem[first_w]) first_w++;
    }
    if (first_w == HW) {
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo, HW);
        return k;
    }
    if (limit >= 2) {
        for (int rw = first_w; rw < HW; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = ((w_lo + rw) << 6) | rb;
                const u64 *nv = nonadj[v] + w_lo;
                int placed = 0;
                for (int c1 = 0; c1 < limit && !placed; c1++) {
                    int bad_cnt = 0, bad_w = -1, bad_b = -1;
                    for (int w = 0; w < HW; w++) {
                        u64 inter = Q[c1][w] & nv[w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) { bad_cnt = 2; break; }
                            bad_cnt = 1; bad_w = w; bad_b = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        int u = ((w_lo + bad_w) << 6) | bad_b;
                        const u64 *nu = nonadj[u] + w_lo;
                        for (int c2 = 0; c2 < limit; c2++) {
                            if (c2 == c1) continue;
                            u64 conflict = 0;
                            for (int w = 0; w < HW; w++) conflict |= (Q[c2][w] & nu[w]);
                            if (!conflict) {
                                Q[c1][bad_w] ^= (1ULL << bad_b);
                                Q[c2][bad_w] |= (1ULL << bad_b);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
                if (!placed) return max_cliques + 1;
            }
        }
        if (g_verify_cliques) assert_cliques_valid(Q, k, w_lo, HW);
        return k;
    }
    return max_cliques + 1;
}

static int full_cc_mcs_lt(const u64 *P_in, int limit_lt) {
    int max_c = limit_lt - 1;
    if (max_c <= 0) {
        for (int w = 0; w < W; w++) if (P_in[w]) return 0;
        return 1;
    }
    if (max_c > 32) max_c = 32;
    u64 rem[W];
    int first_w = W;
    for (int w = 0; w < W; w++) {
        rem[w] = P_in[w];
        if (rem[w] && first_w == W) first_w = w;
    }
    if (first_w == W) return 1;

    u64 Q[32][W];
    int k = 0;
    while (k < max_c && first_w < W) {
        u64 *qc = Q[k];
        memset(qc, 0, W * sizeof(u64));
        int b = __builtin_ctzll(rem[first_w]);
        int v = (first_w << 6) | b;
        rem[first_w] ^= (1ULL << b);
        qc[first_w] |= (1ULL << b);
        u64 cand[W];
        int has_cand = 0;
        for (int w = first_w; w < W; w++) {
            cand[w] = rem[w] & adj[v][w];
            if (cand[w]) has_cand = 1;
        }
        while (has_cand) {
            int cw = first_w;
            while (cw < W && !cand[cw]) cw++;
            int cb = __builtin_ctzll(cand[cw]);
            int u = (cw << 6) | cb;
            rem[cw] ^= (1ULL << cb);
            cand[cw] ^= (1ULL << cb);
            qc[cw] |= (1ULL << cb);
            has_cand = 0;
            for (int w = cw; w < W; w++) {
                cand[w] &= adj[u][w];
                if (cand[w]) has_cand = 1;
            }
        }
        k++;
        while (first_w < W && !rem[first_w]) first_w++;
    }
    if (first_w == W) {
        if (g_verify_cliques) assert_cliques_valid(Q, k, 0, W);
        return 1;
    }
    if (max_c >= 2) {
        for (int rw = first_w; rw < W; rw++) {
            u64 m = rem[rw];
            while (m) {
                int rb = __builtin_ctzll(m);
                m ^= (1ULL << rb);
                int v = (rw << 6) | rb;
                const u64 *nv = nonadj[v];
                int placed = 0;
                for (int c1 = 0; c1 < max_c && !placed; c1++) {
                    int bad_cnt = 0, bad_w = -1, bad_b = -1;
                    for (int w = 0; w < W; w++) {
                        u64 inter = Q[c1][w] & nv[w];
                        if (inter) {
                            if (bad_cnt || (inter & (inter - 1))) { bad_cnt = 2; break; }
                            bad_cnt = 1; bad_w = w; bad_b = __builtin_ctzll(inter);
                        }
                    }
                    if (bad_cnt == 0) {
                        Q[c1][rw] |= (1ULL << rb);
                        rem[rw] ^= (1ULL << rb);
                        placed = 1;
                    } else if (bad_cnt == 1) {
                        int u = (bad_w << 6) | bad_b;
                        const u64 *nu = nonadj[u];
                        for (int c2 = 0; c2 < max_c; c2++) {
                            if (c2 == c1) continue;
                            u64 conflict = 0;
                            for (int w = 0; w < W; w++) conflict |= (Q[c2][w] & nu[w]);
                            if (!conflict) {
                                Q[c1][bad_w] ^= (1ULL << bad_b);
                                Q[c2][bad_w] |= (1ULL << bad_b);
                                Q[c1][rw] |= (1ULL << rb);
                                rem[rw] ^= (1ULL << rb);
                                placed = 1;
                                break;
                            }
                        }
                    }
                }
                if (!placed) return 0;
            }
        }
        if (g_verify_cliques) assert_cliques_valid(Q, k, 0, W);
        return 1;
    }
    return 0;
}

static int g_T = 28;
static int g_need0 = 14;
static int g_found = 0;
static int g_sol[64];
static int g_sol_len = 0;

static int bbmc_single_half(const u64 *P_in, const u64 *P_orig_in, int w_lo, int need,
                            int *cur_path, int cur_len, u64 *nodes) {
    (*nodes)++;
    if (need <= 0) {
        if (!__atomic_exchange_n(&g_found, 1, __ATOMIC_SEQ_CST)) {
            g_sol_len = cur_len;
            memcpy(g_sol, cur_path, (size_t)cur_len * sizeof(int));
        }
        return 1;
    }
    if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) return 0;

    if (w_lo == HW && P_orig_in != NULL) {
        if (dyadic_ub_h1(P_orig_in) < need) return 0;
    }

    int verts[HALF], cols[HALF], cnt = 0;
    int k = color_half_mcs(P_in, w_lo, need, verts, cols, &cnt);
    if (k < need) return 0;

    u64 P[W];
    u64 P_orig[W];
    for (int w = w_lo; w < w_lo + HW; w++) P[w] = P_in[w];
    if (w_lo == HW && P_orig_in != NULL) {
        for (int w = 8; w < 16; w++) P_orig[w] = P_orig_in[w];
    }

    for (int i = cnt - 1; i >= 0; i--) {
        if (cols[i] < need) return 0;
        int v = verts[i];
        int ov = perm_to_orig[v];
        P[v >> 6] ^= (1ULL << (v & 63));
        if (w_lo == HW && P_orig_in != NULL) P_orig[ov >> 6] ^= (1ULL << (ov & 63));
        cur_path[cur_len] = v;
        if (need == 1) {
            if (!__atomic_exchange_n(&g_found, 1, __ATOMIC_SEQ_CST)) {
                g_sol_len = cur_len + 1;
                memcpy(g_sol, cur_path, (size_t)(cur_len + 1) * sizeof(int));
            }
            return 1;
        }
        u64 Pnext[W];
        u64 Pnext_orig[W];
        int any = 0;
        for (int w = w_lo; w < w_lo + HW; w++) {
            Pnext[w] = P[w] & nonadj[v][w];
            if (Pnext[w]) any = 1;
        }
        if (any) {
            if (w_lo == HW && P_orig_in != NULL) {
                for (int w = 8; w < 16; w++) Pnext_orig[w] = P_orig[w] & orig_nonadj[ov][w];
                if (bbmc_single_half(Pnext, Pnext_orig, w_lo, need - 1, cur_path, cur_len + 1, nodes)) return 1;
            } else {
                if (bbmc_single_half(Pnext, NULL, w_lo, need - 1, cur_path, cur_len + 1, nodes)) return 1;
            }
        }
    }
    return 0;
}

static inline void h0counts_add(H0Counts *hc, int ov) {
    hc->c16[ov >> 4]++;
    hc->c32[ov >> 5]++;
    hc->c64[ov >> 6]++;
    hc->c128[ov >> 7]++;
    hc->c256[ov >> 8]++;
}

static int bbmc_phase1(const u64 *P_in, const u64 *P_orig_in, const H0Counts *hc_in,
                       int s0, int *cur_path, u64 *nodes) {
    (*nodes)++;
    if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) return 0;

    /* Fast O(1) dyadic bound on H1 */
    int ub1 = dyadic_ub_h1(P_orig_in);

    /* Case A: stop picking in H0 (valid iff s0 >= g_need0 and s0 + ub1 >= g_T) */
    if (s0 >= g_need0 && s0 + ub1 >= g_T) {
        if (bbmc_single_half(P_in, P_orig_in, HW, g_T - s0, cur_path, s0, nodes)) return 1;
    }
    if (s0 >= g_alpha_h0) return 0;
    if (g_alpha_h0 + ub1 < g_T) return 0;

    /* Fast O(1) dyadic bound on remaining picks in H0 */
    int ub0_dy = dyadic_ub_h0(P_orig_in, hc_in, s0);
    int min_take0 = g_need0 - s0;
    if (min_take0 < 1) min_take0 = 1;
    if (g_T - s0 - ub1 > min_take0) min_take0 = g_T - s0 - ub1;
    if (ub0_dy < min_take0) return 0;
    if (s0 + ub0_dy + ub1 < g_T) return 0;

    /* Refine ub1 with Tomita MCS clique cover on H1 when probe < ub1 */
    if (s0 >= 2) {
        int probe = g_T - g_need0 - 1;
        /* Also if s0 + ub0_dy < g_alpha_h0, even larger probe = g_T - (s0 + ub0_dy) - 1 can prune! */
        int alt_probe = g_T - (s0 + ub0_dy) - 1;
        if (alt_probe > probe) probe = alt_probe;
        if (probe >= ub1) probe = ub1 - 1;
        if (probe >= 1) {
            int h1_cc = half_cc_ub(P_in, HW, probe);
            if (h1_cc <= probe) ub1 = h1_cc;
        }
    }
    if (g_alpha_h0 + ub1 < g_T) return 0;
    if (g_T - s0 - ub1 > min_take0) min_take0 = g_T - s0 - ub1;
    if (ub0_dy < min_take0) return 0;
    if (s0 + ub0_dy + ub1 < g_T) return 0;

    int verts[HALF], cols[HALF], cnt = 0;
    int k0 = color_half_mcs(P_in, 0, min_take0, verts, cols, &cnt);
    if (k0 < min_take0) return 0;

    int r0 = s0 + ((k0 < ub0_dy) ? k0 : ub0_dy);
    if (r0 > g_alpha_h0) r0 = g_alpha_h0;
    if (r0 + ub1 < g_T) return 0;

    /* If r0 < g_alpha_h0 and we didn't probe H1 up to g_T - r0 - 1 yet, probe now! */
    if (s0 >= 2 && g_T - r0 - 1 >= 1 && g_T - r0 - 1 < ub1) {
        int p2 = g_T - r0 - 1;
        int h1_cc2 = half_cc_ub(P_in, HW, p2);
        if (h1_cc2 <= p2) {
            ub1 = h1_cc2;
            if (r0 + ub1 < g_T) return 0;
            if (g_T - s0 - ub1 > min_take0) {
                min_take0 = g_T - s0 - ub1;
                if (k0 < min_take0 || ub0_dy < min_take0) return 0;
            }
        }
    }

    /* Joint Tomita MCS clique cover across H0 U H1 when close */
    if (s0 >= 3 && r0 + ub1 <= g_T + 3) {
        if (full_cc_mcs_lt(P_in, g_T - s0)) return 0;
    }

    u64 P[W];
    u64 P_orig[W];
    memcpy(P, P_in, sizeof(P));
    memcpy(P_orig, P_orig_in, sizeof(P_orig));

    for (int i = cnt - 1; i >= 0; i--) {
        int c = cols[i];
        if (c < min_take0) return 0;
        if (dyadic_ub_h0(P_orig, hc_in, s0) < min_take0) return 0;

        int v = verts[i];
        int ov = perm_to_orig[v];
        P[v >> 6] ^= (1ULL << (v & 63));
        P_orig[ov >> 6] ^= (1ULL << (ov & 63));

        u64 Pnext[W];
        u64 Pnext_orig[W];
        for (int w = 0; w < W; w++) {
            Pnext[w] = P[w] & nonadj[v][w];
            Pnext_orig[w] = P_orig[w] & orig_nonadj[ov][w];
        }

        H0Counts hc_next = *hc_in;
        h0counts_add(&hc_next, ov);

        /* Clear saturated dyadic subcubes in H0 in lockstep on both Pnext and Pnext_orig */
        int b64 = ov >> 6;
        if (hc_next.c64[b64] >= cap64[b64]) {
            Pnext_orig[b64] = 0ULL;
            for (int w = 0; w < HW; w++) Pnext[w] &= ~mask64_perm[b64][w];
        }
        int b128 = ov >> 7;
        if (hc_next.c128[b128] >= cap128[b128]) {
            Pnext_orig[(b128 << 1) + 0] = 0ULL;
            Pnext_orig[(b128 << 1) + 1] = 0ULL;
            for (int w = 0; w < HW; w++) Pnext[w] &= ~mask128_perm[b128][w];
        }
        int b256 = ov >> 8;
        if (hc_next.c256[b256] >= cap256[b256]) {
            for (int w = (b256 << 2); w < (b256 << 2) + 4; w++) Pnext_orig[w] = 0ULL;
            for (int w = 0; w < HW; w++) Pnext[w] &= ~mask256_perm[b256][w];
        }

        if (g_verify_cliques) {
            /* Assert Pnext and Pnext_orig remain in exact bijection */
            int p1 = 0, p2 = 0;
            for (int w = 0; w < W; w++) {
                p1 += __builtin_popcountll(Pnext[w]);
                p2 += __builtin_popcountll(Pnext_orig[w]);
            }
            if (p1 != p2) {
                fprintf(stderr, "FATAL: Pnext / Pnext_orig popcount mismatch (%d vs %d)!\n", p1, p2);
                abort();
            }
        }

        cur_path[s0] = v;
        if (bbmc_phase1(Pnext, Pnext_orig, &hc_next, s0 + 1, cur_path, nodes)) return 1;
    }
    return 0;
}

typedef struct {
    u64 P[W];
    u64 P_orig[W];
    H0Counts hc;
    int s0;
    int path[4];
} Job;

typedef struct {
    Job *jobs;
    int njobs;
    int *next_idx;
    u64 nodes;
    int verbose_progress;
    double t_start;
} WArg;

static pthread_mutex_t g_prog_mtx = PTHREAD_MUTEX_INITIALIZER;
static double g_last_prog = 0.0;

static void *wfn(void *arg) {
    WArg *wa = (WArg *)arg;
    u64 nodes = 0;
    int cur_path[64];
    while (1) {
        if (__atomic_load_n(&g_found, __ATOMIC_RELAXED)) break;
        int idx = __atomic_fetch_add(wa->next_idx, 1, __ATOMIC_SEQ_CST);
        if (idx >= wa->njobs) break;
        memcpy(cur_path, wa->jobs[idx].path, (size_t)wa->jobs[idx].s0 * sizeof(int));
        bbmc_phase1(wa->jobs[idx].P, wa->jobs[idx].P_orig, &wa->jobs[idx].hc,
                    wa->jobs[idx].s0, cur_path, &nodes);
        if (wa->verbose_progress) {
            double tnow = now_sec();
            if (tnow - g_last_prog >= 10.0) {
                if (pthread_mutex_trylock(&g_prog_mtx) == 0) {
                    if (tnow - g_last_prog >= 10.0) {
                        g_last_prog = tnow;
                        fprintf(stderr, "  [progress T=%d] job %d / %d (%.1f%%), thread_nodes=%llu, elapsed=%.1fs\n",
                                g_T, idx + 1, wa->njobs, 100.0 * (double)(idx + 1) / (double)wa->njobs,
                                (unsigned long long)nodes, tnow - wa->t_start);
                    }
                    pthread_mutex_unlock(&g_prog_mtx);
                }
            }
        }
    }
    wa->nodes = nodes;
    return NULL;
}

/* -------------------------------------------------------------------------
 * Positive Controls: 200 Random Subgraph Fuzz Tests + Hidden 27-Word SL Code
 * ------------------------------------------------------------------------- */
static int bf_best_with_need0(const int *vs, int n, int need0) {
    int best = 0;
    int adj_m[32], is_h0[32], h0_mask = 0;
    for (int i = 0; i < n; i++) {
        int m = 0;
        for (int j = 0; j < n; j++) {
            if (i != j && get_bit(adj[vs[i]], vs[j])) m |= (1 << j);
        }
        adj_m[i] = m;
        is_h0[i] = (vs[i] < HALF) ? 1 : 0;
        if (is_h0[i]) h0_mask |= (1 << i);
    }
    int stk_cand[40], stk_s0[40], stk_tot[40];
    stk_cand[0] = (n == 32) ? -1 : ((1 << n) - 1);
    stk_s0[0] = 0;
    stk_tot[0] = 0;
    int sp = 1;
    while (sp > 0) {
        sp--;
        int cand = stk_cand[sp];
        int s0 = stk_s0[sp];
        int tot = stk_tot[sp];
        if (s0 >= need0 && tot > best) best = tot;
        if (tot + __builtin_popcount((unsigned)cand) <= best) continue;
        if (s0 + __builtin_popcount((unsigned)(cand & h0_mask)) < need0) continue;
        while (cand) {
            int i = __builtin_ctz((unsigned)cand);
            cand ^= (1 << i);
            stk_cand[sp] = cand & ~adj_m[i];
            stk_s0[sp] = s0 + is_h0[i];
            stk_tot[sp] = tot + 1;
            sp++;
            if (tot + __builtin_popcount((unsigned)cand) <= best) break;
            if (s0 + __builtin_popcount((unsigned)(cand & h0_mask)) < need0) break;
        }
    }
    return best;
}

static int run_positive_controls(void) {
    int saved_verify = g_verify_cliques;
    g_verify_cliques = 1;

    uint64_t rng = 0x20261203cafebabeULL;
    int fuzz_trials = 200;
    int fuzz_disagree = 0;
    for (int tr = 0; tr < fuzz_trials; tr++) {
        int m = 24 + (int)(rng % 7);
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        int vs[32];
        u64 subP[W], subP_orig[W];
        memset(subP, 0, sizeof(subP));
        memset(subP_orig, 0, sizeof(subP_orig));
        int cnt = 0;
        while (cnt < m) {
            rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
            int v = (int)((rng >> 33) & 1023);
            if (!get_bit(subP, v)) {
                set_bit(subP, v);
                set_bit(subP_orig, perm_to_orig[v]);
                vs[cnt++] = v;
            }
        }
        int need0 = 2 + (tr % 4);
        int bf = bf_best_with_need0(vs, m, need0);
        if (bf < need0) continue;

        H0Counts hc0;
        memset(&hc0, 0, sizeof(hc0));
        int path[64];
        u64 nodes = 0;

        g_T = bf; g_need0 = need0; g_found = 0;
        int r_yes = bbmc_phase1(subP, subP_orig, &hc0, 0, path, &nodes);
        int sol_ok = (r_yes == 1 && g_found == 1 && g_sol_len == bf);
        if (sol_ok) {
            int c_h0 = 0;
            for (int a = 0; a < g_sol_len; a++) {
                if (g_sol[a] < HALF) c_h0++;
                if (!get_bit(subP, g_sol[a])) sol_ok = 0;
                for (int b = a + 1; b < g_sol_len; b++) {
                    if (g_sol[a] == g_sol[b] || get_bit(adj[g_sol[a]], g_sol[b])) sol_ok = 0;
                }
            }
            if (c_h0 < need0) sol_ok = 0;
        }
        g_T = bf + 1; g_need0 = need0; g_found = 0;
        int r_no = bbmc_phase1(subP, subP_orig, &hc0, 0, path, &nodes);
        if (!sol_ok || r_no != 0) fuzz_disagree++;
    }

    /* Hidden 27-word SL code (bit-complement of gpu_sl_T27 so |C cap H0| = 14 >= need0 = 14!)
     * embedded inside 260-vertex subgraph of real G_SL(2,10,1) */
    const char *sl27_raw[27] = {
        "0000101110","0000110000","0001000110","0001111111","0010110101","0011001000",
        "0011001111","0011111001","0100001111","0100111001","0101010000","0110000100",
        "0111011101","1000000000","1000111010","1001001001","1010001010","1010101111",
        "1011110110","1100000110","1100110111","1101111000","1110011000","1110101001",
        "1111000000","1111001011","1111111111"
    };
    u64 hiddenP[W], hiddenP_orig[W];
    memset(hiddenP, 0, sizeof(hiddenP));
    memset(hiddenP_orig, 0, sizeof(hiddenP_orig));
    int hcnt = 0;
    for (int i = 0; i < 27; i++) {
        int oi = 0;
        for (int b = 0; b < 10; b++) oi = (oi << 1) | (sl27_raw[i][b] - '0');
        oi ^= 1023; /* bit-complement puts 14 words in H0 and 13 words in H1 */
        int pi = orig_to_perm[oi];
        if (!get_bit(hiddenP, pi)) {
            set_bit(hiddenP, pi);
            set_bit(hiddenP_orig, oi);
            hcnt++;
        }
    }
    while (hcnt < 260) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        int oi = (int)((rng >> 33) & 1023);
        int pi = orig_to_perm[oi];
        if (!get_bit(hiddenP, pi)) {
            set_bit(hiddenP, pi);
            set_bit(hiddenP_orig, oi);
            hcnt++;
        }
    }
    H0Counts hc0;
    memset(&hc0, 0, sizeof(hc0));
    int path[64];
    u64 n27 = 0, n28 = 0;
    g_T = 27; g_need0 = 14; g_found = 0;
    int found27 = bbmc_phase1(hiddenP, hiddenP_orig, &hc0, 0, path, &n27);
    int sol27_ok = (found27 == 1 && g_sol_len == 27);
    if (sol27_ok) {
        for (int a = 0; a < 27; a++) {
            int oa = perm_to_orig[g_sol[a]];
            for (int b = a + 1; b < 27; b++) {
                int ob = perm_to_orig[g_sol[b]];
                if (oa == ob || get_bit(orig_adj[oa], ob)) sol27_ok = 0;
            }
        }
    }
    g_T = 28; g_need0 = 14; g_found = 0;
    int found28 = bbmc_phase1(hiddenP, hiddenP_orig, &hc0, 0, path, &n28);

    printf("{\n");
    printf("  \"fuzz_subgraphs_tested\": %d, \"fuzz_disagreements\": %d,\n", fuzz_trials, fuzz_disagree);
    printf("  \"hidden_sl27_in_260v_found_27\": %s, \"hidden_sl27_valid\": %s, \"nodes_27\": %llu,\n",
           found27 ? "true" : "false", sol27_ok ? "true" : "false", (unsigned long long)n27);
    printf("  \"hidden_sl27_in_260v_rejects_28\": %s, \"nodes_28\": %llu,\n",
           found28 ? "false" : "true", (unsigned long long)n28);
    printf("  \"verify_cliques_and_bijection_assertions\": true,\n");
    printf("  \"ALL_CONTROLS_OK\": %s\n",
           (fuzz_disagree == 0 && sol27_ok && !found28) ? "true" : "false");
    printf("}\n");

    g_verify_cliques = saved_verify;
    return (fuzz_disagree == 0 && sol27_ok && !found28) ? 0 : 1;
}

/* -------------------------------------------------------------------------
 * Multi-restart Tabu / (1,2)-Swap Iterated Local Search (--ils <sec>)
 * ------------------------------------------------------------------------- */
typedef struct {
    int thread_id;
    double seconds;
    int best_size;
    int best_code[64];
    u64 iters;
} ILSArg;

static inline u64 xorshift64(u64 *s) {
    u64 x = *s;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *s = x;
    return x;
}

static void *ils_worker(void *arg) {
    ILSArg *sa = (ILSArg *)arg;
    u64 rng = 0x9e3779b97f4a7c15ULL ^ ((u64)(sa->thread_id + 1) * 0xbf58476d1ce4e5b9ULL);
    double t_end = now_sec() + sa->seconds;

    int in_set[N_VERTS], conf_cnt[N_VERTS], conf_who[N_VERTS], tabu[N_VERTS];
    int sol[64], sol_sz = 0;
    sa->best_size = 0;
    sa->iters = 0;

    while (now_sec() < t_end) {
        memset(in_set, 0, sizeof(in_set));
        memset(conf_cnt, 0, sizeof(conf_cnt));
        memset(conf_who, 0, sizeof(conf_who));
        memset(tabu, 0, sizeof(tabu));
        sol_sz = 0;

        int order[N_VERTS];
        for (int i = 0; i < N_VERTS; i++) order[i] = i;
        for (int i = N_VERTS - 1; i > 0; i--) {
            int j = (int)(xorshift64(&rng) % (u64)(i + 1));
            int tmp = order[i]; order[i] = order[j]; order[j] = tmp;
        }
        for (int k = 0; k < N_VERTS; k++) {
            int v = order[k];
            if (conf_cnt[v] == 0) {
                in_set[v] = 1;
                sol[sol_sz++] = v;
                for (int w = 0; w < W; w++) {
                    u64 m = orig_adj[v][w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        int u = (w << 6) | b;
                        conf_cnt[u]++;
                        conf_who[u] = v;
                        m &= m - 1;
                    }
                }
            }
        }

        for (int step = 1; step <= 25000; step++) {
            sa->iters++;
            if ((step & 1023) == 0 && now_sec() >= t_end) break;

            int free_list[64], nfree = 0;
            int one_list[N_VERTS], none = 0;
            for (int v = 0; v < N_VERTS; v++) {
                if (!in_set[v]) {
                    if (conf_cnt[v] == 0 && nfree < 64) free_list[nfree++] = v;
                    else if (conf_cnt[v] == 1) one_list[none++] = v;
                }
            }
            if (nfree > 0) {
                int v = free_list[xorshift64(&rng) % (u64)nfree];
                in_set[v] = 1;
                sol[sol_sz++] = v;
                for (int w = 0; w < W; w++) {
                    u64 m = orig_adj[v][w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        int u = (w << 6) | b;
                        if (conf_cnt[u] == 0) conf_who[u] = v;
                        conf_cnt[u]++;
                        m &= m - 1;
                    }
                }
                if (sol_sz > sa->best_size) {
                    sa->best_size = sol_sz;
                    memcpy(sa->best_code, sol, (size_t)sol_sz * sizeof(int));
                }
                continue;
            }

            int by_owner_head[N_VERTS], by_owner_next[N_VERTS];
            for (int i = 0; i < sol_sz; i++) by_owner_head[sol[i]] = -1;
            for (int k = 0; k < none; k++) {
                int u = one_list[k];
                int x = conf_who[u];
                by_owner_next[k] = by_owner_head[x];
                by_owner_head[x] = k;
            }
            int found_12 = 0, rem_x = -1, add_u1 = -1, add_u2 = -1;
            for (int i = 0; i < sol_sz && !found_12; i++) {
                int x = sol[i];
                for (int k1 = by_owner_head[x]; k1 != -1 && !found_12; k1 = by_owner_next[k1]) {
                    int u1 = one_list[k1];
                    for (int k2 = by_owner_next[k1]; k2 != -1; k2 = by_owner_next[k2]) {
                        int u2 = one_list[k2];
                        if (!get_bit(orig_adj[u1], u2)) {
                            found_12 = 1; rem_x = x; add_u1 = u1; add_u2 = u2;
                            break;
                        }
                    }
                }
            }
            if (found_12) {
                in_set[rem_x] = 0;
                for (int i = 0; i < sol_sz; i++) if (sol[i] == rem_x) { sol[i] = sol[--sol_sz]; break; }
                in_set[add_u1] = 1; sol[sol_sz++] = add_u1;
                in_set[add_u2] = 1; sol[sol_sz++] = add_u2;
            } else if (none > 0 && (xorshift64(&rng) % 100) < 94) {
                int pick_u = -1;
                for (int tries = 0; tries < 16; tries++) {
                    int u = one_list[xorshift64(&rng) % (u64)none];
                    if (tabu[u] < step) { pick_u = u; break; }
                }
                if (pick_u < 0) pick_u = one_list[xorshift64(&rng) % (u64)none];
                int x = conf_who[pick_u];
                in_set[x] = 0;
                tabu[x] = step + 7 + (int)(xorshift64(&rng) % 10);
                for (int i = 0; i < sol_sz; i++) if (sol[i] == x) { sol[i] = pick_u; break; }
                in_set[pick_u] = 1;
            } else if (sol_sz >= 2) {
                for (int d = 0; d < 2 && sol_sz > 0; d++) {
                    int idx = (int)(xorshift64(&rng) % (u64)sol_sz);
                    int x = sol[idx];
                    in_set[x] = 0;
                    tabu[x] = step + 5;
                    sol[idx] = sol[--sol_sz];
                }
            }
            memset(conf_cnt, 0, sizeof(conf_cnt));
            for (int i = 0; i < sol_sz; i++) {
                int s = sol[i];
                for (int w = 0; w < W; w++) {
                    u64 m = orig_adj[s][w];
                    while (m) {
                        int b = __builtin_ctzll(m);
                        int u = (w << 6) | b;
                        conf_cnt[u]++;
                        conf_who[u] = s;
                        m &= m - 1;
                    }
                }
            }
            if (sol_sz > sa->best_size) {
                sa->best_size = sol_sz;
                memcpy(sa->best_code, sol, (size_t)sol_sz * sizeof(int));
            }
        }
        if (sol_sz > sa->best_size) {
            sa->best_size = sol_sz;
            memcpy(sa->best_code, sol, (size_t)sol_sz * sizeof(int));
        }
    }
    return NULL;
}

/* -------------------------------------------------------------------------
 * Task A & Small-n Suite (--suite)
 * ------------------------------------------------------------------------- */
static void print_word_json_list(const int *code, int sz, int n) {
    printf("[");
    for (int i = 0; i < sz; i++) {
        char buf[16];
        for (int b = 0; b < n; b++) buf[b] = ((code[i] >> (n - 1 - b)) & 1) ? '1' : '0';
        buf[n] = '\0';
        printf("\"%s\"%s", buf, (i + 1 < sz) ? ", " : "");
    }
    printf("]");
}

static int run_task_a_and_small_suite(GenericBBMC *E) {
    u64 g_cf[N_VERTS][W], g_ball[N_VERTS][W], g_sl[N_VERTS][W];
    printf("{\n  \"task_A_and_controls\": [\n");
    for (int n = 6; n <= 10; n++) {
        double t0 = now_sec();
        build_graphs_n(n, g_cf, g_ball, g_sl);
        int N = 1 << n;
        int e_cf = 0, e_ball = 0, e_sl = 0;
        u64 h_cf = graph_fnv1a_n(g_cf, N, &e_cf);
        u64 h_ball = graph_fnv1a_n(g_ball, N, &e_ball);
        u64 h_sl = graph_fnv1a_n(g_sl, N, &e_sl);

        int all_v[N_VERTS];
        for (int i = 0; i < N; i++) all_v[i] = i;
        int sol_cf[64];
        double tc0 = now_sec();
        int a_cf = solve_generic_mis(E, g_cf, all_v, N, sol_cf);
        u64 nodes_cf = E->nodes;
        double tc1 = now_sec();

        int a_sl = -1;
        u64 nodes_sl = 0;
        double tsl = 0.0;
        int sol_sl[64];
        if (n <= 9) {
            double ts0 = now_sec();
            a_sl = solve_generic_mis(E, g_sl, all_v, N, sol_sl);
            nodes_sl = E->nodes;
            tsl = now_sec() - ts0;
        }
        printf("    {\"n\": %d, \"N\": %d, \"cf_edges\": %d, \"cf_fnv1a\": \"%016llx\", "
               "\"ball_edges\": %d, \"ball_fnv1a\": \"%016llx\", \"sl_edges\": %d, \"sl_fnv1a\": \"%016llx\", "
               "\"A_CF\": %d, \"A_CF_nodes\": %llu, \"A_CF_sec\": %.4f, \"A_CF_code\": ",
               n, N, e_cf, (unsigned long long)h_cf, e_ball, (unsigned long long)h_ball,
               e_sl, (unsigned long long)h_sl, a_cf, (unsigned long long)nodes_cf, tc1 - tc0);
        print_word_json_list(sol_cf, a_cf, n);
        if (n <= 9) {
            printf(", \"alpha_SL\": %d, \"alpha_SL_nodes\": %llu, \"alpha_SL_sec\": %.4f",
                   a_sl, (unsigned long long)nodes_sl, tsl);
        }
        printf(", \"setup_sec\": %.4f}%s\n", tc0 - t0, (n < 10) ? "," : "");
    }
    printf("  ],\n  \"n10_constrained_A_CF\": [\n");
    build_graphs_n(10, g_cf, g_ball, g_sl);
    for (int h = 2; h <= 3; h++) {
        int hv[N_VERTS], nh = 0;
        for (int i = 0; i < 1024; i++) if (max_run_bits(i, 10) <= h) hv[nh++] = i;
        int sol_cf[64];
        double t0 = now_sec();
        int acf = solve_generic_mis(E, g_cf, hv, nh, sol_cf);
        u64 n_cf = E->nodes;
        double t1 = now_sec();
        printf("    {\"n\": 10, \"max_h\": %d, \"ambient_size\": %d, \"A_CF\": %d, \"A_CF_nodes\": %llu, \"A_CF_sec\": %.4f, \"A_CF_code\": ",
               h, nh, acf, (unsigned long long)n_cf, t1 - t0);
        print_word_json_list(sol_cf, acf, 10);
        printf("}%s\n", (h < 3) ? "," : "");
    }
    printf("  ]\n}\n");
    return 0;
}

int main(int argc, char **argv) {
    int nthreads = 2;
    int test_controls = 0;
    int run_suite = 0;
    int verbose = 0;
    double ils_sec = 0.0;
    const char *graph_kind = "sl";

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--T") && i + 1 < argc) g_T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--graph") && i + 1 < argc) graph_kind = argv[++i];
        else if (!strcmp(argv[i], "--order") && i + 1 < argc) g_order_mode = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--ils") && i + 1 < argc) ils_sec = atof(argv[++i]);
        else if (!strcmp(argv[i], "--verify-cliques")) g_verify_cliques = 1;
        else if (!strcmp(argv[i], "--test-controls")) test_controls = 1;
        else if (!strcmp(argv[i], "--suite")) run_suite = 1;
        else if (!strcmp(argv[i], "--verbose")) verbose = 1;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 8) nthreads = 8;
    g_need0 = (g_T + 1) / 2;

    GenericBBMC *E = (GenericBBMC *)malloc(sizeof(GenericBBMC));
    if (!E) return 1;

    if (run_suite) {
        int rc = run_task_a_and_small_suite(E);
        free(E);
        return rc;
    }

    double t0 = now_sec();
    build_graphs_n(10, aux_cf_adj, aux_ball_adj, orig_adj);
    if (!strcmp(graph_kind, "ball")) {
        memcpy(orig_adj, aux_ball_adj, sizeof(orig_adj));
    } else if (!strcmp(graph_kind, "cf")) {
        memcpy(orig_adj, aux_cf_adj, sizeof(orig_adj));
    }

    int edges = 0;
    u64 ghash = graph_fnv1a_n(orig_adj, N_VERTS, &edges);

    if (ils_sec > 0.0) {
        pthread_t th_ils[8];
        ILSArg sa[8];
        double ts0 = now_sec();
        for (int t = 0; t < nthreads; t++) {
            sa[t].thread_id = t;
            sa[t].seconds = ils_sec;
            pthread_create(&th_ils[t], NULL, ils_worker, &sa[t]);
        }
        int best_sz = 0, best_idx = 0;
        u64 tot_iters = 0;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th_ils[t], NULL);
            tot_iters += sa[t].iters;
            if (sa[t].best_size > best_sz) { best_sz = sa[t].best_size; best_idx = t; }
        }
        int silent_b = 0;
        for (int a = 0; a < best_sz; a++)
            for (int b = a + 1; b < best_sz; b++)
                if (sa[best_idx].best_code[b] < sa[best_idx].best_code[a]) {
                    int tmp = sa[best_idx].best_code[a];
                    sa[best_idx].best_code[a] = sa[best_idx].best_code[b];
                    sa[best_idx].best_code[b] = tmp;
                }
        for (int a = 0; a < best_sz; a++)
            for (int b = a + 1; b < best_sz; b++)
                if (get_bit(aux_ball_adj[sa[best_idx].best_code[a]], sa[best_idx].best_code[b])) silent_b++;
        printf("{\"mode\": \"ils\", \"graph\": \"%s\", \"best_size\": %d, \"silent_ball_collisions\": %d, "
               "\"total_iters\": %llu, \"threads\": %d, \"elapsed_sec\": %.3f, \"codebook\": ",
               graph_kind, best_sz, silent_b, (unsigned long long)tot_iters, nthreads, now_sec() - ts0);
        print_word_json_list(sa[best_idx].best_code, best_sz, N_BITS);
        printf("}\n");
        free(E);
        return 0;
    }

    int comp_p[N_VERTS], rev_p[N_VERTS];
    for (int i = 0; i < N_VERTS; i++) {
        comp_p[i] = i ^ (N_VERTS - 1);
        int r = 0;
        for (int b = 0; b < N_BITS; b++) r = (r << 1) | ((i >> b) & 1);
        rev_p[i] = r;
    }
    int comp_aut = check_perm_aut(orig_adj, N_VERTS, comp_p);
    int rev_aut = check_perm_aut(orig_adj, N_VERTS, rev_p);
    if (!comp_aut) {
        fprintf(stderr, "ERROR: bit-complement automorphism check failed!\n");
        free(E);
        return 2;
    }

    u64 subcube_nodes = 0;
    build_n10_ordered_and_dyadic(E, &subcube_nodes);
    double t1 = now_sec();

    /* Self-certify alpha(H0) and alpha(H1) from scratch via BBMC */
    u64 P_h0[W], P_h1[W], P_orig_all[W];
    memset(P_h0, 0, sizeof(P_h0));
    memset(P_h1, 0, sizeof(P_h1));
    for (int w = 0; w < W; w++) P_orig_all[w] = ~0ULL;
    for (int w = 0; w < HW; w++) { P_h0[w] = ~0ULL; P_h1[HW + w] = ~0ULL; }
    int tmp_path[64];
    u64 n_h0_16 = 0, n_h0_17 = 0, n_h1_17 = 0;
    g_alpha_h1 = 512; /* Do not assume alpha(H1)=16 while proving it! */
    g_found = 0;
    int has_h0_16 = bbmc_single_half(P_h0, NULL, 0, 16, tmp_path, 0, &n_h0_16);
    g_found = 0;
    int has_h0_17 = bbmc_single_half(P_h0, NULL, 0, 17, tmp_path, 0, &n_h0_17);
    g_found = 0;
    int has_h1_17 = bbmc_single_half(P_h1, P_orig_all, HW, 17, tmp_path, 0, &n_h1_17);
    if (!has_h0_16 || has_h0_17 || has_h1_17) {
        fprintf(stderr, "Unexpected alpha(H0)/alpha(H1): %d %d %d\n", has_h0_16, has_h0_17, has_h1_17);
        free(E);
        return 3;
    }
    g_alpha_h0 = 16;
    g_alpha_h1 = 16;
    g_found = 0;
    double t2 = now_sec();

    if (test_controls) {
        int rc = run_positive_controls();
        free(E);
        return rc;
    }

    /* Expand root to depth 2 in H0 for fine load balance across threads */
    u64 rootP[W], rootP_orig[W];
    for (int w = 0; w < W; w++) { rootP[w] = ~0ULL; rootP_orig[w] = ~0ULL; }
    int verts1[HALF], cols1[HALF], cnt1 = 0;
    int min_root = g_need0;
    if (g_T - g_alpha_h1 > min_root) min_root = g_T - g_alpha_h1;
    color_half_mcs(rootP, 0, min_root, verts1, cols1, &cnt1);

    size_t max_jobs = 131072;
    Job *jobs = (Job *)malloc(max_jobs * sizeof(Job));
    int njobs = 0;
    u64 total_nodes = 1; /* root node */

    u64 P1[W], P1_orig[W];
    memcpy(P1, rootP, sizeof(P1));
    memcpy(P1_orig, rootP_orig, sizeof(P1_orig));
    for (int i = cnt1 - 1; i >= 0; i--) {
        if (cols1[i] < min_root) break;
        int v1 = verts1[i];
        int ov1 = perm_to_orig[v1];
        P1[v1 >> 6] ^= (1ULL << (v1 & 63));
        P1_orig[ov1 >> 6] ^= (1ULL << (ov1 & 63));

        u64 P2_in[W], P2_orig_in[W];
        for (int w = 0; w < W; w++) {
            P2_in[w] = P1[w] & nonadj[v1][w];
            P2_orig_in[w] = P1_orig[w] & orig_nonadj[ov1][w];
        }
        H0Counts hc1;
        memset(&hc1, 0, sizeof(hc1));
        h0counts_add(&hc1, ov1);

        /* Expand one more level (s0 = 1 -> s0 = 2) */
        total_nodes++;
        int ub1_d = dyadic_ub_h1(P2_orig_in);
        if (g_alpha_h0 + ub1_d < g_T) continue;
        int min_take1 = g_need0 - 1;
        if (min_take1 < 1) min_take1 = 1;
        if (g_T - 1 - ub1_d > min_take1) min_take1 = g_T - 1 - ub1_d;
        int ub0_d = dyadic_ub_h0(P2_orig_in, &hc1, 1);
        if (ub0_d < min_take1 || 1 + ub0_d + ub1_d < g_T) continue;

        int verts2[HALF], cols2[HALF], cnt2 = 0;
        int k2 = color_half_mcs(P2_in, 0, min_take1, verts2, cols2, &cnt2);
        if (k2 < min_take1) continue;
        int r0_2 = 1 + ((k2 < ub0_d) ? k2 : ub0_d);
        if (r0_2 > g_alpha_h0) r0_2 = g_alpha_h0;
        if (r0_2 + ub1_d < g_T) continue;

        u64 P2[W], P2_orig[W];
        memcpy(P2, P2_in, sizeof(P2));
        memcpy(P2_orig, P2_orig_in, sizeof(P2_orig));
        for (int j = cnt2 - 1; j >= 0; j--) {
            if (cols2[j] < min_take1) break;
            int v2 = verts2[j];
            int ov2 = perm_to_orig[v2];
            P2[v2 >> 6] ^= (1ULL << (v2 & 63));
            P2_orig[ov2 >> 6] ^= (1ULL << (ov2 & 63));
            if ((size_t)njobs >= max_jobs) {
                max_jobs *= 2;
                jobs = (Job *)realloc(jobs, max_jobs * sizeof(Job));
            }
            for (int w = 0; w < W; w++) {
                jobs[njobs].P[w] = P2[w] & nonadj[v2][w];
                jobs[njobs].P_orig[w] = P2_orig[w] & orig_nonadj[ov2][w];
            }
            jobs[njobs].hc = hc1;
            h0counts_add(&jobs[njobs].hc, ov2);
            jobs[njobs].s0 = 2;
            jobs[njobs].path[0] = v1;
            jobs[njobs].path[1] = v2;
            njobs++;
        }
    }

    if (verbose) {
        fprintf(stderr, "Setup %.3fs (subcube_nodes=%llu) | Halves alpha=16 in %.3fs | Depth-2 jobs=%d\n",
                t1 - t0, (unsigned long long)subcube_nodes, t2 - t1, njobs);
    }

    int next_idx = 0;
    pthread_t th[8];
    WArg wa[8];
    g_last_prog = now_sec();
    for (int t = 0; t < nthreads; t++) {
        wa[t].jobs = jobs;
        wa[t].njobs = njobs;
        wa[t].next_idx = &next_idx;
        wa[t].nodes = 0;
        wa[t].verbose_progress = verbose;
        wa[t].t_start = g_last_prog;
        pthread_create(&th[t], NULL, wfn, &wa[t]);
    }
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        total_nodes += wa[t].nodes;
    }
    double t3 = now_sec();

    int sol_ok = 1;
    int silent_ball = 0;
    if (g_found) {
        if (g_sol_len != g_T) sol_ok = 0;
        for (int a = 0; a < g_sol_len; a++) {
            int oa = perm_to_orig[g_sol[a]];
            for (int b = a + 1; b < g_sol_len; b++) {
                int ob = perm_to_orig[g_sol[b]];
                if (oa == ob || get_bit(orig_adj[oa], ob)) sol_ok = 0;
                else if (get_bit(aux_ball_adj[oa], ob)) silent_ball++;
            }
        }
    }

    printf("{\n");
    printf("  \"solver\": \"sl_n10_certify (Dyadic Subcube Tree + Tomita MCS Clique-Cover + S2 Half-Split)\",\n");
    printf("  \"graph\": \"%s\", \"n\": 10, \"T\": %d, \"need0\": %d, \"order_mode\": %d,\n",
           graph_kind, g_T, g_need0, g_order_mode);
    printf("  \"conflict_edges\": %d, \"graph_fnv1a\": \"%016llx\",\n", edges, (unsigned long long)ghash);
    printf("  \"complement_automorphism\": %s, \"reversal_automorphism\": %s,\n",
           comp_aut ? "true" : "false", rev_aut ? "true" : "false");
    printf("  \"dyadic_caps_self_certified\": {\"cap32_max\": %d, \"cap64_max\": %d, \"cap128_max\": %d, \"cap256_max\": %d, \"subcube_nodes\": %llu},\n",
           cap32[0], cap64[0], cap128[0], cap256[0], (unsigned long long)subcube_nodes);
    printf("  \"alpha_H0_certified\": %d, \"alpha_H1_certified\": %d, \"nodes_H0_17\": %llu, \"nodes_H1_17\": %llu,\n",
           g_alpha_h0, g_alpha_h1, (unsigned long long)n_h0_17, (unsigned long long)n_h1_17);
    printf("  \"verify_cliques_assertions\": %s,\n", g_verify_cliques ? "true" : "false");
    printf("  \"depth2_jobs\": %d, \"exists_code_of_size_T\": %s, \"complete\": true,\n",
           njobs, g_found ? "true" : "false");
    printf("  \"certified_upper_bound\": %d,\n", g_found ? -1 : g_T - 1);
    printf("  \"solution_verified_in_orig_graph\": %s,\n", g_found ? (sol_ok ? "true" : "false") : "null");
    if (g_found) {
        int orig_code[64];
        for (int a = 0; a < g_sol_len; a++) orig_code[a] = perm_to_orig[g_sol[a]];
        /* Sort ascending for clean canonical output */
        for (int a = 0; a < g_sol_len; a++)
            for (int b = a + 1; b < g_sol_len; b++)
                if (orig_code[b] < orig_code[a]) { int t = orig_code[a]; orig_code[a] = orig_code[b]; orig_code[b] = t; }
        printf("  \"silent_ball_collisions\": %d,\n  \"solution\": ", silent_ball);
        print_word_json_list(orig_code, g_sol_len, N_BITS);
        printf(",\n");
    }
    printf("  \"total_nodes\": %llu, \"threads\": %d,\n", (unsigned long long)total_nodes, nthreads);
    printf("  \"sec_setup\": %.3f, \"sec_alpha_halves\": %.3f, \"sec_search\": %.3f, \"sec_total\": %.3f\n",
           t1 - t0, t2 - t1, t3 - t2, t3 - t0);
    printf("}\n");

    free(jobs);
    free(E);
    return 0;
}
