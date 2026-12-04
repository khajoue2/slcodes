/* Exact Chromatic Numberchi(G_3(5)) + Streaming MIS count in C99.
 * Combines:
 *   1. Pre-coloring natural 11-clique K_0 = I_1(0000) with colors 0..10.
 *   2. Exact per-color reachable deletion-space bound:
 *      For each color c, reach_c = OR_{u uncolored, c legal for u} D_1(u) subset Sigma_3^4.
 *      Any valid completion satisfies sum_{c=0}^{k-1} |reach_c| >= sum_{u uncolored} |D_1(u)|!
 *   3. Fast bitset DSATUR branching (highest saturation, tie-break highest r_runs & degree).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define Q 3
#define N 5
#define NV 243
#define NY 81
#define NW 4

typedef struct { uint64_t w[NW]; } Mask;

static inline void mask_zero(Mask *m) { m->w[0] = m->w[1] = m->w[2] = m->w[3] = 0; }
static inline int mask_empty(const Mask *m) { return (m->w[0] | m->w[1] | m->w[2] | m->w[3]) == 0; }
static inline void mask_set(Mask *m, int v) { m->w[v >> 6] |= 1ULL << (v & 63); }
static inline void mask_clr(Mask *m, int v) { m->w[v >> 6] &= ~(1ULL << (v & 63)); }
static inline int mask_pop(const Mask *m) {
    return __builtin_popcountll(m->w[0]) + __builtin_popcountll(m->w[1])
         + __builtin_popcountll(m->w[2]) + __builtin_popcountll(m->w[3]);
}
static inline Mask mask_and(Mask a, Mask b) {
    Mask r = {{a.w[0] & b.w[0], a.w[1] & b.w[1], a.w[2] & b.w[2], a.w[3] & b.w[3]}};
    return r;
}
static inline Mask mask_or(Mask a, Mask b) {
    Mask r = {{a.w[0] | b.w[0], a.w[1] | b.w[1], a.w[2] | b.w[2], a.w[3] | b.w[3]}};
    return r;
}
static inline Mask mask_andnot(Mask a, Mask b) {
    Mask r = {{a.w[0] & ~b.w[0], a.w[1] & ~b.w[1], a.w[2] & ~b.w[2], a.w[3] & ~b.w[3]}};
    return r;
}

static int words[NV][N];
static uint64_t del_lo[NV], del_hi[NV];
static int r_runs[NV];
static int deg_g[NV];
static Mask adj[NV], cl_adj[NV], nonadj[NV], full_V;
static int nbr_list[NV][NV], nbr_cnt[NV];

static void build_g35(void) {
    mask_zero(&full_V);
    for (int v = 0; v < NV; v++) {
        mask_set(&full_V, v);
        int tmp = v;
        for (int i = N - 1; i >= 0; i--) { words[v][i] = tmp % Q; tmp /= Q; }
        del_lo[v] = del_hi[v] = 0;
        for (int skip = 0; skip < N; skip++) {
            int y = 0;
            for (int i = 0; i < N; i++) if (i != skip) y = y * Q + words[v][i];
            if (y < 64) del_lo[v] |= 1ULL << y;
            else        del_hi[v] |= 1ULL << (y - 64);
        }
        r_runs[v] = __builtin_popcountll(del_lo[v]) + __builtin_popcountll(del_hi[v]);
    }
    for (int u = 0; u < NV; u++) {
        mask_zero(&adj[u]);
        mask_zero(&cl_adj[u]);
        mask_set(&cl_adj[u], u);
        nbr_cnt[u] = 0;
        for (int v = 0; v < NV; v++) {
            if (u == v) continue;
            if ((del_lo[u] & del_lo[v]) | (del_hi[u] & del_hi[v])) {
                mask_set(&adj[u], v);
                mask_set(&cl_adj[u], v);
                nbr_list[u][nbr_cnt[u]++] = v;
            }
        }
        deg_g[u] = nbr_cnt[u];
    }
    for (int u = 0; u < NV; u++) {
        nonadj[u] = mask_andnot(full_V, cl_adj[u]);
    }
}

/* Streaming MIS counter (zero memory allocation) */
static uint64_t total_mis = 0;
static uint64_t mis_size_hist[30];
static clock_t bk_start;
static int bk_aborted = 0;

static void bk_count(int sz, Mask P, Mask X) {
    if (bk_aborted) return;
    if (mask_empty(&P) && mask_empty(&X)) {
        total_mis++;
        if (sz < 30) mis_size_hist[sz]++;
        if ((total_mis & 0x3FFFFFULL) == 0) {
            double s = (double)(clock() - bk_start) / CLOCKS_PER_SEC;
            if (s > 15.0) { bk_aborted = 1; return; }
        }
        return;
    }
    if (mask_empty(&P)) return;

    Mask PX = mask_or(P, X);
    int best_u = -1, min_br = 1000;
    for (int w = 0; w < NW; w++) {
        uint64_t m = PX.w[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1;
            int u = (w << 6) + b;
            Mask br = mask_and(P, cl_adj[u]);
            int c = mask_pop(&br);
            if (c < min_br) {
                min_br = c;
                best_u = u;
                if (c <= 1) break;
            }
        }
        if (min_br <= 1) break;
    }

    Mask cand = mask_and(P, cl_adj[best_u]);
    for (int w = 0; w < NW; w++) {
        uint64_t m = cand.w[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1;
            int v = (w << 6) + b;
            bk_count(sz + 1, mask_and(P, nonadj[v]), mask_and(X, nonadj[v]));
            if (bk_aborted) return;
            mask_clr(&P, v);
            mask_set(&X, v);
        }
    }
}

/* Exact k-coloring solver with reachable deletion-space pruning */
static int K_target;
static int col[NV];
static int sol_col[NV];
static uint32_t forb[NV];        /* bitmask of forbidden colors at u */
static int cnt_forb[NV][16];     /* count of colored neighbors with color c */
static uint64_t color_nodes = 0;
static clock_t col_start;
static double col_tl = 120.0;
static int col_timed_out = 0;

static inline void assign_col(int v, int c) {
    col[v] = c;
    const int *nb = nbr_list[v];
    int d = nbr_cnt[v];
    uint32_t bit = 1U << c;
    for (int i = 0; i < d; i++) {
        int u = nb[i];
        if (cnt_forb[u][c]++ == 0) {
            forb[u] |= bit;
        }
    }
}

static inline void unassign_col(int v, int c) {
    col[v] = -1;
    const int *nb = nbr_list[v];
    int d = nbr_cnt[v];
    uint32_t bit = 1U << c;
    for (int i = 0; i < d; i++) {
        int u = nb[i];
        if (--cnt_forb[u][c] == 0) {
            forb[u] &= ~bit;
        }
    }
}

static int rec_color(int ncol, int nused, int rem_wt) {
    color_nodes++;
    if ((color_nodes & 0xFFFFULL) == 0) {
        if ((double)(clock() - col_start) / CLOCKS_PER_SEC > col_tl) {
            col_timed_out = 1;
            return 0;
        }
    }
    if (ncol == NV) {
        memcpy(sol_col, col, sizeof(col));
        return 1;
    }

    /* Single pass over uncolored vertices:
     * 1) Pick MRV vertex bv (max saturation = popcount(forb[u]), tie-break r_runs[u] desc, deg_g[u] desc)
     * 2) Simultaneously accumulate reach_lo[c], reach_hi[c] for each color c = 0..K_target-1!
     */
    int bv = -1, best_sat = -1, best_r = -1, best_d = -1;
    uint64_t reach_lo[16] = {0}, reach_hi[16] = {0};
    uint32_t full_mask = (1U << K_target) - 1U;

    for (int u = 0; u < NV; u++) {
        if (col[u] >= 0) continue;
        uint32_t f = forb[u];
        int sat = __builtin_popcount(f);
        if (sat >= K_target) return 0; /* Dead end immediately! */
        if (sat > best_sat || (sat == best_sat && (r_runs[u] > best_r || (r_runs[u] == best_r && deg_g[u] > best_d)))) {
            best_sat = sat; best_r = r_runs[u]; best_d = deg_g[u]; bv = u;
        }
        uint32_t avail = full_mask & ~f;
        uint64_t dlo = del_lo[u], dhi = del_hi[u];
        while (avail) {
            int c = __builtin_ctz(avail);
            avail &= avail - 1;
            reach_lo[c] |= dlo;
            reach_hi[c] |= dhi;
        }
    }

    /* Global deletion-packing capacity bound: sum_c |reach_c| >= rem_wt!
     * Note: for colors c >= nused (not yet opened), they all have identical reach (all uncolored vertices),
     * which has size <= 81, already accurately accumulated in reach_lo[c], reach_hi[c]! */
    int total_cap = 0;
    for (int c = 0; c < K_target; c++) {
        total_cap += __builtin_popcountll(reach_lo[c]) + __builtin_popcountll(reach_hi[c]);
    }
    if (total_cap < rem_wt) return 0;

    /* Also check per-deletion-word pigeonhole!
     *Wait: every y in Sigma_3^4 appears in (|I_1(y) uncolored|) uncolored vertices, which form a CLIQUE!
     *Wait: if an uncolored vertex u has sat == K_target - 1 (forced color!), best_sat == K_target - 1 ALREADY picks bv = u
     *and does unit propagation with 1 branch! */
    uint32_t avail_bv = full_mask & ~forb[bv];
    int lim = nused + 1 < K_target ? nused + 1 : K_target;
    for (int c = 0; c < lim; c++) {
        if ((avail_bv >> c) & 1U) {
            assign_col(bv, c);
            if (rec_color(ncol + 1, c + 1 > nused ? c + 1 : nused, rem_wt - r_runs[bv])) return 1;
            unassign_col(bv, c);
            if (col_timed_out) return 0;
        }
    }
    return 0;
}

int main(void) {
    build_g35();

    /* 1. Try streaming MIS count for up to 15s */
    bk_start = clock();
    Mask X; mask_zero(&X);
    bk_count(0, full_V, X);
    double bk_sec = (double)(clock() - bk_start) / CLOCKS_PER_SEC;
    if (bk_aborted) {
        printf("G_3(5) MIS count > %llu (exceeded 15s streaming limit at %.2fs)\n",
               (unsigned long long)total_mis, bk_sec);
    } else {
        printf("G_3(5) EXACT total MIS = %llu (%.3fs)\n",
               (unsigned long long)total_mis, bk_sec);
    }
    fflush(stdout);

    /* 2. Pre-color K_0 = I_1(0000) (11 vertices) and solve k = 12, 13, 14, 15 */
    int k0_verts[11], nk0 = 0;
    int total_wt = 0;
    for (int v = 0; v < NV; v++) {
        total_wt += r_runs[v];
        if (del_lo[v] & 1ULL) k0_verts[nk0++] = v;
    }
    printf("Total deletion weight sum_v r(v) = %d, |K_0| = %d\n", total_wt, nk0);
    fflush(stdout);

    for (int k = 12; k <= 15; k++) {
        K_target = k;
        memset(col, -1, sizeof(col));
        memset(forb, 0, sizeof(forb));
        memset(cnt_forb, 0, sizeof(cnt_forb));
        int rem_wt = total_wt;
        for (int i = 0; i < nk0; i++) {
            assign_col(k0_verts[i], i);
            rem_wt -= r_runs[k0_verts[i]];
        }
        color_nodes = 0;
        col_timed_out = 0;
        col_tl = 60.0;
        col_start = clock();
        int ok = rec_color(nk0, nk0, rem_wt);
        double sec = (double)(clock() - col_start) / CLOCKS_PER_SEC;
        if (ok) {
            /* Verify proper coloring from scratch */
            int valid = 1;
            int sizes[16] = {0};
            for (int v = 0; v < NV; v++) {
                if (sol_col[v] < 0 || sol_col[v] >= k) valid = 0;
                else sizes[sol_col[v]]++;
                for (int i = 0; i < nbr_cnt[v]; i++) {
                    if (sol_col[v] == sol_col[nbr_list[v][i]]) valid = 0;
                }
            }
            printf("k=%d: COLORABLE! valid=%d nodes=%llu time=%.3fs sizes=[",
                   k, valid, (unsigned long long)color_nodes, sec);
            for (int c = 0; c < k; c++) printf("%d%s", sizes[c], c + 1 < k ? "," : "");
            printf("]\nCOL_ARRAY=");
            for (int v = 0; v < NV; v++) printf("%d%s", sol_col[v], v + 1 < NV ? "," : "");
            printf("\n");
            fflush(stdout);
            break;
        } else {
            printf("k=%d: %s nodes=%llu time=%.3fs\n",
                   k, col_timed_out ? "TIMEOUT" : "PROVED IMPOSSIBLE",
                   (unsigned long long)color_nodes, sec);
            fflush(stdout);
        }
    }
    return 0;
}
