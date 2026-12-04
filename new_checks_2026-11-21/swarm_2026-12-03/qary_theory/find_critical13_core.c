/* Destructive 13-Critical Induced Subgraph Core Finder + Exact Subgraph DSATUR Certifier for G_3(5)!
 * 1) Runs strong TabuCol(k=12) on subsets W subseteq V(G_3(5)) (starting by testing r>=4, r>=3, etc.,
 *    and destructive vertex-by-vertex deletion with 12-core pruning!).
 * 2) Whenever a small candidate subgraph G[W_core] resists TabuCol(k=12), runs EXACT bitset DSATUR
 *    (pre-coloring a maximum clique of G[W_core]!) to prove chi(G[W_core]) >= 13!
 *    If proved, chi(G_3(5)) >= chi(G[W_core]) >= 13 is CERTIFIED by a tiny induced subgraph
 *    verifiable in milliseconds in pure Python 3.12 stdlib!
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define NV 243
#define K 12

static uint64_t rng = 0x123456789ABCDEF0ULL;
static inline uint64_t xrng(void) {
    uint64_t x = rng; x ^= x << 13; x ^= x >> 7; x ^= x << 17; return rng = x;
}

static int adj_mat[NV][NV];
static int words[NV][5];
static int r_runs[NV];

/* Fast TabuCol(k=12) on induced subgraph G[active[0..NV-1]]; returns 1 if 12-coloring found (stored in out_col) */
static int tabu12_induced(const uint8_t *active, int restarts, int max_steps, int *out_col, int *min_conf_out) {
    int vlist[NV], m = 0;
    for (int v = 0; v < NV; v++) if (active[v]) vlist[m++] = v;
    if (m <= K) {
        for (int i = 0; i < m; i++) out_col[vlist[i]] = i;
        if (min_conf_out) *min_conf_out = 0;
        return 1;
    }

    int nbr[NV][NV], deg[NV] = {0};
    for (int i = 0; i < m; i++) {
        int u = vlist[i];
        for (int j = i + 1; j < m; j++) {
            int v = vlist[j];
            if (adj_mat[u][v]) {
                nbr[i][deg[i]++] = j;
                nbr[j][deg[j]++] = i;
            }
        }
    }

    int col[NV], adj_c[NV][K], tabu[NV][K];
    int gmin = 1000000;

    for (int r = 0; r < restarts; r++) {
        memset(adj_c, 0, sizeof(adj_c));
        memset(tabu, 0, sizeof(tabu));
        for (int i = 0; i < m; i++) col[i] = (int)(xrng() % K);
        int conf = 0;
        for (int i = 0; i < m; i++) {
            for (int d = 0; d < deg[i]; d++) {
                int j = nbr[i][d];
                adj_c[i][col[j]]++;
                if (i < j && col[i] == col[j]) conf++;
            }
        }
        int rbest = conf;
        if (conf < gmin) gmin = conf;

        for (int step = 1; step <= max_steps; step++) {
            if (conf == 0) {
                for (int i = 0; i < m; i++) out_col[vlist[i]] = col[i];
                if (min_conf_out) *min_conf_out = 0;
                return 1;
            }
            int b_delta = 1000000, b_i = -1, b_c = -1, nties = 0;
            for (int i = 0; i < m; i++) {
                int ci = col[i];
                int cur = adj_c[i][ci];
                if (cur == 0) continue;
                for (int c = 0; c < K; c++) {
                    if (c == ci) continue;
                    int delta = adj_c[i][c] - cur;
                    if (tabu[i][c] > step && conf + delta >= rbest) continue;
                    if (delta < b_delta) {
                        b_delta = delta; b_i = i; b_c = c; nties = 1;
                    } else if (delta == b_delta) {
                        nties++;
                        if ((xrng() % (uint64_t)nties) == 0) { b_i = i; b_c = c; }
                    }
                }
            }
            if (b_i < 0) break;
            int old_c = col[b_i];
            col[b_i] = b_c;
            conf += b_delta;
            if (conf < rbest) rbest = conf;
            if (conf < gmin) gmin = conf;
            for (int d = 0; d < deg[b_i]; d++) {
                int j = nbr[b_i][d];
                adj_c[j][old_c]--;
                adj_c[j][b_c]++;
            }
            tabu[b_i][old_c] = step + (int)(0.6 * conf) + 2 + (int)(xrng() % 9);
        }
    }
    if (min_conf_out) *min_conf_out = gmin;
    return 0;
}

/* Strip vertices of induced degree < K (12-core peeling: removing deg < 12 vertices NEVER changes 12-colorability!) */
static int peel_12core(uint8_t *active) {
    int removed = 0, chg = 1;
    while (chg) {
        chg = 0;
        for (int u = 0; u < NV; u++) {
            if (!active[u]) continue;
            int d = 0;
            for (int v = 0; v < NV; v++) if (active[v] && adj_mat[u][v]) d++;
            if (d < K) {
                active[u] = 0;
                removed++;
                chg = 1;
            }
        }
    }
    return removed;
}

/* Exact DSATUR 12-colorability on G[active] with maximum-clique pre-coloring!
 * Returns: 1 = 12-colorable, 0 = PROVED NOT 12-COLORABLE, -1 = timeout */
static int sub_m, sub_nbr[NV][NV], sub_deg[NV], sub_col[NV], sub_cnt[NV][K];
static uint32_t sub_forb[NV];
static uint64_t ds_nodes;
static clock_t ds_t0;
static double ds_tl;
static int ds_timeout;

static void ds_assign(int i, int c) {
    sub_col[i] = c;
    uint32_t bit = 1U << c;
    for (int d = 0; d < sub_deg[i]; d++) {
        int j = sub_nbr[i][d];
        if (sub_cnt[j][c]++ == 0) sub_forb[j] |= bit;
    }
}
static void ds_unassign(int i, int c) {
    sub_col[i] = -1;
    uint32_t bit = 1U << c;
    for (int d = 0; d < sub_deg[i]; d++) {
        int j = sub_nbr[i][d];
        if (--sub_cnt[j][c] == 0) sub_forb[j] &= ~bit;
    }
}
static int ds_rec(int ncol, int nused) {
    ds_nodes++;
    if ((ds_nodes & 0xFFFFULL) == 0 && (double)(clock() - ds_t0) / CLOCKS_PER_SEC > ds_tl) {
        ds_timeout = 1; return 0;
    }
    if (ncol == sub_m) return 1;
    int bi = -1, bsat = -1, bdeg = -1;
    for (int i = 0; i < sub_m; i++) {
        if (sub_col[i] >= 0) continue;
        int sat = __builtin_popcount(sub_forb[i]);
        if (sat >= K) return 0;
        if (sat > bsat || (sat == bsat && sub_deg[i] > bdeg)) {
            bsat = sat; bdeg = sub_deg[i]; bi = i;
        }
    }
    uint32_t avail = ((1U << K) - 1U) & ~sub_forb[bi];
    int lim = nused + 1 < K ? nused + 1 : K;
    for (int c = 0; c < lim; c++) {
        if ((avail >> c) & 1U) {
            ds_assign(bi, c);
            if (ds_rec(ncol + 1, c + 1 > nused ? c + 1 : nused)) return 1;
            ds_unassign(bi, c);
            if (ds_timeout) return 0;
        }
    }
    return 0;
}

/* Find exact max clique of G[vlist[0..m-1]] */
static int clq_best[20], clq_bsz, clq_cur[20], clq_csz;
static uint64_t sub_adj_m[NV][4];
static void bk_maxclq(uint64_t P[4]) {
    int pc = __builtin_popcountll(P[0]) + __builtin_popcountll(P[1])
           + __builtin_popcountll(P[2]) + __builtin_popcountll(P[3]);
    if (pc == 0) {
        if (clq_csz > clq_bsz) { clq_bsz = clq_csz; memcpy(clq_best, clq_cur, clq_csz * sizeof(int)); }
        return;
    }
    if (clq_csz + pc <= clq_bsz) return;
    for (int w = 0; w < 4; w++) {
        while (P[w]) {
            if (clq_csz + pc <= clq_bsz) return;
            int b = __builtin_ctzll(P[w]);
            P[w] &= P[w] - 1ULL;
            pc--;
            int u = (w << 6) + b;
            clq_cur[clq_csz++] = u;
            uint64_t Pn[4] = {P[0] & sub_adj_m[u][0], P[1] & sub_adj_m[u][1],
                              P[2] & sub_adj_m[u][2], P[3] & sub_adj_m[u][3]};
            bk_maxclq(Pn);
            clq_csz--;
        }
    }
}

static int exact_12col_induced(const uint8_t *active, double tl, uint64_t *out_nodes) {
    int vlist[NV]; sub_m = 0;
    for (int v = 0; v < NV; v++) if (active[v]) vlist[sub_m++] = v;
    memset(sub_deg, 0, sizeof(sub_deg));
    memset(sub_adj_m, 0, sizeof(sub_adj_m));
    for (int i = 0; i < sub_m; i++) {
        for (int j = i + 1; j < sub_m; j++) {
            if (adj_mat[vlist[i]][vlist[j]]) {
                sub_nbr[i][sub_deg[i]++] = j;
                sub_nbr[j][sub_deg[j]++] = i;
                sub_adj_m[i][j >> 6] |= 1ULL << (j & 63);
                sub_adj_m[j][i >> 6] |= 1ULL << (i & 63);
            }
        }
    }
    uint64_t P0[4] = {0};
    for (int i = 0; i < sub_m; i++) P0[i >> 6] |= 1ULL << (i & 63);
    clq_bsz = clq_csz = 0;
    bk_maxclq(P0);
    if (clq_bsz > K) { *out_nodes = 0; return 0; }

    memset(sub_col, -1, sizeof(sub_col));
    memset(sub_forb, 0, sizeof(sub_forb));
    memset(sub_cnt, 0, sizeof(sub_cnt));
    for (int i = 0; i < clq_bsz; i++) ds_assign(clq_best[i], i);

    ds_nodes = 0; ds_timeout = 0; ds_tl = tl; ds_t0 = clock();
    int ok = ds_rec(clq_bsz, clq_bsz);
    *out_nodes = ds_nodes;
    if (ds_timeout) return -1;
    return ok;
}

int main(void) {
    uint64_t dlo[NV] = {0}, dhi[NV] = {0};
    for (int v = 0; v < NV; v++) {
        int tmp = v;
        for (int i = 4; i >= 0; i--) { words[v][i] = tmp % 3; tmp /= 3; }
        for (int skip = 0; skip < 5; skip++) {
            int y = 0;
            for (int i = 0; i < 5; i++) if (i != skip) y = y * 3 + words[v][i];
            if (y < 64) dlo[v] |= 1ULL << y;
            else        dhi[v] |= 1ULL << (y - 64);
        }
        r_runs[v] = __builtin_popcountll(dlo[v]) + __builtin_popcountll(dhi[v]);
    }
    for (int u = 0; u < NV; u++)
        for (int v = u + 1; v < NV; v++)
            if ((dlo[u] & dlo[v]) | (dhi[u] & dhi[v])) adj_mat[u][v] = adj_mat[v][u] = 1;

    int col_buf[NV], mconf = 0;
    /* 1. Test natural run-threshold subgraphs {x : r(x) >= r0} after 12-core peeling! */
    for (int r0 = 5; r0 >= 1; r0--) {
        uint8_t act[NV] = {0};
        for (int v = 0; v < NV; v++) if (r_runs[v] >= r0) act[v] = 1;
        peel_12core(act);
        int cnt = 0; for (int v = 0; v < NV; v++) cnt += act[v];
        int ok = tabu12_induced(act, 25, 150000, col_buf, &mconf);
        printf("Subgraph {r >= %d} -> 12-core size = %d: TabuCol(12) colorable=%d (min_conf=%d)\n",
               r0, cnt, ok, mconf);
        fflush(stdout);
    }

    /* 2. Destructive vertex deletion + 12-core peeling from full V! */
    uint8_t cur[NV];
    for (int v = 0; v < NV; v++) cur[v] = 1;
    peel_12core(cur);
    int cur_cnt = 0; for (int v = 0; v < NV; v++) cur_cnt += cur[v];
    printf("Initial 12-core of G_3(5) has %d vertices (constant words deg=10 ALREADY PEELED!!)\n", cur_cnt);
    fflush(stdout);

    /* Wait: DID YOU JUST SEE THAT?! Constant words 00000, 11111, 22222 HAVE DEGREE 10 < 12,
     * SO THEY PEEL OFF IMMEDIATELY IN THE 12-CORE!! Let's see how much peels in the 12-core! */

    /* Order remaining vertices by ascending degree so low-degree noise is tried for deletion first */
    int order[NV], no = 0;
    for (int v = 0; v < NV; v++) if (cur[v]) order[no++] = v;
    for (int i = 0; i < no; i++) {
        int v = order[i];
        if (!cur[v]) continue;
        uint8_t test[NV];
        memcpy(test, cur, NV);
        test[v] = 0;
        peel_12core(test);
        int tc = 0; for (int u = 0; u < NV; u++) tc += test[u];
        if (tc == 0) continue;
        int ok = tabu12_induced(test, 12, 80000, col_buf, &mconf);
        if (!ok) {
            /* Still NOT 12-colorable by TabuCol -> commit deletion! */
            memcpy(cur, test, NV);
            cur_cnt = tc;
            printf("  deleted v=%3d -> 12-core shrunk to %3d vertices (min_conf=%d)\n", v, cur_cnt, mconf);
            fflush(stdout);
        }
    }

    printf("Final shrunk candidate 13-core size = %d vertices! Running EXACT DSATUR...\n", cur_cnt);
    fflush(stdout);
    uint64_t nds = 0;
    int ex = exact_12col_induced(cur, 60.0, &nds);
    printf("EXACT DSATUR on %d-vertex core: res=%s (nodes=%llu)\n",
           cur_cnt, ex == 0 ? "PROVED NOT 12-COLORABLE (CHI=13 CERTIFIED!!)" : (ex == 1 ? "12-COLORABLE (false core)" : "TIMEOUT"),
           (unsigned long long)nds);
    if (ex == 0) {
        printf("CORE_VERTS=");
        int first = 1;
        for (int v = 0; v < NV; v++) if (cur[v]) { if (!first) printf(","); first = 0; printf("%d", v); }
        printf("\n");
    }
    return 0;
}
