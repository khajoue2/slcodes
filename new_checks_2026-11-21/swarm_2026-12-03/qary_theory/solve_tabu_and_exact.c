/* Fast C99 TabuCol(k=12) for G_3(5) + Iterated (1,2)-swap / Plateau Tabu MIS search
 * for G_3(6), G_4(5), G_3(7), G_4(6).
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

static uint64_t rng_state = 0x9E3779B97F4A7C15ULL;
static inline uint64_t xorshift64(void) {
    uint64_t x = rng_state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return rng_state = x;
}

/* ==================== Part 1: TabuCol on G_3(5) for k = 12 ==================== */
static void run_tabucol_g35(int k, int restarts, int max_steps) {
    const int q = 3, n = 5, nv = 243;
    uint64_t dlo[243] = {0}, dhi[243] = {0};
    int nbr[243][243], deg[243] = {0};

    for (int v = 0; v < nv; v++) {
        int w[5], tmp = v;
        for (int i = 4; i >= 0; i--) { w[i] = tmp % q; tmp /= q; }
        for (int skip = 0; skip < 5; skip++) {
            int y = 0;
            for (int i = 0; i < 5; i++) if (i != skip) y = y * q + w[i];
            if (y < 64) dlo[v] |= 1ULL << y;
            else        dhi[v] |= 1ULL << (y - 64);
        }
    }
    for (int u = 0; u < nv; u++) {
        for (int v = u + 1; v < nv; v++) {
            if ((dlo[u] & dlo[v]) | (dhi[u] & dhi[v])) {
                nbr[u][deg[u]++] = v;
                nbr[v][deg[v]++] = u;
            }
        }
    }

    int col[243], adj_col[243][16], tabu[243][16];
    int global_min_conf = 1000000;
    clock_t t0 = clock();

    for (int r = 0; r < restarts; r++) {
        memset(adj_col, 0, sizeof(adj_col));
        memset(tabu, 0, sizeof(tabu));
        for (int v = 0; v < nv; v++) col[v] = (int)(xorshift64() % (uint64_t)k);
        int conf = 0;
        for (int u = 0; u < nv; u++) {
            for (int i = 0; i < deg[u]; i++) {
                int v = nbr[u][i];
                adj_col[u][col[v]]++;
                if (u < v && col[u] == col[v]) conf++;
            }
        }
        int best_r_conf = conf;

        for (int step = 1; step <= max_steps; step++) {
            if (conf == 0) {
                printf("FOUND %d-COLORING OF G_3(5) at restart=%d step=%d (%.3fs)!\nCOL12=",
                       k, r, step, (double)(clock() - t0) / CLOCKS_PER_SEC);
                for (int v = 0; v < nv; v++) printf("%d%s", col[v], v + 1 < nv ? "," : "");
                printf("\n");
                fflush(stdout);
                return;
            }
            int best_delta = 1000000, best_v = -1, best_c = -1, nties = 0;
            for (int u = 0; u < nv; u++) {
                int cu = col[u];
                int cur_c = adj_col[u][cu];
                if (cur_c == 0) continue;
                for (int c = 0; c < k; c++) {
                    if (c == cu) continue;
                    int delta = adj_col[u][c] - cur_c;
                    int is_tabu = (tabu[u][c] > step);
                    if (is_tabu && conf + delta >= best_r_conf) continue;
                    if (delta < best_delta) {
                        best_delta = delta; best_v = u; best_c = c; nties = 1;
                    } else if (delta == best_delta) {
                        nties++;
                        if ((xorshift64() % (uint64_t)nties) == 0) {
                            best_v = u; best_c = c;
                        }
                    }
                }
            }
            if (best_v < 0) break;
            int old_c = col[best_v];
            col[best_v] = best_c;
            conf += best_delta;
            if (conf < best_r_conf) best_r_conf = conf;
            if (conf < global_min_conf) global_min_conf = conf;
            for (int i = 0; i < deg[best_v]; i++) {
                int w = nbr[best_v][i];
                adj_col[w][old_c]--;
                adj_col[w][best_c]++;
            }
            tabu[best_v][old_c] = step + (int)(0.6 * conf) + 1 + (int)(xorshift64() % 10);
        }
    }
    printf("TabuCol(k=%d) finished %d restarts x %d steps (%.2fs): global_min_conflicts = %d\n",
           k, restarts, max_steps, (double)(clock() - t0) / CLOCKS_PER_SEC, global_min_conf);
    fflush(stdout);
}

/* ==================== Part 2: Fast Bitset (1,2)-Swap + Plateau Tabu MIS ==================== */
static void run_mis_search(int q, int n, double time_limit_sec, int known_lb) {
    int nv = 1;
    for (int i = 0; i < n; i++) nv *= q;
    int ny = nv / q;
    int nw_v = (nv + 63) / 64;
    int nw_y = (ny + 63) / 64;

    uint64_t *del_m = calloc((size_t)nv * nw_y, sizeof(uint64_t));
    for (int v = 0; v < nv; v++) {
        int w[10], tmp = v;
        for (int i = n - 1; i >= 0; i--) { w[i] = tmp % q; tmp /= q; }
        for (int skip = 0; skip < n; skip++) {
            int y = 0;
            for (int i = 0; i < n; i++) if (i != skip) y = y * q + w[i];
            del_m[(size_t)v * nw_y + (y >> 6)] |= 1ULL << (y & 63);
        }
    }

    uint64_t *adj = calloc((size_t)nv * nw_v, sizeof(uint64_t));
    int *deg = calloc(nv, sizeof(int));
    for (int u = 0; u < nv; u++) {
        const uint64_t *du = &del_m[(size_t)u * nw_y];
        for (int v = u + 1; v < nv; v++) {
            const uint64_t *dv = &del_m[(size_t)v * nw_y];
            uint64_t inter = 0;
            for (int w = 0; w < nw_y; w++) inter |= du[w] & dv[w];
            if (inter) {
                adj[(size_t)u * nw_v + (v >> 6)] |= 1ULL << (v & 63);
                adj[(size_t)v * nw_v + (u >> 6)] |= 1ULL << (u & 63);
                deg[u]++; deg[v]++;
            }
        }
    }

    int **nbr = malloc(nv * sizeof(int *));
    for (int u = 0; u < nv; u++) {
        nbr[u] = malloc((deg[u] + 1) * sizeof(int));
        int k = 0;
        for (int w = 0; w < nw_v; w++) {
            uint64_t m = adj[(size_t)u * nw_v + w];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1;
                nbr[u][k++] = (w << 6) + b;
            }
        }
    }

    /* Fix the q simplicial constant words c^n! */
    int *fixed_in = calloc(nv, sizeof(int));
    int *removed = calloc(nv, sizeof(int));
    for (int c = 0; c < q; c++) {
        int v = 0;
        for (int i = 0; i < n; i++) v = v * q + c;
        fixed_in[v] = 1;
        removed[v] = 1;
        for (int i = 0; i < deg[v]; i++) removed[nbr[v][i]] = 1;
    }

    /* Check iterated neighborhood dominance N[v] subseteq N[u] in remaining graph! */
    int dom_removed = 0;
    int changed = 1;
    while (changed) {
        changed = 0;
        for (int u = 0; u < nv; u++) {
            if (removed[u]) continue;
            /* Check if some active neighbor v of u satisfies N'[v] subseteq N'[u] */
            for (int idx = 0; idx < deg[u]; idx++) {
                int v = nbr[u][idx];
                if (removed[v]) continue;
                /* Check if every active neighbor w of v is either u or adjacent to u */
                int sub = 1;
                for (int j = 0; j < deg[v]; j++) {
                    int w = nbr[v][j];
                    if (removed[w] || w == u) continue;
                    if (!((adj[(size_t)u * nw_v + (w >> 6)] >> (w & 63)) & 1ULL)) {
                        sub = 0; break;
                    }
                }
                if (sub) {
                    removed[u] = 1;
                    dom_removed++;
                    changed = 1;
                    break;
                }
            }
        }
    }

    int n_act = 0;
    int *act_list = malloc(nv * sizeof(int));
    for (int v = 0; v < nv; v++) if (!removed[v]) act_list[n_act++] = v;

    printf("[MIS setup] q=%d n=%d: V=%d, fixed_const=%d, active_after_simplicial_and_dom=%d (dom_removed=%d)\n",
           q, n, nv, q, n_act, dom_removed);
    fflush(stdout);

    int *in_s = calloc(nv, sizeof(int));
    int *tight = calloc(nv, sizeof(int));
    int *blockerXor = calloc(nv, sizeof(int)); /* XOR of neighbors in S; equals unique blocker when tight==1! */
    int *tabu = calloc(nv, sizeof(int));
    int *best_s = calloc(nv, sizeof(int));
    int best_sz = 0;

    clock_t t0 = clock();
    int restart = 0;
    while ((double)(clock() - t0) / CLOCKS_PER_SEC < time_limit_sec) {
        restart++;
        memset(in_s, 0, nv * sizeof(int));
        memset(tight, 0, nv * sizeof(int));
        memset(blockerXor, 0, nv * sizeof(int));
        memset(tabu, 0, nv * sizeof(int));
        int cur_sz = 0;
        for (int v = 0; v < nv; v++) {
            if (fixed_in[v]) {
                in_s[v] = 1;
                cur_sz++;
                for (int i = 0; i < deg[v]; i++) {
                    int w = nbr[v][i];
                    tight[w]++;
                    blockerXor[w] ^= v;
                }
            }
        }
        /* Randomized low-degree greedy fill */
        for (int i = n_act - 1; i > 0; i--) {
            int j = (int)(xorshift64() % (uint64_t)(i + 1));
            int t = act_list[i]; act_list[i] = act_list[j]; act_list[j] = t;
        }
        for (int i = 0; i < n_act; i++) {
            int v = act_list[i];
            if (tight[v] == 0) {
                in_s[v] = 1; cur_sz++;
                for (int k = 0; k < deg[v]; k++) {
                    int w = nbr[v][k];
                    tight[w]++;
                    blockerXor[w] ^= v;
                }
            }
        }
        if (cur_sz > best_sz) { best_sz = cur_sz; memcpy(best_s, in_s, nv * sizeof(int)); }

        int stall = 0;
        for (int step = 1; step <= 80000; step++) {
            if ((step & 4095) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC >= time_limit_sec) break;

            /* 1) Add any free vertex (tight == 0) immediately */
            int added = 0;
            for (int i = 0; i < n_act; i++) {
                int v = act_list[i];
                if (!in_s[v] && tight[v] == 0) {
                    in_s[v] = 1; cur_sz++; added = 1;
                    for (int k = 0; k < deg[v]; k++) {
                        int w = nbr[v][k]; tight[w]++; blockerXor[w] ^= v;
                    }
                }
            }
            if (added) {
                if (cur_sz > best_sz) {
                    best_sz = cur_sz; memcpy(best_s, in_s, nv * sizeof(int));
                    printf("  [NEW BEST] q=%d n=%d size=%d (t=%.2fs)\n",
                           q, n, best_sz, (double)(clock() - t0) / CLOCKS_PER_SEC);
                    fflush(stdout);
                }
                stall = 0;
                continue;
            }

            /* 2) Exact (1, 2)-swap scan: look for two non-adjacent tight==1 vertices sharing blocker u */
            int did_12 = 0;
            int start_idx = (int)(xorshift64() % (uint64_t)(n_act ? n_act : 1));
            for (int ii = 0; ii < n_act && !did_12; ii++) {
                int v1 = act_list[(start_idx + ii) % n_act];
                if (in_s[v1] || tight[v1] != 1) continue;
                int u = blockerXor[v1];
                if (fixed_in[u]) continue;
                /* Scan other tight==1 neighbors of u! */
                for (int k = 0; k < deg[u]; k++) {
                    int v2 = nbr[u][k];
                    if (v2 == v1 || removed[v2] || in_s[v2] || tight[v2] != 1) continue;
                    /* Both v1 and v2 have unique blocker u! Check if v1 not adj v2 */
                    if (!((adj[(size_t)v1 * nw_v + (v2 >> 6)] >> (v2 & 63)) & 1ULL)) {
                        /* Perform (1, 2)-swap: remove u, add v1 and v2! */
                        in_s[u] = 0; cur_sz--;
                        for (int j = 0; j < deg[u]; j++) { int w = nbr[u][j]; tight[w]--; blockerXor[w] ^= u; }
                        in_s[v1] = 1; cur_sz++;
                        for (int j = 0; j < deg[v1]; j++) { int w = nbr[v1][j]; tight[w]++; blockerXor[w] ^= v1; }
                        in_s[v2] = 1; cur_sz++;
                        for (int j = 0; j < deg[v2]; j++) { int w = nbr[v2][j]; tight[w]++; blockerXor[w] ^= v2; }
                        did_12 = 1;
                        break;
                    }
                }
            }
            if (did_12) {
                if (cur_sz > best_sz) {
                    best_sz = cur_sz; memcpy(best_s, in_s, nv * sizeof(int));
                    printf("  [NEW BEST] q=%d n=%d size=%d (t=%.2fs)\n",
                           q, n, best_sz, (double)(clock() - t0) / CLOCKS_PER_SEC);
                    fflush(stdout);
                }
                stall = 0;
                continue;
            }

            /* 3) Plateau (1, 1)-swap with tabu, or kick if stalled > 300 steps */
            stall++;
            if (stall > 300) {
                /* Perturbation kick: force-insert a random vertex v outside S (removing its 2 or 3 blockers!) */
                int v = act_list[xorshift64() % (uint64_t)n_act];
                if (!in_s[v]) {
                    /* Collect non-fixed blockers */
                    int ok = 1;
                    for (int k = 0; k < deg[v]; k++) {
                        int u = nbr[v][k];
                        if (in_s[u] && fixed_in[u]) { ok = 0; break; }
                    }
                    if (ok) {
                        for (int k = 0; k < deg[v]; k++) {
                            int u = nbr[v][k];
                            if (in_s[u]) {
                                in_s[u] = 0; cur_sz--;
                                for (int j = 0; j < deg[u]; j++) { int w = nbr[u][j]; tight[w]--; blockerXor[w] ^= u; }
                                tabu[u] = step + 12 + (int)(xorshift64() % 10);
                            }
                        }
                        in_s[v] = 1; cur_sz++;
                        for (int j = 0; j < deg[v]; j++) { int w = nbr[v][j]; tight[w]++; blockerXor[w] ^= v; }
                    }
                }
                stall = 0;
                continue;
            }

            /* Pick a non-tabu tight==1 vertex v whose insertion creates the MOST new tight==1 vertices */
            int pick_v = -1, nties = 0;
            for (int ii = 0; ii < n_act; ii++) {
                int v = act_list[ii];
                if (in_s[v] || tight[v] != 1 || tabu[v] > step) continue;
                int u = blockerXor[v];
                if (fixed_in[u]) continue;
                nties++;
                if ((xorshift64() % (uint64_t)nties) == 0) pick_v = v;
            }
            if (pick_v >= 0) {
                int u = blockerXor[pick_v];
                in_s[u] = 0;
                for (int j = 0; j < deg[u]; j++) { int w = nbr[u][j]; tight[w]--; blockerXor[w] ^= u; }
                in_s[pick_v] = 1;
                for (int j = 0; j < deg[pick_v]; j++) { int w = nbr[pick_v][j]; tight[w]++; blockerXor[w] ^= pick_v; }
                tabu[u] = step + 7 + (int)(xorshift64() % 8);
            } else {
                stall = 301;
            }
        }
    }

    /* Independent verification of best_s */
    int cnt = 0, valid = 1;
    for (int u = 0; u < nv; u++) {
        if (!best_s[u]) continue;
        cnt++;
        for (int v = u + 1; v < nv; v++) {
            if (best_s[v] && ((adj[(size_t)u * nw_v + (v >> 6)] >> (v & 63)) & 1ULL)) valid = 0;
        }
    }
    printf("RESULT q=%d n=%d: best_found=%d (prev_lb=%d, valid=%d, restarts=%d)\n",
           q, n, cnt, known_lb, valid, restart);
    if (cnt > known_lb) {
        printf("IMPROVED_CODE_%d_%d=", q, n);
        int first = 1;
        for (int v = 0; v < nv; v++) {
            if (!best_s[v]) continue;
            if (!first) printf(",");
            first = 0;
            int w[10], tmp = v;
            for (int i = n - 1; i >= 0; i--) { w[i] = tmp % q; tmp /= q; }
            for (int i = 0; i < n; i++) printf("%d", w[i]);
        }
        printf("\n");
    }
    fflush(stdout);

    for (int u = 0; u < nv; u++) free(nbr[u]);
    free(nbr); free(del_m); free(adj); free(deg);
    free(fixed_in); free(removed); free(act_list);
    free(in_s); free(tight); free(blockerXor); free(tabu); free(best_s);
}

int main(void) {
    run_tabucol_g35(12, 80, 400000);
    run_mis_search(3, 6, 8.0, 56);
    run_mis_search(4, 5, 8.0, 64);
    run_mis_search(3, 7, 10.0, 132);
    run_mis_search(4, 6, 10.0, 202);
    return 0;
}
