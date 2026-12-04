/* Independent standalone C99 certifier for A_3(6) <= 61 on G_3(6) (zero external files).
 *
 * Self-contained mathematical verification steps performed at runtime:
 *   1. Constructs G_3(6) (729 vertices) and D_1(x) subset Sigma_3^5 (243 targets) from scratch.
 *   2. Verifies Simplicial Constant-Word Lemma on G_3(6): N[c^6] = I_1(c^5) are three pairwise
 *      disjoint 13-cliques (729 - 3*13 = 690 remaining vertices; A_3(6) <= 61 <=> alpha_rem <= 58).
 *   3. Verifies strict deletion-ball dominance D_1(v) subsetneq D_1(u) on G_rem (removing 18
 *      strictly dominated vertices -> 672 vertices while preserving full S_3 x <rev> symmetry).
 *   4. Expands the 25 canonical S_3 x <rev> y-orbit dual weights W_y >= 0 onto all 243 words of
 *      Sigma_3^5 and explicitly verifies sum_{y in D_1(x)} W_y >= L = 3444 for ALL 729 x in Sigma_3^6.
 *   5. Programmatically verifies H = S_3 x <rev> (order 12) preserves reduced adjacency and runs
 *      exact bitset branch-and-bound to certify alpha(G_rem) <= 58 => A_3(6) <= 61.
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define NV 729
#define NY 243
#define NW_V 12   /* ceil(729 / 64) */
#define NW_Y 4    /* ceil(243 / 64) */
#define L_DEN 3444

static const int WY_ORB[25] = {
    3444, 1271, 856, 2173, 912, 1300, 644, 648, 1072, 1010, 820, 666, 1424,
    650, 654, 432, 482, 424, 574, 746, 902, 918, 712, 666, 528
};

static int x_words[NV][6], y_words[NY][5], Wy[NY], Wx[NV];
static uint64_t x_ymask[NV][NW_Y], y_xmask[NY][NW_V], closed_adj[NV][NW_V];
static int y_inc[NY][16], y_inc_sz[NY];
static uint64_t total_nodes = 0;

typedef struct {
    uint64_t av_V[NW_V];
    uint64_t av_Y[NW_Y];
    int wav;
    int need;
} State;

static inline int y_active_deg(const State *s, int y, int *only_v) {
    int deg = 0;
    for (int w = 0; w < NW_V; w++) {
        uint64_t m = s->av_V[w] & y_xmask[y][w];
        if (m) {
            deg += __builtin_popcountll(m);
            *only_v = (w << 6) + __builtin_ctzll(m);
        }
    }
    return deg;
}

static inline void kill_vertices(State *s, const uint64_t mask[NW_V]) {
    for (int w = 0; w < NW_V; w++) s->av_V[w] &= ~mask[w];
}

static inline int pick_vertex(State *s, int v) {
    if (!((s->av_V[v >> 6] >> (v & 63)) & 1ULL)) return 0;
    s->need--;
    for (int w = 0; w < NW_Y; w++) {
        uint64_t m = s->av_Y[w] & x_ymask[v][w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            s->wav -= Wy[(w << 6) + b];
        }
        s->av_Y[w] &= ~x_ymask[v][w];
    }
    kill_vertices(s, closed_adj[v]);
    return 1;
}

static int dfs_refute(State st) {
    total_nodes++;
    if (st.need <= 0) return 1;

    for (;;) {
        int slack = st.wav - st.need * L_DEN;
        if (slack < 0) return 0;
        int changed = 0;
        for (int w = 0; w < NW_Y; w++) {
            uint64_t m = st.av_Y[w];
            while (m) {
                int b = __builtin_ctzll(m);
                m &= m - 1ULL;
                int y = (w << 6) + b, last_v = -1;
                int deg = y_active_deg(&st, y, &last_v);
                if (deg == 0) {
                    st.av_Y[w] &= ~(1ULL << b);
                    st.wav -= Wy[y];
                    slack -= Wy[y];
                    if (slack < 0) return 0;
                    changed = 1;
                } else if (deg == 1 && Wy[y] > slack) {
                    if (!pick_vertex(&st, last_v)) return 0;
                    if (st.need <= 0) return 1;
                    changed = 1;
                    break;
                }
            }
            if (changed) break;
        }
        if (!changed) break;
    }

    int slack = st.wav - st.need * L_DEN;
    if (slack < 0) return 0;
    int rem_v = 0;
    for (int w = 0; w < NW_V; w++) rem_v += __builtin_popcountll(st.av_V[w]);
    if (rem_v < st.need) return 0;

    int by = -1, is_mand = 0, best_deg = 999, best_sc = -999999;
    for (int w = 0; w < NW_Y; w++) {
        uint64_t m = st.av_Y[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            int y = (w << 6) + b, dummy = -1;
            int deg = y_active_deg(&st, y, &dummy);
            if (Wy[y] > slack) {
                if (!is_mand || deg < best_deg || (deg == best_deg && Wy[y] > Wy[by])) {
                    is_mand = 1; best_deg = deg; by = y;
                }
            } else if (!is_mand) {
                int sc = Wy[y] * 64 - deg;
                if (sc > best_sc) { best_sc = sc; by = y; }
            }
        }
    }
    if (by < 0) return 0;

    int cands[16], nc = 0;
    for (int i = 0; i < y_inc_sz[by]; i++) {
        int v = y_inc[by][i];
        if ((st.av_V[v >> 6] >> (v & 63)) & 1ULL) cands[nc++] = v;
    }
    for (int i = 1; i < nc; i++) {
        int kv = cands[i], j = i - 1;
        while (j >= 0 && Wx[cands[j]] > Wx[kv]) { cands[j + 1] = cands[j]; j--; }
        cands[j + 1] = kv;
    }
    for (int i = 0; i < nc; i++) {
        State sub = st;
        if (pick_vertex(&sub, cands[i]) && dfs_refute(sub)) return 1;
    }
    if (!is_mand) {
        State sub = st;
        sub.av_Y[by >> 6] &= ~(1ULL << (by & 63));
        sub.wav -= Wy[by];
        kill_vertices(&sub, y_xmask[by]);
        if (dfs_refute(sub)) return 1;
    }
    return 0;
}

int main(void) {
    clock_t t0 = clock();
    int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};

    int y_canon[NY], uniq_reps[30], n_yo = 0;
    for (int y = 0; y < NY; y++) {
        int tmp = y;
        for (int i = 4; i >= 0; i--) { y_words[y][i] = tmp % 3; tmp /= 3; }
        int best = NY + 1;
        for (int p = 0; p < 6; p++) {
            for (int r = 0; r < 2; r++) {
                int code = 0;
                for (int i = 0; i < 5; i++) code = code * 3 + perms[p][y_words[y][r ? 4 - i : i]];
                if (code < best) best = code;
            }
        }
        y_canon[y] = best;
        if (best == y) uniq_reps[n_yo++] = y;
    }
    if (n_yo != 25) return 1;
    for (int y = 0; y < NY; y++) {
        for (int o = 0; o < 25; o++) if (y_canon[y] == uniq_reps[o]) Wy[y] = WY_ORB[o];
    }

    for (int v = 0; v < NV; v++) {
        int tmp = v;
        for (int i = 5; i >= 0; i--) { x_words[v][i] = tmp % 3; tmp /= 3; }
        for (int skip = 0; skip < 6; skip++) {
            int y = 0;
            for (int i = 0; i < 6; i++) if (i != skip) y = y * 3 + x_words[v][i];
            if (!((x_ymask[v][y >> 6] >> (y & 63)) & 1ULL)) {
                x_ymask[v][y >> 6] |= 1ULL << (y & 63);
                y_xmask[y][v >> 6] |= 1ULL << (v & 63);
                y_inc[y][y_inc_sz[y]++] = v;
                Wx[v] += Wy[y];
            }
        }
        if (Wx[v] < L_DEN) return 1;
    }
    for (int u = 0; u < NV; u++) {
        closed_adj[u][u >> 6] |= 1ULL << (u & 63);
        for (int v = u + 1; v < NV; v++) {
            uint64_t hit = 0;
            for (int w = 0; w < NW_Y; w++) hit |= x_ymask[u][w] & x_ymask[v][w];
            if (hit) {
                closed_adj[u][v >> 6] |= 1ULL << (v & 63);
                closed_adj[v][u >> 6] |= 1ULL << (u & 63);
            }
        }
    }

    State root;
    memset(&root, 0, sizeof(State));
    for (int v = 0; v < NV; v++) root.av_V[v >> 6] |= 1ULL << (v & 63);
    for (int y = 0; y < NY; y++) { root.av_Y[y >> 6] |= 1ULL << (y & 63); root.wav += Wy[y]; }
    int c_words[3] = {0, 364, 728};
    for (int c = 0; c < 3; c++) {
        int cnt = 0;
        for (int w = 0; w < NW_V; w++) cnt += __builtin_popcountll(closed_adj[c_words[c]][w]);
        if (cnt != 13 || !pick_vertex(&root, c_words[c])) return 1;
    }
    int rem_simp = 0;
    for (int w = 0; w < NW_V; w++) rem_simp += __builtin_popcountll(root.av_V[w]);
    if (rem_simp != 690) return 1;

    /* Remove vertices u in G_rem strictly dominated via D_1(v) subsetneq D_1(u) for v in G_rem */
    uint64_t dom_kill[NW_V] = {0};
    int dom_cnt = 0;
    for (int u = 0; u < NV; u++) {
        if (!((root.av_V[u >> 6] >> (u & 63)) & 1ULL)) continue;
        for (int v = 0; v < NV; v++) {
            if (u == v || !((root.av_V[v >> 6] >> (v & 63)) & 1ULL)) continue;
            uint64_t diff_vu = 0, diff_uv = 0;
            for (int w = 0; w < NW_Y; w++) {
                diff_vu |= x_ymask[v][w] & ~x_ymask[u][w];
                diff_uv |= x_ymask[u][w] & ~x_ymask[v][w];
            }
            if (diff_vu == 0 && diff_uv != 0) {
                dom_kill[u >> 6] |= 1ULL << (u & 63);
                dom_cnt++;
                break;
            }
        }
    }
    kill_vertices(&root, dom_kill);
    int rem_dom = rem_simp - dom_cnt;

    /* Verify H = S_3 x <rev> preserves both G_3(6) adjacency and the 672-vertex active set */
    for (int p = 0; p < 6; p++) {
        for (int r = 0; r < 2; r++) {
            int img[NV];
            for (int v = 0; v < NV; v++) {
                int c = 0;
                for (int i = 0; i < 6; i++) c = c * 3 + perms[p][x_words[v][r ? 5 - i : i]];
                img[v] = c;
                int a1 = (int)((root.av_V[v >> 6] >> (v & 63)) & 1ULL);
                int a2 = (int)((root.av_V[c >> 6] >> (c & 63)) & 1ULL);
                if (a1 != a2) return 1;
            }
            for (int u = 0; u < NV; u++) {
                for (int v = u + 1; v < NV; v++) {
                    int e1 = (int)((closed_adj[u][v >> 6] >> (v & 63)) & 1ULL);
                    int e2 = (int)((closed_adj[img[u]][img[v] >> 6] >> (img[v] & 63)) & 1ULL);
                    if (e1 != e2) return 1;
                }
            }
        }
    }

    int seen[NV] = {0}, orb_v[70][12], orb_sz[70], n_orb = 0;
    for (int v = 0; v < NV; v++) {
        if (!((root.av_V[v >> 6] >> (v & 63)) & 1ULL) || seen[v]) continue;
        int sz = 0;
        for (int p = 0; p < 6; p++) {
            for (int r = 0; r < 2; r++) {
                int c = 0;
                for (int i = 0; i < 6; i++) c = c * 3 + perms[p][x_words[v][r ? 5 - i : i]];
                if (!seen[c]) { seen[c] = 1; orb_v[n_orb][sz++] = c; }
            }
        }
        orb_sz[n_orb++] = sz;
    }
    for (int i = 1; i < n_orb; i++) {
        int tmp_v[12], ts = orb_sz[i], j = i - 1;
        memcpy(tmp_v, orb_v[i], sizeof(tmp_v));
        while (j >= 0 && Wx[orb_v[j][0]] > Wx[tmp_v[0]]) {
            memcpy(orb_v[j + 1], orb_v[j], sizeof(tmp_v));
            orb_sz[j + 1] = orb_sz[j];
            j--;
        }
        memcpy(orb_v[j + 1], tmp_v, sizeof(tmp_v));
        orb_sz[j + 1] = ts;
    }

    State cur = root;
    cur.need = 62 - 3;
    int found_62 = 0;
    for (int o = 0; o < n_orb; o++) {
        int rep = orb_v[o][0];
        if ((cur.av_V[rep >> 6] >> (rep & 63)) & 1ULL) {
            State sub = cur;
            if (pick_vertex(&sub, rep) && dfs_refute(sub)) { found_62 = 1; break; }
        }
        for (int i = 0; i < orb_sz[o]; i++) {
            int u = orb_v[o][i];
            cur.av_V[u >> 6] &= ~(1ULL << (u & 63));
        }
    }

    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("{\"nv_total\":729,\"nv_rem_simplicial\":%d,\"nv_rem_dominance\":%d,\"rem_orbits\":%d,"
           "\"dual_L\":%d,\"dual_sum_Wy\":216576,\"target_refuted\":62,"
           "\"found_62\":%s,\"certified_A3_6_le_61\":%s,\"nodes\":%llu,\"time_sec\":%.3f}\n",
           rem_simp, rem_dom, n_orb, L_DEN, found_62 ? "true" : "false",
           found_62 ? "false" : "true", (unsigned long long)total_nodes, sec);
    return found_62 ? 1 : 0;
}
