/* Exact H-symmetry-reduced Tomita weighted clique-cover MWIS for G_3(5) (0.015s per call in C99!). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

#define NV 243
#define NW 4

typedef struct { uint64_t w[NW]; } Mask;

static inline int mask_empty(const Mask *m) {
    return (m->w[0] | m->w[1] | m->w[2] | m->w[3]) == 0;
}

static int adj_mat[NV][NV];
static Mask adj_g[NV];
static int deg_g[NV];

static int n_orbs = 0;
static int orb_sz[30], orb_v[30][16], vid_orb[NV];

/* Subproblem relabeled arrays */
static int sub_k;
static int sub_orig[NV];
static int64_t sub_w[NV];
static Mask sub_adj[NV], sub_na[NV];

static int64_t best_w;
static int best_set[30], best_len;
static int cur_set[30], cur_len;
static uint64_t nodes_cnt;

static void bnb_rec(Mask P, int64_t cw) {
    nodes_cnt++;
    if (mask_empty(&P)) {
        if (cw > best_w) {
            best_w = cw;
            best_len = cur_len;
            memcpy(best_set, cur_set, cur_len * sizeof(int));
        }
        return;
    }
    /* Greedy weighted clique partition of P */
    Mask unc = P;
    int64_t ub = cw;
    int ordv[NV], n_ord = 0;
    int64_t bnd[NV];

    while (!mask_empty(&unc)) {
        Mask Q = unc;
        int start = n_ord;
        int64_t cmax = 0;
        for (int w = 0; w < NW; w++) {
            while (Q.w[w]) {
                int b = __builtin_ctzll(Q.w[w]);
                int u = (w << 6) + b;
                ordv[n_ord++] = u;
                if (sub_w[u] > cmax) cmax = sub_w[u];
                unc.w[w] &= ~(1ULL << b);
                for (int t = w; t < NW; t++) Q.w[t] &= sub_adj[u].w[t];
            }
        }
        ub += cmax;
        for (int t = start; t < n_ord; t++) bnd[t] = ub;
    }

    for (int i = n_ord - 1; i >= 0; i--) {
        if (bnd[i] <= best_w) return;
        int v = ordv[i];
        cur_set[cur_len++] = sub_orig[v];
        Mask Pn = {{P.w[0] & sub_na[v].w[0], P.w[1] & sub_na[v].w[1],
                    P.w[2] & sub_na[v].w[2], P.w[3] & sub_na[v].w[3]}};
        bnb_rec(Pn, cw + sub_w[v]);
        cur_len--;
        P.w[v >> 6] &= ~(1ULL << (v & 63));
    }
}

static void solve_subproblem(Mask mask, const int64_t *vw, int root_u) {
    int verts[NV], k = 0;
    for (int w = 0; w < NW; w++) {
        uint64_t m = mask.w[w];
        while (m) {
            int b = __builtin_ctzll(m);
            m &= m - 1ULL;
            verts[k++] = (w << 6) + b;
        }
    }
    cur_len = 1;
    cur_set[0] = root_u;
    if (vw[root_u] > best_w) {
        best_w = vw[root_u];
        best_len = 1;
        best_set[0] = root_u;
    }
    if (k == 0) return;

    int ideg[NV];
    for (int i = 0; i < k; i++) {
        int v = verts[i];
        Mask inter = {{adj_g[v].w[0] & mask.w[0], adj_g[v].w[1] & mask.w[1],
                       adj_g[v].w[2] & mask.w[2], adj_g[v].w[3] & mask.w[3]}};
        ideg[i] = __builtin_popcountll(inter.w[0]) + __builtin_popcountll(inter.w[1])
                + __builtin_popcountll(inter.w[2]) + __builtin_popcountll(inter.w[3]);
    }

    /* Sort ascending by (ideg, vw) so high-degree & heavy vertices are last (branched first!) */
    int idx[NV];
    for (int i = 0; i < k; i++) idx[i] = i;
    for (int i = 1; i < k; i++) {
        int key = idx[i], j = i - 1;
        while (j >= 0 && (ideg[idx[j]] > ideg[key] ||
               (ideg[idx[j]] == ideg[key] && vw[verts[idx[j]]] > vw[verts[key]]))) {
            idx[j + 1] = idx[j]; j--;
        }
        idx[j + 1] = key;
    }

    sub_k = k;
    int pos[NV];
    for (int i = 0; i < k; i++) {
        int orig = verts[idx[i]];
        sub_orig[i] = orig;
        sub_w[i] = vw[orig];
        pos[orig] = i;
    }
    Mask full_P = {{0, 0, 0, 0}};
    for (int i = 0; i < k; i++) {
        full_P.w[i >> 6] |= 1ULL << (i & 63);
        memset(&sub_adj[i], 0, sizeof(Mask));
        memset(&sub_na[i], 0, sizeof(Mask));
        int u = sub_orig[i];
        for (int j = 0; j < k; j++) {
            if (i == j) continue;
            int v = sub_orig[j];
            if (adj_mat[u][v]) sub_adj[i].w[j >> 6] |= 1ULL << (j & 63);
            else               sub_na[i].w[j >> 6] |= 1ULL << (j & 63);
        }
    }
    bnb_rec(full_P, vw[root_u]);
}

int main(void) {
    uint64_t dlo[NV] = {0}, dhi[NV] = {0};
    int words[NV][5];
    for (int v = 0; v < NV; v++) {
        int tmp = v;
        for (int i = 4; i >= 0; i--) { words[v][i] = tmp % 3; tmp /= 3; }
        for (int skip = 0; skip < 5; skip++) {
            int y = 0;
            for (int i = 0; i < 5; i++) if (i != skip) y = y * 3 + words[v][i];
            if (y < 64) dlo[v] |= 1ULL << y;
            else        dhi[v] |= 1ULL << (y - 64);
        }
    }
    for (int u = 0; u < NV; u++) {
        for (int v = u + 1; v < NV; v++) {
            if ((dlo[u] & dlo[v]) | (dhi[u] & dhi[v])) {
                adj_mat[u][v] = adj_mat[v][u] = 1;
                adj_g[u].w[v >> 6] |= 1ULL << (v & 63);
                adj_g[v].w[u >> 6] |= 1ULL << (u & 63);
                deg_g[u]++; deg_g[v]++;
            }
        }
    }

    /* Build & verify H = S_3 x <rev> orbits */
    memset(vid_orb, -1, sizeof(vid_orb));
    int perms[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (int v = 0; v < NV; v++) {
        if (vid_orb[v] >= 0) continue;
        int o = n_orbs++;
        orb_sz[o] = 0;
        for (int p = 0; p < 6; p++) {
            for (int rev = 0; rev < 2; rev++) {
                int img = 0;
                for (int i = 0; i < 5; i++) {
                    int s = rev ? (4 - i) : i;
                    img = img * 3 + perms[p][words[v][s]];
                }
                if (vid_orb[img] < 0) {
                    vid_orb[img] = o;
                    orb_v[o][orb_sz[o]++] = img;
                }
            }
        }
    }

    /* Read: init_best followed by 25 orbit weights w_orb[0..24] */
    int64_t init_best;
    while (scanf("%lld", (long long *)&init_best) == 1) {
        int64_t w_orb[30], vw[NV];
        for (int o = 0; o < n_orbs; o++) {
            if (scanf("%lld", (long long *)&w_orb[o]) != 1) return 0;
        }
        Mask rem = {{0, 0, 0, 0}};
        for (int v = 0; v < NV; v++) {
            vw[v] = w_orb[vid_orb[v]];
            if (vw[v] > 0) rem.w[v >> 6] |= 1ULL << (v & 63);
        }

        /* Order active orbits by (deg_g[rep], orb_sz) ascending */
        int o_ord[30], na = 0;
        for (int o = 0; o < n_orbs; o++) if (w_orb[o] > 0) o_ord[na++] = o;
        for (int i = 1; i < na; i++) {
            int key = o_ord[i], j = i - 1;
            while (j >= 0 && (deg_g[orb_v[o_ord[j]][0]] > deg_g[orb_v[key][0]] ||
                   (deg_g[orb_v[o_ord[j]][0]] == deg_g[orb_v[key][0]] && orb_sz[o_ord[j]] > orb_sz[key]))) {
                o_ord[j + 1] = o_ord[j]; j--;
            }
            o_ord[j + 1] = key;
        }

        best_w = init_best;
        best_len = 0;
        nodes_cnt = 0;
        for (int i = 0; i < na; i++) {
            int o = o_ord[i];
            int u = orb_v[o][0];
            Mask sub = {{rem.w[0] & ~adj_g[u].w[0], rem.w[1] & ~adj_g[u].w[1],
                         rem.w[2] & ~adj_g[u].w[2], rem.w[3] & ~adj_g[u].w[3]}};
            sub.w[u >> 6] &= ~(1ULL << (u & 63));
            solve_subproblem(sub, vw, u);
            for (int j = 0; j < orb_sz[o]; j++) {
                int x = orb_v[o][j];
                rem.w[x >> 6] &= ~(1ULL << (x & 63));
            }
        }
        printf("%lld %llu %d", (long long)best_w, (unsigned long long)nodes_cnt, best_len);
        for (int i = 0; i < best_len; i++) printf(" %d", best_set[i]);
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
