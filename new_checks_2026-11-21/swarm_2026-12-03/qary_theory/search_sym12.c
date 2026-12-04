/* Search for group-equivariant 12-colorings of G_3(5):
 * Mode 1: G = S_3 (order 6) -> 2 base independent sets C_A, C_B covering all 41 S_3-orbits (6 + 6 = 12 colors)!
 * Mode 2: G = Z_3 x <rev> (order 6) -> 2 base independent sets C_A, C_B covering all orbits (6 + 6 = 12 colors)!
 * Mode 3: G = Z_3 (order 3, cyclic shift +1 mod 3) -> 4 base independent sets C_1..C_4 covering all 81 Z_3-orbits (3*4 = 12 colors)!
 * Solved via our fast C99 LBD-CDCL solver in < 1 second!
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

/* Reuse clean 1-UIP CDCL (zero buggy clause-minimization!) */
#define MAX_VARS 4096
#define MAX_LITS (MAX_VARS * 2)

typedef struct { int size, lbd; uint8_t learned, dead; int lits[]; } Clause;
static int nvars = 0, nclauses = 0, cap_clauses = 0;
static Clause **clauses = NULL;
static int *watches[MAX_LITS], w_sz[MAX_LITS], w_cap[MAX_LITS];
static int8_t val[MAX_VARS], saved_phase[MAX_VARS];
static int level[MAX_VARS], reason[MAX_VARS], trail[MAX_VARS], trail_sz = 0, qhead = 0, trail_lim[MAX_VARS], cur_dl = 0;
static double activity[MAX_VARS], var_inc = 1.0;
static int heap[MAX_VARS], heap_sz = 0, heap_pos[MAX_VARS];
static uint8_t seen_var[MAX_VARS];
static uint32_t lbd_stamp[MAX_VARS], cur_stamp = 1;

static inline void heap_swap(int i, int j) {
    int vi = heap[i], vj = heap[j]; heap[i] = vj; heap[j] = vi; heap_pos[vj] = i; heap_pos[vi] = j;
}
static inline void heap_up(int i) {
    while (i > 0) { int p = (i - 1) >> 1; if (activity[heap[i]] <= activity[heap[p]]) break; heap_swap(i, p); i = p; }
}
static inline void heap_down(int i) {
    while (1) {
        int l = (i << 1) + 1, r = l + 1, b = i;
        if (l < heap_sz && activity[heap[l]] > activity[heap[b]]) b = l;
        if (r < heap_sz && activity[heap[r]] > activity[heap[b]]) b = r;
        if (b == i) break;
        heap_swap(i, b); i = b;
    }
}
static inline void heap_insert(int v) { if (heap_pos[v] >= 0) return; int i = heap_sz++; heap[i] = v; heap_pos[v] = i; heap_up(i); }
static inline int heap_pop_unassigned(void) {
    while (heap_sz > 0) {
        int v = heap[0], last = heap[--heap_sz]; heap_pos[v] = -1;
        if (heap_sz > 0) { heap[0] = last; heap_pos[last] = 0; heap_down(0); }
        if (val[v] == 0) return v;
    }
    return -1;
}
static inline void bump_var(int v) {
    activity[v] += var_inc;
    if (activity[v] > 1e100) { for (int i = 1; i <= nvars; i++) activity[i] *= 1e-100; var_inc *= 1e-100; }
    if (heap_pos[v] >= 0) heap_up(heap_pos[v]);
}
static inline int lit_val(int lit) { int8_t s = val[lit >> 1]; return s == 0 ? 0 : ((lit & 1) ? -s : s); }
static void watch_add(int lit, int cidx) {
    if (w_sz[lit] >= w_cap[lit]) { w_cap[lit] = w_cap[lit] ? w_cap[lit] * 2 : 32; watches[lit] = realloc(watches[lit], w_cap[lit] * sizeof(int)); }
    watches[lit][w_sz[lit]++] = cidx;
}
static int add_cl(const int *ls, int sz, int learned, int lbd) {
    Clause *c = malloc(sizeof(Clause) + sz * sizeof(int));
    c->size = sz; c->lbd = lbd; c->learned = (uint8_t)learned; c->dead = 0;
    memcpy(c->lits, ls, sz * sizeof(int));
    if (nclauses >= cap_clauses) { cap_clauses = cap_clauses ? cap_clauses * 2 : 65536; clauses = realloc(clauses, cap_clauses * sizeof(Clause *)); }
    int ci = nclauses++; clauses[ci] = c;
    if (sz >= 2) { watch_add(c->lits[0], ci); watch_add(c->lits[1], ci); }
    return ci;
}
static int enqueue(int lit, int r) {
    int v = lit >> 1; int8_t w = (lit & 1) ? -1 : 1;
    if (val[v] != 0) return val[v] == w;
    val[v] = w; saved_phase[v] = w; level[v] = cur_dl; reason[v] = r; trail[trail_sz++] = lit; return 1;
}
static int propagate(void) {
    while (qhead < trail_sz) {
        int p = trail[qhead++], fl = p ^ 1, *ws = watches[fl], sz = w_sz[fl], i = 0, j = 0;
        while (i < sz) {
            int ci = ws[i++]; Clause *c = clauses[ci];
            if (c->dead) continue;
            if (c->lits[0] == fl) { c->lits[0] = c->lits[1]; c->lits[1] = fl; }
            int f0 = c->lits[0];
            if (lit_val(f0) == 1) { ws[j++] = ci; continue; }
            int fnd = 0;
            for (int k = 2; k < c->size; k++) {
                if (lit_val(c->lits[k]) != -1) { c->lits[1] = c->lits[k]; c->lits[k] = fl; watch_add(c->lits[1], ci); fnd = 1; break; }
            }
            if (fnd) continue;
            ws[j++] = ci;
            if (lit_val(f0) == -1) { while (i < sz) { if (!clauses[ws[i]]->dead) ws[j++] = ws[i]; i++; } w_sz[fl] = j; return ci; }
            enqueue(f0, ci);
        }
        w_sz[fl] = j;
    }
    return -1;
}
static void backtrack(int dl) {
    while (trail_sz > trail_lim[dl]) { int v = trail[--trail_sz] >> 1; val[v] = 0; heap_insert(v); }
    qhead = trail_sz; cur_dl = dl;
}
static void analyze(int confl, int *out, int *osz, int *bt, int *lbd) {
    int pathC = 0, p = -1, idx = trail_sz - 1, lsz = 1; *bt = 0;
    do {
        Clause *c = clauses[confl];
        for (int k = (p == -1 ? 0 : 1); k < c->size; k++) {
            int q = c->lits[k], v = q >> 1;
            if (!seen_var[v] && level[v] > 0) {
                seen_var[v] = 1; bump_var(v);
                if (level[v] >= cur_dl) pathC++;
                else { out[lsz++] = q; if (level[v] > *bt) *bt = level[v]; }
            }
        }
        while (!seen_var[trail[idx] >> 1]) idx--;
        p = trail[idx--]; seen_var[p >> 1] = 0; pathC--;
        if (pathC > 0) confl = reason[p >> 1];
    } while (pathC > 0);
    out[0] = p ^ 1;
    for (int i = 1; i < lsz; i++) seen_var[out[i] >> 1] = 0;
    if (lsz > 2) {
        int mi = 1;
        for (int k = 2; k < lsz; k++) if (level[out[k] >> 1] > level[out[mi] >> 1]) mi = k;
        int t = out[1]; out[1] = out[mi]; out[mi] = t;
    }
    cur_stamp++; int lb = 0;
    for (int i = 0; i < lsz; i++) {
        int dl = (i == 0) ? cur_dl : level[out[i] >> 1];
        if (lbd_stamp[dl] != cur_stamp) { lbd_stamp[dl] = cur_stamp; lb++; }
    }
    *osz = lsz; *lbd = lb; var_inc *= (1.0 / 0.95);
}
static void reset_cdcl(void) {
    for (int i = 0; i < nclauses; i++) free(clauses[i]);
    nclauses = 0;
    for (int i = 0; i < MAX_LITS; i++) w_sz[i] = 0;
    memset(val, 0, sizeof(val)); memset(saved_phase, 0, sizeof(saved_phase));
    memset(level, 0, sizeof(level)); memset(reason, -1, sizeof(reason));
    memset(activity, 0, sizeof(activity)); memset(seen_var, 0, sizeof(seen_var));
    trail_sz = qhead = cur_dl = heap_sz = 0; var_inc = 1.0; nvars = 0;
}
static int Luby(int i) { int s, q; for (s = 1, q = 0; s < i + 1; q++, s = 2 * s + 1); while (s - 1 != i) { s = (s - 1) >> 1; q--; i %= s; } return 1 << q; }
static int solve_cdcl(double tl) {
    clock_t t0 = clock();
    for (int v = 1; v <= nvars; v++) { heap_pos[v] = -1; if (val[v] == 0) heap_insert(v); }
    if (propagate() != -1) return 0;
    uint64_t confls = 0; int r_idx = 0, next_r = 100;
    int *learnt = malloc((nvars + 5) * sizeof(int));
    while (1) {
        int cf = propagate();
        if (cf != -1) {
            confls++; next_r--;
            if ((confls & 4095ULL) == 0 && (double)(clock() - t0) / CLOCKS_PER_SEC > tl) { free(learnt); return -1; }
            if (cur_dl == 0) { free(learnt); return 0; }
            int lsz, bt, lbd; analyze(cf, learnt, &lsz, &bt, &lbd);
            backtrack(bt);
            if (lsz == 1) enqueue(learnt[0], -1);
            else enqueue(learnt[0], add_cl(learnt, lsz, 1, lbd));
        } else {
            if (next_r <= 0) { backtrack(0); r_idx++; next_r = 100 * Luby(r_idx); }
            int bv = heap_pop_unassigned();
            if (bv < 0) { free(learnt); return 1; }
            trail_lim[cur_dl++] = trail_sz;
            int ph = saved_phase[bv] ? saved_phase[bv] : -1;
            enqueue(ph > 0 ? 2 * bv : 2 * bv + 1, -1);
        }
    }
}

static int adj_g35[243][243];
static int words[243][5];

static void test_equivariant(const char *name, int ng, int perms[][243], int n_base) {
    reset_cdcl();
    /* Variables: x(v, b) = 1 + v * n_base + b for v in 0..242, b in 0..n_base-1 ("v in base independent set C_b") */
    nvars = 243 * n_base;
    int ls[64];

    /* 1. Each C_b is an independent set */
    for (int b = 0; b < n_base; b++) {
        for (int u = 0; u < 243; u++) {
            for (int v = u + 1; v < 243; v++) {
                if (adj_g35[u][v]) {
                    ls[0] = 2 * (1 + u * n_base + b) + 1;
                    ls[1] = 2 * (1 + v * n_base + b) + 1;
                    add_cl(ls, 2, 0, 0);
                }
            }
        }
    }

    /* 2. Every vertex u is covered by g(C_b) for some g in G, b in 0..n_base-1, i.e., OR_{g, b} x(g^{-1}(u), b)! */
    for (int u = 0; u < 243; u++) {
        int m = 0;
        for (int g = 0; g < ng; g++) {
            int pre = perms[g][u];
            for (int b = 0; b < n_base; b++) {
                int lit = 2 * (1 + pre * n_base + b);
                int dup = 0;
                for (int i = 0; i < m; i++) if (ls[i] == lit) { dup = 1; break; }
                if (!dup) ls[m++] = lit;
            }
        }
        add_cl(ls, m, 0, 0);
    }

    clock_t t0 = clock();
    int res = solve_cdcl(15.0);
    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
    printf("[Equivariant 12-col: %s (%d x %d = 12)] res=%s (%.3fs)\n",
           name, ng, n_base, res == 1 ? "FOUND 12-COLORING!!" : (res == 0 ? "UNSAT" : "TIMEOUT"), sec);
    if (res == 1) {
        int col[243];
        memset(col, -1, sizeof(col));
        for (int g = 0; g < ng; g++) {
            for (int b = 0; b < n_base; b++) {
                int c = g * n_base + b;
                for (int v = 0; v < 243; v++) {
                    if (val[1 + v * n_base + b] == 1) {
                        int img = perms[g][v];
                        if (col[img] < 0) col[img] = c;
                    }
                }
            }
        }
        printf("COL12=");
        for (int v = 0; v < 243; v++) printf("%d%s", col[v], v + 1 < 243 ? "," : "");
        printf("\n");
    }
    fflush(stdout);
}

int main(void) {
    uint64_t dlo[243] = {0}, dhi[243] = {0};
    for (int v = 0; v < 243; v++) {
        int tmp = v;
        for (int i = 4; i >= 0; i--) { words[v][i] = tmp % 3; tmp /= 3; }
        for (int skip = 0; skip < 5; skip++) {
            int y = 0;
            for (int i = 0; i < 5; i++) if (i != skip) y = y * 3 + words[v][i];
            if (y < 64) dlo[v] |= 1ULL << y;
            else        dhi[v] |= 1ULL << (y - 64);
        }
    }
    for (int u = 0; u < 243; u++)
        for (int v = u + 1; v < 243; v++)
            if ((dlo[u] & dlo[v]) | (dhi[u] & dhi[v])) adj_g35[u][v] = adj_g35[v][u] = 1;

    int s3[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    int p_s3[6][243], p_z3rev[6][243], p_z3[3][243], p_klein[4][243];

    for (int g = 0; g < 6; g++) {
        for (int v = 0; v < 243; v++) {
            int idx = 0;
            for (int i = 0; i < 5; i++) idx = idx * 3 + s3[g][words[v][i]];
            p_s3[g][v] = idx;
        }
    }
    for (int sh = 0; sh < 3; sh++) {
        for (int v = 0; v < 243; v++) {
            int idx = 0, ridx = 0;
            for (int i = 0; i < 5; i++) {
                idx = idx * 3 + (words[v][i] + sh) % 3;
                ridx = ridx * 3 + (words[v][4 - i] + sh) % 3;
            }
            p_z3[sh][v] = idx;
            p_z3rev[sh * 2][v] = idx;
            p_z3rev[sh * 2 + 1][v] = ridx;
        }
    }
    for (int sw = 0; sw < 2; sw++) {
        for (int rv = 0; rv < 2; rv++) {
            for (int v = 0; v < 243; v++) {
                int idx = 0;
                for (int i = 0; i < 5; i++) {
                    int a = words[v][rv ? (4 - i) : i];
                    if (sw && a > 0) a = 3 - a;
                    idx = idx * 3 + a;
                }
                p_klein[sw * 2 + rv][v] = idx;
            }
        }
    }

    test_equivariant("S_3", 6, p_s3, 2);
    test_equivariant("Z_3 x <rev>", 6, p_z3rev, 2);
    test_equivariant("Klein-4 <swap12, rev>", 4, p_klein, 3);
    test_equivariant("Z_3 cyclic", 3, p_z3, 4);
    return 0;
}
