/*
 * Effective concentration between nascent chains on two transcripts of one gene that are both still
 * attached to the DNA through their RNA polymerases. The model and its parameters are described in
 * gene3d.py, which also holds a slower reference implementation of the same estimator.
 *
 * One call samples n arrangements for one spacing of the polymerases: a worm-like DNA leaves the
 * upstream end of the polymerase ahead (body A, at the origin) and enters the downstream end of the
 * polymerase behind (body B), whose rotation about the DNA is free. A body is the whole expressome
 * (coupled ribosome) or the polymerase alone, in which case the ribosome with the chain is drawn from
 * a pool of tethered placements. Arrangements with steric clashes are rejected. For the others whose
 * tunnel exits are closer than d_cut, the Gaussian N-terminal clouds of every pair of chain lengths
 * are overlapped (zero if the point of largest overlap lies inside a body) and summed.
 *
 * Build: cc -O2 -shared -fPIC -o libgene3d.so gene3d.c -lm
 */
#include <math.h>
#include <stdint.h>
#include <string.h>

/* Random numbers: xoshiro256** with splitmix64 seeding, after the public-domain reference code of
 * D. Blackman and S. Vigna (https://prng.di.unimi.it/; ACM Trans. Math. Softw. 47:36, 2021). */
static uint64_t s[4];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next_u64(void) {
    uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return r;
}
static void seed_rng(uint64_t x) {
    for (int i = 0; i < 4; i++) {
        x += 0x9E3779B97F4A7C15ULL;
        uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        s[i] = z ^ (z >> 31);
    }
}
static inline double urand(void) { return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }

#define NA_A3 6.02214e-4
#define MAXSEG 1024
#define MAXN 24
#define MAXB 64

typedef struct { const float *c; int nx, ny, nz; double ox, oy, oz, h; } Grid;

static Grid grid_of(const float *c, const int *dim, const double *o) {
    Grid g = {c, dim[0], dim[1], dim[2], o[0], o[1], o[2], o[3]};
    return g;
}

static inline double clear_at(const Grid *g, double x, double y, double z) {
    int i = (int)floor((x - g->ox) / g->h), j = (int)floor((y - g->oy) / g->h), k = (int)floor((z - g->oz) / g->h);
    if (i < 0 || j < 0 || k < 0 || i >= g->nx || j >= g->ny || k >= g->nz) return 99.0;
    return g->c[((size_t)i * g->ny + j) * g->nz + k];
}

/* clearance of lab point p from a body placed at (R, t): look up R^T (p - t) */
static inline double clear_body(const Grid *g, const double *R, const double *t, const double *p) {
    double d0 = p[0] - t[0], d1 = p[1] - t[1], d2 = p[2] - t[2];
    return clear_at(g, R[0] * d0 + R[3] * d1 + R[6] * d2, R[1] * d0 + R[4] * d1 + R[7] * d2, R[2] * d0 + R[5] * d1 + R[8] * d2);
}

static inline void apply(const double *R, const double *t, const double *q, double *p) {
    for (int i = 0; i < 3; i++) p[i] = R[3 * i] * q[0] + R[3 * i + 1] * q[1] + R[3 * i + 2] * q[2] + t[i];
}
static inline void rot(const double *R, const double *q, double *p) {
    for (int i = 0; i < 3; i++) p[i] = R[3 * i] * q[0] + R[3 * i + 1] * q[1] + R[3 * i + 2] * q[2];
}
static void matmul(const double *A, const double *B, double *C) {
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
}
static inline void normalise(double *u) {
    double n = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
    u[0] /= n; u[1] /= n; u[2] /= n;
}

/* rotate unit vector u by an angle drawn from exp(kappa cos theta), uniform azimuth */
static void bend(double *u, double kappa, double em2k) {
    double c = 1.0 + log1p(-urand() * (1.0 - em2k)) / kappa;
    double sn = sqrt(fmax(0.0, 1.0 - c * c)), phi = 2.0 * M_PI * urand();
    double a[3] = {1, 0, 0};
    if (fabs(u[0]) >= 0.9) { a[0] = 0; a[1] = 1; }
    double e1[3] = {u[1] * a[2] - u[2] * a[1], u[2] * a[0] - u[0] * a[2], u[0] * a[1] - u[1] * a[0]};
    normalise(e1);
    double e2[3] = {u[1] * e1[2] - u[2] * e1[1], u[2] * e1[0] - u[0] * e1[2], u[0] * e1[1] - u[1] * e1[0]};
    double cp = cos(phi), sp = sin(phi);
    for (int i = 0; i < 3; i++) u[i] = c * u[i] + sn * (cp * e1[i] + sp * e2[i]);
    normalise(u);
}

/* rotation taking unit vector a onto unit vector b */
static void align(const double *a, const double *b, double *R) {
    double v[3] = {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    double c = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    if (c < -0.999999) {
        double q[3] = {1, 0, 0};
        if (fabs(a[0]) >= 0.9) { q[0] = 0; q[1] = 1; }
        double p[3] = {a[1] * q[2] - a[2] * q[1], a[2] * q[0] - a[0] * q[2], a[0] * q[1] - a[1] * q[0]};
        normalise(p);
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) R[3 * i + j] = 2 * p[i] * p[j] - (i == j);
        return;
    }
    double K[9] = {0, -v[2], v[1], v[2], 0, -v[0], -v[1], v[0], 0}, K2[9];
    matmul(K, K, K2);
    double f = 1.0 / (1.0 + c);
    for (int i = 0; i < 9; i++) R[i] = K[i] + f * K2[i];
    R[0] += 1; R[4] += 1; R[8] += 1;
}

static void axis_rot(const double *u, double ang, double *R) {
    double c = cos(ang), sn = sin(ang), C = 1 - c, x = u[0], y = u[1], z = u[2];
    double M[9] = {c + x * x * C, x * y * C - z * sn, x * z * C + y * sn,
                   y * x * C + z * sn, c + y * y * C, y * z * C - x * sn,
                   z * x * C - y * sn, z * y * C + x * sn, c + z * z * C};
    memcpy(R, M, sizeof(M));
}

/* fraction test: do at most `allowed` of the points (body placed at Rp, tp) clash with grid body (Rg, tg)? */
static int few_clashes(const Grid *g, const double *Rg, const double *tg, const double *pts, int n,
                       const double *Rp, const double *tp, int allowed, double clash) {
    int bad = 0;
    double p[3];
    for (int m = 0; m < n; m++) {
        apply(Rp, tp, pts + 3 * m, p);
        if (clear_body(g, Rg, tg, p) < clash && ++bad > allowed) return 0;
    }
    return 1;
}

static int points_clear(const Grid *g, const double *Rg, const double *tg, const double *pts, int from, int to, double minc) {
    for (int m = from; m < to; m++)
        if (clear_body(g, Rg, tg, pts + 3 * m) < minc) return 0;
    return 1;
}

static void cloud(const double *Rot, const double *tr, const double *m12, double *mu, double *S) {
    double tmp[9], RT[9];
    apply(Rot, tr, m12, mu);
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) RT[3 * i + j] = Rot[3 * j + i];
    matmul(Rot, m12 + 3, tmp);
    matmul(tmp, RT, S);
}

/*
 * par:  [0] d_bp (unused here)  [1] n samples  [2] seed  [3] coupled A  [4] coupled B  [5] d_cut (A)
 *       [6] nseg  [7] segment length (A)  [8] kappa  [9] clash (A)  [10] max clash fraction
 *       [11] DNA clearance (A)  [12] bead clearance (A)  [13] nn (chain lengths)  [14] index of n = 100
 *       [15] number of batches
 * geom: u_up(3) end_up(3) u_down(3) end_down(3) exit1(3) Rs(9) ts(3)
 * grids: expressome (E), polymerase (P), ribosome (R): float data, int dims[3], double origin+spacing[4]
 * pts*: backbone points of each body in its own frame; pools: n x 12 (R row-major, t) placements of a
 *       tethered ribosome relative to its polymerase; mom: nn x 12 (mean, covariance) in the ribosome frame
 * out:  sums and sums of squares (nn x nn), stats[0..7], batches (nb x 2: summed c(100,100), accepted count)
 * stats: [0] accepted  [1] near (exits closer than d_cut)  [2] near and accepted  [3] summed c(100,100)
 *        from exits beyond 0.7 d_cut  [4] rejected by body-body clashes  [5] rejected by DNA
 *        [6] rejected by tethered ribosomes  [7] summed exit distance of accepted near arrangements
 */
int trans_kernel(const double *par, const double *geom,
                 const float *gE, const int *dE, const double *oE, const double *pE, int nE,
                 const float *gP, const int *dP, const double *oP, const double *pP, int nP,
                 const float *gR, const int *dR, const double *oR, const double *pR, int nR,
                 const double *poolA, int nA, const double *poolB, int nB,
                 const double *mom, double *sums, double *sums2, double *stats, double *batches) {
    long n = (long)par[1];
    seed_rng((uint64_t)par[2]);
    int cA = (int)par[3], cB = (int)par[4], nseg = (int)par[6], nn = (int)par[13], i100 = (int)par[14], nb = (int)par[15];
    double dcut = par[5], b = par[7], kap = par[8], clash = par[9], maxf = par[10], dna_c = par[11], bead = par[12];
    if (nseg > MAXSEG || nn > MAXN || nb > MAXB) return -1;
    double em2k = exp(-2.0 * kap);
    const double *u_up = geom, *end_up = geom + 3, *u_down = geom + 6, *end_down = geom + 9, *exit1 = geom + 12;
    const double *Rs = geom + 15, *ts = geom + 24;
    Grid GE = grid_of(gE, dE, oE), GP = grid_of(gP, dP, oP), GR = grid_of(gR, dR, oR);
    const Grid *gA = cA ? &GE : &GP, *gB = cB ? &GE : &GP;
    const double *ptsB = cB ? pE : pP; int npB = cB ? nE : nP;
    int allowB = (int)floor(maxf * npB), allowR = (int)floor(maxf * nR);
    double I[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, Z[3] = {0, 0, 0};
    static double dna[3 * (2 * MAXSEG + 1)];
    int ndna = 2 * nseg + 1;
    double neg_down[3] = {-u_down[0], -u_down[1], -u_down[2]};
    memset(sums, 0, sizeof(double) * nn * nn);
    memset(sums2, 0, sizeof(double) * nn * nn);
    memset(stats, 0, sizeof(double) * 8);
    memset(batches, 0, sizeof(double) * 2 * nb);
    double muA[MAXN][3], SA[MAXN][9], muB[MAXN][3], SB[MAXN][9];

    for (long k = 0; k < n; k++) {
        int bi = (int)(k * nb / n);
        /* DNA from the upstream end of A to the downstream end of B */
        double u[3] = {u_up[0], u_up[1], u_up[2]}, p[3] = {end_up[0], end_up[1], end_up[2]};
        memcpy(dna, p, sizeof(p));
        for (int sgi = 0; sgi < nseg; sgi++) {
            bend(u, kap, em2k);
            for (int i = 0; i < 3; i++) { dna[3 * (2 * sgi + 1) + i] = p[i] + 0.5 * b * u[i]; p[i] += b * u[i]; }
            memcpy(dna + 3 * (2 * sgi + 2), p, sizeof(p));
        }
        double uin[3] = {u[0], u[1], u[2]};
        bend(uin, kap, em2k);
        double Ral[9], Rtw[9], RB[9], tB[3], q[3];
        align(neg_down, uin, Ral);
        axis_rot(uin, 2.0 * M_PI * urand(), Rtw);
        matmul(Rtw, Ral, RB);
        rot(RB, end_down, q);
        for (int i = 0; i < 3; i++) tB[i] = p[i] - q[i];
        /* frames of the two ribosomes that carry the chains (9GFT ribosome-1 frame -> lab) */
        double RotA[9], trA[3], RotB[9], trB[3], tmp[9];
        const double *QA = 0, *QB = 0;
        if (cA) { memcpy(RotA, Rs, sizeof(RotA)); memcpy(trA, ts, sizeof(trA)); }
        else { QA = poolA + 12 * (long)(urand() * nA); memcpy(RotA, QA, sizeof(RotA)); memcpy(trA, QA + 9, sizeof(trA)); }
        if (cB) { matmul(RB, Rs, RotB); apply(RB, tB, ts, trB); }
        else { QB = poolB + 12 * (long)(urand() * nB); matmul(RB, QB, RotB); apply(RB, tB, QB + 9, trB); }
        (void)tmp;
        double eA[3], eB[3];
        apply(RotA, trA, exit1, eA); apply(RotB, trB, exit1, eB);
        double dist = sqrt((eB[0] - eA[0]) * (eB[0] - eA[0]) + (eB[1] - eA[1]) * (eB[1] - eA[1]) + (eB[2] - eA[2]) * (eB[2] - eA[2]));
        int near = dist < dcut;
        stats[1] += near;
        /* steric tests */
        if (!few_clashes(gA, I, Z, ptsB, npB, RB, tB, allowB, clash)) { stats[4] += 1; continue; }
        if (!points_clear(gA, I, Z, dna, 2, ndna, dna_c) || !points_clear(gB, RB, tB, dna, 0, ndna - 2, dna_c)) { stats[5] += 1; continue; }
        int ok = 1;
        if (!cA) { /* tethered ribosome on A against body B and the DNA */
            ok = few_clashes(gB, RB, tB, pR, nR, RotA, trA, allowR, clash) && points_clear(&GR, RotA, trA, dna, 0, ndna, dna_c);
        }
        if (ok && !cB) { /* tethered ribosome on B against body A and the DNA */
            ok = few_clashes(gA, I, Z, pR, nR, RotB, trB, allowR, clash) && points_clear(&GR, RotB, trB, dna, 0, ndna, dna_c);
        }
        if (ok && !cA && !cB) ok = few_clashes(&GR, RotB, trB, pR, nR, RotA, trA, allowR, clash);
        if (!ok) { stats[6] += 1; continue; }
        stats[0] += 1;
        batches[2 * bi + 1] += 1;
        if (!near) continue;
        stats[2] += 1;
        stats[7] += dist;
        /* overlaps of the N-terminal clouds */
        for (int a = 0; a < nn; a++) { cloud(RotA, trA, mom + 12 * a, muA[a], SA[a]); cloud(RotB, trB, mom + 12 * a, muB[a], SB[a]); }
        for (int a = 0; a < nn; a++) {
            for (int c2 = 0; c2 < nn; c2++) {
                double S[9];
                for (int i = 0; i < 9; i++) S[i] = SA[a][i] + SB[c2][i];
                double det = S[0] * (S[4] * S[8] - S[5] * S[7]) - S[1] * (S[3] * S[8] - S[5] * S[6]) + S[2] * (S[3] * S[7] - S[4] * S[6]);
                double inv[9] = {(S[4] * S[8] - S[5] * S[7]) / det, (S[2] * S[7] - S[1] * S[8]) / det, (S[1] * S[5] - S[2] * S[4]) / det,
                                 (S[5] * S[6] - S[3] * S[8]) / det, (S[0] * S[8] - S[2] * S[6]) / det, (S[2] * S[3] - S[0] * S[5]) / det,
                                 (S[3] * S[7] - S[4] * S[6]) / det, (S[1] * S[6] - S[0] * S[7]) / det, (S[0] * S[4] - S[1] * S[3]) / det};
                double dl[3] = {muB[c2][0] - muA[a][0], muB[c2][1] - muA[a][1], muB[c2][2] - muA[a][2]}, w[3];
                rot(inv, dl, w);
                double qq = dl[0] * w[0] + dl[1] * w[1] + dl[2] * w[2];
                if (0.5 * qq > 60.0) continue;
                double cval = exp(-0.5 * qq) / sqrt(248.05021344239853 * det) / NA_A3;   /* (2 pi)^3 = 248.05 */
                double mpt[3];
                rot(SA[a], w, mpt);
                for (int i = 0; i < 3; i++) mpt[i] += muA[a][i];
                if (clear_body(gA, I, Z, mpt) < bead || clear_body(gB, RB, tB, mpt) < bead) continue;
                if (!cA && clear_body(&GR, RotA, trA, mpt) < bead) continue;
                if (!cB && clear_body(&GR, RotB, trB, mpt) < bead) continue;
                sums[a * nn + c2] += cval;
                sums2[a * nn + c2] += cval * cval;
                if (a == i100 && c2 == i100) {
                    batches[2 * bi] += cval;
                    if (dist > 0.7 * dcut) stats[3] += cval;
                }
            }
        }
    }
    return 0;
}
