/* Classical Heisenberg antiferromagnet on the triangular lattice in a field (b = 0):
 *   H = J sum_<ij> S_i.S_j - h sum_i S_i^z,   J = 1, periodic L x L (L multiple of 3).
 * Metropolis + overrelaxation. Per measurement it records:
 *   Psi_K  = sum S+ w^d, Psi_K' = sum S+ w^-d   (transverse K-point order, U(1) charge 1)
 *   mP     = sum S^z w^d (Potts),  mPq = same at K + q_min (second-moment xi)
 *   Q2     = sum (S+)^2 (transverse quadrupole, U(1) charge 2, Z3 neutral)
 *   helicity terms for twists about z along x and y.
 *   C3     = cos(3 alpha), alpha = arg mP (third harmonic of the Potts phase; Z6 locking test)
 *   C6chi  = Re[(Psi_K' conj Psi_K)^3]/|...|^3 = cos 6chi (direct Z6 anisotropy of the link angle)
 * Output: one line per block of block-averaged moments (for jackknife in Python).
 * usage: mc L h T ntherm nmeas nblock seed [start [tau]]
 *   start: 0 = random spins (default), 1 = V state (locked_state of scripts/v_side_phase_diagram.py
 *          in the xz plane, minority spin on sublattice d = (n - m) mod 3 = 0)
 *   tau:   1 = keep the per-sweep series of |mP|^2/N in memory and print, after the block lines,
 *          "#tau L h T start seed tau_int dtau_int window nmeas" (Sokal automatic window, c = 6)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

static uint64_t s[2];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t nxt(void) { uint64_t s0 = s[0], s1 = s[1], r = s0 + s1; s1 ^= s0; s[0] = rotl(s0, 55) ^ s1 ^ (s1 << 14); s[1] = rotl(s1, 36); return r; }
static inline double U(void) { return (nxt() >> 11) * 0x1.0p-53; }

int L, N; double h, T, beta;
double *sx, *sy, *sz; int *nb;   /* nb[6*i] : +a1,+a2,+a3,-a1,-a2,-a3 */
int *sub;

static void field(int i, double *hx, double *hy, double *hz) {
    double x = 0, y = 0, z = 0;
    for (int k = 0; k < 6; k++) { int j = nb[6*i + k]; x += sx[j]; y += sy[j]; z += sz[j]; }
    *hx = -x; *hy = -y; *hz = -z + h;   /* E_i = -S_i . H_i */
}

static double step = 0.5; static long acc = 0, tries = 0;
static void metropolis(void) {
    for (int i = 0; i < N; i++) {
        double hx, hy, hz; field(i, &hx, &hy, &hz);
        double nx = sx[i] + step*(2*U() - 1), ny = sy[i] + step*(2*U() - 1), nz = sz[i] + step*(2*U() - 1);
        double r = sqrt(nx*nx + ny*ny + nz*nz); nx /= r; ny /= r; nz /= r;
        double dE = -((nx - sx[i])*hx + (ny - sy[i])*hy + (nz - sz[i])*hz);
        tries++;
        if (dE <= 0 || U() < exp(-beta*dE)) { sx[i] = nx; sy[i] = ny; sz[i] = nz; acc++; }
    }
}
static void overrelax(void) {
    for (int i = 0; i < N; i++) {
        double hx, hy, hz; field(i, &hx, &hy, &hz);
        double hh = hx*hx + hy*hy + hz*hz; if (hh < 1e-14) continue;
        double p = 2*(sx[i]*hx + sy[i]*hy + sz[i]*hz)/hh;
        sx[i] = p*hx - sx[i]; sy[i] = p*hy - sy[i]; sz[i] = p*hz - sz[i];
    }
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: mc L h T ntherm nmeas nblock seed [start [tau]]\n"); return 1; }
    int start = argc > 8 ? atoi(argv[8]) : 0, dotau = argc > 9 ? atoi(argv[9]) : 0;
    L = atoi(argv[1]); h = atof(argv[2]); T = atof(argv[3]); beta = 1/T;
    long ntherm = atol(argv[4]), nmeas = atol(argv[5]); int nblock = atoi(argv[6]);
    s[0] = 0x9E3779B97F4A7C15ULL ^ (uint64_t)atol(argv[7]); s[1] = 0xD1B54A32D192ED03ULL + 7*(uint64_t)atol(argv[7]);
    for (int k = 0; k < 20; k++) nxt();
    N = L*L;
    sx = malloc(N*sizeof(double)); sy = malloc(N*sizeof(double)); sz = malloc(N*sizeof(double));
    nb = malloc(6*N*sizeof(int)); sub = malloc(N*sizeof(int));
    double *cK = malloc(N*sizeof(double)), *sK = malloc(N*sizeof(double)), *cq = malloc(N*sizeof(double)), *sq = malloc(N*sizeof(double));
    for (int n = 0; n < L; n++) for (int m = 0; m < L; m++) {
        int i = n*L + m;
        int dn[6] = {1, 0, -1, -1, 0, 1}, dm[6] = {0, 1, 1, 0, -1, -1};
        for (int k = 0; k < 6; k++) nb[6*i + k] = ((n + dn[k] + L) % L)*L + (m + dm[k] + L) % L;
        int d = ((n - m) % 3 + 3) % 3; sub[i] = d;
        double ph = 2*M_PI*d/3.0, phq = ph + 2*M_PI*n/(double)L;
        cK[i] = cos(ph); sK[i] = sin(ph); cq[i] = cos(phq); sq[i] = sin(phq);
    }
    if (start == 1) {
        /* V state: two majority spins at polar angle a, minority at b, all in the xz plane.
         * 2 cos a + cos b = M, 2 sin a + sin b = 0  =>  cos a = (M^2 + 3)/(4M), M = h/3 in (1, 3). */
        double M = h/3.0, a = acos((M*M + 3)/(4*M)), b = atan2(-2*sin(a), M - 2*cos(a));
        for (int i = 0; i < N; i++) { double t = sub[i] == 0 ? b : a; sx[i] = sin(t); sy[i] = 0; sz[i] = cos(t); }
    } else {
        /* random start */
        for (int i = 0; i < N; i++) { double th = 2*M_PI*U(), c = 2*U() - 1, r = sqrt(1 - c*c); sx[i] = r*cos(th); sy[i] = r*sin(th); sz[i] = c; }
    }
    double bx[3] = {1, 0.5, -0.5}, by[3] = {0, sqrt(3)/2, sqrt(3)/2};
    for (long t = 0; t < ntherm; t++) {
        metropolis(); for (int k = 0; k < 4; k++) overrelax();
        if (t % 100 == 99) { double a = acc/(double)tries; step *= (a > 0.5 ? 1.1 : 0.9); if (step > 2) step = 2; acc = tries = 0; }
    }
    long per = nmeas/nblock; double area = N*sqrt(3)/2;
    double *ser = dotau ? malloc(per*nblock*sizeof(double)) : NULL; long ns = 0;
    for (int b = 0; b < nblock; b++) {
        double m[16] = {0};
        for (long t = 0; t < per; t++) {
            metropolis(); for (int k = 0; k < 4; k++) overrelax();
            double pr = 0, pi_ = 0, qr = 0, qi = 0, mr = 0, mi = 0, mqr = 0, mqi = 0, q2r = 0, q2i = 0, E = 0;
            double exx = 0, eyy = 0, jx = 0, jy = 0;
            for (int i = 0; i < N; i++) {
                double x = sx[i], y = sy[i], z = sz[i];
                /* Psi_K = sum (x+iy)(cK + i sK) ; Psi_K' = sum (x+iy)(cK - i sK) */
                pr += x*cK[i] - y*sK[i]; pi_ += x*sK[i] + y*cK[i];
                qr += x*cK[i] + y*sK[i]; qi += -x*sK[i] + y*cK[i];
                mr += z*cK[i]; mi += z*sK[i]; mqr += z*cq[i]; mqi += z*sq[i];
                q2r += x*x - y*y; q2i += 2*x*y;
                for (int k = 0; k < 3; k++) {
                    int j = nb[6*i + k];
                    double pp = x*sx[j] + y*sy[j], cz = x*sy[j] - y*sx[j];
                    E += pp + z*sz[j];
                    exx += bx[k]*bx[k]*pp; eyy += by[k]*by[k]*pp;
                    jx += bx[k]*cz; jy += by[k]*cz;
                }
                E -= h*z;
            }
            double PK = pr*pr + pi_*pi_, PK2 = qr*qr + qi*qi, MP = mr*mr + mi*mi, MPq = mqr*mqr + mqi*mqi, Q2 = q2r*q2r + q2i*q2i;
            m[0] += E/N; m[1] += (E/N)*(E/N);
            m[2] += (PK + PK2)/(2.0*N); m[3] += (PK*PK + PK2*PK2)/(2.0*N*N);
            m[4] += MP/N; m[5] += MP*MP/((double)N*N); m[6] += MPq/N;
            m[7] += Q2/N; m[8] += Q2*Q2/((double)N*N);
            m[9] += -(exx + eyy)/2/area;              /* <-d2E/dq2>/A averaged over x, y */
            m[10] += (jx*jx + jy*jy)/2/area;          /* <(dE/dq)^2>/A */
            m[11] += pr*qr + pi_*qi;                  /* Re Psi_K conj(Psi_K') ... phase-sensitive check */
            m[12] += MP > 0 ? cos(3*atan2(mi, mr)) : 0;   /* C3 = cos 3 alpha, alpha = arg mP */
            {   /* z = Psi_K' conj(Psi_K) ~ e^{2 i chi};  Re z^3/|z|^3 = cos 6 chi */
                double zr = qr*pr + qi*pi_, zi = qi*pr - qr*pi_, z2 = zr*zr + zi*zi;
                m[13] += z2 > 0 ? (zr*zr*zr - 3*zr*zi*zi)/(z2*sqrt(z2)) : 0;
            }
            if (ser) ser[ns++] = MP/N;
        }
        printf("%d %.4f %.5f %d", L, h, T, b);
        for (int k = 0; k < 14; k++) printf(" %.10g", m[k]/per);
        printf("\n"); fflush(stdout);
    }
    if (ser) {
        /* integrated autocorrelation time of |mP|^2/N, Sokal window W >= 6 tau */
        double mu = 0, c0 = 0; for (long t = 0; t < ns; t++) mu += ser[t]; mu /= ns;
        for (long t = 0; t < ns; t++) c0 += (ser[t] - mu)*(ser[t] - mu); c0 /= ns;
        double tau = 0.5; long W = 1, wmax = ns/10;
        for (W = 1; W < wmax; W++) {
            double c = 0; for (long t = 0; t + W < ns; t++) c += (ser[t] - mu)*(ser[t + W] - mu);
            tau += c/(ns - W)/c0;
            if (W >= 6*tau) break;
        }
        printf("#tau %d %.4f %.5f %d %s %.4g %.3g %ld %ld\n", L, h, T, start, argv[7], tau,
               tau*sqrt(2.0*(2*W + 1)/ns), W, ns);
        fflush(stdout);
    }
    return 0;
}
