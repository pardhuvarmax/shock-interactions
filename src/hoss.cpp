// hoss.cpp - two-dimensional compressible Euler / laminar Navier-Stokes solver on structured grids,
// written to compare reconstruction schemes with everything else held fixed.
//
// usage: hoss case=NAME out=STEM [key=value ...]      (cases/cases.txt lists every run of this repository)
//
//   case     vortex  isentropic vortex on a periodic square, prints the error and writes no field
//            dmr     double Mach reflection of a Mach 10 shock
//            inlet   two-ramp inlet with a zero-thickness cowl, inviscid
//            sbli    oblique shock on a laminar boundary layer, Mach 2
//            cyl     blunt cylinder with or without an impinging shock, laminar; only in bin/hoss_cyl
//   rec      0 first order, 1 MUSCL (van Leer, primitive variables), 2 WENO5-JS, 3 WENO5-Z, 4 TENO5
//            (2-4 in local characteristic variables)
//   n, nj    cells; for dmr per unit length; ni for the inlet
//   t        end time              cfl      Courant number (0.5)
//   hyb      1: HLLE instead of HLLC at faces next to a strong shock
//   fix      1: fourth-order transverse correction of the face fluxes (periodic Cartesian grids only)
//   eps      small constant of the WENO-Z weights (1e-40); only in bin/hoss_eps
//   ct       cut-off of the TENO weights (1e-5)
//   restart  field to continue from (sbli), with t0 = its time
//   snap     interval between intermediate fields
//   Re, beta, bt, H      sbli: Reynolds number, shock angle in degrees, wall stretching, domain height
//   x1, xl, yl, Li, M    inlet: second-ramp corner, lip position, isolator length, Mach number
//   M, Re, Tinf, Tw      cyl: Mach number, Reynolds number on the radius, temperatures in K
//   imp, beta, yi        cyl: 1 impinging shock along y = tan(beta) x + yi, angle in degrees
//   thj, cl              cyl: angle about which cells are clustered, strength (0 uniform)
//   t1st, tavg, dtw      cyl: end of the first-order start, start of averaging, wall output interval
//   pb, pb0, tpb, dtr    inlet: back-pressure, its first value, start and duration of the rise (not used yet)
//
// Method: finite volumes with one flux per face, HLLC, third-order strong-stability-preserving Runge-Kutta.
// If a reconstructed state has non-positive density or pressure the face falls back to first order; the
// number of such faces is printed. Output: STEM.bin (field) and STEM.log (iteration, time, step, density
// residual, fallbacks). Formats: docs/data_format.md.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <omp.h>
#include <string>
#include <vector>
#ifdef CYLINDER // the default build must not contain this code: it would change the rounding of the stored runs
#define CYL(...) __VA_ARGS__
#else
#define CYL(...)
#endif
using namespace std;
typedef double D;
static const D g = 1.4;
static int REC = 3;
static bool HYB = false;
static D CT = 1e-5;
static bool MPFIX = false;
#ifdef EPS_OPTION
static D EPZ = 1e-40;
#endif
struct V4 {
    D v[4];
    D &operator[](int i) {
        return v[i];
    }
    const D &operator[](int i) const {
        return v[i];
    }
};
static inline D pres(const V4 &U) {
    return (g - 1) * (U[3] - 0.5 * (U[1] * U[1] + U[2] * U[2]) / U[0]);
}
static inline V4 prim(const V4 &U) {
    return {{U[0], U[1] / U[0], U[2] / U[0], pres(U)}};
}
static inline V4 cons(D r, D u, D v, D p) {
    return {{r, r * u, r * v, p / (g - 1) + 0.5 * r * (u * u + v * v)}};
}
// fifth-order value at the right face of cell c from the averages a..e of five cells
static inline D rec5(D a, D b, D c, D d, D e) {
    D q0 = (2 * a - 7 * b + 11 * c) / 6, q1 = (-b + 5 * c + 2 * d) / 6, q2 = (2 * c + 5 * d - e) / 6;
    D b0 = 13. / 12 * (a - 2 * b + c) * (a - 2 * b + c) + .25 * (a - 4 * b + 3 * c) * (a - 4 * b + 3 * c);
    D b1 = 13. / 12 * (b - 2 * c + d) * (b - 2 * c + d) + .25 * (b - d) * (b - d);
    D b2 = 13. / 12 * (c - 2 * d + e) * (c - 2 * d + e) + .25 * (3 * c - 4 * d + e) * (3 * c - 4 * d + e);
    D w0, w1, w2;
    if (REC == 2) {
        const D ep = 1e-6;
        w0 = .1 / ((ep + b0) * (ep + b0));
        w1 = .6 / ((ep + b1) * (ep + b1));
        w2 = .3 / ((ep + b2) * (ep + b2));
    } else if (REC == 3) {
        D t = fabs(b0 - b2);
#ifdef EPS_OPTION // bin/hoss_eps; a literal lets the compiler round as it did for the stored runs
        const D ep = EPZ;
#else
        const D ep = 1e-40;
#endif
        D r0 = t / (b0 + ep), r1 = t / (b1 + ep), r2 = t / (b2 + ep);
        w0 = .1 * (1 + r0 * r0);
        w1 = .6 * (1 + r1 * r1);
        w2 = .3 * (1 + r2 * r2);
    } else {
        D t = fabs(b0 - b2);
        const D ep = 1e-40;
        auto p6 = [](D x) {
            D y = x * x * x;
            return y * y;
        };
        // scaled to avoid overflow
        D r0 = 1 + t / (b0 + ep), r1 = 1 + t / (b1 + ep), r2 = 1 + t / (b2 + ep);
        D m = max(r0, max(r1, r2));
        D g0 = p6(r0 / m), g1 = p6(r1 / m), g2 = p6(r2 / m);
        D s = CT * (g0 + g1 + g2);
        w0 = g0 < s ? 0 : .1;
        w1 = g1 < s ? 0 : .6;
        w2 = g2 < s ? 0 : .3;
    }
    D s = w0 + w1 + w2;
    return (w0 * q0 + w1 * q1 + w2 * q2) / s;
}
// van Leer slope
static inline D vl(D a, D b) {
    D p = a * b;
    return p > 0 ? 2 * p / (a + b) : 0;
}
static long long NFB = 0;
static inline bool okst(const V4 &U) {
    return U[0] > 1e-10 && pres(U) > 1e-10;
}
// reconstruct states at interface between c[2] and c[3] of six cells
static inline void recon(const V4 *c, D nx, D ny, V4 &L, V4 &R) {
    if (REC == 0) {
        L = c[2];
        R = c[3];
        return;
    }
    if (REC == 1) {
        V4 a = prim(c[1]), b = prim(c[2]), d = prim(c[3]), e = prim(c[4]);
        V4 l, r;
        for (int k = 0; k < 4; k++) {
            l[k] = b[k] + .5 * vl(b[k] - a[k], d[k] - b[k]);
            r[k] = d[k] - .5 * vl(d[k] - b[k], e[k] - d[k]);
        }
        L = cons(l[0], l[1], l[2], l[3]);
        R = cons(r[0], r[1], r[2], r[3]);
    } else {
        V4 a = prim(c[2]), b = prim(c[3]);
        D s = sqrt(b[0] / a[0]), w = 1 / (1 + s);
        D u = (a[1] + s * b[1]) * w, v = (a[2] + s * b[2]) * w,
          H = ((c[2][3] + a[3]) / a[0] + s * (c[3][3] + b[3]) / b[0]) * w;
        D k2 = .5 * (u * u + v * v), A = sqrt(max((g - 1) * (H - k2), 1e-12)), un = u * nx + v * ny,
          ut = -u * ny + v * nx, b1 = (g - 1) / (A * A), b2 = k2 * b1;
        D l[4][4] = {{.5 * (b2 + un / A), -.5 * (b1 * u + nx / A), -.5 * (b1 * v + ny / A), .5 * b1},
                     {1 - b2, b1 * u, b1 * v, -b1},
                     {-ut, -ny, nx, 0},
                     {.5 * (b2 - un / A), -.5 * (b1 * u - nx / A), -.5 * (b1 * v - ny / A), .5 * b1}};
        D r[4][4] = {{1, 1, 0, 1},
                     {u - A * nx, u, -ny, u + A * nx},
                     {v - A * ny, v, nx, v + A * ny},
                     {H - un * A, k2, ut, H + un * A}};
        D W[6][4];
        for (int m = 0; m < 6; m++)
            for (int k = 0; k < 4; k++)
                W[m][k] = l[k][0] * c[m][0] + l[k][1] * c[m][1] + l[k][2] * c[m][2] + l[k][3] * c[m][3];
        D wl[4], wr[4];
        for (int k = 0; k < 4; k++) {
            wl[k] = rec5(W[0][k], W[1][k], W[2][k], W[3][k], W[4][k]);
            wr[k] = rec5(W[5][k], W[4][k], W[3][k], W[2][k], W[1][k]);
        }
        for (int k = 0; k < 4; k++) {
            L[k] = R[k] = 0;
            for (int m = 0; m < 4; m++) {
                L[k] += r[k][m] * wl[m];
                R[k] += r[k][m] * wr[m];
            }
        }
    }
    if (!okst(L) || !okst(R)) {
        L = c[2];
        R = c[3];
#pragma omp atomic
        NFB++;
    }
}
static inline V4 pflux(const V4 &U, D nx, D ny) {
    V4 w = prim(U);
    D un = w[1] * nx + w[2] * ny;
    return {{U[0] * un, U[1] * un + w[3] * nx, U[2] * un + w[3] * ny, (U[3] + w[3]) * un}};
}
static inline V4 riem(const V4 &L, const V4 &R, D nx, D ny, bool hll) {
    V4 a = prim(L), b = prim(R);
    D uL = a[1] * nx + a[2] * ny, uR = b[1] * nx + b[2] * ny, aL = sqrt(g * a[3] / a[0]),
      aR = sqrt(g * b[3] / b[0]);
    D s = sqrt(b[0] / a[0]), w = 1 / (1 + s), u = (a[1] + s * b[1]) * w, v = (a[2] + s * b[2]) * w,
      H = ((L[3] + a[3]) / a[0] + s * (R[3] + b[3]) / b[0]) * w;
    D A = sqrt(max((g - 1) * (H - .5 * (u * u + v * v)), 1e-12)), un = u * nx + v * ny,
      SL = min(uL - aL, un - A), SR = max(uR + aR, un + A);
    if (SL >= 0)
        return pflux(L, nx, ny);
    if (SR <= 0)
        return pflux(R, nx, ny);
    if (hll) {
        V4 f = pflux(L, nx, ny), h = pflux(R, nx, ny), o;
        for (int k = 0; k < 4; k++)
            o[k] = (SR * f[k] - SL * h[k] + SL * SR * (R[k] - L[k])) / (SR - SL);
        return o;
    }
    D SM =
        (b[3] - a[3] + a[0] * uL * (SL - uL) - b[0] * uR * (SR - uR)) / (a[0] * (SL - uL) - b[0] * (SR - uR));
    const V4 &U = SM >= 0 ? L : R;
    V4 q = SM >= 0 ? a : b;
    D S = SM >= 0 ? SL : SR, uk = SM >= 0 ? uL : uR;
    V4 f = pflux(U, nx, ny);
    D c = q[0] * (S - uk) / (S - SM);
    V4 st = {{c, c * (q[1] + (SM - uk) * nx), c * (q[2] + (SM - uk) * ny),
              c * (U[3] / q[0] + (SM - uk) * (SM + q[3] / (q[0] * (S - uk))))}};
    for (int k = 0; k < 4; k++)
        f[k] += S * (st[k] - U[k]);
    return f;
}

struct Sim {
    int ni, nj;
    vector<D> x, y;
    vector<V4> U, U0, Rh, Fi, Gj;
    vector<D> vol, ilx, ily, jlx, jly;
    vector<char> flag;
    int cas;
    D t = 0;
    int ic = 0, jc = 0;
    int iw = 0;
    D M = 6, Re = 0, Tw = 0;
    D pb = 0;
    vector<D> xc, yc;
    D ths = 0;
    V4 inf, ps, ps2;
    D xs0 = 0;
    int nx_;
    inline int id(int i, int j) const {
        return (j + 3) * (ni + 6) + i + 3;
    }
    inline int nd(int i, int j) const {
        return j * (ni + 1) + i;
    }
    void init(int a, int b) {
        ni = a;
        nj = b;
        x.resize((ni + 1) * (nj + 1));
        y = x;
        U.resize((ni + 6) * (nj + 6));
        U0 = Rh = U;
        flag.assign(U.size(), 0);
        Fi.resize((ni + 1) * nj);
        Gj.resize(ni * (nj + 1));
    }
    void metrics() {
        vol.resize(ni * nj);
        ilx.resize((ni + 1) * nj);
        ily = ilx;
        jlx.resize(ni * (nj + 1));
        jly = jlx;
        xc.resize(ni * nj);
        yc = xc;
        for (int j = 0; j < nj; j++)
            for (int i = 0; i <= ni; i++) {
                int a = nd(i, j), b = nd(i, j + 1);
                ilx[j * (ni + 1) + i] = y[b] - y[a];
                ily[j * (ni + 1) + i] = -(x[b] - x[a]);
            }
        for (int j = 0; j <= nj; j++)
            for (int i = 0; i < ni; i++) {
                int a = nd(i, j), b = nd(i + 1, j);
                jlx[j * ni + i] = -(y[b] - y[a]);
                jly[j * ni + i] = x[b] - x[a];
            }
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                int a = nd(i, j), b = nd(i + 1, j), c = nd(i + 1, j + 1), d = nd(i, j + 1);
                vol[j * ni + i] = .5 * ((x[c] - x[a]) * (y[d] - y[b]) - (x[d] - x[b]) * (y[c] - y[a]));
                xc[j * ni + i] = .25 * (x[a] + x[b] + x[c] + x[d]);
                yc[j * ni + i] = .25 * (y[a] + y[b] + y[c] + y[d]);
            }
    }
#ifdef CYLINDER
    vector<D> Xg, Yg, dw0, dw1; // cell centres with ghosts; distance of the first two cells from the wall
    D Tw_ = 1, Smu = 110.4, tb = 0, yi = 0;
    bool imp = false;
    void ghosts() { // centres of the ghost cells: mirrored at the wall, extrapolated elsewhere
        Xg.assign(U.size(), 0);
        Yg = Xg;
        dw0.resize(ni);
        dw1 = dw0;
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                Xg[id(i, j)] = xc[j * ni + i];
                Yg[id(i, j)] = yc[j * ni + i];
            }
        for (int i = 0; i < ni; i++) {
            D wx = .5 * (x[nd(i, 0)] + x[nd(i + 1, 0)]), wy = .5 * (y[nd(i, 0)] + y[nd(i + 1, 0)]),
              l = hypot(jlx[i], jly[i]), nx = jlx[i] / l, ny = jly[i] / l;
            dw0[i] = (xc[i] - wx) * nx + (yc[i] - wy) * ny;
            dw1[i] = (xc[ni + i] - wx) * nx + (yc[ni + i] - wy) * ny;
            for (int k = 1; k <= 3; k++) {
                Xg[id(i, -k)] = 2 * wx - Xg[id(i, k - 1)];
                Yg[id(i, -k)] = 2 * wy - Yg[id(i, k - 1)];
                Xg[id(i, nj - 1 + k)] = 2 * Xg[id(i, nj - 2 + k)] - Xg[id(i, nj - 3 + k)];
                Yg[id(i, nj - 1 + k)] = 2 * Yg[id(i, nj - 2 + k)] - Yg[id(i, nj - 3 + k)];
            }
        }
        for (int j = -3; j < nj + 3; j++)
            for (int k = 1; k <= 3; k++)
                for (auto *q : {&Xg, &Yg}) {
                    vector<D> &Q = *q;
                    Q[id(-k, j)] = 2 * Q[id(1 - k, j)] - Q[id(2 - k, j)];
                    Q[id(ni - 1 + k, j)] = 2 * Q[id(ni - 2 + k, j)] - Q[id(ni - 3 + k, j)];
                }
    }
    const V4 &outer(int a) const { // state outside the bow shock: behind or ahead of the impinging shock
        return imp && Yg[a] < tb * Xg[a] + yi ? ps2 : inf;
    }
    void bc_cylinder() {
        for (int i = 0; i < ni; i++)
            for (int k = 1; k <= 3; k++) {
                V4 w = prim(U[id(i, k - 1)]); // isothermal no-slip wall
                D T = g * w[3] / w[0], Tg = max(2 * Tw_ - T, .5 * Tw_);
                U[id(i, -k)] = cons(g * w[3] / Tg, -w[1], -w[2], w[3]);
                int a = id(i, nj - 1 + k);
                U[a] = outer(a);
            }
        for (int j = -3; j < nj + 3; j++)
            for (int k = 1; k <= 3; k++) {
                U[id(-k, j)] = U[id(0, j)];
                U[id(ni - 1 + k, j)] = U[id(ni - 1, j)];
            }
    }
    D muT(D T) const {
        return pow(T, 1.5) * (1 + Smu) / (T + Smu);
    }
    // pressure, heat flux into the wall and shear stress of wall cell i; units rho a^2, rho a^3, rho a^2
    void wall(int i, D &p, D &q, D &tau) const {
        V4 a = prim(U[id(i, 0)]), b = prim(U[id(i, 1)]);
        D l = hypot(jlx[i], jly[i]), nx = jlx[i] / l, ny = jly[i] / l, d0 = dw0[i], d1 = dw1[i];
        D c0 = d1 / (d0 * (d1 - d0)), c1 = -d0 / (d1 * (d1 - d0)); // second-order one-sided derivative
        D Ta = g * a[3] / a[0], Tb = g * b[3] / b[0], m = M / Re * muT(Tw_);
        p = a[3];
        q = m / ((g - 1) * .72) * (c0 * (Ta - Tw_) + c1 * (Tb - Tw_));
        tau = m * (c0 * (-a[1] * ny + a[2] * nx) + c1 * (-b[1] * ny + b[2] * nx));
    }
    // viscous terms on a general structured grid, central differences in grid coordinates
    void visc_general() {
        static vector<V4> P;
        P.resize(U.size());
        int s = ni + 6;
#pragma omp parallel for
        for (size_t a = 0; a < U.size(); a++) {
            P[a] = prim(U[a]);
            P[a][3] = g * P[a][3] / P[a][0];
        }
        const D K = M / Re, kT = 1 / ((g - 1) * .72);
        // flux through the face between cells a and b = a + e with area vector (lx, ly); t: step along the face
        auto face = [&](int a, int e, int t, D lx, D ly) {
            int b = a + e;
            D xe = Xg[b] - Xg[a], ye = Yg[b] - Yg[a], xt = .25 * (Xg[a + t] - Xg[a - t] + Xg[b + t] - Xg[b - t]),
              yt = .25 * (Yg[a + t] - Yg[a - t] + Yg[b + t] - Yg[b - t]), J = 1 / (xe * yt - xt * ye);
            D G[4][2], q[4];
            for (int k = 1; k < 4; k++) {
                D fe = P[b][k] - P[a][k], ft = .25 * (P[a + t][k] - P[a - t][k] + P[b + t][k] - P[b - t][k]);
                G[k][0] = (fe * yt - ft * ye) * J;
                G[k][1] = (ft * xe - fe * xt) * J;
                q[k] = .5 * (P[a][k] + P[b][k]);
            }
            D m = K * muT(q[3]), dv = 2. / 3 * (G[1][0] + G[2][1]), txx = m * (2 * G[1][0] - dv),
              tyy = m * (2 * G[2][1] - dv), txy = m * (G[1][1] + G[2][0]);
            return V4{{0, txx * lx + txy * ly, txy * lx + tyy * ly,
                       (q[1] * txx + q[2] * txy + m * kT * G[3][0]) * lx +
                           (q[1] * txy + q[2] * tyy + m * kT * G[3][1]) * ly}};
        };
#pragma omp parallel
        {
#pragma omp for
            for (int j = 0; j < nj; j++) {
                V4 pf;
                for (int i = 0; i <= ni; i++) {
                    V4 f = face(id(i - 1, j), 1, s, ilx[j * (ni + 1) + i], ily[j * (ni + 1) + i]);
                    if (i > 0)
                        for (int k = 1; k < 4; k++)
                            Rh[id(i - 1, j)][k] += (f[k] - pf[k]) / vol[j * ni + i - 1];
                    pf = f;
                }
            }
#pragma omp for
            for (int i = 0; i < ni; i++) {
                D p, q, tau;
                wall(i, p, q, tau);
                V4 pf = {{0, -tau * jly[i], tau * jlx[i], q * hypot(jlx[i], jly[i])}};
                for (int j = 1; j <= nj; j++) {
                    V4 f = {{0, 0, 0, 0}};
                    if (j < nj)
                        f = face(id(i, j - 1), s, 1, jlx[j * ni + i], jly[j * ni + i]);
                    for (int k = 1; k < 4; k++)
                        Rh[id(i, j - 1)][k] += (f[k] - pf[k]) / vol[(j - 1) * ni + i];
                    pf = f;
                }
            }
        }
    }
#endif
    // cas: 0 periodic 1 DMR 2 inlet 3 SBLI
    // ghost cells
    void bc() {
#ifdef CYLINDER
        bc_cylinder();
        return;
#endif
        if (cas == 0) {
            for (int j = 0; j < nj; j++)
                for (int k = 1; k <= 3; k++) {
                    U[id(-k, j)] = U[id(ni - k, j)];
                    U[id(ni - 1 + k, j)] = U[id(k - 1, j)];
                }
            for (int i = -3; i < ni + 3; i++)
                for (int k = 1; k <= 3; k++) {
                    U[id(i, -k)] = U[id(i, nj - k)];
                    U[id(i, nj - 1 + k)] = U[id(i, k - 1)];
                }
            return;
        }
        for (int j = 0; j < nj; j++)
            for (int k = 1; k <= 3; k++) {
                U[id(-k, j)] = cas == 1 ? ps : inf;
                V4 e = U[id(ni - 1, j)];
                if (cas == 2 && pb > 0 && j < jc) {
                    V4 w = prim(e);
                    if (w[1] < sqrt(g * w[3] / w[0]))
                        e = cons(w[0], w[1], w[2], pb);
                }
                U[id(ni - 1 + k, j)] = e;
            }
        for (int i = 0; i < ni; i++) {
            D X = .5 * (x[nd(i, 0)] + x[nd(i + 1, 0)]);
            for (int k = 1; k <= 3; k++) {
                V4 b = U[id(i, k - 1)];
                if (cas == 1) {
                    if (X < 1. / 6)
                        b = ps;
                    else
                        b[2] = -b[2];
                } else if (cas == 2) {
                    D lx = jlx[i], ly = jly[i], l = hypot(lx, ly);
                    lx /= l;
                    ly /= l;
                    D mn = b[1] * lx + b[2] * ly;
                    b[1] -= 2 * mn * lx;
                    b[2] -= 2 * mn * ly;
                } else {
                    if (X < 0)
                        b[2] = -b[2];
                    else {
                        V4 w = prim(b);
                        D T = g * w[3] / w[0];
                        b = cons(w[0], -w[1], -w[2], w[3]);
                        (void)T;
                    }
                }
                U[id(i, -k)] = b;
                V4 tp;
                if (cas == 1) {
                    D xs = 1. / 6 + (1 + 20 * t) / sqrt(3.);
                    tp = X < xs ? ps : inf;
                } else if (cas == 2)
                    tp = U[id(i, nj - 1)];
                else
                    tp = X > xs0 ? ps2 : inf;
                if (cas == 2 && i < ic)
                    tp = inf;
                U[id(i, nj - 1 + k)] = tp;
            }
        }
    }
    // mark cells next to a pressure jump of more than a factor of two
    void sensor() {
        if (!HYB)
            return;
#pragma omp parallel for
        for (int j = -1; j <= nj; j++)
            for (int i = -1; i <= ni; i++) {
                D p0 = pres(U[id(i, j)]);
                D m = 0;
                if (!((j < 0 || j >= nj) && (i < 0 || i >= ni))) {
                    D a = pres(U[id(i + 1, j)]), b = pres(U[id(i - 1, j)]), c = pres(U[id(i, j + 1)]),
                      d = pres(U[id(i, j - 1)]);
                    for (D q : {a, b, c, d})
                        m = max(m, fabs(q - p0) / min(q, p0));
                }
                flag[id(i, j)] = m > 1.0;
            }
    }
#ifdef CYLINDER
    long long NFIX = 0;
    vector<V4> Us;
    vector<char> bad;
    map<pair<int, int>, int> where;
    // Cells that a stage would leave with a non-positive density or pressure get first-order HLLE fluxes on all
    // four faces, and the stage is repeated for them and their neighbours. Conservative; the same for every scheme.
    void repair(D a0, D dt) {
        for (int pass = 0; pass < 20; pass++) {
            vector<int> todo;
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++)
                    if (!(U[id(i, j)][0] > 1e-3) || !(pres(U[id(i, j)]) > 1e-3))
                        todo.push_back(j * ni + i);
            if (todo.empty())
                return;
            NFIX += todo.size();
            swap(U, Us); // U: state at the start of the stage, with ghosts
            auto change = [&](V4 &F, int a, int b, D lx, D ly) {
                D l = hypot(lx, ly);
                V4 f = riem(U[a], U[b], lx / l, ly / l, true);
                for (int k = 0; k < 4; k++) {
                    D d = f[k] * l - F[k];
                    F[k] = f[k] * l;
                    f[k] = d;
                }
                return f;
            };
            auto add = [&](int i, int j, const V4 &d, D sg) {
                if (i < 0 || j < 0 || i >= ni || j >= nj)
                    return;
                for (int k = 0; k < 4; k++)
                    Rh[id(i, j)][k] += sg * d[k] / vol[j * ni + i];
            };
            for (int c : todo) {
                int i = c % ni, j = c / ni;
                where[{i, j}]++;
                for (int e = 0; e < 2; e++) {
                    int f = j * (ni + 1) + i + e;
                    V4 d = change(Fi[f], id(i + e - 1, j), id(i + e, j), ilx[f], ily[f]);
                    add(i + e - 1, j, d, -1);
                    add(i + e, j, d, 1);
                    f = (j + e) * ni + i;
                    if (j + e > 0) {
                        d = change(Gj[f], id(i, j + e - 1), id(i, j + e), jlx[f], jly[f]);
                        add(i, j + e - 1, d, -1);
                        add(i, j + e, d, 1);
                    }
                }
            }
            swap(U, Us);
            for (int c : todo)
                for (int q = 0; q < 5; q++) {
                    int i = c % ni + (q == 1) - (q == 2), j = c / ni + (q == 3) - (q == 4);
                    if (i < 0 || j < 0 || i >= ni || j >= nj)
                        continue;
                    int a = id(i, j);
                    for (int k = 0; k < 4; k++)
                        U[a][k] = a0 * U0[a][k] + (1 - a0) * (Us[a][k] + dt * Rh[a][k]);
                }
        }
    }
#endif
    // right-hand side: face fluxes in both directions, cowl walls, viscous terms
    void rhs() {
        bc();
        sensor();
        if (MPFIX) {
            rhsfix();
            return;
        }
#pragma omp parallel
        {
            vector<V4> c(nj + 6);
#pragma omp for
            for (int j = 0; j < nj; j++)
                for (int i = 0; i <= ni; i++) {
                    D lx = ilx[j * (ni + 1) + i], ly = ily[j * (ni + 1) + i], l = sqrt(lx * lx + ly * ly),
                      nx = lx / l, ny = ly / l;
                    V4 L, R;
                    recon(&U[id(i - 3, j)], nx, ny, L, R);
                    V4 f = riem(L, R, nx, ny, HYB && (flag[id(i - 1, j)] || flag[id(i, j)]));
                    for (int k = 0; k < 4; k++)
                        f[k] *= l;
                    Fi[j * (ni + 1) + i] = f;
                }
#pragma omp for
            for (int i = 0; i < ni; i++) {
                bool sp = cas == 2 && i >= ic;
                for (int j = -3; j < nj + 3; j++)
                    c[j + 3] = U[id(i, j)];
                for (int j = 0; j <= nj; j++) {
                    D lx = jlx[j * ni + i], ly = jly[j * ni + i], l = sqrt(lx * lx + ly * ly), nx = lx / l,
                      ny = ly / l;
                    V4 s[6];
                    for (int m = 0; m < 6; m++)
                        s[m] = c[j + m];
                    if (sp) { // zero-thickness cowl on grid line jc : mirror ghosts
                        for (int m = 0; m < 6; m++) {
                            int jj = j - 3 + m;
                            bool low = j < jc || (j == jc);
                            if (j < jc && jj >= jc) {
                                V4 b = c[2 * jc - 1 - jj + 3];
                                b[2] = -b[2];
                                s[m] = b;
                            }
                            if (j > jc && jj < jc) {
                                V4 b = c[2 * jc - 1 - jj + 3];
                                b[2] = -b[2];
                                s[m] = b;
                            }
                            (void)low;
                        }
                        if (j == jc)
                            continue;
                    }
                    V4 L, R;
                    recon(s, nx, ny, L, R);
                    V4 f = riem(L, R, nx, ny, HYB && (flag[id(i, j - 1)] || flag[id(i, j)]));
                    for (int k = 0; k < 4; k++)
                        f[k] *= l;
                    CYL(if (j == 0) {
                        D p = pres(U[id(i, 0)]);
                        f = {{0, p * lx, p * ly, 0}};
                    })
                    Gj[j * ni + i] = f;
                }
            }
#pragma omp for
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++) {
                    V4 r;
                    D iv = 1 / vol[j * ni + i];
                    V4 gt = Gj[(j + 1) * ni + i], gb = Gj[j * ni + i];
                    if (cas == 2 && i >= ic && (j == jc - 1 || j == jc)) {
                        D l = jly[jc * ni + i];
                        V4 s[6], L, R; // one-sided wall flux with mirrored stencil
                        for (int m = 0; m < 6; m++) {
                            int jj = jc - 3 + m;
                            V4 b;
                            bool lo = (j == jc - 1);
                            if (lo ? jj < jc : jj >= jc)
                                b = U[id(i, jj)];
                            else {
                                b = U[id(i, 2 * jc - 1 - jj)];
                                b[2] = -b[2];
                            }
                            s[m] = b;
                        }
                        recon(s, 0, 1, L, R);
                        V4 f = riem(L, R, 0, 1, false);
                        for (int k = 0; k < 4; k++)
                            f[k] *= l;
                        if (j == jc - 1)
                            gt = f;
                        else
                            gb = f;
                    }
                    for (int k = 0; k < 4; k++)
                        r[k] = -(Fi[j * (ni + 1) + i + 1][k] - Fi[j * (ni + 1) + i][k] + gt[k] - gb[k]) * iv;
                    Rh[id(i, j)] = r;
                }
        }
#ifdef CYLINDER
        visc_general();
        return;
#endif
        if (Re > 0)
            visc();
    }
    // 4th-order transverse correction of face averages (Cartesian, periodic): Buchmueller-Helzel
    void rhsfix() {
        D h = x[1] - x[0];
        (void)h;
        for (int dir = 0; dir < 2; dir++) {
            int n = dir ? nj : ni, m = dir ? ni : nj;
            vector<V4> L((n + 1) * (m + 4)), R = L, Fa = L, Fp = L;
#pragma omp parallel for
            for (int q = -2; q < m + 2; q++)
                for (int f = 0; f <= n; f++) {
                    V4 s[6];
                    for (int k = 0; k < 6; k++)
                        s[k] = dir ? U[id(q, f - 3 + k)] : U[id(f - 3 + k, q)];
                    int a = (q + 2) * (n + 1) + f;
                    recon(s, !dir, dir, L[a], R[a]);
                    Fa[a] = riem(L[a], R[a], !dir, dir, false);
                }
            int N = n + 1;
#pragma omp parallel for
            for (int q = -1; q < m + 1; q++)
                for (int f = 0; f <= n; f++) {
                    int a = (q + 2) * N + f;
                    V4 l, r;
                    for (int k = 0; k < 4; k++) {
                        l[k] = L[a][k] - (L[a + N][k] - 2 * L[a][k] + L[a - N][k]) / 24;
                        r[k] = R[a][k] - (R[a + N][k] - 2 * R[a][k] + R[a - N][k]) / 24;
                    }
                    Fp[a] = riem(l, r, !dir, dir, false);
                }
#pragma omp parallel for
            for (int q = 0; q < m; q++)
                for (int f = 0; f <= n; f++) {
                    int a = (q + 2) * N + f;
                    V4 o;
                    D l = dir ? jly[f * ni + q] : ilx[q * (ni + 1) + f];
                    for (int k = 0; k < 4; k++)
                        o[k] = l * (Fp[a][k] + (Fa[a + N][k] - 2 * Fa[a][k] + Fa[a - N][k]) / 24);
                    if (dir)
                        Gj[f * ni + q] = o;
                    else
                        Fi[q * (ni + 1) + f] = o;
                }
        }
#pragma omp parallel for
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++)
                for (int k = 0; k < 4; k++)
                    Rh[id(i, j)][k] = -(Fi[j * (ni + 1) + i + 1][k] - Fi[j * (ni + 1) + i][k] +
                                        Gj[(j + 1) * ni + i][k] - Gj[j * ni + i][k]) /
                                      vol[j * ni + i];
    }
    static D mu(D T) {
        D S = 110.4 / 293.;
        return pow(T, 1.5) * (1 + S) / (T + S);
    }
    vector<D> X1, Y1; // cell centres incl. ghosts (Cartesian viscous case)
    // viscous terms, central differences on a stretched Cartesian grid; Sutherland viscosity, Pr = 0.72
    void visc() {
        static vector<V4> P;
        P.resize(U.size());
        int s = ni + 6;
#pragma omp parallel for
        for (size_t a = 0; a < U.size(); a++) {
            P[a] = prim(U[a]);
            P[a][3] = g * P[a][3] / P[a][0];
        }                             // T/Tinf (a=1)
        const D Pr = .72, K = M / Re; // u in units of a_inf; Re on u_inf
#pragma omp parallel
        {
#pragma omp for
            for (int j = 0; j < nj; j++) {
                V4 pf = {{0, 0, 0, 0}};
                for (int i = 0; i <= ni; i++) {
                    int a = id(i - 1, j), b = id(i, j);
                    D dx = X1[i + 3] - X1[i + 2], dy = Y1[j + 4] - Y1[j + 2];
                    D ux = (P[b][1] - P[a][1]) / dx, vx = (P[b][2] - P[a][2]) / dx,
                      Tx = (P[b][3] - P[a][3]) / dx;
                    D uy = .5 * (P[a + s][1] - P[a - s][1] + P[b + s][1] - P[b - s][1]) / dy,
                      vy = .5 * (P[a + s][2] - P[a - s][2] + P[b + s][2] - P[b - s][2]) / dy;
                    D u = .5 * (P[a][1] + P[b][1]), v = .5 * (P[a][2] + P[b][2]),
                      m = K * mu(.5 * (P[a][3] + P[b][3]));
                    D txx = m * (4. / 3 * ux - 2. / 3 * vy), txy = m * (uy + vx);
                    V4 f = {{0, txx, txy, u * txx + v * txy + m / ((g - 1) * Pr) * Tx}};
                    if (i == ni)
                        f = pf;
                    if (i > 0) {
                        D iv = 1 / (x[i] - x[i - 1]);
                        for (int k = 1; k < 4; k++)
                            Rh[a][k] += (f[k] - pf[k]) * iv;
                    }
                    pf = f;
                }
            }
#pragma omp for
            for (int i = 0; i < ni; i++) {
                V4 pf = {{0, 0, 0, 0}};
                for (int j = 0; j <= nj; j++) {
                    int a = id(i, j - 1), b = id(i, j);
                    D dy = Y1[j + 3] - Y1[j + 2], dx = X1[i + 4] - X1[i + 2];
                    D uy = (P[b][1] - P[a][1]) / dy, vy = (P[b][2] - P[a][2]) / dy,
                      Ty = (P[b][3] - P[a][3]) / dy;
                    D ux = .5 * (P[a + 1][1] - P[a - 1][1] + P[b + 1][1] - P[b - 1][1]) / dx,
                      vx = .5 * (P[a + 1][2] - P[a - 1][2] + P[b + 1][2] - P[b - 1][2]) / dx;
                    D u = .5 * (P[a][1] + P[b][1]), v = .5 * (P[a][2] + P[b][2]),
                      m = K * mu(.5 * (P[a][3] + P[b][3]));
                    D tyy = m * (4. / 3 * vy - 2. / 3 * ux), txy = m * (uy + vx);
                    V4 f = {{0, txy, tyy, u * txy + v * tyy + m / ((g - 1) * Pr) * Ty}};
                    if (j == nj)
                        f = pf;
                    if (j > 0) {
                        D iv = 1 / (y[nd(0, j)] - y[nd(0, j - 1)]);
                        for (int k = 1; k < 4; k++)
                            Rh[a][k] += (f[k] - pf[k]) * iv;
                    }
                    pf = f;
                }
            }
        }
    }
    D dtmax(D cfl) {
        D m = 0;
#pragma omp parallel for reduction(max : m)
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                V4 w = prim(U[id(i, j)]);
                D a = sqrt(g * w[3] / w[0]);
                D ax = .5 * (ilx[j * (ni + 1) + i] + ilx[j * (ni + 1) + i + 1]),
                  ay = .5 * (ily[j * (ni + 1) + i] + ily[j * (ni + 1) + i + 1]),
                  bx = .5 * (jlx[j * ni + i] + jlx[(j + 1) * ni + i]),
                  by = .5 * (jly[j * ni + i] + jly[(j + 1) * ni + i]);
                D s = (fabs(w[1] * ax + w[2] * ay) + a * hypot(ax, ay) + fabs(w[1] * bx + w[2] * by) +
                       a * hypot(bx, by)) /
                      vol[j * ni + i];
                CYL({
                    D V = vol[j * ni + i], nu = M / Re * muT(a * a) / w[0] * g / .72;
                    s += 2 * nu * (ax * ax + ay * ay + bx * bx + by * by) / (V * V);
                } if (0))
                if (Re > 0) {
                    D T = a * a;
                    D nu = M / Re * mu(T) / w[0] * g / .72;
                    s += 2 * nu * (1 / pow(vol[j * ni + i] / by, 2) + 1 / pow(vol[j * ni + i] / ax, 2));
                }
                m = max(m, s);
            }
        return cfl / m;
    }
    // one Runge-Kutta step; returns the density residual
    D step(D dt) {
        U0 = U;
        D t0 = t, res = 0;
        const D A[3] = {0, .75, 1. / 3};
        const D ct[3] = {0, 1, .5};
        for (int s = 0; s < 3; s++) {
            t = t0 + ct[s] * dt;
            rhs();
            CYL(Us = U;)
#pragma omp parallel for reduction(+ : res)
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < ni; i++) {
                    int a = id(i, j);
                    for (int k = 0; k < 4; k++) {
                        U[a][k] = A[s] * U0[a][k] + (1 - A[s]) * (U[a][k] + dt * Rh[a][k]);
                    }
                    if (s == 0)
                        res += Rh[a][0] * Rh[a][0];
                }
            CYL(repair(A[s], dt);)
        }
        t = t0 + dt;
        return sqrt(res / (ni * nj));
    }
    void dump(string f) {
        FILE *o = fopen((f + ".bin").c_str(), "wb");
        int h[2] = {ni, nj};
        fwrite(h, 4, 2, o);
        fwrite(x.data(), 8, x.size(), o);
        fwrite(y.data(), 8, y.size(), o);
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < ni; i++) {
                V4 w = prim(U[id(i, j)]);
                fwrite(w.v, 8, 4, o);
            }
        fclose(o);
    }
};
int main(int c, char **v) {
    map<string, string> o;
    for (int i = 1; i < c; i++) {
        string s = v[i];
        auto p = s.find('=');
        o[s.substr(0, p)] = s.substr(p + 1);
    }
    auto G = [&](string k, D d) { return o.count(k) ? atof(o[k].c_str()) : d; };
    REC = G("rec", 3);
#ifdef EPS_OPTION
    EPZ = G("eps", 1e-40);
#else
    if (o.count("eps")) {
        fprintf(stderr, "eps= needs bin/hoss_eps\n");
        return 2;
    }
#endif
    HYB = G("hyb", 0);
    CT = G("ct", 1e-5);
    MPFIX = G("fix", 0);
    string cs = o["case"], out = o["out"];
    if (cs != "vortex" && cs != "dmr" && cs != "inlet" && cs != "sbli" CYL(&&cs != "cyl")) {
        fprintf(stderr, "usage: hoss case=vortex|dmr|inlet|sbli out=STEM [key=value ...], see src/hoss.cpp\n");
        return 2;
    }
    Sim S;
    D cfl = G("cfl", .5), tend = G("t", 1);
    S.inf = S.ps = S.ps2 = cons(1, 0, 0, 1);
    int n = G("n", 120);
    if (cs == "vortex") {
        S.cas = 0;
        S.init(n, n);
        for (int j = 0; j <= n; j++)
            for (int i = 0; i <= n; i++) {
                S.x[S.nd(i, j)] = 10. * i / n;
                S.y[S.nd(i, j)] = 10. * j / n;
            }
        S.metrics();
        tend = G("t", 10);
        static const D gx[5] = {0, .5384693101056831, -.5384693101056831, .9061798459386640,
                                -.9061798459386640},
                       gw[5] = {.5688888888888889, .4786286704993665, .4786286704993665, .2369268850561891,
                                .2369268850561891};
        D h = 10. / n;
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) {
                V4 A = {{0, 0, 0, 0}};
                for (int a = 0; a < 5; a++)
                    for (int b = 0; b < 5; b++) {
                        D X = (i + .5 + .5 * gx[a]) * h - 5, Y = (j + .5 + .5 * gx[b]) * h - 5,
                          r2 = X * X + Y * Y, B = G("b", 5), e = exp(.5 * (1 - r2));
                        D T = 1 - (g - 1) * B * B / (8 * g * M_PI * M_PI) * exp(1 - r2),
                          r = pow(T, 1 / (g - 1));
                        V4 q = cons(r, 1 - B / (2 * M_PI) * e * Y, 1 + B / (2 * M_PI) * e * X, r * T);
                        for (int k = 0; k < 4; k++)
                            A[k] += .25 * gw[a] * gw[b] * q[k];
                    }
                S.U[S.id(i, j)] = A;
            }
        vector<V4> E = S.U;
        bool h5 = G("dt5", 1);
        while (S.t < tend - 1e-12) {
            D dt = S.dtmax(cfl);
            if (h5)
                dt *= pow(20. / n, 2. / 3);
            dt = min(dt, tend - S.t);
            S.step(dt);
        }
        D e1 = 0, ei = 0;
        for (int j = 0; j < n; j++)
            for (int i = 0; i < n; i++) {
                D d = fabs(S.U[S.id(i, j)][0] - E[S.id(i, j)][0]);
                e1 += d / n / n;
                ei = max(ei, d);
            }
        printf("vortex rec=%d fix=%d n=%d L1=%.6e Linf=%.6e\n", REC, (int)MPFIX, n, e1, ei);
        return 0;
    }
    if (cs == "dmr") {
        S.cas = 1;
        S.init(n * 13 / 4, n);
        D h = 1. / n;
        for (int j = 0; j <= S.nj; j++)
            for (int i = 0; i <= S.ni; i++) {
                S.x[S.nd(i, j)] = i * h;
                S.y[S.nd(i, j)] = j * h;
            }
        S.metrics();
        S.inf = cons(1.4, 0, 0, 1);
        S.ps = cons(8, 8.25 * sin(M_PI / 3), -8.25 * cos(M_PI / 3), 116.5);
        tend = G("t", .2);
        for (int j = 0; j < S.nj; j++)
            for (int i = 0; i < S.ni; i++)
                S.U[S.id(i, j)] = ((i + .5) * h < 1. / 6 + (j + .5) * h / sqrt(3.)) ? S.ps : S.inf;
    }
    if (cs == "inlet") {
        S.cas = 2;
        S.M = G("M", 6);
        S.pb = 0;
        D th1 = 9 * M_PI / 180, th2 = 16 * M_PI / 180, x1 = G("x1", 0), xl = G("xl", 0), yl = G("yl", 0),
          Li = G("Li", 10);
        D xsh = xl + (yl - 1 - (x1 * tan(th1) + (xl - x1) * tan(th2))) / tan(th2);
        D xa = -.5, xe = xsh + Li;
        int nup = n / 3, ni = (int)G("ni", 9 * n);
        S.init(ni, n + nup);
        S.jc = n;
        // x-grid: node exactly at LE, corner, lip, shoulder; finer near lip/isolator
        auto wall = [&](D X) {
            return X < 0     ? 0.
                   : X < x1  ? X * tan(th1)
                   : X < xsh ? x1 * tan(th1) + (X - x1) * tan(th2)
                             : yl - 1;
        };
        vector<D> bp = {xa, 0, x1, xl, xsh, xe};
        D dens[5] = {1, 1, 1.3, 2, 1.6};
        D tot = 0;
        for (int k = 0; k < 5; k++)
            tot += (bp[k + 1] - bp[k]) * dens[k];
        vector<D> X;
        X.push_back(xa);
        int used = 0;
        for (int k = 0; k < 5; k++) {
            int m = k < 4 ? max(2, (int)round(ni * (bp[k + 1] - bp[k]) * dens[k] / tot)) : ni - used;
            for (int q = 1; q <= m; q++)
                X.push_back(bp[k] + (bp[k + 1] - bp[k]) * q / m);
            used += m;
            if (k == 2)
                S.ic = used;
        }
        for (int i = 0; i <= ni; i++) {
            D wb = wall(X[i]);
            for (int j = 0; j <= S.nj; j++) {
                S.x[S.nd(i, j)] = X[i];
                S.y[S.nd(i, j)] = j <= n ? wb + (yl - wb) * j / n : yl + 1.2 * (j - n) / (D)nup;
            }
        }
        S.metrics();
        S.inf = cons(1, S.M, 0, 1 / g);
        for (auto &u : S.U)
            u = S.inf;
        tend = G("t", 12);
    }
    if (cs == "sbli") {
        S.cas = 3;
        S.M = 2;
        S.Re = G("Re", 296000);
        int nj = G("nj", n);
        S.init(n, nj);
        D xa = -.2, xe = 1.8, H = G("H", .8), be = G("bt", 4.0);
        for (int j = 0; j <= nj; j++)
            for (int i = 0; i <= n; i++) {
                S.x[S.nd(i, j)] = xa + (xe - xa) * i / n;
                S.y[S.nd(i, j)] = H * (sinh(be * j / (D)nj)) / sinh(be);
            }
        S.metrics();
        S.X1.resize(n + 6);
        S.Y1.resize(nj + 6);
        D dx = (xe - xa) / n;
        for (int i = -3; i < n + 3; i++)
            S.X1[i + 3] = xa + (i + .5) * dx;
        for (int j = 0; j < nj; j++)
            S.Y1[j + 3] = .5 * (S.y[S.nd(0, j)] + S.y[S.nd(0, j + 1)]);
        for (int k = 1; k <= 3; k++) {
            S.Y1[3 - k] = -S.Y1[2 + k];
            S.Y1[nj + 2 + k] = 2 * H - S.Y1[nj + 3 - k];
        }
        D be1 = G("beta", 32.585) * M_PI / 180, m = 2 * sin(be1), pr = 1 + 2 * g / (g + 1) * (m * m - 1),
          rr = (g + 1) * m * m / ((g - 1) * m * m + 2),
          th = atan(2 / tan(be1) * (m * m - 1) / (4 * (g + cos(2 * be1)) + 2));
        D un = 2 * sin(be1) / rr, ut = 2 * cos(be1);
        S.inf = cons(1, 2, 0, 1 / g);
        S.ps2 = cons(rr, ut * cos(be1) + un * sin(be1), -(ut * sin(be1) - un * cos(be1)), pr / g);
        S.xs0 = 1 - H / tan(be1);
        printf("deflection %.3f p2/p1 %.4f v/u %.4f\n", th * 180 / M_PI, pr, -tan(th));
        for (int j = -3; j < nj + 3; j++)
            for (int i = -3; i < n + 3; i++)
                S.U[S.id(i, j)] = S.inf;
        tend = G("t", 10);
        if (o.count("restart")) {
            FILE *q = fopen(o["restart"].c_str(), "rb");
            int hh[2];
            (void)!fread(hh, 4, 2, q);
            if (hh[0] != n || hh[1] != nj)
                exit(1);
            fseek(q, 8 + 16L * (n + 1) * (nj + 1), 0);
            for (int j = 0; j < nj; j++)
                for (int i = 0; i < n; i++) {
                    D w[4];
                    (void)!fread(w, 8, 4, q);
                    S.U[S.id(i, j)] = cons(w[0], w[1], w[2], w[3]);
                }
            fclose(q);
            S.t = G("t0", 9);
        }
    }
#ifdef CYLINDER
    const int rec = REC;
    vector<D> mean;
    D tsum = 0, tavg = G("tavg", 1e9), t1st = G("t1st", .3), dtw = G("dtw", .01), nextw = 0;
    FILE *wf = fopen((out + ".wall").c_str(), "wb");
    if (cs != "cyl") {
        fprintf(stderr, "bin/hoss_cyl runs case=cyl only\n");
        return 2;
    }
    {
        S.cas = 4;
        S.M = G("M", 8.03);
        S.Re = G("Re", 194000);
        D Tinf = G("Tinf", 122.11);
        S.Tw_ = G("Tw", 294.44) / Tinf;
        S.Smu = 110.4 / Tinf;
        S.imp = G("imp", 1);
        S.yi = G("yi", .4147);
        int nj = G("nj", n);
        S.init(n, nj);
        // spacing functions, integrated numerically so that refined grids are nested
        D thj = G("thj", -20) * M_PI / 180, cl = G("cl", 3), e = G("ew", .03);
        const int Q = 200000;
        vector<D> ca(Q + 1, 0), cb(Q + 1, 0);
        for (int k = 0; k < Q; k++) {
            D th = -M_PI / 2 + M_PI * (k + .5) / Q, z = (th - thj) / .35;
            ca[k + 1] = ca[k] + 1 + cl / (1 + z * z); // cells per radian
            D q = min(1., (k + .5) / Q / .25);
            cb[k + 1] = cb[k] + e + (1 - e) * q * q * (3 - 2 * q); // cell height
        }
        for (int i = 0; i <= n; i++) {
            D want = ca[Q] * i / n;
            int k = min<int>(Q - 1, upper_bound(ca.begin(), ca.end(), want) - ca.begin() - 1);
            D th = -M_PI / 2 + M_PI * (k + (want - ca[k]) / (ca[k + 1] - ca[k])) / Q;
            if (i == n)
                th = M_PI / 2;
            D R = G("r0", 2.2) + (G("r1", 4) - G("r0", 2.2)) * pow(sin(.5 * fabs(th)), 2) * 2;
            for (int j = 0; j <= nj; j++) {
                D f = (D)j / nj * Q;
                int m = min(Q - 1, (int)f);
                D r = 1 + (R - 1) * (cb[m] + (f - m) * (cb[m + 1] - cb[m])) / cb[Q];
                S.x[S.nd(i, j)] = -r * cos(th);
                S.y[S.nd(i, j)] = r * sin(th);
            }
        }
        S.metrics();
        S.ghosts();
        D be = G("beta", 18.1114) * M_PI / 180, m = S.M * sin(be), pr = 1 + 2 * g / (g + 1) * (m * m - 1),
          rr = (g + 1) * m * m / ((g - 1) * m * m + 2), un = m / rr, ut = S.M * cos(be);
        S.tb = tan(be);
        S.inf = cons(1, S.M, 0, 1 / g);
        S.ps2 = cons(rr, ut * cos(be) + un * sin(be), ut * sin(be) - un * cos(be), pr / g);
        printf("deflection %.3f p2/p1 %.4f first cell %.3e\n", atan((ut * sin(be) - un * cos(be)) / (ut * cos(be) + un * sin(be))) * 180 / M_PI, pr, 2 * S.dw0[n / 2]);
        for (int j = 0; j < nj; j++)
            for (int i = 0; i < n; i++) { // free stream, brought to rest smoothly at the wall
                int a = S.id(i, j);
                V4 w = prim(S.outer(a));
                D f = tanh((hypot(S.Xg[a], S.Yg[a]) - 1) / .1);
                S.U[a] = cons(w[0], w[1] * f, w[2] * f, w[3]);
            }
        fwrite(&n, 4, 1, wf);
        for (int i = 0; i < n; i++) {
            float th = atan2(S.Yg[S.id(i, 0)], -S.Xg[S.id(i, 0)]) * 180 / M_PI;
            fwrite(&th, 4, 1, wf);
        }
        mean.assign(4 * n * nj, 0);
    }
#endif
    auto T0 = chrono::steady_clock::now();
    int it = 0;
    D pbt = G("pb", 0), t1 = G("tpb", 0), dtr = G("dtr", 3);
    D nextd = S.t + G("snap", 1e9);
    int sn = 0;
    FILE *lg = fopen((out + ".log").c_str(), "w");
    while (S.t < tend - 1e-12) {
        D dt = min(S.dtmax(cfl), tend - S.t);
        if (!(dt > 0)) {
            printf("NaN at t=%g\n", S.t);
            break;
        }
        if (pbt > 0 && S.t > t1) {
            D f = min(1., (S.t - t1) / dtr);
            S.pb = (G("pb0", 10) + (pbt - G("pb0", 10)) * .5 * (1 - cos(M_PI * f))) / g;
        }
#ifdef CYLINDER
        REC = S.t < t1st ? 0 : rec;
#endif
        D r = S.step(dt);
        it++;
#ifdef CYLINDER
        if (S.t >= nextw) {
            nextw += dtw;
            vector<float> b(1, S.t);
            for (int i = 0; i < S.ni; i++) {
                D q[3];
                S.wall(i, q[0], q[1], q[2]);
                b.insert(b.end(), q, q + 3);
            }
            fwrite(b.data(), 4, b.size(), wf);
            fflush(wf);
        }
        if (S.t > tavg) {
            tsum += dt;
            for (int j = 0; j < S.nj; j++)
                for (int i = 0; i < S.ni; i++) {
                    V4 w = prim(S.U[S.id(i, j)]);
                    for (int k = 0; k < 4; k++)
                        mean[4 * (j * S.ni + i) + k] += dt * w[k];
                }
        }
#endif
        if (it % 200 == 0) {
            fprintf(lg, "%d %g %g %g %lld\n", it, S.t, dt, r, NFB);
            fflush(lg);
        }
        if (S.t > nextd) {
            S.dump(out + "_s" + to_string(sn++));
            nextd += G("snap", 1e9);
        }
    }
    D w = chrono::duration<D>(chrono::steady_clock::now() - T0).count();
    printf("%s rec=%d ni=%d nj=%d it=%d t=%g wall=%.1fs Mcellstage/s=%.2f fallbacks=%lld\n", out.c_str(), REC,
           S.ni, S.nj, it, S.t, w, 1e-6 * it * 3. * S.ni * S.nj / w, NFB);
    S.dump(out);
#ifdef CYLINDER
    printf("repaired cells=%lld\n", S.NFIX);
    if (getenv("WHERE"))
        for (auto &q : S.where)
            printf("%d %d %.3f %.3f %d\n", q.first.first, q.first.second, S.Xg[S.id(q.first.first, q.first.second)], S.Yg[S.id(q.first.first, q.first.second)], q.second);
    if (tsum > 0) {
        for (int j = 0; j < S.nj; j++)
            for (int i = 0; i < S.ni; i++) {
                D *w = &mean[4 * (j * S.ni + i)];
                S.U[S.id(i, j)] = cons(w[0] / tsum, w[1] / tsum, w[2] / tsum, w[3] / tsum);
            }
        S.dump(out + "_mean");
    }
#endif
}
