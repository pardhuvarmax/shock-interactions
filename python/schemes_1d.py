"""The four reconstructions in one dimension: dispersion, advection, shock-entropy wave, blast waves, weights.
Independent of src/hoss.cpp. Prints the tables of data/tables/schemes_1d.txt."""

from style import *
import numba as nb

g = 1.4


@nb.njit(cache=True)
def rec5(a, b, c, d, e, R, CT):
    q0 = (2 * a - 7 * b + 11 * c) / 6
    q1 = (-b + 5 * c + 2 * d) / 6
    q2 = (2 * c + 5 * d - e) / 6
    if R == 5:
        return 0.1 * q0 + 0.6 * q1 + 0.3 * q2
    b0 = 13.0 / 12 * (a - 2 * b + c) ** 2 + 0.25 * (a - 4 * b + 3 * c) ** 2
    b1 = 13.0 / 12 * (b - 2 * c + d) ** 2 + 0.25 * (b - d) ** 2
    b2 = 13.0 / 12 * (c - 2 * d + e) ** 2 + 0.25 * (3 * c - 4 * d + e) ** 2
    if R == 2:
        w0 = 0.1 / (1e-6 + b0) ** 2
        w1 = 0.6 / (1e-6 + b1) ** 2
        w2 = 0.3 / (1e-6 + b2) ** 2
    else:
        t = abs(b0 - b2)
        r0 = t / (b0 + 1e-40)
        r1 = t / (b1 + 1e-40)
        r2 = t / (b2 + 1e-40)
        if R == 3:
            w0 = 0.1 * (1 + r0 * r0)
            w1 = 0.6 * (1 + r1 * r1)
            w2 = 0.3 * (1 + r2 * r2)
        else:
            m = max(r0, r1, r2) + 1
            g0 = ((1 + r0) / m) ** 6
            g1 = ((1 + r1) / m) ** 6
            g2 = ((1 + r2) / m) ** 6
            s = CT * (g0 + g1 + g2)
            w0 = 0.0 if g0 < s else 0.1
            w1 = 0.0 if g1 < s else 0.6
            w2 = 0.0 if g2 < s else 0.3
    return (w0 * q0 + w1 * q1 + w2 * q2) / (w0 + w1 + w2)


@nb.njit(cache=True)
def vl(a, b):
    return 2 * a * b / (a + b) if a * b > 0 else 0.0


@nb.njit(cache=True)
def adv(u, h, R, CT, dt, nt):
    n = len(u)
    def_rhs = np.zeros(n)

    def rhs(v):
        f = np.zeros(n)
        for i in range(n):
            a, b, c, d, e = v[(i - 2) % n], v[(i - 1) % n], v[i], v[(i + 1) % n], v[(i + 2) % n]
            f[i] = c + 0.5 * vl(c - b, d - c) if R == 1 else rec5(a, b, c, d, e, R, CT)
        r = np.zeros(n)
        for i in range(n):
            r[i] = -(f[i] - f[(i - 1) % n]) / h
        return r

    for _ in range(nt):
        u1 = u + dt * rhs(u)
        u2 = 0.75 * u + 0.25 * (u1 + dt * rhs(u1))
        u = u / 3 + 2 / 3 * (u2 + dt * rhs(u2))
    return u


# ADR (Pirozzoli 2006)
def adr(R, CT=1e-5, N=256):
    ks = np.arange(1, N // 2 + 1)
    out = []
    x = np.arange(N)
    for n in ks:
        ph = 2 * np.pi * n / N
        # cell averages of a sine
        v = np.cos(ph * x)
        dt = 1e-3
        w = adv(v, 1.0, R, CT, dt, 1)
        a = np.fft.fft(v)[n]
        b = np.fft.fft(w)[n]
        z = np.log(b / a) / dt  # = -i*Phi
        out.append(1j * z)
    return 2 * np.pi * ks / N, np.array(out)


f, ax = plt.subplots(1, 2, figsize=(6.7, 2.9))
for R in (1, 2, 3, 4):
    k, p = adr(R)
    c, l, n = SC[R]
    ax[0].plot(k, p.real, l, color=c, label=n)
    ax[1].plot(k, p.imag, l, color=c)
k, p = adr(5)
ax[0].plot(k, p.real, ":", color="k", lw=1, label="linear fifth order")
ax[1].plot(k, p.imag, ":", color="k", lw=1)
ax[0].plot([0, np.pi], [0, np.pi], color=GREY, lw=0.7, label="exact")
ax[1].axhline(0, color=GREY, lw=0.7)
ax[0].set(
    xlabel=r"reduced wavenumber $k\,\Delta x$",
    ylabel=r"$\mathrm{Re}\,\Phi$ (dispersion)",
    xlim=(0, np.pi),
    ylim=(0, 2.3),
)
ax[1].set(
    xlabel=r"reduced wavenumber $k\,\Delta x$", ylabel=r"$\mathrm{Im}\,\Phi$ (dissipation)", xlim=(0, np.pi)
)
ax[0].legend(fontsize=7.6, loc="upper left", borderaxespad=0.1)
f.tight_layout()
save(f, "adr")
for R in (1, 2, 3, 4, 5):
    k, p = adr(R)
    i = np.argmax(np.abs(p.real - k) > 0.05 * k)
    j = np.argmax(-p.imag > 0.05 * k)
    print(
        "ADR",
        R,
        "5%% dispersion kdx %.2f PPW %.1f; 5%% diss kdx %.2f PPW %.1f"
        % (k[i], 2 * np.pi / k[i], k[j], 2 * np.pi / k[j]),
    )


# critical point accuracy: advection of sin(pi x - sin(pi x)/pi) with critical points
def exact(n):
    G, W = np.polynomial.legendre.leggauss(6)
    h = 2 / n
    xc = -1 + (np.arange(n) + 0.5) * h
    return (
        sum(
            w / 2 * np.sin(np.pi * (xc + h / 2 * q) - np.sin(np.pi * (xc + h / 2 * q)) / np.pi)
            for q, w in zip(G, W)
        ),
        h,
    )


print("advection L1 / Linf")
T = {}
for R in (1, 2, 3, 4, 5):
    e = []
    for n in (20, 40, 80, 160, 320):
        u, h = exact(n)
        dt = 0.5 * h ** (5 / 3) if R > 1 else 0.4 * h
        nt = int(np.ceil(2 / dt))
        w = adv(u.copy(), h, R, 1e-5, 2 / nt, nt)
        e.append((np.abs(w - u).mean(), np.abs(w - u).max()))
    T[R] = np.array(e)
    print(
        R,
        " ".join("%.2e" % q for q in T[R][:, 0]),
        "ord",
        np.round(np.log2(T[R][:-1, 0] / T[R][1:, 0]), 2),
        "inf ord",
        np.round(np.log2(T[R][:-1, 1] / T[R][1:, 1]), 2),
    )


# 1D Euler
@nb.njit(cache=True)
def rhsE(U, h, R, CT, per):
    n = U.shape[1] - 6
    F = np.zeros((3, n + 1))
    W = np.zeros((6, 3))
    for i in range(n + 1):
        j = i + 3

        def pr(q):
            return q[0], q[1] / q[0], 0.4 * (q[2] - 0.5 * q[1] ** 2 / q[0])

        if R == 1:
            P = np.zeros((4, 3))
            for m in range(4):
                P[m, 0], P[m, 1], P[m, 2] = pr(U[:, j - 2 + m])
            l = np.zeros(3)
            r = np.zeros(3)
            for k in range(3):
                l[k] = P[1, k] + 0.5 * vl(P[1, k] - P[0, k], P[2, k] - P[1, k])
                r[k] = P[2, k] - 0.5 * vl(P[2, k] - P[1, k], P[3, k] - P[2, k])
        else:
            ra, ua, pa = pr(U[:, j - 1])
            rb, ub, pb = pr(U[:, j])
            s = np.sqrt(rb / ra)
            w = 1 / (1 + s)
            u = (ua + s * ub) * w
            H = ((U[2, j - 1] + pa) / ra + s * (U[2, j] + pb) / rb) * w
            a = np.sqrt(max(0.4 * (H - 0.5 * u * u), 1e-12))
            b1 = 0.4 / a**2
            b2 = 0.5 * u * u * b1
            L = np.array(
                [
                    [0.5 * (b2 + u / a), -0.5 * (b1 * u + 1 / a), 0.5 * b1],
                    [1 - b2, b1 * u, -b1],
                    [0.5 * (b2 - u / a), -0.5 * (b1 * u - 1 / a), 0.5 * b1],
                ]
            )
            Rm = np.array([[1.0, 1.0, 1.0], [u - a, u, u + a], [H - u * a, 0.5 * u * u, H + u * a]])
            for m in range(6):
                for k in range(3):
                    W[m, k] = (
                        L[k, 0] * U[0, j - 3 + m] + L[k, 1] * U[1, j - 3 + m] + L[k, 2] * U[2, j - 3 + m]
                    )
            x = np.zeros(3)
            y = np.zeros(3)
            for k in range(3):
                x[k] = rec5(W[0, k], W[1, k], W[2, k], W[3, k], W[4, k], R, CT)
                y[k] = rec5(W[5, k], W[4, k], W[3, k], W[2, k], W[1, k], R, CT)
            A = Rm @ x
            B = Rm @ y
            l = np.array(pr(A))
            r = np.array(pr(B))
            if min(l[0], l[2], r[0], r[2]) <= 0:
                l = np.array(pr(U[:, j - 1]))
                r = np.array(pr(U[:, j]))
        aL = np.sqrt(1.4 * l[2] / l[0])
        aR = np.sqrt(1.4 * r[2] / r[0])
        EL = l[2] / 0.4 + 0.5 * l[0] * l[1] ** 2
        ER = r[2] / 0.4 + 0.5 * r[0] * r[1] ** 2
        s = np.sqrt(r[0] / l[0])
        w = 1 / (1 + s)
        u = (l[1] + s * r[1]) * w
        H = ((EL + l[2]) / l[0] + s * (ER + r[2]) / r[0]) * w
        a = np.sqrt(0.4 * (H - 0.5 * u * u))
        SL = min(l[1] - aL, u - a)
        SR = max(r[1] + aR, u + a)
        SM = (r[2] - l[2] + l[0] * l[1] * (SL - l[1]) - r[0] * r[1] * (SR - r[1])) / (
            l[0] * (SL - l[1]) - r[0] * (SR - r[1])
        )
        if SM >= 0:
            q = l
            E = EL
            S = SL
        else:
            q = r
            E = ER
            S = SR
        f0 = q[0] * q[1]
        f1 = f0 * q[1] + q[2]
        f2 = (E + q[2]) * q[1]
        if (SM >= 0 and SL < 0) or (SM < 0 and SR > 0):
            c = q[0] * (S - q[1]) / (S - SM)
            f0 += S * (c - q[0])
            f1 += S * (c * SM - q[0] * q[1])
            f2 += S * (c * (E / q[0] + (SM - q[1]) * (SM + q[2] / (q[0] * (S - q[1])))) - E)
        F[0, i] = f0
        F[1, i] = f1
        F[2, i] = f2
    return -(F[:, 1:] - F[:, :-1]) / h


def euler(init, x0, x1, n, T, R, CT=1e-5, wall=False, cfl=0.5):
    h = (x1 - x0) / n
    G, Wt = np.polynomial.legendre.leggauss(4)
    xc = x0 + (np.arange(n) + 0.5) * h
    U = np.zeros((3, n + 6))
    for q, w in zip(G, Wt):
        r, u, p = init(xc + h / 2 * q)
        U[:, 3:-3] += w / 2 * np.array([r, r * u, p / 0.4 + 0.5 * r * u * u])
    L0, R0 = U[:, 3].copy(), U[:, -4].copy()

    def bc(U):
        if wall:
            U[:, :3] = U[:, 5:2:-1] * np.array([[1], [-1], [1]])
            U[:, -3:] = U[:, -4:-7:-1] * np.array([[1], [-1], [1]])
        else:
            U[:, :3] = L0[:, None]
            U[:, -3:] = R0[:, None]
        return U

    t = 0
    while t < T - 1e-14:
        I = U[:, 3:-3]
        p = 0.4 * (I[2] - 0.5 * I[1] ** 2 / I[0])
        dt = min(cfl * h / np.max(np.abs(I[1] / I[0]) + np.sqrt(1.4 * p / I[0])), T - t)
        V = U.copy()
        bc(V)
        A = V.copy()
        A[:, 3:-3] = V[:, 3:-3] + dt * rhsE(V, h, R, CT, 0)
        bc(A)
        B = A.copy()
        B[:, 3:-3] = 0.75 * V[:, 3:-3] + 0.25 * (A[:, 3:-3] + dt * rhsE(A, h, R, CT, 0))
        bc(B)
        U[:, 3:-3] = V[:, 3:-3] / 3 + 2 / 3 * (B[:, 3:-3] + dt * rhsE(B, h, R, CT, 0))
        t += dt
    return xc, U[0, 3:-3]


so = lambda x: (
    np.where(x < -4, 3.857143, 1 + 0.2 * np.sin(5 * x)),
    np.where(x < -4, 2.629369, 0.0),
    np.where(x < -4, 10.33333, 1.0),
)
bw = lambda x: (np.ones_like(x), np.zeros_like(x), np.where(x < 0.1, 1000.0, np.where(x > 0.9, 100.0, 0.01)))
xr, rr = euler(so, -5, 5, 3200, 1.8, 4)
f, ax = plt.subplots(1, 2, figsize=(6.7, 2.9), gridspec_kw=dict(width_ratios=[1.25, 1]))
E = {}
for a in ax:
    a.plot(xr, rr, color="#bbbbbb", lw=2.6, label="reference")
for R in (1, 2, 3, 4):
    x, r = euler(so, -5, 5, 200, 1.8, R)
    c, l, n = SC[R]
    for a in ax:
        a.plot(x, r, l, color=c, lw=1.1, label=n)
ax[0].set(xlim=(-4.5, 4.5), xlabel="$x$", ylabel=r"density $\rho$")
ax[1].set(xlim=(0.4, 2.4), ylim=(3.2, 4.8), xlabel="$x$")
ax[0].legend(fontsize=7.8, loc="lower left")
f.tight_layout()
save(f, "shuosher")
print("Shu-Osher L1, n=200,400,800,1600")
for R in (1, 2, 3, 4):
    E[R] = []
    for n in (200, 400, 800):
        x, r = euler(so, -5, 5, n, 1.8, R)
        q = 3200 // n
        E[R].append(np.abs(r - rr.reshape(n, q).mean(1)).mean())
    print(R, " ".join("%.3e" % q for q in E[R]), np.round(-np.diff(np.log2(E[R])), 2))
xb, rb = euler(bw, 0, 1, 3200, 0.038, 4, wall=True)
print("blast L1")
B = {}
for R in (1, 2, 3, 4):
    B[R] = []
    for n in (200, 400, 800):
        x, r = euler(bw, 0, 1, n, 0.038, R, wall=True)
        B[R].append(np.abs(r - rb.reshape(n, 3200 // n).mean(1)).mean())
    print(R, " ".join("%.3e" % q for q in B[R]), np.round(-np.diff(np.log2(B[R])), 2))
# CT sensitivity
print(
    "CT sens SO n=200:",
    [
        (ct, "%.3e" % np.abs(euler(so, -5, 5, 200, 1.8, 4, CT=ct)[1] - rr.reshape(200, 16).mean(1)).mean())
        for ct in (1e-3, 1e-4, 1e-5, 1e-6, 1e-7)
    ],
)
# weights figure
x = np.linspace(-1, 1, 41)
v = np.where(x < 0, np.sin(2.2 * x), 1.2 + 0.3 * np.cos(5 * x))
W = {}


def weights(R, CT=1e-5):
    o = []
    for i in range(2, len(v) - 2):
        a, b, c, d, e = v[i - 2 : i + 3]
        be = np.array(
            [
                13 / 12 * (a - 2 * b + c) ** 2 + 0.25 * (a - 4 * b + 3 * c) ** 2,
                13 / 12 * (b - 2 * c + d) ** 2 + 0.25 * (b - d) ** 2,
                13 / 12 * (c - 2 * d + e) ** 2 + 0.25 * (3 * c - 4 * d + e) ** 2,
            ]
        )
        dk = np.array([0.1, 0.6, 0.3])
        t = abs(be[0] - be[2])
        if R == 3:
            al = dk * (1 + (t / (be + 1e-40)) ** 2)
        elif R == 2:
            al = dk / (1e-6 + be) ** 2
        else:
            q = (1 + t / (be + 1e-40)) ** 6
            ch = q / q.sum()
            al = dk * (ch >= CT)
        o.append(al / al.sum())
    return np.array(o)


f, ax = plt.subplots(1, 4, figsize=(6.9, 2.2))
ax[0].plot(x, v, "o-", ms=2.5, lw=0.8, color="k")
ax[0].set_title("data")
ax[0].set_xlabel("$x$")
for a, R in zip(ax[1:], (2, 3, 4)):
    w = weights(R)
    for k, c in enumerate((GOLD, NAVY, RED)):
        a.plot(x[2:-2], w[:, k], color=c, lw=1.1, label=rf"$\omega_{k}$")
        a.axhline([0.1, 0.6, 0.3][k], color=c, lw=0.5, ls=":")
    a.set_title(SC[R][2])
    a.set_ylim(-0.03, 1.03)
    a.set_xlabel("$x$")
    if R > 2:
        a.set_yticklabels([])
ax[1].legend(fontsize=7.5, loc="upper left")
f.tight_layout(w_pad=0.4)
save(f, "weights")
