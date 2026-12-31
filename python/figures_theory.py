"""Figures of exact theory: oblique shocks, starting limits, shock polars, reflection domains, real-gas effects, design sweep."""

from style import *
from shock_relations import *

d = np.pi / 180
# theta-beta-M
f, a = plt.subplots(figsize=(5.6, 3.3))
cm = plt.cm.viridis
for k, M in enumerate([2, 3, 4, 5, 6, 8, 10]):
    b = np.linspace(np.arcsin(1 / M), np.pi / 2, 800)
    t = th(b, M)
    a.plot(b / d, t / d, color=cm(k / 6.5))
    i = t.argmax()
    a.text(b[i] / d - (0 if M < 5 else 0), t[i] / d - 1.6, "", fontsize=8)
    a.plot([], [], color=cm(k / 6.5), label=f"$M={M}$")
b1, M1, *_ = sh(6, 9 * d)
b2, M2, *_ = sh(M1, 7 * d)
b3, M3, *_ = sh(M2, 16 * d)
for b, t, l, o in [
    (b1, 9, "ramp 1, $M=6.00$", (-40, 40)),
    (b2, 7, "ramp 2, $M=4.78$", (150, -14)),
    (b3, 16, "cowl, $M=4.13$", (60, -20)),
]:
    a.plot(b / d, t, "o", color=RED, ms=5)
    a.annotate(
        l,
        (b / d, t),
        xytext=o,
        textcoords="offset points",
        fontsize=8.5,
        color=RED,
        arrowprops=dict(arrowstyle="-", color=RED, lw=0.6),
    )
a.set(
    xlabel=r"wave angle $\beta$ (degrees)",
    ylabel=r"deflection $\theta$ (degrees)",
    xlim=(0, 90),
    ylim=(0, 48),
    xticks=range(0, 91, 15),
)
a.legend(ncol=1, loc="upper left", fontsize=7.8)
save(f, "tbm")
# Kantrowitz
f, a = plt.subplots(figsize=(5.6, 3.2))
M = np.linspace(1.05, 8, 400)
ki = isen(M)
kk = kant(M)
a.fill_between(M, kk, np.minimum(ki, 6), color="#f3e3c4", lw=0)
a.fill_between(M, 1, kk, color="#d5ebe6", lw=0)
a.fill_between(M, np.minimum(ki, 6), 6, color="#f2d6d2", lw=0)
a.plot(M, kk, color=TEAL, label="Kantrowitz limit")
a.plot(M, ki, color=RED, label="isentropic limit")
a.text(5.7, 1.2, "self-starting", color=TEAL)
a.text(5.2, 3.2, "dual state: started or\nunstarted by history", color="#8a5d08")
a.text(1.25, 4.9, "cannot be started", color=RED, fontsize=9)
a.plot(M2, 1.25, "o", color=NAVY, ms=6)
a.annotate(
    r"pilot inlet, $M_{\rm lip}=4.13$, $\mathrm{CR_i}=1.25$",
    (M2, 1.25),
    xytext=(-12, 30),
    textcoords="offset points",
    color=NAVY,
    arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.6),
    ha="center",
    fontsize=8.5,
)
a.set(
    xlabel="Mach number at the cowl plane",
    ylabel=r"internal contraction ratio $\mathrm{CR_i}$",
    xlim=(1, 8),
    ylim=(1, 6),
)
a.legend(loc="upper right")
save(f, "kantrowitz")


# shock polars regular reflection
def polar(M, p0=1, t0=0):
    b = np.linspace(np.arcsin(1 / M), np.pi / 2, 1500)
    p = 1 + 2 * g / (g + 1) * ((M * np.sin(b)) ** 2 - 1)
    t = th(b, M)
    t[0] = 0
    t[-1] = 0
    return np.r_[t0 + t / d, (t0 - t / d)[::-1]], np.r_[p, p[::-1]] * p0


f, ax = plt.subplots(1, 2, figsize=(6.6, 3.1), sharey=True)
from scipy.optimize import brentq

M0 = M3 = sh(M2, 16 * d)[1]


def tmax(M):
    b = np.linspace(np.arcsin(1 / M), np.pi / 2, 8000)
    return th(b, M).max() / d


det = brentq(lambda t: tmax(sh(M0, t * d)[1]) - t, 5, tmax(M0) - 1)


def vn(t):
    b, Mm, p, _, _ = sh(M0, t * d)
    b = beta(Mm, t * d)
    m = Mm * np.sin(b)
    return p * (1 + 2 * g / (g + 1) * (m * m - 1)) - (1 + 2 * g / (g + 1) * (M0**2 - 1))


N = brentq(vn, 8, det - 0.05)
print("RR/MR at M", M0, "detach", det, "vonNeumann", N)
for a, t in zip(ax, [14.0, 22.5]):
    x, y = polar(M0)
    a.semilogy(x, y, color=GREY, label="incident polar")
    b, Mm, p, _, _ = sh(M0, t * d)
    x, y = polar(Mm, p, t)
    a.semilogy(x, y, color=RED, label="reflected polar")
    a.plot(t, p, "o", color=NAVY, ms=4)
    a.axvline(0, color="k", lw=0.6)
    a.set(
        xlabel=r"flow deflection $\theta$ (degrees)",
        title=rf"$\theta_w={t:g}^\circ$: " + ("regular reflection" if t < N else "Mach reflection"),
        xlim=(-36, 62),
        ylim=(0.55, 22),
    )
ax[0].set_ylabel(r"$p/p_1$")
ax[1].legend(loc="lower right", fontsize=7.8)
save(f, "polars")
# RR/MR domain
Ms = np.linspace(2.0, 7, 40)
D = []
NN = []
for M in Ms:
    M0 = M
    dd = brentq(lambda t: tmax(sh(M, t * d)[1]) - t, 3, tmax(M) - 0.6)
    D.append(dd)
    try:
        NN.append(brentq(vn, 4, dd - 0.02))
    except Exception:
        NN.append(np.nan)
f, a = plt.subplots(figsize=(5.6, 3.0))
D = np.array(D)
NN = np.array(NN)
a.fill_between(Ms, NN, D, color="#e6dcef", lw=0)
a.plot(Ms, D, color=RED, label="detachment criterion")
a.plot(Ms, NN, color=NAVY, label="von Neumann criterion")
a.text(5.0, 24.3, "dual-solution domain", color=PURP, fontsize=9, ha="center")
a.text(5.3, 17, "regular reflection only", ha="center")
a.text(3.6, 32, "Mach reflection only", ha="center")
a.plot(M3, 16, "o", color=TEAL)
a.annotate(
    "pilot isolator, first reflection",
    (M3, 16),
    xytext=(8, -22),
    textcoords="offset points",
    color=TEAL,
    fontsize=8.5,
)
a.set(
    xlabel=r"Mach number upstream of the incident shock",
    ylabel=r"shock deflection $\theta_w$ (deg)",
    xlim=(2, 7),
    ylim=(8, 36),
)
a.legend(loc="lower right")
save(f, "rrmr")
# thermally perfect normal shock (harmonic oscillator N2/O2)
R = 287.05


def h(T):
    e = 0
    for x, mw, tv in [(0.767, 28.013, 3393.0), (0.233, 31.999, 2273.0)]:
        Rs = 8314.46 / mw
        e += x * Rs * (3.5 * T + tv / (np.expm1(tv / T)))
    return e


def cp(T):
    return h(T + 0.5) - h(T - 0.5)


Rm = 0.767 * 8314.46 / 28.013 + 0.233 * 8314.46 / 31.999


def ns(M, T1):
    gm = cp(T1) / (cp(T1) - Rm)
    u1 = M * np.sqrt(gm * Rm * T1)

    def F(e):  # e=rho1/rho2
        pr = 1 + u1 * u1 / (Rm * T1) * (1 - e)
        T2 = pr * e * T1
        return h(T2) - h(T1) - 0.5 * u1 * u1 * (1 - e * e)

    e = brentq(F, 0.03, 0.9 if M > 1.3 else 0.999)
    pr = 1 + u1 * u1 / (Rm * T1) * (1 - e)
    return pr * e * T1, 1 / e, pr


T1 = 226.5
Ms = np.linspace(1.5, 10, 80)
A = np.array([ns(M, T1) for M in Ms])
cT = (1 + 0.4 / 2.4 * 2 * 1.4 / 1.4 * 0) * 0
rc = 2.4 * Ms**2 / (0.4 * Ms**2 + 2)
pc = 1 + 2.8 / 2.4 * (Ms**2 - 1)
Tc = T1 * pc / rc
f, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
a = ax[0]
a.plot(Ms, Tc, color=NAVY, label=r"$\gamma=1.4$")
a.plot(Ms, A[:, 0], color=RED, label=r"thermally perfect, $c_p(T)$")
a.axhline(800, color=GREY, lw=0.7, ls=":")
a.axhline(2500, color=GREY, lw=0.7, ls=":")
a.text(9.9, 840, "vibration excited", fontsize=8, ha="right")
a.text(1.6, 2560, r"O$_2$ dissociation onset (1\,atm)", fontsize=8)
a.set(xlabel="normal-shock Mach number", ylabel="post-shock temperature (K)", ylim=(0, 5000))
a.legend(loc="upper left")
ax[1].plot(Ms, rc, color=NAVY)
ax[1].plot(Ms, A[:, 1], color=RED)
ax[1].set(xlabel="normal-shock Mach number", ylabel=r"density ratio $\rho_2/\rho_1$")
f.tight_layout()
save(f, "tpg")
for M in (2, 3, 4, 5, 6, 8, 10):
    q = ns(M, T1)
    print(
        M,
        "T2 cpg %.0f tpg %.0f  rho cpg %.3f tpg %.3f"
        % (
            T1 * (1 + 2.8 / 2.4 * (M * M - 1)) / (2.4 * M * M / (0.4 * M * M + 2)),
            q[0],
            2.4 * M * M / (0.4 * M * M + 2),
            q[1],
        ),
    )
# stagnation T for flight M
for M in (5, 6, 7, 8, 10):
    gm = cp(T1) / (cp(T1) - Rm)
    u = M * np.sqrt(gm * Rm * T1)
    print("T0", M, brentq(lambda T: h(T) - h(T1) - 0.5 * u * u, 300, 9000), T1 * (1 + 0.2 * M * M))
# inlet performance sweep fixed geometry angles
Ms = np.linspace(4.5, 9, 60)
O = []
for M in Ms:
    b, m, p, r, q = sh(M, 9 * d)
    b_, m2, p2, r2, q2 = sh(m, 7 * d)
    _, m3, p3, r3, q3 = sh(m2, 16 * d)
    P = p * p2 * p3
    O.append([P, P / (r * r2 * r3), q * q2 * q3, m3, P * (1 + 2.8 / 2.4 * (m3**2 - 1))])
O = np.array(O)
f, ax = plt.subplots(1, 3, figsize=(6.8, 2.4))
ax[0].plot(Ms, O[:, 0], color=NAVY, label=r"$p_3/p_\infty$")
ax[0].plot(Ms, O[:, 1] * 10, color=GOLD, ls="--", label=r"$10\,T_3/T_\infty$")
ax[0].legend()
ax[1].plot(Ms, O[:, 2], color=TEAL, label=r"$p_{t3}/p_{t\infty}$")
ax[1].set_ylim(0, 1)
ax[1].legend()
ax[2].plot(Ms, O[:, 3], color=RED, label="$M_3$")
ax[2].set_ylim(0, 4)
ax[2].legend(loc="lower right")
for a in ax:
    a.set_xlabel(r"$M_\infty$")
f.tight_layout()
save(f, "sweep")
# Waltrup-Billig
f, a = plt.subplots(figsize=(5.6, 3.0))
x = np.linspace(1, 4.5, 200)
R_ = 50 * (x - 1) + 170 * (x - 1) ** 2
Mi = 2.0
Ret = 7500
th_ = 0.02
for ex, c, l in [(0.25, NAVY, r"exponent $1/4$"), (0.2, RED, r"exponent $1/5$")]:
    a.plot(x, R_ * np.sqrt(th_) / ((Mi**2 - 1) * Ret**ex), color=c, label=l)
a.axvline(1 + 2.8 / 2.4 * (Mi**2 - 1), color=GREY, ls=":")
a.text(
    1 + 2.8 / 2.4 * (Mi**2 - 1) - 0.04,
    1,
    "normal-shock limit",
    rotation=90,
    ha="right",
    color=GREY,
    fontsize=8.5,
)
a.set(
    xlabel=r"pressure ratio $p_{\rm back}/p_1$", ylabel=r"length $L_{\rm st}/D$", xlim=(1, 4.6), ylim=(0, 13)
)
a.legend()
save(f, "wb")
