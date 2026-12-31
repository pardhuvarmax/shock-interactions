"""Shock on a laminar boundary layer: field, skin friction, separation length against grid and cost."""

from style import *
from fields import load, summary
from fields import cf, bubble

TAG = {1: "muscl", 3: "wenoz", 4: "teno"}
g = 1.4
# SBLI
f, ax = plt.subplots(2, 1, figsize=(6.6, 4.3), gridspec_kw=dict(height_ratios=[1, 1]))
x, y, w = load("sbli_teno_200_t20")
a = ax[0]
m = a.pcolormesh(x, y, g * w[..., 3], cmap="turbo", rasterized=True, vmin=0.98, vmax=1.45)
a.set(ylim=(0, 0.36), ylabel="$y$", xlim=(-0.1, 1.8))
a.grid(False)
cb = f.colorbar(m, ax=a, pad=0.015)
cb.set_label(r"$p/p_\infty$")
xx = 0.5 * (x[0, 1:] + x[0, :-1])
yy = 0.5 * (y[1:, 0] + y[:-1, 0])
a.contour(xx, yy, w[..., 1], [0], colors="w", linewidths=1)
a = ax[1]
for fn, c, l, n in (
    ("sbli_muscl_100_t35_s0", NAVY, ":", "MUSCL, 100"),
    ("sbli_muscl_200_t20", NAVY, "-", "MUSCL, 200"),
    ("sbli_teno_100_t35_s0", RED, ":", "TENO5, 100"),
    ("sbli_teno_200_t20", RED, "-", "TENO5, 200"),
):
    X, cc, pp = cf(fn)
    a.plot(X, 1e3 * cc, l, color=c, lw=1.2, label=n)
a.plot(
    X[X > 0.08],
    1e3 * 0.664 / np.sqrt(X[X > 0.08] * 296000),
    color=GOLD,
    lw=3,
    alpha=0.5,
    zorder=0,
    label="Blasius",
)
a.axhline(0, color="k", lw=0.6)
a.set(
    xlim=(-0.1, 1.8), ylim=(-1.1, 3.6), xlabel="$x$ (plate length to impingement = 1)", ylabel=r"$10^3\,C_f$"
)
a.legend(ncol=2, fontsize=7.8)
f.tight_layout()
save(f, "sbli", dpi=260)
L = {}
PROPOSAL = {
    1: (100, 140, 200),
    3: (100, 140),
    4: (100, 140, 200),
}  # grids shown in the figures of the proposal
for R in (1, 3, 4):
    for n in PROPOSAL[R]:
        k = f"sbli_{TAG[R]}_100_t35_s0" if n == 100 and R != 3 else f"sbli_{TAG[R]}_{n}_t20"
        s, r = bubble(k)
        X, c, p = cf(k)
        L[(R, n)] = r[-1] - s[0]
        print(
            R,
            n,
            "sep %.4f reatt %.4f L %.4f" % (s[0], r[-1], r[-1] - s[0]),
            len(s),
            "cfmin %.3e" % c[(X > 0.6) & (X < 1.4)].min(),
        )
# iterations for 20 time units; the continued runs cover 11 of them (t = 9 to 20), as in the proposal
its = {
    (1, 100): summary("sbli_muscl_100_t35")["it"],
    (4, 100): summary("sbli_teno_100_t35")["it"],
    (3, 100): summary("sbli_wenoz_100_t15")["it"] * 20 / 15,
}
for R, n in L:
    if n > 100:
        its[R, n] = summary(f"sbli_{TAG[R]}_{n}_t20")["it"] * 20 / 11
TH = {1: 6.66, 2: 4.37, 3: 3.47, 4: 3.39}
f, ax = plt.subplots(1, 2, figsize=(6.7, 2.8), sharey=True)
for R in (1, 3, 4):
    ns = sorted(n for r, n in L if r == R)
    c, l, nm = SC[R]
    C = [its[(R, n)] * 3 * n * (n * 0.6) / TH[R] / 1e6 for n in ns]
    ax[0].plot([100 / n for n in ns], [L[(R, n)] for n in ns], "o" + l, color=c, label=nm, ms=4)
    ax[1].semilogx(C, [L[(R, n)] for n in ns], "o" + l, color=c, ms=4)
    print(nm, [(n, "%.0fs" % q, "%.4f" % L[(R, n)]) for n, q in zip(ns, C)])
ax[0].set(xlabel=r"relative cell size $100/N_x$", ylabel=r"separation length $L_{\rm sep}$", xlim=(0, 1.05))
ax[1].set(xlabel="cost (core-seconds)")
ax[0].legend()
f.tight_layout()
save(f, "sblicost")
