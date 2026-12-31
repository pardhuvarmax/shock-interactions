"""Shock on a laminar boundary layer: field, skin friction, separation length against grid and cost."""

from style import *
from fields import load, summary
from fields import cf
from separation_limits import REFERENCES, all_lengths, cost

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
Q = all_lengths()
for (t, n), (s, r, l) in Q.items():
    print(
        f"{t:6s} {n:4d}  separation {s:.4f}  reattachment {r:.4f}  length {l:.4f}  cost {cost(t, n):6.0f} core-s"
    )
f, ax = plt.subplots(1, 2, figsize=(6.7, 2.8), sharey=True)
for R in (1, 3, 4):
    ns = [n for t, n in Q if t == TAG[R]]
    c, l, nm = SC[R]
    y = [Q[TAG[R], n][2] for n in ns]
    ax[0].plot([100 / n for n in ns], y, "o" + l, color=c, label=nm, ms=4)
    ax[1].semilogx([cost(TAG[R], n) for n in ns], y, "o" + l, color=c, ms=4)
for a in ax:
    a.axhspan(REFERENCES[0], REFERENCES[-1], color=GOLD, alpha=0.18, lw=0, zorder=0)
ax[0].text(0.98, 0.4835, "extrapolated", fontsize=7.6, color=GREY, ha="right", va="center")
ax[0].set(xlabel=r"relative cell size $100/N_x$", ylabel=r"separation length $L_{\rm sep}$", xlim=(0, 1.05))
ax[1].set(xlabel="cost (core-seconds)")
ax[0].legend(loc="lower left")
f.tight_layout()
save(f, "sblicost")
