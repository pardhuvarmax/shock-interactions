"""Inviscid two-ramp inlet at Mach 6: fields, wall pressure, integral quantities."""

from style import *
from fields import load, summary
from shock_relations import *

g = 1.4
# inlet
b1, M1, p1, r1, q1 = sh(6, 9 * np.pi / 180)
b2, M2, p2, r2, q2 = sh(M1, 7 * np.pi / 180)
b3, M3, p3, r3, q3 = sh(M2, 16 * np.pi / 180)
x1, xl, yl, xs, _ = geom()
x, y, w = load("inlet_wenoz")
f, ax = plt.subplots(3, 1, figsize=(6.8, 5.3), gridspec_kw=dict(height_ratios=[1, 1, 1.15]))
P = g * w[..., 3]
xc = 0.25 * (x[1:, 1:] + x[1:, :-1] + x[:-1, 1:] + x[:-1, :-1])
yc = 0.25 * (y[1:, 1:] + y[1:, :-1] + y[:-1, 1:] + y[:-1, :-1])
M = np.hypot(w[..., 1], w[..., 2]) / np.sqrt(g * w[..., 3] / w[..., 0])
for a, Z, lb, cm, kw in (
    (ax[0], P, r"$p/p_\infty$", "turbo", dict(norm=matplotlib.colors.LogNorm(1, 40))),
    (ax[1], M, "Mach number", "viridis", dict(vmin=1.5, vmax=6)),
):
    m = a.pcolormesh(x, y, Z, cmap=cm, rasterized=True, **kw)
    a.set_aspect("equal")
    a.grid(False)
    a.set_xlim(-0.5, x.max())
    a.set_ylim(0, 5.5)
    cb = f.colorbar(m, ax=a, pad=0.015, shrink=0.95, aspect=12)
    cb.set_label(lb)
    a.set_ylabel("$y/H$")
    if lb[1] == "p":
        cb.set_ticks([1, 3, 10, 30])
        cb.set_ticklabels(["1", "3", "10", "30"])
    X = x[0]
    Y = y[0]
    a.fill_between(X, 0, Y, color="k", lw=0)
    a.plot([xl, x.max()], [yl, yl], "k", lw=1.6)
a = ax[2]
for fn, c, l, n in (("inlet_muscl", NAVY, "-", "MUSCL"), ("inlet_wenoz", RED, "--", "WENO5-Z")):
    x, y, w = load(fn)
    X = 0.5 * (x[0, 1:] + x[0, :-1])
    pw = g * w[0, :, 3]
    jc = 48
    pc = g * w[jc - 1, :, 3]
    a.plot(X, pw, l, color=c, lw=1.2, label=n + ", lower wall")
    k = X > xl
    a.plot(X[k], pc[k], l, color=c, lw=0.9, alpha=0.55, label=n + ", cowl")
    s = lambda lo, hi: (pw[(X > lo) & (X < hi)].mean())
    print(fn, "ramp1 %.4f (%.4f) ramp2 %.4f (%.4f)" % (s(4, 7.5), p1, s(11, 14), p1 * p2))
    ro, u, v, p = [w[..., q] for q in range(4)]
    MM = np.hypot(u, v) / np.sqrt(g * p / ro)
    pt = p * g * (1 + 0.2 * MM**2) ** 3.5
    dy = np.diff(y, axis=0)[:, :-1]
    for sx in (16, 20, 25):
        i = np.argmin(abs(X - sx))
        mm = (ro * u * dy)[:jc, i]
        print(
            "  x",
            sx,
            "recovery %.4f capture %.4f meanM %.3f meanp %.2f"
            % (
                (mm * pt[:jc, i]).sum() / mm.sum() / (6.0 / 6.0 * (1 + 0.2 * 36) ** 3.5),
                mm.sum() / (6 * yl),
                (mm * MM[:jc, i]).sum() / mm.sum(),
                (g * p[:jc, i] * dy[:jc, i]).sum() / dy[:jc, i].sum(),
            ),
        )
    q = np.argmax(np.diff(pw)[X[:-1] > 16.5])
    print(
        "  first reflection x",
        X[X > 16.5][q],
        "cowl refl",
        X[X > 19][np.argmax(np.diff(pc)[X[:-1] > 19])],
        "second",
        X[X > 21][np.argmax(np.diff(pw)[X[:-1] > 21])],
        "pmax",
        pw.max(),
    )
for v, z, t in ((p1, (0, x1), "theory"), (p1 * p2, (x1, xs), None)):
    a.plot(z, [v, v], color=GOLD, lw=3, alpha=0.6, label=t, zorder=0)
a.set(xlabel="$x/H$", ylabel=r"$p_w/p_\infty$", xlim=(-0.5, x.max()))
a.legend(ncol=2, fontsize=7.8, loc="upper left")
f.tight_layout()
save(f, "inlet", dpi=260)
