"""Double Mach reflection: density figure, error at equal grid and at equal cost."""

from style import *
from fields import load, summary
from scipy.ndimage import map_coordinates

TAG = {1: "muscl", 2: "wenojs", 3: "wenoz", 4: "teno"}


# DMR panels
def dm(f):
    x, y, w = load(f)
    return x, y, w[..., 0]


f, ax = plt.subplots(3, 1, figsize=(6.6, 6.4), sharex=True)
for a, (fn, t) in zip(
    ax, [("dmr_muscl_240", "MUSCL"), ("dmr_wenoz_240", "WENO5-Z"), ("dmr_teno_240", "TENO5")]
):
    x, y, r = dm(fn)
    m = a.pcolormesh(x, y, r, cmap="turbo", vmin=1.4, vmax=21.5, rasterized=True)
    a.set_xlim(1.9, 2.9)
    a.set_ylim(0, 0.52)
    xc = 0.5 * (x[:-1, 1:] + x[:-1, :-1])
    yc = 0.5 * (y[1:, :-1] + y[:-1, :-1])
    a.contour(xc, yc, r, np.linspace(1.6, 21, 28), colors="k", linewidths=0.25)
    a.set_aspect("equal")
    a.grid(False)
    a.set_ylabel("$y$")
    a.text(1.93, 0.45, t, color="k", fontsize=10, bbox=dict(fc="w", ec="none", pad=2.5))
ax[-1].set_xlabel("$x$")
cb = f.colorbar(m, ax=ax, shrink=0.6, pad=0.02)
cb.set_label(r"density $\rho$")
save(f, "dmr", dpi=260)


def fine(f, n=600, xm=3.0):
    x, y, w = load(f)
    nj = w.shape[0]
    s = nj / n
    J, I = np.mgrid[0:n, 0 : int(xm * n)]
    return map_coordinates(w[..., 0], [(J + 0.5) * s - 0.5, (I + 0.5) * s - 0.5], order=1, mode="nearest")


F = {k: fine(k) for k in ("dmr_muscl_240", "dmr_wenoz_240", "dmr_teno_240")}
ref = sum(F.values()) / 3
print("DMR ref spread", {k: "%.4f" % np.abs(v - ref).mean() for k, v in F.items()})
E = {}
for k in (
    "dmr_muscl_60",
    "dmr_wenojs_60",
    "dmr_wenoz_60",
    "dmr_teno_60",
    "dmr_muscl_120",
    "dmr_wenojs_120",
    "dmr_wenoz_120",
    "dmr_teno_120",
    "dmr_muscl_150",
):
    d = np.abs(fine(k) - ref)
    E[k] = d.mean()
    sub = d[:300, 1140:1800].mean()
    print(k, "L1 %.4f  jet region %.4f" % (E[k], sub))
# cost from benchmark throughput (Mcell-stage/s)
TH = {1: 6.66, 2: 4.37, 3: 3.47, 4: 3.39}
f, ax = plt.subplots(1, 2, figsize=(6.7, 2.8))
for R in (1, 2, 3, 4):
    ns = [60, 120] + ([150] if R == 1 else [])
    c, l, nm = SC[R]
    e = [E[f"dmr_{TAG[R]}_{n}"] for n in ns]
    C = [summary(f"dmr_{TAG[R]}_{n}")["it"] * 3 * n * (n * 13 // 4) / TH[R] / 1e6 for n in ns]
    ax[0].loglog(ns, e, "o" + l, color=c, label=nm, ms=4)
    ax[1].loglog(C, e, "o" + l, color=c, ms=4)
    print(nm, [("%.1fs" % a, "%.4f" % b) for a, b in zip(C, e)], "order %.2f" % np.log2(e[0] / e[1]))
ax[0].set(xlabel="cells per unit length", ylabel=r"$L^1$ density error")
ax[1].set(xlabel="cost (core-seconds)")
ax[0].legend()
from matplotlib.ticker import NullFormatter, FixedLocator, FixedFormatter

ax[0].xaxis.set_major_locator(FixedLocator([60, 120, 150]))
ax[0].xaxis.set_major_formatter(FixedFormatter(["60", "120", "150"]))
ax[0].xaxis.set_minor_formatter(NullFormatter())
for a in ax:
    a.yaxis.set_minor_formatter(NullFormatter())
    a.set_yticks([0.1, 0.2, 0.3])
    a.set_yticklabels(["0.1", "0.2", "0.3"])
ax[1].xaxis.set_major_locator(FixedLocator([3, 10, 30]))
ax[1].xaxis.set_major_formatter(FixedFormatter(["3", "10", "30"]))
ax[1].xaxis.set_minor_formatter(NullFormatter())
f.tight_layout()
save(f, "dmrcost")
