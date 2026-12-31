"""Two figures from earlier repositories. usage: prior_work.py path/to/hypersonic-shock-geometry path/to/n-body"""

from style import *
import csv
import sys

if len(sys.argv) != 3:
    sys.exit(__doc__)
R, N = [p + "/" for p in sys.argv[1:]]
f, ax = plt.subplots(1, 2, figsize=(6.8, 2.9))
for d, c, l, n in (
    ("grid_48", TEAL, "-", r"HLLE, $48\times120$"),
    ("long_hlle_va", NAVY, "-", r"HLLE, $96\times240$"),
    ("grid_192", RED, "-", r"HLLE, $192\times480$"),
    ("hc_char_96", GOLD, "--", r"HLLC, $96\times240$"),
):
    a = np.loadtxt(R + f"runs/{d}/residual.log")
    ax[0].semilogy(a[:, 0] / 1e3, a[:, 1], l, color=c, lw=1.1, label=n)
ax[0].set(xlabel=r"iterations ($10^3$)", ylabel="density residual", xlim=(0, 100), ylim=(1e-10, 1e3))
ax[0].legend(fontsize=7.4, loc="lower right", bbox_to_anchor=(1.02, 0.08))
t = np.array([0.5, 2, 10, 20])
w = np.array([21.2, 19.0, 2.2, 1.0])
p = np.array([0.092, 0.091, 0.090, 0.086])
a = ax[1]
a.semilogx(t, w, "o-", color=RED)
a.set(
    xlabel=r"sensor threshold $\epsilon_s$",
    ylabel=r"change in wake density (\%)",
    ylim=(0, 29),
    xlim=(0.4, 26),
)
a.yaxis.label.set_color(RED)
a.set_xticks([0.5, 1, 2, 5, 10, 20])
a.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
a.minorticks_off()
a.axhline(24.4, color=RED, lw=0.7, ls=":")
a.text(0.43, 25, "diffusion everywhere", color=RED, fontsize=7.6)
b = a.twinx()
b.semilogx(t, p, "s--", color=NAVY)
b.axhline(0.133, color=NAVY, lw=0.7, ls=":")
b.text(25, 0.1235, "plain HLLC", color=NAVY, fontsize=7.6, ha="right")
b.set(ylim=(0, 0.17), ylabel=r"shock-position jitter ($h$)")
b.yaxis.label.set_color(NAVY)
b.spines["right"].set_visible(True)
b.grid(False)
b.set_xticks([0.5, 1, 2, 5, 10, 20])
b.set_xticklabels(["0.5", "1", "2", "5", "10", "20"])
b.minorticks_off()
f.tight_layout()
save(f, "prior_shock")
q = [r for r in csv.DictReader(open(N + "output/barneshut.csv"))]
print(q[0].keys())
f, ax = plt.subplots(1, 2, figsize=(6.8, 2.85))
q = [r for r in q if r["n"] == "256000"]
for k, c, m, l in (("0", NAVY, "o-", "monopole"), ("1", RED, "s-", "quadrupole")):
    r = sorted([r for r in q if r["quad"] == k], key=lambda r: float(r["theta"]))
    x = [float(i["t_bh_ms_median"]) for i in r]
    y = [float(i["rms_rel_force_err"]) for i in r]
    ax[0].loglog(x, y, m, color=c, ms=3.5, lw=1.2, label=l)
    for i, a, b in zip(r, x, y):
        if i["theta"] in ("0.2", "0.3", "0.5"):
            ax[0].annotate(
                r"$\theta=" + i["theta"] + "$",
                (a, b),
                xytext=(5, 3) if k == "1" else (5, 2),
                textcoords="offset points",
                fontsize=7,
                color=c,
            )
from matplotlib.ticker import NullFormatter

ax[0].set(xlabel="time per force evaluation (ms)", ylabel="rms relative force error", xlim=(55, 800))
ax[0].set_xticks([60, 100, 200, 400, 800])
ax[0].set_xticklabels(["60", "100", "200", "400", "800"])
ax[0].xaxis.set_minor_formatter(NullFormatter())
ax[0].legend(loc="upper right")


def rd(p):
    r = [x for x in csv.DictReader(open(N + p)) if x["n"] == "16000"]
    return [int(x["threads"]) for x in r], [float(x["gpairs_per_s"]) for x in r]


ax[1].plot([0, 24], [0, 24 * 1.8319], ":", color=GREY, lw=1, label="ideal, performance cores")
ax[1].plot(
    [8, 24],
    [13.8345, 13.8345 + 16 * 0.4584],
    "--",
    color=GOLD,
    lw=1.1,
    label="8 performance + $n$ efficiency",
)
a, b = rd("output/exp/pin_all.csv")
ax[1].plot(a, b, "o-", color=TEAL, ms=3.5, lw=1.2, label="measured")
print(list(zip(a, b)))
ax[1].set(xlabel="threads", ylabel=r"$10^9$ interactions s$^{-1}$", xlim=(0, 25), ylim=(0, 34))
ax[1].set_xticks([0, 4, 8, 16, 24])
ax[1].legend(fontsize=7.6, loc="lower right")
f.tight_layout()
save(f, "prior_cost")
