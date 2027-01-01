#!/usr/bin/env python3
"""Type IV shock interference on a cylinder at Mach 8.03: wall pressure and heating against experiment.

p0, q0: stagnation values of the undisturbed cylinder. Reference computation: Xu, Mao and Tang (2005).
Experiment: Wieting (1987), run 21.
"""

import re

from style import *
from fields import ROOT, load

M = 8.03
P0, Q0 = 0.9209 * M**2, 0.003655 * M**3  # in rho a^2, rho a^3
SPEED = dict(muscl=5.5, wenoz=2.9, teno=2.9)  # million cell-stage updates per core-second of this case
NAME = dict(muscl="MUSCL", wenoz="WENO5-Z", teno="TENO5")
COL = dict(muscl=NAVY, wenoz=TEAL, teno=RED)
T0 = 4.0  # start of averaging

# run 21: angle in degrees, q/q0 and p/p0
EXP_Q = np.loadtxt(ROOT + "/data/experiment/wieting_run21_heat_flux.csv", delimiter=",", skiprows=1)
EXP_P = np.loadtxt(ROOT + "/data/experiment/wieting_run21_pressure.csv", delimiter=",", skiprows=1)


def wall(name):
    """angle [n], time [m], p/p0 [m, n], q/q0 [m, n]"""
    b = np.load(f"{ROOT}/data/wall/{name}.npz")
    return b["theta"], b["t"], b["p"] / P0, b["q"] / Q0


def iterations(name):
    s = open(f"{ROOT}/data/logs/{name}.txt").read()
    return [int(re.search(k + r"=(\d+)", s)[1]) for k in ("ni", "nj", "it", "repaired cells")]


def stats(name):
    th, t, p, q = wall(name)
    k = t >= T0
    r = {}
    for key, a in (("p", p[k]), ("q", q[k])):
        m = a.mean(0)
        peak = a.max(1)
        r[key] = dict(
            mean=m.max(), at=th[m.argmax()], inst=peak.mean(), sd=peak.std(), prof=m, lo=a.min(0), hi=a.max(0)
        )
    ang = th[p[k].argmax(1)]
    r["swing"] = ang.std()
    return th, r


if __name__ == "__main__":
    print("undisturbed cylinder: p0/(rho u^2), q0/(rho u^3); reference 0.9209, 0.003655")
    for s in NAME:
        th, t, p, q = wall(f"cyl_free_{s}_60")
        k, c = t > 5, abs(th) < 4
        print(f"  {s:6s} {p[k][:, c].mean() * P0 / M**2:.4f} {q[k][:, c].mean() * Q0 / M**3:.6f}")
    print(
        "type IV: peak of the time-mean profile (angle), mean of the instantaneous peak +- standard deviation"
    )
    print(
        f"  {'experiment':22s} p {EXP_P[:,1].max():5.2f} ({EXP_P[EXP_P[:,1].argmax(),0]:.1f})  q {EXP_Q[:,1].max():5.2f} ({EXP_Q[EXP_Q[:,1].argmax(),0]:.1f})"
    )
    names = [f"cyl_{s}_{n}" for n in (100, 140, 200) for s in NAME] + [
        "cyl_muscl_140_wall1",
        "cyl_muscl_140_wall2",
    ]
    R = {}
    for n in names:
        th, r = stats(n)
        ni, nj, it, rep = iterations(n)
        x, y, _ = load(n)
        h = np.hypot(x[1, ni // 2], y[1, ni // 2]) - 1
        cost = 3 * it * ni * nj / SPEED[n.split("_")[1]] / 1e6
        R[n] = r
        P, Q = r["p"], r["q"]
        print(
            f"  {n:22s} p {P['mean']:5.2f} ({P['at']:.1f}) {P['inst']:5.2f}+-{P['sd']:.2f}  q {Q['mean']:5.2f} ({Q['at']:.1f}) "
            f"{Q['inst']:5.2f}+-{Q['sd']:.2f}  jet swing {r['swing']:.2f} deg  first cell {h:.1e}  cost {cost:.0f} core-s  repaired {rep}"
        )

    # field
    f, ax = plt.subplots(1, 3, figsize=(7.0, 3.3), sharey=True)
    for a, s in zip(ax, NAME):
        x, y, w = load(f"cyl_{s}_200")
        m = np.hypot(w[..., 1], w[..., 2]) / np.sqrt(1.4 * w[..., 3] / w[..., 0])
        c = a.pcolormesh(x, y, m, cmap="turbo", vmin=0, vmax=3, rasterized=True)
        a.add_patch(plt.Circle((0, 0), 1, color="0.75"))
        a.set(aspect="equal", xlim=(-2.1, -0.55), ylim=(-1.15, 0.75), title=NAME[s], xlabel="$x/R$")
        a.grid(False)
    ax[0].set_ylabel("$y/R$")
    f.colorbar(c, ax=ax, shrink=0.8, label="Mach number", extend="max")
    f.savefig(ROOT + "/figures/typeiv.png", dpi=170, bbox_inches="tight")

    # wall distributions on the finest grid
    f, ax = plt.subplots(1, 2, figsize=(6.9, 2.9))
    for s in NAME:
        th, r = stats(f"cyl_{s}_200")
        for a, key in zip(ax, "pq"):
            a.fill_between(th, r[key]["lo"], r[key]["hi"], color=COL[s], alpha=0.12, lw=0)
            a.plot(th, r[key]["prof"], color=COL[s], lw=1.2, label=NAME[s])
    for a, e, l in zip(ax, (EXP_P, EXP_Q), (r"$p/p_0$", r"$q/q_0$")):
        a.plot(e[:, 0], e[:, 1], "o", ms=3.2, mfc="w", color="k", label="experiment")
        a.set(xlim=(-60, 20), xlabel="angle (degrees)", ylabel=l, ylim=(0, None))
    ax[0].legend(loc="upper left")
    f.tight_layout()
    f.savefig(ROOT + "/figures/typeivwall.png", dpi=170, bbox_inches="tight")

    # grid and wall-spacing dependence
    f, ax = plt.subplots(1, 2, figsize=(6.9, 2.8))
    for s in NAME:
        n = np.array((100, 140, 200))
        for a, key in zip(ax, "pq"):
            v = [R[f"cyl_{s}_{k}"][key] for k in n]
            a.errorbar(
                100 / n,
                [q["inst"] for q in v],
                [q["sd"] for q in v],
                fmt="o-",
                ms=4,
                capsize=2,
                color=COL[s],
                label=NAME[s],
            )
    w = ["cyl_muscl_140_wall1", "cyl_muscl_140_wall2"]
    for a, key in zip(ax, "pq"):
        a.plot(
            [100 / 140] * 2,
            [R[k][key]["inst"] for k in w],
            "D",
            ms=4,
            mfc="w",
            color=NAVY,
            label="MUSCL, thinner wall cells",
        )
        a.axhline((EXP_P if key == "p" else EXP_Q)[:, 1].max(), color="k", ls=":", lw=1, label="experiment")
        a.set(xlabel="relative cell size $100/N$", xlim=(0.4, 1.05))
    ax[0].set(ylabel=r"peak $p/p_0$", ylim=(0, 13))
    ax[1].set(ylabel=r"peak $q/q_0$", ylim=(0, 13))
    ax[0].legend(loc="lower left")
    f.tight_layout()
    f.savefig(ROOT + "/figures/typeivgrid.png", dpi=170, bbox_inches="tight")
