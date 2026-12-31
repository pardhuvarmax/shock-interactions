#!/usr/bin/env python3
"""Separation length of the boundary-layer case: extrapolation to zero cell size and error against the limit."""

import os

import numpy as np
from scipy.optimize import brentq

from fields import ROOT, bubble, summary

SPEED = dict(
    muscl=6.66, wenoz=3.47, teno=3.39
)  # million cell-stage updates per core-second, measured on an idle core


def cost(tag, n):
    """core-seconds for 20 time units"""
    if n == 100:
        it = (
            summary(f"sbli_{tag}_100_t35")["it"]
            if tag != "wenoz"
            else summary("sbli_wenoz_100_t15")["it"] * 20 / 15
        )
    else:
        it = summary(f"sbli_{tag}_{n}_t20")["it"]
        if os.path.exists(
            f"{ROOT}/data/logs/sbli_{tag}_{n}_t9.txt"
        ):  # continued run: 11 of the 20 time units
            it *= 20 / 11
    return it * 3 * n * (n * 3 // 5) / SPEED[tag] / 1e6


def length(tag, n):
    name = f"sbli_{tag}_{n}_t20"
    if n == 100 and tag != "wenoz":
        name = f"sbli_{tag}_100_t35_s0"
    if not os.path.exists(f"{ROOT}/data/fields/{name}.bin.xz"):
        return None
    s, r = bubble(name)
    return s[0], r[-1], r[-1] - s[0]


REFERENCES = (0.479, 0.483, 0.488)  # converged length: lower limit, mean, upper limit (see the output)


def limit(n, L):
    """order p and limit L0 from L(h) = L0 + c h^p on three grids (generalised Richardson extrapolation)"""
    h = 1 / np.array(n, float)
    ratio = (L[0] - L[1]) / (L[1] - L[2])
    f = lambda p: (h[0] ** p - h[1] ** p) / (h[1] ** p - h[2] ** p) - ratio
    if f(0.05) * f(12) > 0:
        return np.nan, np.nan
    p = brentq(f, 0.05, 12)
    c = (L[1] - L[2]) / (h[1] ** p - h[2] ** p)
    return p, L[2] - c * h[2] ** p


def all_lengths():
    """{(scheme, cells along the plate): (separation, reattachment, length)} at t = 20"""
    r = {(t, n): length(t, n) for t in ("muscl", "wenoz", "teno") for n in (100, 140, 200, 280, 400)}
    return {k: v for k, v in r.items() if v}


if __name__ == "__main__":
    L = {}
    for (tag, n), q in all_lengths().items():
        L[tag, n] = q[2]
        print(
            f"{tag:6s} {n:4d}  separation {q[0]:.4f}  reattachment {q[1]:.4f}  length {q[2]:.4f}"
            f"  cost {cost(tag, n):6.0f} core-s"
        )
    for tag in ("muscl", "wenoz", "teno"):
        g = [n for t, n in L if t == tag]
        for k in range(len(g) - 2):
            p, l0 = limit(g[k : k + 3], [L[tag, n] for n in g[k : k + 3]])
            print(f"{tag:6s} grids {g[k : k + 3]}: order {p:.2f}, limit {l0:.4f}")
    # error at equal cost: MUSCL interpolated in log(cost) to the cost of the other scheme
    g = [n for t, n in L if t == "muscl"]
    x, y = np.log([cost("muscl", n) for n in g]), [L["muscl", n] for n in g]
    print("cost of MUSCL (core-s):", *[f"{n}: {np.exp(q):.0f}" for n, q in zip(g, x)])
    for tag in ("teno", "wenoz"):
        for n in (n for t, n in L if t == tag):
            c = np.log(cost(tag, n))
            if c <= x[-1]:
                m = np.interp(c, x, y)
                r = [(ref - m) / (ref - L[tag, n]) for ref in REFERENCES]
                print(
                    f"MUSCL error / {tag} error at {np.exp(c):5.0f} core-s ({tag} {n}):",
                    *[f"{ref}: {q:.2f} " for ref, q in zip(REFERENCES, r)],
                )
    print("change of the length after t = 20, on 200 x 120 cells:")
    for tag in ("muscl", "teno"):
        t = [L[tag, 200]]
        for name in (f"sbli_{tag}_200_t35_s0", f"sbli_{tag}_200_t35_s1", f"sbli_{tag}_200_t35"):
            a, b = bubble(name)
            t.append(b[-1] - a[0])
        print(f"{tag:6s}", *[f"t={k}: {q:.4f}" for k, q in zip((20, 25, 30, 35), t)])
