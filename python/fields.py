"""Read solver output, and the wall quantities of the boundary-layer case."""

import lzma
import os
import re
import numpy as np

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")


def load(name):
    """name of a case, or path of a .bin file -> node coordinates x, y [nj+1, ni+1] and rho, u, v, p [nj, ni, 4]"""
    b = (
        open(name, "rb").read()
        if name.endswith(".bin")
        else lzma.open(f"{ROOT}/data/fields/{name}.bin.xz").read()
    )
    ni, nj = np.frombuffer(b, "i4", 2)
    o = 8
    N = (ni + 1) * (nj + 1)
    x = np.frombuffer(b, "f8", N, o).reshape(nj + 1, ni + 1)
    y = np.frombuffer(b, "f8", N, o + 8 * N).reshape(nj + 1, ni + 1)
    w = np.frombuffer(b, "f8", 4 * ni * nj, o + 16 * N).reshape(nj, ni, 4)
    return x, y, w


def summary(name):
    """last line printed by the solver: iterations and first-order fallbacks"""
    s = open(f"{ROOT}/data/logs/{name}.txt").read()
    return {k: int(re.search(k + r"=(\d+)", s)[1]) for k in ("it", "fallbacks")}


def cf(f):
    """x, skin friction and p/p_inf along the plate"""
    x, y, w = load(f)
    xc = 0.5 * (x[0, 1:] + x[0, :-1])
    yc = 0.5 * (y[0, 0] + y[1, 0])
    u = w[0, :, 1]
    T = 1.4 * w[0, :, 3] / w[0, :, 0]
    S = 110.4 / 293
    mu = T**1.5 * (1 + S) / (T + S)
    return xc, 2 * mu * u / yc * (2 / 296000) / 4, 1.4 * w[0, :, 3]  # tau/(.5 rho u^2)


def bubble(f):
    """positions where the skin friction changes sign: separations, reattachments"""
    xc, c, p = cf(f)
    m = xc > 0.3
    s = np.where((c[:-1] > 0) & (c[1:] <= 0) & m[1:])[0]
    r = np.where((c[:-1] <= 0) & (c[1:] > 0) & m[1:])[0]
    z = lambda i: xc[i] - c[i] * (xc[i + 1] - xc[i]) / (c[i + 1] - c[i])
    return ([z(i) for i in s], [z(i) for i in r])
