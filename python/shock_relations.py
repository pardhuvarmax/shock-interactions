"""Exact oblique-shock relations, the inlet geometry derived from them, and the starting limits (gamma = 1.4)."""

import numpy as np
from scipy.optimize import brentq

g = 1.4
d = np.pi / 180


def th(b, M):
    return np.arctan(2 / np.tan(b) * (M * M * np.sin(b) ** 2 - 1) / (M * M * (g + np.cos(2 * b)) + 2))


def beta(M, t):
    bs = np.linspace(np.arcsin(1 / M) + 1e-9, np.pi / 2, 20000)
    i = np.argmax(th(bs, M))
    if th(bs[i], M) < t:
        return np.nan
    return brentq(lambda b: th(b, M) - t, bs[0], bs[i])


def sh(M, t):
    b = beta(M, t)
    m = M * np.sin(b)
    p = 1 + 2 * g / (g + 1) * (m * m - 1)
    r = (g + 1) * m * m / ((g - 1) * m * m + 2)
    m2 = np.sqrt((1 + (g - 1) / 2 * m * m) / (g * m * m - (g - 1) / 2))
    M2 = m2 / np.sin(b - t)
    pt = r ** (g / (g - 1)) * ((g + 1) / (2 * g * m * m - (g - 1))) ** (1 / (g - 1))
    return b, M2, p, r, pt


def geom(M=6, t1=9 * d, t2=16 * d, CR=1.25):
    b1, M1, *_ = sh(M, t1)
    b2, M2, *_ = sh(M1, t2 - t1)
    B = b2 + t1
    # lip on both shocks: xl*tan(b1)=x1*tan t1+D*tanB ; opening: D*(tanB-tan t2)=CR
    D = CR / (np.tan(B) - np.tan(t2))
    x1 = D * (np.tan(B) - np.tan(b1)) / (np.tan(b1) - np.tan(t1))
    xl = x1 + D
    yl = xl * np.tan(b1)
    xs = xl + (CR - 1) / np.tan(t2)
    return x1, xl, yl, xs, M2


def kant(M):  # limiting contraction A_in/A_throat for self-start
    r = (g + 1) * M * M / ((g - 1) * M * M + 2)
    return M * 0 + 1 / (
        np.sqrt((g - 1) / (g + 1) + 2 / ((g + 1) * M * M))
        * (2 * g / (g + 1) - (g - 1) / ((g + 1) * M * M)) ** (1 / (g - 1))
    )


def isen(M):
    return 1 / M * ((2 + (g - 1) * M * M) / (g + 1)) ** ((g + 1) / 2 / (g - 1))


if __name__ == "__main__":
    x = geom()
    print(["%.5f" % q for q in x], "Kantrowitz", kant(x[4]), "isen", isen(x[4]))
