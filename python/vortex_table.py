#!/usr/bin/env python3
"""Isentropic vortex: L1 density error and observed order from data/logs."""

import re

import numpy as np

from fields import ROOT

N = (20, 40, 80, 160)
for tag, label in (
    ("muscl", "MUSCL"),
    ("wenojs", "WENO5-JS"),
    ("wenoz", "WENO5-Z"),
    ("teno", "TENO5"),
    ("wenoz_corr", "WENO5-Z, corrected"),
    ("wenoz_corr_eps", "WENO5-Z, corrected, eps = h^4"),
    ("teno_corr", "TENO5, corrected"),
):
    e = [float(re.search(r"L1=(\S+)", open(f"{ROOT}/data/logs/vortex_{tag}_{n}.txt").read())[1]) for n in N]
    p = np.log2(np.array(e[:-1]) / e[1:])
    print(f"{label:30s}", " ".join(f"{x:.2e}" for x in e), " order", " ".join(f"{x:.2f}" for x in p))
