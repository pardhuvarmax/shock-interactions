"""Checks of the exact relations, the stored data and the solver. Run: python3 -m pytest -q tests"""

import lzma
import os
import re
import subprocess
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "python"), os.path.join(ROOT, "scripts")]
import shock_relations as sr
from fields import bubble, cf, load, summary
from run_cases import read_cases

DEG = np.pi / 180
SOLVER = ROOT + "/bin/hoss"
needs_solver = pytest.mark.skipif(not os.path.exists(SOLVER), reason="solver not built; run make")


def vortex_error(tag, n):
    return float(re.search(r"L1=(\S+)", open(f"{ROOT}/data/logs/vortex_{tag}_{n}.txt").read())[1])


def test_oblique_shock_textbook_value():
    b, m2, p, *_ = sr.sh(3.0, 10 * DEG)  # NACA 1135: 27.38 degrees, 2.505, 2.054
    assert (b / DEG, m2, p) == pytest.approx((27.38, 2.505, 2.054), abs=5e-3)


def test_inlet_geometry_puts_both_shocks_on_the_lip():
    x1, xl, yl, xs, m2 = sr.geom()
    b1, m1, *_ = sr.sh(6, 9 * DEG)
    b2, *_ = sr.sh(m1, 7 * DEG)
    assert xl * np.tan(b1) == pytest.approx(yl)
    assert x1 * np.tan(9 * DEG) + (xl - x1) * np.tan(b2 + 9 * DEG) == pytest.approx(yl)
    assert (x1, xl, yl, m2) == pytest.approx((8.369, 14.437, 4.315, 4.13), abs=5e-3)
    assert 1.25 < sr.kant(m2) == pytest.approx(1.50, abs=0.01)  # self-starting


def test_every_run_has_a_log_and_a_field():
    for name, (group, args, start) in read_cases().items():
        assert os.path.exists(f"{ROOT}/data/logs/{name}.txt"), name
        if group != "vortex":
            assert os.path.exists(f"{ROOT}/data/fields/{name}.bin.xz"), name
        assert start is None or start in read_cases()


def test_vortex_orders():
    order = lambda tag: np.log2(vortex_error(tag, 80) / vortex_error(tag, 160))
    assert 1.8 < order("wenoz") < 2.2  # one flux per face: second order
    assert order("teno_corr") > 4.8  # transverse correction restores the design order
    assert order("wenoz_corr") < 2.5 and order("wenoz_corr_eps") > 4.5  # and WENO-Z needs a scaled constant


def test_inlet_ramp_pressures_and_capture():
    b1, m1, p1, *_ = sr.sh(6, 9 * DEG)
    p2 = sr.sh(m1, 7 * DEG)[2]
    yl = sr.geom()[2]
    for name in ("inlet_muscl", "inlet_wenoz"):
        x, y, w = load(name)
        X = 0.5 * (x[0, 1:] + x[0, :-1])
        p = 1.4 * w[0, :, 3]
        assert p[(X > 4) & (X < 7.5)].mean() == pytest.approx(p1, rel=0.0025)
        assert p[(X > 11) & (X < 14)].mean() == pytest.approx(p1 * p2, rel=0.0025)
        i = np.argmin(abs(X - 25))
        flux = (w[:48, i, 0] * w[:48, i, 1] * np.diff(y[:49, i])).sum()
        assert flux / (6 * yl) == pytest.approx(0.995, abs=0.002)


def test_separation_lengths():
    for name, length in (
        ("sbli_muscl_200_t20", 0.464),
        ("sbli_teno_200_t20", 0.474),
        ("sbli_wenoz_140_t20", 0.458),
    ):
        s, r = bubble(name)
        assert r[-1] - s[0] == pytest.approx(length, abs=6e-4)


def test_schemes_agree_on_the_finest_grids():
    length = [
        r[-1] - s[0]
        for s, r in map(bubble, ("sbli_muscl_400_t20", "sbli_wenoz_280_t20", "sbli_teno_280_t20"))
    ]
    assert max(length) - min(length) < 5e-4


def test_undisturbed_cylinder_matches_published_stagnation_values():
    for s in ("muscl", "wenoz", "teno"):
        b = np.load(f"{ROOT}/data/wall/cyl_free_{s}_60.npz")
        k, c = b["t"] > 5, abs(b["theta"]) < 4
        assert b["p"][k][:, c].mean() / 8.03**2 == pytest.approx(0.9209, rel=0.003)
        assert b["q"][k][:, c].mean() / 8.03**3 == pytest.approx(0.003655, rel=0.025)


def test_type_iv_jet_strikes_where_it_was_measured():
    for s in ("muscl", "wenoz", "teno"):
        b = np.load(f"{ROOT}/data/wall/cyl_{s}_200.npz")
        p = b["p"][b["t"] >= 4].mean(0)
        assert b["theta"][p.argmax()] == pytest.approx(-19.1, abs=2)


def test_skin_friction_ahead_of_the_shock_follows_blasius():
    x, c, _ = cf("sbli_teno_200_t20")
    k = (x > 0.3) & (x < 0.5)
    assert np.abs(c[k] / (0.664 / np.sqrt(x[k] * 296000)) - 1).max() < 0.06


@needs_solver
def test_solver_reproduces_a_stored_field(tmp_path):
    subprocess.run(
        [SOLVER, "case=dmr", "rec=1", "n=60", "hyb=1", f"out={tmp_path}/a"], check=True, capture_output=True
    )
    new = np.frombuffer(open(tmp_path / "a.bin", "rb").read(), "f8", offset=8)
    old = np.frombuffer(lzma.open(f"{ROOT}/data/fields/dmr_muscl_60.bin.xz").read(), "f8", offset=8)
    assert (
        np.abs(new - old).max() < 1e-7
    )  # rounding may differ between compilers; make check asks for identical bytes


@needs_solver
def test_solver_vortex_error():
    r = subprocess.run(
        [SOLVER, "case=vortex", "rec=4", "fix=1", "n=20"], check=True, capture_output=True, text=True
    )
    assert float(re.search(r"L1=(\S+)", r.stdout)[1]) == pytest.approx(
        vortex_error("teno_corr", 20), rel=1e-5
    )
