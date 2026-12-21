import numpy as np
import pytest
from sonia_curve import (
    g_eval, g_integral, build_curve, inst_forward, zero_rate,
    Deposit, OIS, calibrate, repricing_errors, calibrate_iterated
)

DEPOSITS = [
    (1/365, 0.0400), (7/365, 0.0400), (31/365, 0.0403),
    (91/365, 0.0410), (182/365, 0.0420), (1.0, 0.0435),
]
OIS_QUOTES = [
    (2, 0.0455), (3, 0.0468), (4, 0.0478), (5, 0.0485), (6, 0.0490),
    (7, 0.0494), (8, 0.0497), (9, 0.0499), (10, 0.0500),
    (15, 0.0503), (20, 0.0502), (30, 0.0495),
]

@pytest.fixture(scope="module")
def instruments():
    return [Deposit(T, r) for T, r in DEPOSITS] + [OIS(T, r) for T, r in OIS_QUOTES]


@pytest.fixture(scope="module")
def curve():
    """Calibrate once; every test in this file gets the same result."""
    instruments = [Deposit(T, r) for T, r in DEPOSITS] + [OIS(T, r) for T, r in OIS_QUOTES]
    nodes = calibrate(instruments)
    mats, f_d, f_nodes = build_curve([m for m, _ in nodes], [r for _, r in nodes])
    return nodes, mats, f_d, f_nodes


def test_g_integral_vanishes_over_full_interval():
    rng = np.random.default_rng(0)
    for _ in range(2000):
        g0, g1 = rng.uniform(-1, 1, 2)
        assert abs(g_integral(1.0, g0, g1)) < 1e-12, f"g0={g0!r}, g1={g1!r}"


def test_g_integral_matches_quadrature():
    rng = np.random.default_rng(1)
    for _ in range(300):
        g0, g1 = rng.uniform(-1, 1, 2)
        x = rng.uniform(0, 1)
        us = np.linspace(0, x, 20001)
        num = np.trapezoid([g_eval(u, g0, g1) for u in us], us)
        assert abs(g_integral(x, g0, g1) - num) < 1e-8

def test_extrapolation_is_continuous(curve):
    nodes, mats, f_d, f_nodes = curve
    T = mats[-1]
    assert abs(inst_forward(T + 1e-9, mats, f_d, f_nodes) - f_nodes[-1]) < 1e-12
    assert abs(inst_forward(T - 1e-9, mats, f_d, f_nodes) - f_nodes[-1]) < 1e-9
    assert abs(zero_rate(T + 1e-9, mats, f_d, f_nodes)
               - zero_rate(T - 1e-9, mats, f_d, f_nodes)) < 1e-12


def test_extrapolated_forward_is_flat(curve):
    nodes, mats, f_d, f_nodes = curve
    for t in [31.0, 35.0, 40.0, 100.0]:
        assert inst_forward(t, mats, f_d, f_nodes) == f_nodes[-1]


def test_zero_rate_tends_to_terminal_forward(curve):
    nodes, mats, f_d, f_nodes = curve
    """As T grows the flat tail dominates, so r(T) -> f_nodes[-1]."""
    assert abs(zero_rate(5000.0, mats, f_d, f_nodes) - f_nodes[-1]) < 1e-3


def test_extrapolated_zero_rate_matches_quadrature(curve):
    nodes, mats, f_d, f_nodes = curve
    """The two functions must still describe the same curve past 30y."""
    for T in [32.0, 39.5, 45.0]:
        seg = np.linspace(0, T, 200001)
        num = np.trapezoid([inst_forward(t, mats, f_d, f_nodes) for t in seg], seg) / T
        assert abs(zero_rate(T, mats, f_d, f_nodes) - num) < 1e-9


def test_discount_factors_still_decrease(curve):
    nodes, mats, f_d, f_nodes = curve
    DF = lambda t: np.exp(-zero_rate(t, mats, f_d, f_nodes) * t)
    ts = [1.0, 10.0, 25.0, 30.0, 35.0, 39.5]
    dfs = [DF(t) for t in ts]
    assert all(a > b for a, b in zip(dfs, dfs[1:]))
    
def test_pillar_recovery_is_exact(curve):
    nodes, mats, f_d, f_nodes = curve
    for T, r in nodes:
        err = abs(zero_rate(T, mats, f_d, f_nodes) - r)
        assert err <= 2 * np.spacing(r), f"T={T}: err={err:.3e}, ulp={np.spacing(r):.3e}"


def test_zero_rate_matches_fine_quadrature(curve):
    nodes, mats, f_d, f_nodes = curve
    for T in [0.25, 1.0, 2.5, 7.3, 15.0, 29.9]:
        seg = np.linspace(0, T, 200001)
        num = np.trapezoid([inst_forward(t, mats, f_d, f_nodes) for t in seg], seg) / T
        assert abs(zero_rate(T, mats, f_d, f_nodes) - num) < 1e-9

def test_iterated_calibration_reprices_every_instrument(instruments):
    errs = repricing_errors(calibrate_iterated(instruments), instruments)
    worst = max(abs(e) for e in errs.values()) * 1e4
    assert worst < 1e-3, f"worst repricing error {worst:.6f} bp"


def test_single_pass_calibration_does_not_reprice(instruments):
    """Documents the defect that calibrate_iterated exists to fix.

    Monotone convex interpolation is non-local, so placing a later node
    reshapes the forwards before it and earlier instruments stop repricing.
    If this ever goes green, the interpolation became local and
    calibrate_iterated is redundant.
    """
    errs = repricing_errors(calibrate(instruments), instruments)
    assert max(abs(e) for e in errs.values()) * 1e4 > 1e-2