"""Size Distribution totals and running sums count each bin once, in full.

Before: the total volume used the trapezoid rule (edge bins at half weight)
while the cumulative number and surface curves used backward steps (first
bin at zero weight). One filled bin at r = 10, 20, 30 Å of [10, 20, 30]
reported volume 0.005 / 0.010 / 0.005 and sphere surface 0 / 0.0015 / 0.0010.
"""
from __future__ import annotations

import numpy as np
import pytest

from pyirena.core.form_factors import bin_widths
from pyirena.core.sizes import bin_integrals, number_distribution, surface_distribution

R = np.array([10.0, 20.0, 30.0])


@pytest.mark.parametrize("k", [0, 1, 2])
def test_one_filled_bin_counts_in_full_wherever_it_is(k):
    x = np.zeros(3)
    x[k] = 0.01                                  # solver's per-bin volume fraction
    density = x / bin_widths(R)
    assert bin_integrals(density, R).sum() == pytest.approx(0.01)
    _, cumul_s, specific = surface_distribution(density, R)
    assert specific == pytest.approx(0.01 * 3.0 / R[k])
    assert cumul_s[-1] == pytest.approx(specific)
    _, cumul_n = number_distribution(density, R)
    V = 4 / 3 * np.pi * R[k] ** 3 * 1e-24
    assert cumul_n[-1] == pytest.approx(0.01 / V)


def test_empty_bins_add_nothing():
    density = np.array([0.0, 1e-3, 0.0])
    assert np.diff(np.cumsum(bin_integrals(density, R)))[1] == 0.0


def test_fit_volume_fraction_equals_sum_of_solver_bins():
    from pyirena.core.form_factors import build_g_matrix
    from pyirena.core.sizes import SizesDistribution

    q = np.geomspace(0.005, 0.3, 120)
    rg = np.geomspace(10, 300, 40)
    f = np.exp(-np.log(rg / 60) ** 2 / (2 * 0.3 ** 2))
    I = build_g_matrix(q, rg, "sphere", 1.0) @ (0.01 * f / f.sum())
    s = SizesDistribution()
    s.method, s.r_min, s.r_max, s.n_bins, s.contrast = "maxent", 10, 300, 40, 1.0
    res = s.fit(q, I, 0.02 * I)
    x_raw = res["distribution"] * bin_widths(res["r_grid"])
    assert res["volume_fraction"] == pytest.approx(x_raw.sum(), rel=1e-12)
    assert s.calculate_volume_fraction() == pytest.approx(x_raw.sum(), rel=1e-12)
