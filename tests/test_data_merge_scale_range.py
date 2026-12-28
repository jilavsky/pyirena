"""Data Merge: the scale is not confined to 0.001–1000.

A second dataset on an arbitrary scale (detector counts against absolute
intensity) can need a factor far outside that window. The old fixed bounds
clipped the scale to 0.001 or 1000 and reported success, leaving a step of
decades at the junction.
"""

import numpy as np
import pytest

from pyirena.core.data_merge import DataMerge, MergeConfig, _params_on_bounds


def _curve(q):
    return 1e-3 * q ** -3 + 0.5 * np.exp(-(q - 0.3) ** 2 / 2e-4) + 0.02


@pytest.fixture
def pair():
    q1 = np.geomspace(1e-3, 0.4, 300)
    q2 = np.linspace(0.15, 3, 400)
    return q1, _curve(q1), q2, _curve(q2)


def _merge_ds2(pair, true_scale, fit_background):
    q1, I1, q2, I2 = pair
    I2raw = I2 / true_scale
    cfg = MergeConfig(q_overlap_min=0.2, q_overlap_max=0.38,
                      fit_background=fit_background)
    return DataMerge().optimize(q1, I1, 0.02 * I1, q2, I2raw, 0.02 * I2raw, cfg)


@pytest.mark.parametrize("true_scale", [1e-6, 1e-5, 1.0, 37.0, 1e5, 1e6])
def test_scale_of_dataset_2_recovered(pair, true_scale):
    r = _merge_ds2(pair, true_scale, fit_background=False)
    assert r.success
    assert r.scale == pytest.approx(true_scale, rel=0.01)


@pytest.mark.parametrize("true_scale", [1e-6, 37.0, 1e6])
def test_scale_with_background_is_scale_invariant(pair, true_scale):
    """With a fitted background, any scale gives the answer scale 1 gives."""
    ref = _merge_ds2(pair, 1.0, fit_background=True)
    r = _merge_ds2(pair, true_scale, fit_background=True)
    assert r.success
    assert r.scale / true_scale == pytest.approx(ref.scale, rel=1e-6)
    assert r.background == pytest.approx(ref.background, rel=1e-6)


@pytest.mark.parametrize("true_scale", [1e-6, 1e6])
def test_scale_of_dataset_1_recovered(pair, true_scale):
    q1, I1, q2, I2 = pair
    I1raw = I1 / true_scale
    cfg = MergeConfig(q_overlap_min=0.2, q_overlap_max=0.38,
                      fit_background=False, scale_dataset=1)
    r = DataMerge().optimize(q1, I1raw, 0.02 * I1raw, q2, I2, 0.02 * I2, cfg)
    assert r.success
    assert r.scale == pytest.approx(true_scale, rel=0.01)


def test_solution_on_a_bound_is_reported_as_failure():
    bounds = [(-1.0, 1.0), (1e-3, 1e3), (-0.1, 0.1)]
    assert _params_on_bounds([0.0, 1e3, 0.0], bounds, (True, True, True)) == ["scale"]
    assert _params_on_bounds([1.0, 5.0, 0.0], bounds, (True, True, True)) == ["background"]
    # A fixed parameter sitting on a bound is the user's value, not a failure.
    assert _params_on_bounds([1.0, 5.0, 0.0], bounds, (False, True, True)) == []
    assert _params_on_bounds([0.2, 5.0, 0.01], bounds, (True, True, True)) == []


def test_scale_clipped_at_bound_fails():
    """Anti-correlated overlap: the closed form wants a negative scale."""
    q1 = np.linspace(0.1, 0.5, 200)
    q2 = np.linspace(0.1, 0.5, 200)
    I1 = 1.0 + q1            # rising in the overlap
    I2 = 2.0 - q2            # falling in the overlap
    cfg = MergeConfig(q_overlap_min=0.2, q_overlap_max=0.4, fit_background=True)
    r = DataMerge().optimize(q1, I1, 0.01 * I1, q2, I2, 0.01 * I2, cfg)
    assert not r.success
    assert "scale" in r.message and "search bound" in r.message
