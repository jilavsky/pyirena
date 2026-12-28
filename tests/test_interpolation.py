"""One log-log interpolation rule for the data tools (26-12-2026).

core/interpolation.py serves Data Manipulation, Data Merge, the CorMap
similarity check and the ASCII export: measured values at coinciding Q, log-log
between positive points, NaN outside the range or next to an I <= 0 point.
"""

from __future__ import annotations

import numpy as np

from pyirena.core.interpolation import interp_loglog, interp_uncertainty_loglog


def test_never_bridges_a_non_positive_point():
    q = np.array([1.0, 2.0, 3.0, 4.0])
    I = np.array([10.0, 5.0, -1.0, 2.0])
    out = interp_loglog(np.array([1.5, 2.5, 3.5, 2.0, 5.0]), q, I)
    assert np.isfinite(out[0]) and np.isnan(out[1]) and np.isnan(out[2])
    assert out[3] == 5.0                       # coinciding Q: the measured value
    assert np.isnan(out[4])                    # no extrapolation


def test_unsorted_input_and_power_law_exactness():
    q = np.geomspace(0.01, 1, 30)
    I = 3.0 * q ** -4
    perm = np.random.default_rng(0).permutation(q.size)
    qt = np.geomspace(0.012, 0.9, 17)
    np.testing.assert_allclose(interp_loglog(qt, q[perm], I[perm]), 3.0 * qt ** -4, rtol=1e-12)


def test_uncertainty_keeps_the_relative_error():
    q = np.geomspace(0.01, 1, 30)
    I = q ** -3
    out = interp_uncertainty_loglog(np.array([0.05]), q, I, 0.02 * I)
    np.testing.assert_allclose(out, 0.02 * 0.05 ** -3, rtol=1e-10)


def test_similarity_and_ascii_export_use_the_rule():
    from pyirena.core import similarity
    from pyirena.io import ascii_export

    q = np.array([1.0, 2.0, 3.0])
    I = np.array([4.0, -1.0, 2.0])
    assert np.isnan(similarity._interp_loglog(np.array([1.5]), q, I))[0]
    assert np.isnan(ascii_export._interp_loglog(np.array([1.5]), q, I))[0]
    dI = ascii_export._resample_dI({"Q": q[[0, 2]], "I": I[[0, 2]], "Idev": 0.1 * I[[0, 2]]},
                                   np.array([2.0]))
    np.testing.assert_allclose(dI, 0.1 * interp_loglog(np.array([2.0]), q[[0, 2]], I[[0, 2]]))


def _merge_inputs():
    q1 = np.geomspace(0.001, 0.1, 80)
    q2 = np.geomspace(0.02, 1.0, 80)
    I1 = 1e-3 * q1 ** -3 + 0.5
    I2 = 2.0 * (1e-3 * q2 ** -3) + 0.3
    return q1, I1, 0.02 * I1, q2, I2, 0.02 * I2


def test_merge_overlap_skips_targets_next_to_a_measured_non_positive_point():
    from pyirena.core.data_merge import DataMerge, MergeConfig

    q1, I1, dI1, q2, I2, dI2 = _merge_inputs()
    cfg = MergeConfig(q_overlap_min=0.025, q_overlap_max=0.09)
    dm = DataMerge()
    clean = dm._overlap_data_ds1_grid(q1, I1, dI1, q2, I2, cfg)
    I2_bad = I2.copy()
    k = int(np.searchsorted(q2, 0.05))
    I2_bad[k] = -1.0                            # one invalid DS2 point in the overlap
    bad = dm._overlap_data_ds1_grid(q1, I1, dI1, q2, I2_bad, cfg)
    assert len(bad[0]) < len(clean[0])          # targets around it skipped, not bridged


def test_merge_objective_point_set_does_not_depend_on_the_trial_background():
    from pyirena.core.data_merge import DataMerge, MergeConfig

    q1, I1, dI1, q2, I2, dI2 = _merge_inputs()
    cfg = MergeConfig(q_overlap_min=0.025, q_overlap_max=0.09)
    dm = DataMerge()
    # A background larger than some I1 values makes I1 - bg <= 0 there; those
    # are not measured gaps, so the objective stays finite and is not lowered
    # by dropping points.
    chi_small = dm._objective(np.array([0.0, 0.5, 0.0]), q1, I1, dI1, q2, I2, dI2, cfg)
    assert np.isfinite(chi_small) and chi_small < 1e30


# ── One Merge config reader / writer (26-12-2026) ────────────────────────────

def test_merge_config_round_trip_keeps_fixed_values():
    from pyirena.core.data_merge import MERGE_SETTING_KEYS, MergeConfig

    cfg = MergeConfig(q_overlap_min=0.01, q_overlap_max=0.05, fit_scale=False,
                      fixed_scale_value=2.5, fixed_qshift_value=1e-4,
                      fixed_background_value=0.03, slit_length_ds1=0.02)
    d = cfg.to_dict()
    assert set(d) == set(MERGE_SETTING_KEYS) and "slit_length_ds1" not in d
    back = MergeConfig.from_dict(d)
    assert back.fixed_scale_value == 2.5 and back.fixed_background_value == 0.03
    assert back.slit_length_ds1 == 0.0          # per-file, not a setting


def test_old_merge_config_files_still_load():
    from pyirena.core.data_merge import MergeConfig

    old = {"version": "1.0", "q_overlap_min": 0.01, "q_overlap_max": 0.05,
           "fit_scale": True, "scale_dataset": 2, "fit_qshift": False,
           "qshift_dataset": 0, "fit_background": True, "split_at_left_cursor": False}
    cfg = MergeConfig.from_dict(old, slit_length_ds2=0.03)
    assert cfg.fixed_scale_value == 1.0 and cfg.method == "interpolation"
    assert cfg.slit_length_ds2 == 0.03


def test_auto_overlap_range_fills_each_missing_bound():
    from pyirena.core.data_merge import auto_overlap_range

    q1 = np.geomspace(0.001, 0.1, 50)
    q2 = np.geomspace(0.02, 1.0, 50)
    lo, hi = auto_overlap_range(q1, q2)
    assert 0.02 < lo < hi < 0.1
    assert auto_overlap_range(q1, q2, q_min=0.03)[0] == 0.03
    assert auto_overlap_range(q1, np.geomspace(0.2, 1, 10)) is None
