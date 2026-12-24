"""Slit smearing is accurate at Q far below the slit length.

Before, the l-integral used 200 evenly spaced points over [0, SL]. For a steep
model at Q ≪ SL the integrand changes on a scale of Q, so the smeared model
was overestimated: +16.5 % for Q⁻⁴ at Q = 1e-4 with SL = 0.03 (review
finding 14). Igor's IR1B_SmearData copies the data's logarithmic spacing and
does not have this problem; the tests compare with exact quadrature and with
a transcription of the Igor routine on a measured USAXS file.
"""
from __future__ import annotations

import os

import numpy as np
import pytest
from scipy.integrate import quad

from pyirena.core.smearing import smear_curve, smear_model

SL = 0.03
Q = np.geomspace(1e-4, 0.3, 200)


def _exact(f, q):
    return np.array([
        quad(lambda l: f(np.sqrt(qi ** 2 + l ** 2)), 0, SL,
             points=[qi, min(10 * qi, 0.99 * SL)], limit=400, epsrel=1e-10)[0] / SL
        for qi in q])


@pytest.mark.parametrize("p", [4.0, 3.0, 2.0])
def test_power_law_model_matches_quadrature_at_every_q(p):
    f = lambda x: x ** -p  # noqa: E731
    rel = smear_model(f, Q, SL) / _exact(f, Q) - 1
    assert np.max(np.abs(rel)) < 0.01, f"worst {rel[np.argmax(np.abs(rel))]:+.3%}"
    assert abs(rel[0]) < 0.005


def test_tabulated_power_law_matches_quadrature_at_low_q():
    f = lambda x: x ** -4.0  # noqa: E731
    rel = smear_curve(Q, f(Q), SL) / _exact(f, Q) - 1
    assert np.max(np.abs(rel[:40])) < 0.01


def _igor_smear(q, I, sl):
    """Transcription of Igor's IR1B_SmearData (IR1_Desmearing.ipf)."""
    n0 = q.size
    n1 = 2 * n0 if n0 < 300 else n0 + 300
    qt = np.resize(q, n1).astype(float)
    It = np.resize(I, n1).astype(float)
    qt[n0:] = qt[n0 - 1] + 20 * qt[:n1 - n0]
    It[n0:] = It[n0 - 1] * (1 - (qt[n0:] - qt[n0]) / (20 * qt[n0 - 1]))
    lq = 2 * sl * (q - q[0]) / (q[-1] - q[0])
    l = np.append(lq[lq <= sl], sl)
    return np.array([np.trapezoid(np.interp(np.sqrt(qi ** 2 + l ** 2), qt, It), l) / sl
                     for qi in q])


_FILE = os.path.join(os.path.dirname(__file__), "..", "..", "testData",
                     "BoehNaNO2_10m_34_84min_0923.h5")


@pytest.mark.skipif(not os.path.exists(_FILE), reason="test data not present")
def test_lowest_points_agree_with_igor_on_measured_usaxs():
    from pyirena.io.hdf5 import readGenericNXcanSAS

    folder, name = os.path.split(os.path.abspath(_FILE))
    dsm = readGenericNXcanSAS(folder, name)
    sl = float(readGenericNXcanSAS(folder, name, prefer_slit_smeared=True)["slit_length"])
    q, I = dsm["Q"], dsm["Intensity"]
    keep = np.isfinite(q) & np.isfinite(I) & (q > 0) & (I > 0)
    q, I = q[keep], I[keep]
    ours = smear_curve(q, I, sl)
    igor = _igor_smear(q, I, sl)
    assert np.max(np.abs(ours[:15] / igor[:15] - 1)) < 0.02
