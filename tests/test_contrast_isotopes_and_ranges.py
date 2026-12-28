"""Scattering contrast: isotopes in X-ray lookups, table ranges, bad density.

``periodictable`` names deuterium and tritium ``D`` and ``T``; ``xraydb``
does not know those symbols, and the energy-dependent SLD and absorption used
to drop the element with only a log line. D2O entered as a formula then
disagreed with H2O entered with the H→2 isotope override.
"""

import pytest

pytest.importorskip("xraydb")
pytest.importorskip("periodictable")

from pyirena.core import scattering_contrast as sc  # noqa: E402


@pytest.mark.parametrize("formula, overrides", [
    ("D2O", None), ("H[2]2O", None), ("H2O", {"H": "2"}),
])
def test_heavy_water_entry_routes_agree(formula, overrides):
    ref = sc.compute_compound("H2O", 1.107, isotope_overrides={"H": "2"})
    ref_a = sc.compute_anomalous(ref, 12.0)
    c = sc.compute_compound(formula, 1.107, isotope_overrides=overrides)
    a = sc.compute_anomalous(c, 12.0)
    assert c.xray_sld == pytest.approx(ref.xray_sld, rel=1e-9)
    assert a.xray_sld_anom == pytest.approx(ref_a.xray_sld_anom, rel=1e-9)
    assert a.mu_linear == pytest.approx(ref_a.mu_linear, rel=1e-9)


@pytest.mark.parametrize("formula", ["D2O", "T2O", "C[13]O2", "H2O", "SiO2"])
def test_anomalous_sld_close_to_free_electron_far_from_edges(formula):
    c = sc.compute_compound(formula, 1.1)
    a = sc.compute_anomalous(c, 12.0)
    assert a.xray_sld_anom == pytest.approx(c.xray_sld, rel=0.01)


def test_deuterium_absorbs_like_hydrogen_per_atom():
    h = sc.compute_anomalous(sc.compute_compound("H2O", 1.0), 12.0)
    d = sc.compute_anomalous(sc.compute_compound("D2O", 1.0), 12.0)
    # Same electrons per molecule, heavier molecule: at equal mass density
    # the D2O photo-absorption is lower by about the mass ratio, never as if
    # the two D atoms were missing.
    assert d.mu_linear > 0.85 * h.mu_linear * 18.015 / 20.027


def test_scan_includes_deuterium():
    h2o = sc.compute_compound("H2O", 1.0)
    d2o = sc.compute_compound("D2O", 1.107)
    scan = sc.compute_anomalous_scan(d2o, h2o, 10.0, 12.0, n_points=5)
    single = sc.compute_anomalous(d2o, 12.0)
    assert scan["xray_sld_anom_1"][-1] == pytest.approx(single.xray_sld_anom, rel=1e-9)
    assert scan["mu_1"][-1] == pytest.approx(single.mu_linear, rel=1e-9)


@pytest.mark.parametrize("energy_keV", [1e-4, 2000.0, float("nan")])
def test_energy_outside_tables_raises(energy_keV):
    c = sc.compute_compound("H2O", 1.0)
    with pytest.raises(ValueError):
        sc.compute_anomalous(c, energy_keV)


def test_scan_with_one_energy_outside_tables_raises():
    c1 = sc.compute_compound("H2O", 1.0)
    c2 = sc.compute_compound("SiO2", 2.2)
    with pytest.raises(ValueError, match="outside the Chantler table"):
        sc.compute_anomalous_scan(c1, c2, 0.0005, 12.0, n_points=20)


def test_element_without_xray_tables_raises():
    c = sc.compute_compound("PuO2", 11.5)
    with pytest.raises(ValueError, match="no Chantler X-ray table"):
        sc.compute_anomalous(c, 12.0)


@pytest.mark.parametrize("density", [float("nan"), float("inf"), -1.0])
def test_bad_density_raises(density):
    with pytest.raises(ValueError, match="Density"):
        sc.compute_compound("H2O", density)


def test_api_reports_unavailable_energy_as_error():
    from pyirena.api.calculators import calc_compound, calc_contrast

    out = calc_contrast("H2O", 1.0, "SiO2", 2.2, energy_keV=2000.0)
    assert out.get("code") == "ANOMALOUS_UNAVAILABLE"
    out = calc_compound("D2O", 1.107, energy_keV=2000.0)
    assert out.get("code") == "ANOMALOUS_UNAVAILABLE"
