"""Material database: provenance, agreement between sources, derived quantities, device integration."""

import json
import math

import numpy as np
import pytest

import qdraw as qd
from qdraw import materials
from qdraw.materials import Alloy, Material, bibliography

GAAS = materials.get("GaAs")
M_GAAS = 69.723 + 74.921595        # standard atomic weights of Ga and As, g/mol
N_A = 6.02214076e23


# -- provenance ----------------------------------------------------------------------------

ALL = [materials.get(m) for m in materials.available()]


def test_catalog_and_lookup():
    assert materials.available() == ["GaAs", "InAs", "InGaAs"]
    assert materials.get("gaas") is GAAS
    with pytest.raises(KeyError, match="unknown material"):
        materials.get("unobtainium")


@pytest.mark.parametrize("mat", ALL, ids=lambda m: m.id)
def test_every_value_has_a_unit_a_known_source_and_a_location(mat):
    bib = bibliography()
    for key, p in mat.parameters.items():
        for v in (p, *p.alternatives):
            assert v.unit and v.where, key
            assert v.source in bib, key
            assert math.isfinite(v.value), key
    for src in bib.values():
        assert src.get("doi") or src.get("isbn")


@pytest.mark.parametrize("mat", ALL, ids=lambda m: m.id)
def test_only_the_g_factor_comes_from_outside_the_provided_sources(mat):
    bib = bibliography()
    external = {k for k, p in mat.parameters.items() if not bib[p.source]["provided"]}
    assert external == {"electron_g_factor"}


# -- the sources agree with each other ---------------------------------------------------------

@pytest.mark.parametrize("key,tol", [("lattice_constant", 1e-4), ("spin_orbit_splitting", 0.01),
                                     ("electron_mass", 0.004), ("dielectric_static", 1e-9),
                                     ("dielectric_high_frequency", 1e-9), ("exciton_rydberg", 1e-9)])
def test_alternative_sources_agree(key, tol):
    p = GAAS[key]
    for alt in p.alternatives:
        assert abs(alt.value - p.value) <= tol, (key, alt.source)


def test_band_gap_at_room_temperature_matches_adachi():
    eg300 = GAAS.band_gap(300)                                      # Vurgaftman Varshni form
    assert eg300 == pytest.approx(1.424, abs=0.002)                  # Adachi 1985, Table II
    assert eg300 == pytest.approx(1.42, abs=0.005)                   # Adachi 1987, Table I
    assert GAAS.band_gap(300, "L") < GAAS.band_gap(300, "X")


def test_density_follows_from_the_lattice_constant():
    rho = 4 * M_GAAS / (N_A * (GAAS.value("lattice_constant") * 1e-8) ** 3)
    assert GAAS.value("density") == pytest.approx(rho, abs=1e-3)
    old = GAAS["density"].alternatives[0]
    assert old.source == "adachi1985" and abs(old.value - rho) / rho > 0.005   # documented discrepancy


def test_elastic_constants_low_and_room_temperature():
    for key in ("elastic_c11", "elastic_c12", "elastic_c44"):
        low_t = GAAS[key].alternatives[0].value                     # Vurgaftman, read as kbar
        assert 1.0 < low_t / GAAS.value(key) < 1.06, key           # stiffer when cold, by a few percent


def test_lyddane_sachs_teller():
    ratio = GAAS.value("dielectric_static") / GAAS.value("dielectric_high_frequency")
    assert ratio == pytest.approx((GAAS.value("lo_phonon_energy") / GAAS.value("to_phonon_energy")) ** 2, rel=0.03)


# -- derived quantities --------------------------------------------------------------------

def test_kp_electron_mass_reproduces_the_tabulated_mass():
    assert GAAS.electron_mass_kp(0) == pytest.approx(GAAS.value("electron_mass"), rel=0.005)
    assert GAAS.electron_mass_kp(300) < GAAS.electron_mass_kp(0)       # lighter at 300 K (0.0635 tabulated)


def test_kp_g_factor_is_the_documented_underestimate():
    g_kp = GAAS.g_factor_kp(0)
    assert g_kp == pytest.approx(-0.317, abs=0.002)
    assert GAAS.g_factor == -0.44 and abs(g_kp) < abs(GAAS.g_factor)
    assert GAAS.larmor_per_tesla == pytest.approx(0.44 * qd.units.MU_B_OVER_H)


def test_hydrogenic_scales_match_the_donor_binding_energy():
    assert GAAS.effective_rydberg == pytest.approx(GAAS.value("donor_binding_energy"), rel=0.02)
    assert GAAS.effective_bohr_radius == pytest.approx(10.41, abs=0.01)


def test_dot_size_and_orbital_energy_are_inverse():
    for e in (0.5, 1.0, 3.0, 10.0):
        assert GAAS.orbital_energy(GAAS.confinement_length(e)) == pytest.approx(e)
    assert GAAS.confinement_length(3.0) == pytest.approx(19.47, abs=0.02)
    with pytest.raises(ValueError):
        GAAS.confinement_length(0)


def test_hole_masses_from_luttinger_parameters():
    m = GAAS.hole_masses()
    assert m["heavy_001"] == pytest.approx(1 / (6.98 - 4.12)) and m["light_001"] == pytest.approx(1 / (6.98 + 4.12))


def test_sound_velocity_formulas_reproduce_adachi_1992_table_3_2():
    """InP from Table 3.1 (C_ij, density) must give the Table 3.2 velocities."""
    inp = Material({"id": "InP-test", "parameters": {
        "density": {"value": 4.791, "unit": "g/cm3", "source": "adachi1992", "where": "Table 2.1"},
        "elastic_c11": {"value": 101.1, "unit": "GPa", "source": "adachi1992", "where": "Table 3.1"},
        "elastic_c12": {"value": 56.1, "unit": "GPa", "source": "adachi1992", "where": "Table 3.1"},
        "elastic_c44": {"value": 45.6, "unit": "GPa", "source": "adachi1992", "where": "Table 3.1"}}})
    table = {"L[100]": 4594, "T[100]": 3085, "L[110]": 5092, "T[110]_001": 3085, "T[110]_1-10": 2167,
             "L[111]": 5247, "T[111]": 2511}
    v = inp.sound_velocities()
    for k, want in table.items():
        assert v[k] == pytest.approx(want, rel=1e-3), k
    gaas = GAAS.sound_velocities()
    assert gaas["L[100]"] == pytest.approx(4727, abs=2) and gaas["T[100]"] == pytest.approx(3342, abs=2)


def test_atom_density():
    assert GAAS.atom_density == pytest.approx(4.428e22, rel=1e-3)


# -- alloys (ready for InGaAs and friends) -------------------------------------------------------

def test_alloy_interpolation_with_bowing():
    b = Material({"id": "B", "parameters": {
        "band_gap_gamma": {"value": 0.5, "unit": "eV", "source": "vurgaftman2001", "where": "test"},
        "electron_mass": {"value": 0.03, "unit": "m0", "source": "vurgaftman2001", "where": "test"}}})
    alloy = Alloy("AB", GAAS, b, bowing={"band_gap_gamma": (0.4, "vurgaftman2001", "test table")})
    assert alloy.at(1.0).value("band_gap_gamma") == pytest.approx(GAAS.value("band_gap_gamma"))
    assert alloy.at(0.0).value("electron_mass") == pytest.approx(0.03)
    mid = alloy.at(0.5)
    assert mid.value("band_gap_gamma") == pytest.approx(0.5 * (1.519 + 0.5) - 0.25 * 0.4)
    assert mid.value("electron_mass") == pytest.approx(0.5 * (0.067 + 0.03))
    assert set(mid.parameters) == {"band_gap_gamma", "electron_mass"}
    assert "bowing 0.4" in mid["band_gap_gamma"].where
    with pytest.raises(ValueError):
        alloy.at(1.5)


# -- devices, IR and simulation ---------------------------------------------------------------

def test_lattice_material_sets_g_and_round_trips():
    dev = qd.lattice.chain(3, J=0.005, magnetic_field=(0, 0, 0.5), material="GaAs")
    assert dev.material == "GaAs" and all(d.g == -0.44 for d in dev.dots)
    assert np.allclose(dev.larmor_frequencies(), GAAS.larmor_per_tesla * 0.5)
    assert np.allclose(dev.zeeman_frequencies(), -GAAS.larmor_per_tesla * 0.5)
    sim = qd.Simulation(dev, qd.ProductState("udu"), [0, 10])
    doc = json.loads(sim.to_json())
    qd.validate_document(doc)
    assert doc["device"]["material"] == "GaAs"
    assert qd.Simulation.from_dict(doc).device.material == "GaAs"
    materials.apply(dev, None)
    assert dev.material is None and all(d.g == 2.0 for d in dev.dots)


def test_unknown_material_in_a_file_is_rejected():
    doc = qd.Simulation(qd.lattice.chain(1), qd.ProductState("u"), [0, 1]).to_dict()
    doc["device"]["material"] = "Unobtainium"
    with pytest.raises(KeyError, match="unknown material"):
        qd.Simulation.from_dict(doc)


def test_schema_03_documents_load_as_04():
    doc = qd.Simulation(qd.lattice.chain(2, J=0.01), qd.ProductState("ud"), [0, 1]).to_dict()
    doc["schema_version"] = "0.3"
    doc["device"].pop("material")
    assert qd.Simulation.from_dict(doc).to_dict()["schema_version"] == "0.4"


def test_gaas_bell_circuit_end_to_end():
    dev = qd.lattice.chain(2, magnetic_field=(0, 0, 0.5), material="GaAs")
    qd.lattice.set_field_gradient(dev, (0, 0, 2e-4))                 # about 62 MHz between the dots
    r = qd.simulate(qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cx q[0], q[1];", points=2))
    assert 1 - r.circuit_fidelity < 1e-6


def test_summary_for_the_editor():
    s = GAAS.summary()
    assert s["id"] == "GaAs" and s["g_factor"] == -0.44
    assert {r["label"] for r in s["rows"]} >= {"Electron g-factor", "Electron mass", "Static dielectric constant"}
    assert all(r["source"] in s["sources"] for r in s["rows"])


@pytest.mark.parametrize("material_id", ["GaAs", "InAs", "InGaAs"])
def test_provenance_document_is_up_to_date(material_id):
    """docs/materials-<id>.md is generated from the data file; regenerate it after editing the JSON:
    python -c "from qdraw import materials; print(materials.get('InAs').to_markdown(), end='')" > docs/materials-InAs.md"""
    from pathlib import Path
    doc = Path(__file__).resolve().parents[1] / "docs" / f"materials-{material_id}.md"
    assert doc.read_text(encoding="utf-8") == materials.get(material_id).to_markdown()
