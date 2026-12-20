"""InAs and the InGaAs alloy against the provided sources and independent measurements.

Each check compares a value QDraw computes with a number printed in a source it was not computed from:
Adachi 1987 (room-temperature gaps), Adachi 1992 (its In0.53Ga0.47As column, interpolated from its own
binary data), Vurgaftman 2001's recommended values for Ga0.47In0.53As (Sec. IV A 2), and spin-resonance
measurements of the g-factor.
"""

import json

import numpy as np
import pytest

import qdraw as qd
from qdraw import materials

INAS, GAAS = materials.get("InAs"), materials.get("GaAs")
INGAAS = materials.get("InGaAs")                                   # x = 0.53, lattice-matched to InP
ALLOY = materials.alloy("InGaAs")
M_INAS = 114.818 + 74.921595                                       # standard atomic weights of In and As, g/mol
N_A = 6.02214076e23
A_INP = {"vurgaftman2001": 5.8697, "adachi1992": 5.8688}          # Table VI (300 K); Table 2.1


# -- InAs ------------------------------------------------------------------------------------------

def test_inas_lattice_constants_agree_across_sources():
    values = [INAS.value("lattice_constant")] + [a.value for a in INAS["lattice_constant"].alternatives]
    assert len(values) == 3 and max(values) - min(values) < 1e-3          # 6.0583, 6.0584, 6.0590


def test_inas_density_follows_from_the_lattice_constant():
    rho = 4 * M_INAS / (N_A * (INAS["lattice_constant"].alternatives[1].value * 1e-8) ** 3)   # Nahory's a
    assert rho == pytest.approx(INAS.value("density"), abs=1e-3)           # Adachi 1992 p. 13: 5.666


def test_inas_room_temperature_gaps_match_adachi_1987():
    """Vurgaftman's 0 K gaps and Varshni parameters, taken to 300 K, against Adachi 1987 Table I (RT)."""
    for valley, rt in (("gamma", 0.36), ("L", 1.07), ("X", 1.37)):
        assert INAS.band_gap(300, valley) == pytest.approx(rt, abs=0.01)
    assert INAS.band_gap(300) < INAS.band_gap(300, "L") < INAS.band_gap(300, "X")


def test_inas_kp_reproduces_mass_and_g_factor():
    """Eq. 2.15 with E_P and F gives the tabulated 0.026 m0; Roth's formula gives -14.6 against the
    measured -14.7 (remote bands matter less than in GaAs, where k.p gives -0.32 for -0.44)."""
    assert INAS.electron_mass_kp(0) == pytest.approx(INAS.value("electron_mass"), rel=0.01)
    assert INAS.g_factor_kp(0) == pytest.approx(INAS.g_factor, abs=0.2)
    assert abs(INAS.g_factor - INAS.g_factor_kp(0)) < abs(GAAS.g_factor - GAAS.g_factor_kp(0))


def test_inas_piezoelectric_d14_is_e14_over_c44():
    assert INAS.value("piezoelectric_e14") / (INAS.value("elastic_c44") * 1e9) == pytest.approx(
        INAS.value("piezoelectric_d14"), rel=0.01)


def test_inas_split_off_mass_and_effective_rydberg():
    assert INAS["split_off_mass"].alternatives[0].value == INAS.value("split_off_mass")       # 0.14 in both
    assert INAS.effective_rydberg == pytest.approx(INAS.value("exciton_rydberg"), abs=0.1)    # 1.66 vs 1.7 meV


# -- the alloy ---------------------------------------------------------------------------------------

@pytest.mark.parametrize("x,end", [(1.0, INAS), (0.0, GAAS)], ids=["InAs", "GaAs"])
def test_alloy_end_points_are_the_binaries(x, end):
    m = ALLOY.at(x)
    for key, p in m.parameters.items():
        if key in end:          # d14 is derived as e14 / c44, equal to the tabulated d14 to its rounding
            rel = 5e-3 if key == "piezoelectric_d14" else 1e-12
            assert p.value == pytest.approx(end.value(key), rel=rel, abs=1e-15), key
    assert m.g_factor == pytest.approx(end.g_factor, abs=1e-12)
    for t in (0, 77, 300):
        for valley in ("gamma", "L", "X"):
            assert m.band_gap(t, valley) == pytest.approx(end.band_gap(t, valley), abs=1e-12)


def test_alloy_bowing_follows_vurgaftman_table_xiii():
    x = 0.3
    m = ALLOY.at(x)
    for key, c in [("band_gap_gamma", 0.477), ("band_gap_x", 1.4), ("band_gap_l", 0.33), ("spin_orbit_splitting", 0.15),
                   ("electron_mass", 0.0091), ("kane_energy", -1.48), ("remote_band_f", 1.77),
                   ("valence_band_offset", -0.38), ("deformation_potential_ac", 2.61), ("elastic_c11", 0.0)]:
        assert m.value(key) == pytest.approx(x * INAS.value(key) + (1 - x) * GAAS.value(key) - x * (1 - x) * c), key
    for t in (4, 300):          # temperature-independent bowing of the end members' gaps at T
        expected = x * INAS.band_gap(t) + (1 - x) * GAAS.band_gap(t) - x * (1 - x) * 0.477
        assert m.band_gap(t) == pytest.approx(expected, abs=1e-12)


def test_in053_is_lattice_matched_to_inp():
    a_in, a_ga = INAS.value("lattice_constant"), GAAS.value("lattice_constant")
    for a_inp in A_INP.values():
        x_match = (a_inp - a_ga) / (a_in - a_ga)
        assert 0.525 < x_match < 0.54
    assert INGAAS.value("lattice_constant") == pytest.approx(A_INP["adachi1992"], abs=0.002)


def test_in053_reproduces_vurgaftmans_anchors():
    """Vurgaftman fixed the bowing parameters at x = 0.53: E_g(0) = 816 meV, m* = 0.043, E_P = 25.3 eV,
    and hole bowing consistent with the Luttinger set of Alavi et al. (11.01, 4.18, 4.84)."""
    assert INGAAS.band_gap(0) == pytest.approx(0.816, abs=5e-4)
    assert INGAAS.value("electron_mass") == pytest.approx(0.043, abs=2e-4)
    assert INGAAS.value("kane_energy") == pytest.approx(25.3, abs=0.02)
    for i, v in ((1, 11.01), (2, 4.18), (3, 4.84)):
        assert INGAAS.value(f"luttinger_gamma{i}") == pytest.approx(v, abs=0.005)
    # F was bowed so that Eq. 2.15 gives the same mass as the bowed m*: the two routes agree
    assert INGAAS.electron_mass_kp(0) == pytest.approx(INGAAS.value("electron_mass"), rel=0.01)


def test_in053_matches_adachi_1992_column():
    """Adachi 1992 interpolated its In0.53Ga0.47As values from its own binary data."""
    for key, value, tol in [("elastic_c11", 99.9, 0.15), ("elastic_c12", 49.3, 0.1), ("elastic_c44", 48.9, 0.05),
                            ("dielectric_static", 13.94, 0.01), ("dielectric_high_frequency", 11.61, 0.01),
                            ("frohlich_coupling", 0.059, 0.001), ("density", 5.504, 0.005)]:
        assert INGAAS.value(key) == pytest.approx(value, abs=tol), key
    assert abs(INGAAS.value("piezoelectric_e14")) == pytest.approx(0.099, abs=0.001)
    assert abs(INGAAS.value("piezoelectric_d14")) == pytest.approx(2.03e-12, abs=0.01e-12)   # d14 = e14 / c44
    for key, p in INGAAS.parameters.items():                    # the recorded cross-checks agree too
        for a in p.alternatives:
            if a.source == "adachi1992" and key not in ("electron_mass",):
                assert abs(abs(a.value) - abs(p.value)) <= 0.002 * abs(p.value) + 0.01, key


def test_in053_room_temperature_gap_lies_within_adachis_expressions():
    """Adachi 1992 Table 6.3: RT E0(y) of InGaAsP on InP from nine studies; at y = 1 they span 0.717-0.75 eV."""
    expressions = [1.35 - 0.72 + 0.12, 1.35 - 0.883 + 0.250, 1.35 - 0.738 + 0.138, 1.337 - 0.73 + 0.13,
                   1.349 - 0.641 + 0.038, 1.343 - 0.709 + 0.11, 1.35 - 0.778 + 0.149, 1.35 - 0.775 + 0.149]
    assert min(expressions) - 0.01 < INGAAS.band_gap(300) < max(expressions) + 0.01      # 0.737 eV


def test_alloy_g_factor_model_predicts_the_measured_value():
    """The model (k.p with the bowed parameters plus the interpolated remote correction) was not fitted
    to InGaAs; it predicts -4.05 against -4.070 (Kowalski 1996) and -4.04 (Beerens 1995)."""
    unmeasured = materials.Alloy("model", INAS, GAAS, ALLOY.bowing, hole_bowing=ALLOY.hole_bowing)
    model = unmeasured.at(0.53).g_factor                         # the same alloy without the measured point
    measured = [INGAAS.g_factor] + [a.value for a in INGAAS["electron_g_factor"].alternatives]
    assert INGAAS.g_factor == -4.07 and INGAAS["electron_g_factor"].source == "kowalski1996"
    for g in measured:
        assert model == pytest.approx(g, abs=0.04)
    gs = [materials.get(f"InGaAs(x={x})").g_factor for x in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)]
    assert all(np.diff(gs) < 0)                                  # |g| grows monotonically towards InAs


def test_compositions_by_id_and_caching():
    m = materials.get("InGaAs(x=0.25)")
    assert m.id == "InGaAs(x=0.25)" and m.x == 0.25 and materials.get("ingaas( x = 0.25 )") is m
    assert INGAAS.id == "InGaAs(x=0.53)" and materials.get("InGaAs(x=0.53)") is INGAAS
    with pytest.raises(ValueError):
        materials.get("InGaAs(x=1.5)")
    with pytest.raises(KeyError):
        materials.alloy("GaAs")


# -- devices --------------------------------------------------------------------------------------

@pytest.mark.parametrize("material_id,g", [("InAs", -14.7), ("InGaAs", -4.07), ("InGaAs(x=0.2)", None)])
def test_devices_round_trip_with_new_materials(material_id, g):
    dev = qd.lattice.chain(2, J=0.005, magnetic_field=(0, 0, 0.05), material=material_id)
    expected = materials.get(material_id).g_factor if g is None else g
    assert all(d.g == pytest.approx(expected) for d in dev.dots)
    doc = json.loads(qd.Simulation(dev, qd.ProductState("ud"), [0, 1]).to_json())
    qd.validate_document(doc)
    back = qd.Simulation.from_dict(doc).device
    assert back.material == materials.get(material_id).id
    assert np.allclose(back.zeeman_frequencies(), -abs(expected) * materials.MU_B_OVER_H * 0.05)


def test_inas_and_ingaas_qubits_end_to_end():
    """Larmor frequency per tesla from the g-factor, and a resonant pi pulse and a Bell circuit on each."""
    for mid, bz in (("InAs", 0.02), ("InGaAs", 0.1)):
        dev = qd.lattice.chain(2, magnetic_field=(0, 0, bz), material=mid)
        m = materials.get(mid)
        assert dev.larmor_frequencies()[0] == pytest.approx(m.larmor_per_tesla * bz)
        f = float(dev.larmor_frequencies()[0])
        sch = qd.Schedule().add(qd.Drive("d0", f, qd.Constant(50, 0.01)))
        res = qd.simulate(qd.Simulation(dev, qd.ProductState("dd"), [50.0], sch, frame=qd.qubit_frame(dev),
                                        observables=[qd.observables.up_probability("d0")]))
        assert res["P_up[d0]"][0] == pytest.approx(1.0, abs=1e-9)
        qd.lattice.set_field_gradient(dev, (0, 0, 2e-4 * 0.44 / abs(m.g_factor)))   # 123 MHz, as for GaAs
        r = qd.simulate(qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cx q[0], q[1];", points=2))
        assert 1 - r.circuit_fidelity < 1e-6
