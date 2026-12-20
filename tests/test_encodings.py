import json

import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob
from qdraw.circuits import I2, eo_sequence
from qdraw.encodings import ENCODINGS, get_encoding, total_spin_squared
from qdraw.pauli import total_sz


def gradient_chain(n, gradient=5e-5):
    dev = qd.lattice.chain(n, magnetic_field=(0, 0, 0.3))
    return qd.lattice.set_field_gradient(dev, (0, 0, gradient))      # ~140 MHz per 100 nm


# -- conventions and code spaces --------------------------------------------------------

def test_zero_is_the_ground_state():
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.5))
    h = qd.build_hamiltonian(dev).static.to_dense(1)
    assert h[0, 0].real < h[1, 1].real
    assert np.allclose(qd.ProductState("0").vector(dev), qd.ProductState("d").vector(dev))


@pytest.mark.parametrize("name,s2,sz", [("ld", [0.75, 0.75], [-0.5, 0.5]),
                                        ("st", [0.0, 2.0], [0.0, 0.0]),
                                        ("eo", [0.75, 0.75], [-0.5, -0.5])])
def test_code_spaces(name, s2, sz):
    enc = get_encoding(name)
    e, n = enc.logical(), enc.n_dots
    assert np.allclose(e.conj().T @ e, np.eye(2))
    assert np.allclose(np.diag(e.conj().T @ total_spin_squared(n) @ e).real, s2)
    assert np.allclose(np.diag(e.conj().T @ total_sz(n).to_dense(n) @ e).real, sz)
    g = np.array([[0, 1], [1, 0]])
    u = enc.embed(g)
    assert np.allclose(u @ u.conj().T, np.eye(2 ** n))


def test_st_zero_is_the_singlet_and_eo_axes_are_120_degrees():
    st = get_encoding("st").logical()[:, 0]
    dev = qd.lattice.chain(2)
    assert np.allclose(abs(np.vdot(st, qd.SingletPairs([("d0", "d1")]).vector(dev))), 1.0)
    gens = get_encoding("eo").generators()
    axes = []
    for p in ((0, 1), (1, 2)):
        _, v = np.linalg.eigh(gens[p])
        s = v[:, 0]                                            # eigenvalue -1: singlet on the pair
        axes.append(np.array([2 * (s[0].conj() * s[1]).real, 2 * (s[0].conj() * s[1]).imag,
                              abs(s[0]) ** 2 - abs(s[1]) ** 2]))
    assert np.degrees(np.arccos(np.dot(*axes))) == pytest.approx(120.0)


# -- singlet-triplet ----------------------------------------------------------------------

ST_CIRCUITS = [
    ("qubit[1] q; h q[0];", 1e-4),
    ("qubit[1] q; ry(2.9) q[0]; t q[0]; sx q[0];", 1e-4),
    ("qubit[2] q; h q[0]; cx q[0], q[1];", 1e-3),
    ("qubit[2] q; h q[0]; h q[1]; cz q[0], q[1]; h q[0]; h q[1];", 1e-3),
    ("qubit[2] q; h q; swap q[0], q[1]; t q[1];", 1e-3),
    ("qubit[2] q; ry(-3.069052) q[1]; cx q[0], q[1];", 1e-3),   # merges into a small rotation
]


@pytest.mark.parametrize("qasm,bound", ST_CIRCUITS)
def test_st_circuits(qasm, bound):
    r = qd.simulate(qd.Simulation.for_circuit(gradient_chain(4), qasm, encoding="st", points=2))
    assert 1 - r.circuit_fidelity < bound
    assert r.circuit_leakage < 1e-8


@pytest.mark.parametrize("gradient", [5e-5, -5e-5, 2e-5])
def test_st_small_angles_use_whole_modulation_periods(gradient):
    """Pulses shorter than a period of the |Delta E_z| modulation used to reach 1 - F ~ 1e-2."""
    dev = gradient_chain(2, gradient)
    period = 1 / abs(np.diff(dev.zeeman_frequencies()))[0]
    for angle in (0.01, 0.03, 0.07, 0.1, 0.15, 0.2, 0.3):
        sim = qd.Simulation.for_circuit(dev, f"qubit[1] q; ry({angle}) q[0];", encoding="st", points=2)
        (pulse,) = sim.compiled().schedule.instructions
        periods = pulse.waveform.duration / period
        assert periods == pytest.approx(round(periods), abs=1e-9) and periods > 2 - 1e-9
        assert 1 - qd.simulate(sim).circuit_fidelity < 1e-5


def test_st_logical_x_is_virtual():
    sim = qd.Simulation.for_circuit(gradient_chain(2), "qubit[1] q; x q[0];", encoding="st")
    assert sim.compiled().end == 0.0 and sim.times.tolist() == [0.0]
    assert qd.simulate(sim).circuit_fidelity == pytest.approx(1.0, abs=1e-12)


def test_st_chirp_removes_the_second_order_shift():
    """Without the chirp, a native pi rotation keeps a w^2/Delta error of order 1e-3."""
    dev = gradient_chain(2)
    qasm = "qubit[1] q; ry(2.9) q[0];"
    sim = qd.Simulation.for_circuit(dev, qasm, encoding="st", points=2)
    with_chirp = 1 - qd.simulate(sim).circuit_fidelity
    comp = sim.compiled()
    (pulse,) = comp.schedule.instructions
    assert pulse.chirp > 0 and pulse.frequency == pytest.approx(abs(np.diff(dev.larmor_frequencies()[:2]))[0])
    sim.initial_state = qd.StateVector(sim.initial_vector())
    sim.circuit = None
    sim.schedule = qd.Schedule([qd.ExchangePulse(pulse.dots, pulse.waveform, pulse.t0, pulse.frequency, pulse.phase)])
    unchirped = qd.simulate(sim)
    assert with_chirp < 1e-5
    assert 1 - comp.fidelity(unchirped.final_state, sim.initial_vector(), dev) > 10 * with_chirp


def test_st_requires_a_gradient_and_moderate_modulation():
    with pytest.raises(ValueError, match="Zeeman difference"):
        qd.Simulation.for_circuit(qd.lattice.chain(2, magnetic_field=(0, 0, 0.3)), "qubit[1] q; h q[0];",
                                  encoding="st")
    with pytest.raises(ValueError, match="too large"):
        qd.Simulation.for_circuit(gradient_chain(2, gradient=1e-6), "qubit[1] q; h q[0];", encoding="st")


# -- exchange-only ----------------------------------------------------------------------

def test_eo_decomposition_is_exact():
    gens = get_encoding("eo").generators()
    rng = np.random.default_rng(5)
    for _ in range(10):
        u, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
        seq = eo_sequence(u)
        v = I2
        for pair, area in seq:
            w, vec = np.linalg.eigh(gens[pair])
            v = (vec * np.exp(-2j * np.pi * area * w)) @ vec.conj().T @ v
            assert 0 < area < 1
        assert len(seq) <= 4
        assert 1 - abs(np.trace(u.conj().T @ v)) / 2 < 1e-12


@pytest.mark.parametrize("qasm", ["qubit[1] q; x q[0];", "qubit[1] q; h q[0]; t q[0]; sx q[0]; rz(0.3) q[0];"])
def test_eo_single_qubit_circuits(qasm):
    r = qd.simulate(qd.Simulation.for_circuit(qd.lattice.chain(3, magnetic_field=(0, 0, 0.3)), qasm,
                                              encoding="eo", points=2,
                                              observables=[ob.singlet_probability("d0", "d1", name="P0")]))
    assert 1 - r.circuit_fidelity < 1e-8
    assert r.circuit_leakage < 1e-8


def test_eo_is_hurt_by_zeeman_gradients():
    sim = qd.Simulation.for_circuit(gradient_chain(3, 2e-5), "qubit[1] q; h q[0]; t q[0]; h q[0];",
                                    encoding="eo", points=2)
    r = qd.simulate(sim)
    assert r.circuit_leakage > 1e-3 and r.circuit_fidelity < 0.9


def test_stored_eo_sequence_is_leakage_free_gauge_independent_and_cz_class():
    """Independent check in the full 64-dimensional space, for both gauge sectors."""
    from qdraw.circuits import eo_cz_sequence, eo_sequence_unitary
    from qdraw.pauli import PauliSum
    pairs, areas, depth, *_ = eo_cz_sequence()
    u = eo_sequence_unitary(pairs, areas)
    e_dn = get_encoding("eo").logical()
    s_plus = sum((PauliSum({((k, "X"),): 0.5, ((k, "Y"),): 0.5j}) for k in range(3)), PauliSum()).to_dense(3)
    e_up = s_plus @ e_dn
    ud, du = np.kron(e_up, e_dn), np.kron(e_dn, e_up)
    codes = {"singlet": (ud - du) / np.sqrt(2), "triplet0": (ud + du) / np.sqrt(2),
             "triplet-": np.kron(e_dn, e_dn), "triplet+": np.kron(e_up, e_up)}
    act = {name: c.conj().T @ u @ c for name, c in codes.items()}
    for name, g in act.items():                           # no leakage out of any gauge sector
        assert np.allclose(g.conj().T @ g, np.eye(4), atol=1e-12), name
    assert np.allclose(codes["singlet"].conj().T @ u @ codes["triplet0"], 0, atol=1e-12)
    triplet = act["triplet-"]
    for name, g in act.items():                           # same logical action in every gauge sector
        k = g @ triplet.conj().T
        assert np.allclose(k, k[0, 0] * np.eye(4), atol=1e-7), name
    q = np.array([[1, 0, 0, 1j], [0, 1j, 1, 0], [0, 1j, -1, 0], [1, 0, 0, -1j]]) / np.sqrt(2)
    ub = q.conj().T @ triplet @ q
    m = ub.T @ ub
    g1 = np.trace(m) ** 2 / (16 * np.linalg.det(triplet))
    g2 = (np.trace(m) ** 2 - np.trace(m @ m)) / (4 * np.linalg.det(triplet))
    assert abs(g1) < 1e-10 and abs(g2 - 1) < 1e-10     # Makhlin invariants of CZ / CNOT
    assert depth <= 17


@pytest.mark.parametrize("qasm", ["qubit[2] q; h q[0]; cx q[0], q[1];",
                                  "qubit[2] q; ry(0.7) q[0]; h q[1]; cp(pi/3) q[0], q[1]; t q[0];"])
def test_eo_two_qubit_circuits(qasm):
    r = qd.simulate(qd.Simulation.for_circuit(qd.lattice.chain(6, magnetic_field=(0, 0, 0.3)), qasm,
                                              encoding="eo", points=2))
    assert 1 - r.circuit_fidelity < 1e-8
    assert r.circuit_leakage < 1e-8


def test_eo_two_qubit_orientation():
    dev = qd.lattice.chain(6, magnetic_field=(0, 0, 0.3))
    reversed_order = [["d3", "d4", "d5"], ["d0", "d1", "d2"]]       # B's last dot couples to A's first
    r = qd.simulate(qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cz q[0], q[1]; h q[1];", encoding="eo",
                                              qubits=reversed_order, points=2))
    assert 1 - r.circuit_fidelity < 1e-8
    also_valid = [["d2", "d1", "d0"], ["d5", "d4", "d3"]]          # the line d5 d4 d3 - d2 d1 d0
    assert qd.Simulation.for_circuit(dev, "qubit[2] q; cz q[0], q[1];", encoding="eo", qubits=also_valid)
    with pytest.raises(ValueError, match="last dot of one qubit"):
        qd.Simulation.for_circuit(dev, "qubit[2] q; cz q[0], q[1];", encoding="eo",
                                  qubits=[["d0", "d1", "d2"], ["d5", "d4", "d3"]])


def test_eo_trivial_cphase_is_dropped():
    comp = qd.Simulation.for_circuit(qd.lattice.chain(6, magnetic_field=(0, 0, 0.3)), "qubit[2] q; cp(2*pi) q[0], q[1];",
                                     encoding="eo").compiled()
    assert comp.n_exchange_pulses == 0


def test_encoding_assignment_errors():
    with pytest.raises(ValueError, match="exactly 2"):
        qd.Simulation.for_circuit(gradient_chain(4), "qubit[1] q; h q[0];", encoding="st", qubits=[["d0"]])
    with pytest.raises(ValueError, match="need 6 dots"):
        qd.Simulation.for_circuit(qd.lattice.chain(4), "qubit[2] q; h q[0];", encoding="eo")


# -- standard charge noise ------------------------------------------------------------------

def test_charge_noise_amplitude_and_sites():
    assert qd.ChargeNoise(1.0).amplitude == pytest.approx(1.0)           # alpha = 1: A = S(1 Hz)
    assert qd.ChargeNoise(2.0, exponent=2.0).amplitude == pytest.approx(4.0 * 1e9 * 1e-18)
    dev = qd.lattice.chain(3)
    dev.dots[1].charge_sensitivity = 1e-4
    dev.couplings[0].charge_sensitivity = 0.01
    sites = qd.ChargeNoise(1.0).sites(dev)
    assert [(k, s) for k, _, _, s in sites] == [("dot", 1e-4), ("coupling", 0.01)]
    assert np.allclose(sites[1][2], (50.0, 0.0))                        # coupling noise at the midpoint


def test_charge_noise_scales_through_sensitivities():
    dev = qd.lattice.chain(2, J=0.01)
    dev.dots[0].charge_sensitivity = 2e-4
    dev.couplings[0].charge_sensitivity = 0.03
    src = qd.ChargeNoise(1.5, f_min=1e-6, f_max=1e-2, correlation_length=1e12)  # effectively fully correlated
    r = qd.NoiseModel([src], realizations=1).sample_realizations(dev, np.random.default_rng(0), 200.0)[0]
    t = np.linspace(0, 200, 41)
    f_trace, j_trace = r.frequency_traces["d0"](t), r.exchange_traces[("d0", "d1")](t)
    assert "d1" not in r.frequency_traces
    eps_dot, eps_bond = f_trace / 2e-4, j_trace / 0.03                         # same eps(t), different sensitivity
    assert np.max(abs(eps_dot - eps_bond)) < 1e-4 * np.max(abs(eps_bond))   # vs the scale: eps crosses zero


def test_charge_noise_variance_matches_spec():
    dev = qd.lattice.chain(1)
    dev.dots[0].charge_sensitivity = 1.0
    src = qd.ChargeNoise(0.8, f_min=1e-6, f_max=1e-2)
    rng = np.random.default_rng(1)
    vals = [r.frequency_traces["d0"](50.0)
            for r in qd.NoiseModel([src], realizations=20000).sample_realizations(dev, rng, 100.0)]
    expected = 0.8 ** 2 * np.log(1e-2 / 1e-6)                             # ueV^2, then x (1 GHz/ueV)^2
    assert np.var(vals) == pytest.approx(expected, rel=0.03)


def test_charge_noise_degrades_st_and_round_trips():
    dev = gradient_chain(4)
    for c in dev.couplings:
        c.charge_sensitivity = 0.05
    for d in dev.dots:
        d.charge_sensitivity = 5e-5
    noise = qd.NoiseModel([qd.ChargeNoise(1.0, correlation_length=200.0)], realizations=3, seed=2)
    sim = qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cx q[0], q[1];", encoding="st", points=2,
                                    noise=noise)
    doc = json.loads(sim.to_json())
    qd.validate_document(doc)
    again = qd.Simulation.from_dict(doc)
    assert again.to_dict() == sim.to_dict()
    r1, r2 = qd.simulate(sim), qd.simulate(again)
    assert r1.circuit_fidelity == pytest.approx(r2.circuit_fidelity, abs=1e-12)
    assert r1.circuit_fidelity < 0.9999


def test_all_encodings_registered():
    assert sorted(ENCODINGS) == ["eo", "ld", "st"]
