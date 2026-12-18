"""MPS backend: agreement with the exact backend (chains, rings, 2D lattices, trajectories),
an analytic long-chain check, and its scope."""

import numpy as np
import pytest
from scipy.linalg import expm

import qdraw as qd
from qdraw import observables as ob


def gradient_chain(n, J=0.01, gradient=2e-5):
    dev = qd.lattice.chain(n, J=J, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, gradient))
    return dev


def quench(n=6, times=None):
    """Qubit frame with a gradient: the flip-flops rotate, so H(t) is time dependent."""
    times = np.linspace(0, 200, 11) if times is None else times
    dev = gradient_chain(n)
    obs = [ob.spin(d) for d in dev.dot_ids] + [ob.spin(dev.dot_ids[1], "X"),
                                               ob.singlet_probability(dev.dot_ids[1], dev.dot_ids[2]),
                                               ob.spin_correlation(dev.dot_ids[0], dev.dot_ids[-1])]
    return qd.Simulation(dev, qd.ProductState("u+duld"[:n]), times, frame=qd.qubit_frame(dev), observables=obs)


def max_error(a, b):
    return max(np.max(np.abs(a[k] - b[k])) for k in a.expectations)


def test_matches_the_exact_backend_and_converges_at_second_order():
    sim = quench()
    exact = qd.simulate(sim)
    errors = [max_error(exact, qd.simulate(sim, qd.get_backend("mps", dt=dt, cutoff=0.0))) for dt in (0.2, 0.1, 0.05)]
    assert errors[0] / errors[1] == pytest.approx(4, rel=0.05) and errors[1] / errors[2] == pytest.approx(4, rel=0.05)
    r = qd.simulate(sim, "mps")                                        # defaults: dt 0.1 ns, cutoff 1e-14
    assert max_error(exact, r) < 1e-5
    assert abs(np.vdot(exact.final_state, r.final_state)) ** 2 > 1 - 1e-8
    assert r.metadata["mps"]["dt"] == 0.1 and r.metadata["mps"]["discarded_weight"] < 1e-8


@pytest.mark.parametrize("encoding,n,qasm,gradient", [
    ("ld", 2, "qubit[2] q; h q[0]; cx q[0], q[1];", 1e-4),
    ("st", 4, "qubit[2] q; h q[0]; cx q[0], q[1];", 5e-5),
    ("eo", 3, "qubit[1] q; h q[0]; t q[0];", 0.0),
])
def test_circuits_match_the_exact_backend(encoding, n, qasm, gradient):
    dev = qd.lattice.chain(n, magnetic_field=(0, 0, 0.3))
    if gradient:
        qd.lattice.set_field_gradient(dev, (0, 0, gradient))
    sim = qd.Simulation.for_circuit(dev, qasm, encoding=encoding, points=2)
    exact, r = qd.simulate(sim), qd.simulate(sim, "mps")
    assert abs(np.vdot(exact.final_state, r.final_state)) ** 2 > 1 - 1e-8
    assert r.circuit_fidelity == pytest.approx(exact.circuit_fidelity, abs=5e-6)


def test_noise_realizations_match_the_exact_backend():
    sim = quench(4, np.linspace(0, 100, 5))
    sim.noise = qd.NoiseModel([qd.QuasiStaticFrequency(0.002)], realizations=6, seed=3)
    exact, r = qd.simulate(sim), qd.simulate(sim, qd.get_backend("mps", dt=0.05))
    assert max_error(exact, r) < 5e-6
    assert max(np.max(np.abs(exact.std_errors[k] - r.std_errors[k])) for k in r.std_errors) < 5e-6


def test_one_flipped_spin_in_a_40_dot_chain_matches_the_analytic_solution():
    """One flip above an all-down chain stays in an n-dimensional subspace: hopping J/2 between
    neighbours and -J/2 per bond at the flipped site. Solved here independently of QDraw."""
    n, J, site = 40, 0.01, 19
    dev = qd.lattice.chain(n, J=J, magnetic_field=(0, 0, 0.3))
    times = np.linspace(0, 300, 7)
    spins = "d" * site + "u" + "d" * (n - site - 1)
    sim = qd.Simulation(dev, qd.ProductState(spins), times, frame=qd.qubit_frame(dev),
                        observables=[ob.spin(d) for d in dev.dot_ids])
    r = qd.simulate(sim, "mps")
    h = np.diag(np.full(n - 1, J / 2), 1) + np.diag(np.full(n - 1, J / 2), -1)
    h -= np.diag([J / 2 * ((k > 0) + (k < n - 1)) for k in range(n)])
    psi0 = np.eye(n)[site]
    for i, t in enumerate(times):
        p_up = np.abs(expm(-2j * np.pi * h * t) @ psi0) ** 2
        assert np.allclose([r[f"sz[d{k}]"][i] for k in range(n)], p_up - 0.5, atol=1e-5)
    assert r.final_state is None and r.metadata["mps"]["largest_bond"] == 2


def test_long_neel_quench_conserves_total_sz():
    n = 30
    dev = qd.lattice.chain(n, J=0.01, magnetic_field=(0, 0, 0.3))
    sim = qd.Simulation(dev, qd.ProductState("ud" * (n // 2)), np.linspace(0, 10, 3), frame=qd.qubit_frame(dev),
                        observables=[ob.spin(d) for d in dev.dot_ids])
    r = qd.simulate(sim, "mps")
    total = sum(r[f"sz[d{k}]"] for k in range(n))
    assert np.allclose(total, 0.0, atol=1e-10)
    assert r["sz[d0]"][-1] < 0.5 - 1e-3                              # it does evolve


def far_coupled():
    """Couplings between dots that are not neighbours in dot order, one with a DM vector."""
    pos = {f"q{k}": (100.0 * k, 0.0) for k in range(5)}
    dev = qd.lattice.from_edges(pos, [("q0", "q1"), ("q1", "q2"), ("q4", "q0"), ("q3", "q1")], [0.01, 0.008, 0.006, 0.004],
                                magnetic_field=(0, 0, 0.3))
    dev.couplings[2].dm_vector = (0.001, -0.002, 0.0015)
    qd.lattice.set_field_gradient(dev, (0, 0, 2e-5))
    return dev


@pytest.mark.parametrize("make,spins", [
    (lambda: qd.lattice.set_field_gradient(qd.lattice.chain(6, J=0.01, magnetic_field=(0, 0, 0.3), periodic=True),
                                           (0, 0, 2e-5)), "u+dudl"),
    (lambda: qd.lattice.square(2, 3, J=0.01, magnetic_field=(0, 0, 0.3)), "udu+dd"),
    (far_coupled, "u+dul"),
    (lambda: qd.lattice.from_edges({f"q{k}": (100.0 * k, 0.0) for k in range(4)},            # every pair coupled:
                                   [(f"q{a}", f"q{b}") for a in range(4) for b in range(a + 1, 4)],  # swaps over 2 dots
                                   [0.002 * (k + 1) for k in range(6)], magnetic_field=(0, 0, 0.3)), "u+rd"),
])
def test_rings_2d_lattices_and_far_couplings_use_swap_gates(make, spins):
    dev = make()
    sim = qd.Simulation(dev, qd.ProductState(spins), np.linspace(0, 150, 7), frame=qd.qubit_frame(dev),
                        observables=[ob.spin(d, a) for d in dev.dot_ids for a in "XZ"]
                        + [ob.singlet_probability(dev.dot_ids[0], dev.dot_ids[-1])])
    exact = qd.simulate(sim)
    coarse, fine = (max_error(exact, qd.simulate(sim, qd.get_backend("mps", dt=dt, cutoff=0.0))) for dt in (0.1, 0.05))
    assert fine < 3e-5 and coarse / fine == pytest.approx(4, rel=0.05)     # a wrong swap would not converge


@pytest.mark.parametrize("g", [2.0, -0.44])
def test_t1_and_tphi_trajectories_average_to_the_master_equation(g):
    dev = qd.lattice.chain(2, J=0.01, magnetic_field=(0, 0, 0.3), g=g)
    noise = qd.NoiseModel([qd.Relaxation(40.0, excited_population=0.1), qd.Dephasing(60.0)], realizations=300, seed=2)
    sim = qd.Simulation(dev, qd.ProductState("u+"), np.linspace(0, 80, 5), frame=qd.qubit_frame(dev), noise=noise,
                        observables=[ob.spin("d0"), ob.spin("d1", "X"), ob.singlet_probability("d0", "d1")])
    exact, r = qd.simulate(sim), qd.simulate(sim, qd.get_backend("mps", dt=0.2))
    assert r.metadata["n_realizations"] == 300
    for k in exact.expectations:                            # statistical agreement, plus the O(dt) jump timing
        assert np.all(np.abs(r[k] - exact[k]) <= 4 * r.std_errors[k] + 0.01), k
    assert np.trace(r.final_state).real == pytest.approx(1.0)  # trajectory-averaged density matrix


def test_scope_is_reported():
    pair = qd.lattice.chain(2, J=0.01)
    with pytest.raises(ValueError, match="trajectories"):
        qd.simulate(qd.Simulation(pair, qd.ProductState("ud"), [0, 1], noise=qd.NoiseModel([qd.Relaxation(100.0)], realizations=1)),
                    "mps")
    with pytest.raises(ValueError, match="at least 2 dots"):
        qd.simulate(qd.Simulation(qd.lattice.chain(1), qd.ProductState("u"), [0, 1]), "mps")
    long = qd.lattice.chain(22, J=0.01)
    with pytest.raises(ValueError, match="product states"):
        qd.simulate(qd.Simulation(long, qd.SingletPairs([("d0", "d1")]), [0, 1]), "mps")
