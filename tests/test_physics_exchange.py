"""Exchange and many-body physics against analytic results.

Exchange is H_J = J (S_i . S_j - 1/4): on {|ud>, |du>} it is -J/2 on the diagonal and J/2 off it,
on the triplets 0. Expected values come from closed-form solutions of that model.
"""

from functools import reduce
from itertools import product

import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob
from qdraw.hamiltonian import build_hamiltonian

SX = np.array([[0, 1], [1, 0]], complex) / 2
SY = np.array([[0, 1j], [-1j, 0]], complex) / 2
SZ = np.diag([-0.5, 0.5]).astype(complex)


def embed(op, k, n):
    return reduce(np.kron, [op if j == k else np.eye(2) for j in range(n)])


def pair(df=0.0, J=0.0, dm=(0, 0, 0)):
    """Two dots in the lab frame with Zeeman frequencies +df/2 and -df/2 (no field, offsets only)."""
    return qd.Device([qd.Dot("d0", frequency_offset=df / 2), qd.Dot("d1", (100, 0), frequency_offset=-df / 2)],
                     [qd.Coupling(("d0", "d1"), J=J, dm_vector=dm)])


def spectrum(dev):
    return np.sort(np.linalg.eigvalsh(build_hamiltonian(dev).static.to_dense(dev.n_sites)))


@pytest.mark.parametrize("df", [0.0, 0.01, 0.03])
def test_swap_oscillation_with_a_zeeman_difference(df):
    """P(ud -> du) = J^2/(J^2 + dEz^2) sin^2(pi sqrt(J^2 + dEz^2) t)."""
    J = 0.01
    t = np.linspace(0, 200, 41)
    res = qd.simulate(qd.Simulation(pair(df, J), qd.ProductState("ud"), t,
                                    observables=[ob.projector({"d0": "d", "d1": "u"})]))
    w2 = J ** 2 + df ** 2
    assert np.allclose(res["P[du]"], J ** 2 / w2 * np.sin(np.pi * np.sqrt(w2) * t) ** 2, atol=1e-9)


@pytest.mark.parametrize("J", [0.0, 0.004, 0.015])
def test_singlet_triplet_precession(J):
    """In {S, T0} the Zeeman difference couples S and T0 by dEz/2 and exchange lowers S by J:
    P_S(t) = 1 - dEz^2/(dEz^2 + J^2) sin^2(pi sqrt(dEz^2 + J^2) t)."""
    df = 0.008
    t = np.linspace(0, 300, 31)
    res = qd.simulate(qd.Simulation(pair(df, J), qd.SingletPairs([("d0", "d1")]), t,
                                    observables=[ob.singlet_probability("d0", "d1")]))
    w2 = df ** 2 + J ** 2
    assert np.allclose(res["P_singlet[d0,d1]"], 1 - df ** 2 / w2 * np.sin(np.pi * np.sqrt(w2) * t) ** 2,
                       atol=1e-9)


@pytest.mark.parametrize("J,D", [(0.0, 0.01), (0.01, 0.006)])
def test_dm_interaction_rotates_the_exchange_axis(J, D):
    """D_z (S_1 x S_2)_z couples |ud> and |du> by -i D/2, so with exchange the flip-flop amplitude is
    (J - iD)/2 and P(ud -> du) = sin^2(pi sqrt(J^2 + D^2) t)."""
    t = np.linspace(0, 150, 31)
    res = qd.simulate(qd.Simulation(pair(0.0, J, (0, 0, D)), qd.ProductState("ud"), t,
                                    observables=[ob.projector({"d0": "d", "d1": "u"})]))
    assert np.allclose(res["P[du]"], np.sin(np.pi * np.hypot(J, D) * t) ** 2, atol=1e-9)


def test_ising_limit_phases():
    """With dEz >> J the flip-flops are suppressed and the two-spin phases follow J S_z S_z - J/4:
    |uu> and |dd> keep their phase, |ud> and |du> gain exp(+i pi J t) relative to them (energy -J/2)."""
    J, df, t = 0.001, 0.5, 250.0
    dev = pair(df, J)
    psi0 = qd.ProductState("++").vector(dev)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("++"), [0.0, t], frame=qd.qubit_frame(dev)))
    psi = res.final_state / res.final_state[0] * abs(res.final_state[0])
    expected = psi0 * np.exp(1j * np.pi * J * t * np.array([0, 1, 1, 0]))   # order dd, du, ud, uu
    assert abs(np.vdot(expected, psi)) ** 2 > 1 - 4 * (J / df) ** 2


def test_two_three_and_four_spin_spectra():
    """Dimer: singlet -J, triplet 0. Triangle (all J): 4 x -3J/2, 4 x 0.
    Four-spin ring: J/2 [S(S+1) - Sa(Sa+1) - Sb(Sb+1)] - J with Sa, Sb the diagonal-pair spins."""
    J = 0.01
    assert np.allclose(spectrum(qd.lattice.chain(2, J=J)), [-J, 0, 0, 0], atol=1e-14)
    tri = qd.lattice.from_edges({"a": (0, 0), "b": (100, 0), "c": (50, 87)}, [("a", "b"), ("b", "c"), ("c", "a")], J)
    assert np.allclose(spectrum(tri), [-1.5 * J] * 4 + [0.0] * 4, atol=1e-14)
    ring = []
    for sa, sb in product((0, 1), repeat=2):
        for s in range(abs(sa - sb), sa + sb + 1):
            ring += [J / 2 * (s * (s + 1) - sa * (sa + 1) - sb * (sb + 1)) - J] * (2 * s + 1)
    assert np.allclose(spectrum(qd.lattice.chain(4, J=J, periodic=True)), sorted(ring), atol=1e-14)
    assert min(ring) == -3 * J


def test_perfect_state_transfer_in_an_engineered_chain():
    """Couplings J_n = 2 lam sqrt(n (N - n)) make the one-magnon hopping 2 lam J_x of a spin (N-1)/2, so a
    flipped spin moves from one end to the other at t = 1/(4 lam). Heisenberg exchange also shifts each
    site by -(J_left + J_right)/2; offsets of +(J_left + J_right)/2 cancel that. Without them the transfer
    is imperfect, which shows the diagonal part of the exchange is there."""
    N, lam = 6, 0.002
    js = [2 * lam * np.sqrt(n * (N - n)) for n in range(1, N)]
    shift = [((js[k - 1] if k > 0 else 0) + (js[k] if k < N - 1 else 0)) / 2 for k in range(N)]
    t = 1 / (4 * lam)

    def run(offsets):
        dots = [qd.Dot(f"d{k}", (100.0 * k, 0), frequency_offset=o) for k, o in enumerate(offsets)]
        cps = [qd.Coupling((f"d{k}", f"d{k + 1}"), J=j) for k, j in enumerate(js)]
        res = qd.simulate(qd.Simulation(qd.Device(dots, cps), qd.ProductState("u" + "d" * (N - 1)), [t],
                                        observables=[ob.up_probability(f"d{N - 1}")]))
        return res[f"P_up[d{N - 1}]"][0]

    assert run(shift) > 1 - 1e-9
    assert run([0.0] * N) < 0.95


def random_graph(seed, n=5, gradient=False, dm=False):
    rng = np.random.default_rng(seed)
    dots = [qd.Dot(f"d{k}", (100.0 * k, 0), frequency_offset=(0.01 * rng.normal() if gradient else 0.0))
            for k in range(n)]
    edges = [(a, b) for a in range(n) for b in range(a + 1, n) if rng.random() < 0.6] + [(0, n - 1)]
    cps = [qd.Coupling((f"d{a}", f"d{b}"), J=rng.uniform(0.002, 0.02),
                       dm_vector=(0, 0, 0.004 * rng.normal()) if dm else (0, 0, 0)) for a, b in set(edges)]
    return qd.Device(dots, cps, magnetic_field=(0, 0, 0.002))


def total_spin_squared(dev, psi):
    n = dev.n_sites
    s = [sum(embed(op, k, n) for k in range(n)) for op in (SX, SY, SZ)]
    return float(np.real(psi.conj() @ sum(x @ x for x in s) @ psi))


@pytest.mark.parametrize("gradient,dm,s2_conserved", [(False, False, True), (True, False, False),
                                                      (False, True, False)])
def test_conservation_laws(gradient, dm, s2_conserved):
    """Isotropic exchange in a uniform field conserves S_z, S^2 and energy. A field gradient or a
    DM term breaks S^2 but keeps S_z and energy."""
    dev = random_graph(4, gradient=gradient, dm=dm)
    state = qd.ProductState("+ru-d")
    h = build_hamiltonian(dev).static.to_dense(dev.n_sites)
    psi0 = state.vector(dev)
    sz = sum(embed(SZ, k, dev.n_sites) for k in range(dev.n_sites))
    res = qd.simulate(qd.Simulation(dev, state, [0.0, 400.0]))
    psi = res.final_state
    assert np.linalg.norm(psi) == pytest.approx(1.0, abs=1e-10)
    for op in (h, sz):
        assert np.real(psi.conj() @ op @ psi) == pytest.approx(np.real(psi0.conj() @ op @ psi0), abs=1e-9)
    changed = abs(total_spin_squared(dev, psi) - total_spin_squared(dev, psi0))
    assert (changed < 1e-9) if s2_conserved else (changed > 1e-3)


def test_singlet_and_correlation_observables_match_their_definitions():
    rng = np.random.default_rng(7)
    dev = qd.lattice.chain(3)
    amps = rng.normal(size=8) + 1j * rng.normal(size=8)
    psi = amps / np.linalg.norm(amps)
    obs = [ob.singlet_probability("d0", "d2"), ob.spin_correlation("d1", "d2"), ob.total_spin_z(dev),
           ob.projector({"d0": "u", "d2": "d"})]
    res = qd.simulate(qd.Simulation(dev, qd.StateVector(amps), [0.0], observables=obs))
    # singlet of (d0, d2), (|ud> - |du>)/sqrt2, times either state of d1
    s02 = np.zeros((8, 2), complex)
    for m in range(2):
        e1 = np.eye(2)[m]
        s02[:, m] = (np.kron(np.kron([0, 1], e1), [1, 0]) - np.kron(np.kron([1, 0], e1), [0, 1])) / np.sqrt(2)
    p_s = float(np.sum(abs(s02.conj().T @ psi) ** 2))
    ss12 = np.real(psi.conj() @ sum(embed(o, 1, 3) @ embed(o, 2, 3) for o in (SX, SY, SZ)) @ psi)
    sz = np.real(psi.conj() @ sum(embed(SZ, k, 3) for k in range(3)) @ psi)
    proj = np.real(psi.conj() @ reduce(np.kron, [np.diag([0, 1]), np.eye(2), np.diag([1, 0])]) @ psi)
    assert res["P_singlet[d0,d2]"][0] == pytest.approx(p_s, abs=1e-12)
    assert res["SS[d1,d2]"][0] == pytest.approx(ss12, abs=1e-12)
    assert res["sz_total"][0] == pytest.approx(sz, abs=1e-12)
    assert res["P[ud]"][0] == pytest.approx(proj, abs=1e-12)
