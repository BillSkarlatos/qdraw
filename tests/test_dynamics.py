from functools import reduce

import numpy as np
import pytest
from scipy.linalg import expm

import qdraw as ds
from qdraw import observables as ob
from qdraw.units import TWO_PI

# spin operators in the computational ordering (|down>, |up>)
SX = np.array([[0, 1], [1, 0]]) / 2
SY = np.array([[0, 1j], [-1j, 0]]) / 2
SZ = np.diag([-0.5, 0.5])


def embed(op, k, n):
    return reduce(np.kron, [op if j == k else np.eye(2) for j in range(n)])


def test_static_exchange_swap_oscillation():
    J = 0.01
    t = np.linspace(0, 150, 31)
    sim = ds.Simulation(ds.lattice.chain(2, J=J), ds.ProductState("ud"), t,
                        observables=[ob.projector({"d0": "u", "d1": "d"})])
    assert np.allclose(ds.simulate(sim)["P[ud]"], np.cos(np.pi * J * t) ** 2, atol=1e-12)


def test_exchange_pulse_swap_with_breakpoints():
    J = 0.02
    t_swap = 1 / (2 * J)
    sch = ds.Schedule().add(ds.ExchangePulse(("d0", "d1"), ds.Constant(t_swap, J), t0=10.0))
    times = np.array([0, 5, 10, 10 + t_swap / 2, 10 + t_swap, 40 + t_swap])
    sim = ds.Simulation(ds.lattice.chain(2), ds.ProductState("ud"), times, sch,
                        observables=[ob.projector({"d0": "d", "d1": "u"})])
    p = ds.simulate(sim)["P[du]"]
    assert np.allclose(p, [0, 0, 0, 0.5, 1, 1], atol=1e-8)


def test_gaussian_pi_pulse_from_area():
    dev = ds.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    seg = ds.Gaussian(60, 1.0, 10)
    seg = ds.Gaussian(60, 0.5 / seg.area(), 10)  # rotation angle = 2 pi * area = pi
    sch = ds.Schedule().add(ds.Drive("d0", f, seg))
    sim = ds.Simulation(dev, ds.ProductState("u"), [60.0], sch, frame=ds.RotatingFrame(f),
                        observables=[ob.up_probability("d0")])
    assert ds.simulate(sim)["P_up[d0]"][0] < 1e-9


def test_heisenberg_chain_against_brute_force():
    rng = np.random.default_rng(3)
    n = 5
    js = rng.uniform(0.005, 0.02, n - 1)
    dev = ds.lattice.from_edges({f"d{k}": (100.0 * k, 0) for k in range(n)},
                                [(f"d{k}", f"d{k + 1}") for k in range(n - 1)], js,
                                magnetic_field=(0, 0, 0.01))
    ds.lattice.set_field_gradient(dev, (0, 0, 2e-5))
    times = np.linspace(0, 200, 9)
    obs = [ob.spin(d) for d in dev.dot_ids]
    res = ds.simulate(ds.Simulation(dev, ds.ProductState("udud+"), times, observables=obs))

    h = np.zeros((2 ** n, 2 ** n), complex)
    for k, dot in enumerate(dev.dots):
        fz = dot.zeeman_vector(dev.magnetic_field)[2]
        h += fz * embed(SZ, k, n)
    for k, j in enumerate(js):
        for s in (SX, SY, SZ):
            h += j * embed(s, k, n) @ embed(s, k + 1, n)
    up, dn, plus = np.array([0, 1]), np.array([1, 0]), np.array([1, 1]) / np.sqrt(2)
    psi0 = reduce(np.kron, [up, dn, up, dn, plus])
    for ti, t in enumerate(times):
        psi = expm(-1j * TWO_PI * h * t) @ psi0
        for k, o in enumerate(obs):
            expected = np.real(psi.conj() @ embed(SZ, k, n) @ psi)
            assert res[o.name][ti] == pytest.approx(expected, abs=1e-10)


def test_total_sz_conserved_under_exchange_pulses():
    dev = ds.lattice.ladder(3, J_leg=0.01, J_rung=0.005, magnetic_field=(0, 0, 0.1))
    ds.lattice.set_field_gradient(dev, (0, 0, 1e-4))
    f = float(np.mean(dev.larmor_frequencies()))
    sch = ds.Schedule().add(ds.ExchangePulse(("d0_1", "d1_1"), ds.Hann(50, 0.03), t0=20))
    sim = ds.Simulation(dev, ds.ProductState("ududdu"), np.linspace(0, 100, 11), sch,
                        frame=ds.RotatingFrame(f), observables=[ob.total_spin_z(dev)])
    assert np.allclose(ds.simulate(sim)["sz_total"], 0.0, atol=1e-9)


def test_solver_paths_agree():
    """Dense vs sparse ODE, and eigendecomposition vs expm_multiply."""
    dev = ds.lattice.square(2, 2, J=0.01, magnetic_field=(0, 0, 0.02))
    ds.lattice.set_field_gradient(dev, (0, 0, 5e-5))
    f = float(dev.larmor_frequencies()[0])
    obs = [ob.spin(d) for d in dev.dot_ids] + [ob.singlet_probability("d0_0", "d0_1")]
    times = np.linspace(0, 60, 7)
    static = ds.Simulation(dev, ds.SingletPairs([("d0_0", "d0_1")], others="+"), times, observables=obs)
    a = ds.simulate(static, ds.ScipyBackend())
    b = ds.simulate(static, ds.ScipyBackend(eig_max_dim=1, dense_max_dim=1))
    driven = ds.Simulation(dev, ds.ProductState("uudd"), times,
                           ds.Schedule().add(ds.Drive("d0_0", f, ds.Constant(60, 0.01))),
                           observables=obs)
    c = ds.simulate(driven, ds.ScipyBackend())
    d = ds.simulate(driven, ds.ScipyBackend(dense_max_dim=1))
    for o in obs:
        assert np.allclose(a[o.name], b[o.name], atol=1e-9)
        assert np.allclose(c[o.name], d[o.name], atol=1e-8)
