"""Single-spin physics and the Hamiltonian, checked against independent references.

Each expected value comes from a textbook formula or from matrices built here with numpy from the
documented model, never from qdraw itself:

    H = sum_k (g_k^T B_k) . S_k mu_B/h + df_k S_z,k + sum_ij J_ij (S_i . S_j - 1/4) + D_ij . (S_i x S_j)
    lab-frame drive: 2 |w| Omega(t) cos(2 pi f t + phi + arg w) S_x,   d psi/dt = -2 pi i H psi
"""

from functools import reduce

import numpy as np
import pytest
from scipy.constants import physical_constants
from scipy.integrate import solve_ivp
from scipy.linalg import expm

import qdraw as qd
from qdraw import observables as ob
from qdraw.hamiltonian import build_hamiltonian
from qdraw.units import MU_B_OVER_H

# spin operators in the basis order (|down>, |up>) used throughout qdraw
SX = np.array([[0, 1], [1, 0]], complex) / 2
SY = np.array([[0, 1j], [-1j, 0]], complex) / 2
SZ = np.diag([-0.5, 0.5]).astype(complex)
S = (SX, SY, SZ)


def embed(op, k, n):
    return reduce(np.kron, [op if j == k else np.eye(2) for j in range(n)])


def bloch(psi):
    return np.real([psi.conj() @ s @ psi for s in S])


def reference_hamiltonian(dev):
    """The documented lab-frame model, built from Kronecker products."""
    n = dev.n_sites
    ops = [[embed(s, k, n) for s in S] for k in range(n)]
    h = np.zeros((2 ** n, 2 ** n), complex)
    for k, dot in enumerate(dev.dots):
        b = np.asarray(dev.magnetic_field) + np.asarray(dot.local_field)
        v = MU_B_OVER_H * (b @ dot.g_tensor())                         # B^T g
        v[2] += dot.frequency_offset
        h += sum(v[a] * ops[k][a] for a in range(3))
    for c in dev.couplings:
        i, j = dev.index(c.dots[0]), dev.index(c.dots[1])
        si, sj = ops[i], ops[j]
        h += c.J * (sum(si[a] @ sj[a] for a in range(3)) - np.eye(2 ** n) / 4)
        cross = [si[1] @ sj[2] - si[2] @ sj[1], si[2] @ sj[0] - si[0] @ sj[2], si[0] @ sj[1] - si[1] @ sj[0]]
        h += sum(d * x for d, x in zip(c.dm_vector, cross))
    return h


def random_device(seed):
    rng = np.random.default_rng(seed)
    dots = [qd.Dot(f"d{k}", (100.0 * k, 0.0), g=tuple(map(tuple, 2 * np.eye(3) + 0.3 * rng.normal(size=(3, 3)))),
                   local_field=tuple(0.01 * rng.normal(size=3)), frequency_offset=0.01 * rng.normal())
            for k in range(3)]
    couplings = [qd.Coupling(("d0", "d1"), J=0.02, dm_vector=(0.003, -0.002, 0.004)),
                 qd.Coupling(("d2", "d1"), J=0.015, dm_vector=(-0.001, 0.005, 0.002)),   # reversed order
                 qd.Coupling(("d0", "d2"), J=0.004)]
    return qd.Device(dots, couplings, magnetic_field=(0.01, -0.02, 0.05))


def test_bohr_magneton_matches_codata():
    mu_b_hz_per_t = physical_constants["Bohr magneton in Hz/T"][0]
    assert MU_B_OVER_H == pytest.approx(mu_b_hz_per_t / 1e9, rel=2e-9)          # CODATA 2018 and 2022 both pass
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    assert dev.larmor_frequencies()[0] == pytest.approx(2 * 0.3 * mu_b_hz_per_t / 1e9, rel=2e-9)  # 8.398 GHz


@pytest.mark.parametrize("seed", [0, 1])
def test_hamiltonian_matches_an_independent_construction(seed):
    """Non-symmetric g-tensors, local fields, offsets, exchange and DM (one pair in reversed order)."""
    dev = random_device(seed)
    assert np.allclose(build_hamiltonian(dev).static.to_dense(3), reference_hamiltonian(dev), atol=1e-12)


def test_evolution_matches_the_matrix_exponential():
    dev = random_device(2)
    h = reference_hamiltonian(dev)
    psi0 = qd.ProductState("u+r").vector(dev)
    for t in (3.7, 41.0):
        res = qd.simulate(qd.Simulation(dev, qd.ProductState("u+r"), [0.0, t]))
        expected = expm(-2j * np.pi * h * t) @ psi0
        assert abs(np.vdot(expected, res.final_state)) ** 2 > 1 - 1e-10


@pytest.mark.parametrize("g", [((2.0, 0.1, 0.0), (0.0, 1.6, 0.0), (0.3, 0.0, 1.2)), -0.44])
def test_larmor_precession_about_the_effective_field(g):
    """<S>(t) rotates right-handedly about n = g^T B / |g^T B| at |g^T B| mu_B / h."""
    dev = qd.Device([qd.Dot("d0", g=g)], magnetic_field=(0.02, 0.01, 0.03))
    h_vec = MU_B_OVER_H * (np.asarray(dev.magnetic_field) @ dev.dots[0].g_tensor())
    f, n = np.linalg.norm(h_vec), h_vec / np.linalg.norm(h_vec)
    s0 = np.array([0.5, 0.0, 0.0])                                      # state "+"
    times = np.linspace(0, 3, 13)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("+"), times,
                                    observables=[ob.spin("d0", a) for a in "xyz"]))
    for k, t in enumerate(times):
        a = 2 * np.pi * f * t
        expected = n * (n @ s0) + (s0 - n * (n @ s0)) * np.cos(a) + np.cross(n, s0) * np.sin(a)
        got = [res[f"s{a_}[d0]"][k] for a_ in "xyz"]
        assert np.allclose(got, expected, atol=1e-8)


def test_lab_frame_drive_matches_an_independent_integration():
    """Complex crosstalk weight, drive phase, detuning and a trapezoid envelope, against solve_ivp."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.04))             # f = 1.12 GHz
    f = float(dev.larmor_frequencies()[0])
    w, phi, fd, peak = 0.7 * np.exp(0.4j), 0.3, f + 0.004, 0.03
    wave = [qd.Ramp(10, 0, peak), qd.Constant(20, peak), qd.Ramp(10, peak, 0)]
    sch = qd.Schedule().add(qd.Drive({"d0": w}, fd, wave, phase=phi, t0=5.0))

    def omega(t):
        tau = t - 5.0
        return np.interp(tau, [0, 10, 30, 40], [0, peak, peak, 0], left=0, right=0)

    def rhs(t, y):
        h = f * SZ + 2 * abs(w) * omega(t) * np.cos(2 * np.pi * fd * t + phi + np.angle(w)) * SX
        return -2j * np.pi * h @ y

    times = np.array([0, 15, 30, 45, 50])
    ref = solve_ivp(rhs, (0, 50), np.array([1, 0], complex), t_eval=times, rtol=1e-11, atol=1e-12,
                    max_step=0.02)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), times, sch,
                                    observables=[ob.spin("d0", a) for a in "xyz"]))
    for k in range(len(times)):
        got = [res[f"s{a}[d0]"][k] for a in "xyz"]
        assert np.allclose(got, bloch(ref.y[:, k]), atol=1e-7)
    assert res["sz[d0]"][-1] > -0.45                                    # the drive did something


@pytest.mark.parametrize("g", [2.0, -0.44])
@pytest.mark.parametrize("detuning", [0.0, 0.003, -0.007])
def test_off_resonant_rabi_formula(g, detuning):
    """P_flip(t) = W^2/(W^2 + D^2) sin^2(pi sqrt(W^2 + D^2) t)."""
    dev = qd.lattice.chain(1, g=g, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    omega = 0.005
    times = np.linspace(0, 300, 31)
    sch = qd.Schedule().add(qd.Drive("d0", f - detuning, qd.Constant(300, omega)))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), times, sch, frame=qd.qubit_frame(dev),
                                    observables=[ob.up_probability("d0")]))
    w2 = omega ** 2 + detuning ** 2
    assert np.allclose(res["P_up[d0]"], omega ** 2 / w2 * np.sin(np.pi * np.sqrt(w2) * times) ** 2, atol=1e-8)


SHAPES = {  # each shape at unit scale s
    "constant": lambda s: qd.Constant(40, s),
    "ramp": lambda s: qd.Ramp(40, 0.2 * s, s),
    "hann": lambda s: qd.Hann(40, s),
    "gaussian": lambda s: qd.Gaussian(40, s, 8),
    "samples": lambda s: qd.Samples(5.0, tuple(s * v for v in (0.1, 0.5, 1.0, 0.8, 0.4, 0.3, 0.9, 0.2))),
}


@pytest.mark.parametrize("shape", SHAPES)
@pytest.mark.parametrize("theta", [np.pi / 2, np.pi, 1.5 * np.pi])
def test_rotation_angle_is_two_pi_times_the_area(shape, theta):
    seg = SHAPES[shape](1.0)
    tau = np.linspace(0, seg.duration, 400001)[:-1]                  # samples are piecewise constant
    assert seg.area() == pytest.approx(np.mean(seg.evaluate(tau)) * seg.duration, rel=1e-5)
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    scaled = SHAPES[shape](theta / (2 * np.pi * seg.area()))
    sch = qd.Schedule().add(qd.Drive("d0", f, scaled))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), [seg.duration], sch, frame=qd.qubit_frame(dev),
                                    observables=[ob.up_probability("d0")]))
    assert res["P_up[d0]"][0] == pytest.approx(np.sin(theta / 2) ** 2, abs=1e-8)


@pytest.mark.parametrize("g", [2.0, -0.44])
@pytest.mark.parametrize("phase,weight", [(0.0, 1.0), (np.pi / 2, 1.0), (0.4, np.exp(0.9j)), (-2.0, 1j)])
def test_drive_phase_sets_the_rotation_axis(g, phase, weight):
    """A resonant pi/2 pulse rotates -z about n = (cos a, sgn(f) sin a, 0), a = phase + arg w:
    <S> ends at (-sgn(f) sin a, cos a, 0)/2 ... rotated as a right-handed rotation."""
    dev = qd.lattice.chain(1, g=g, magnetic_field=(0, 0, 0.3))
    fs = float(dev.zeeman_frequencies()[0])
    sch = qd.Schedule().add(qd.Drive({"d0": weight}, abs(fs), qd.Constant(25, 0.01 / abs(weight)), phase=phase))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), [25.0], sch, frame=qd.qubit_frame(dev),
                                    observables=[ob.spin("d0", a) for a in "xyz"]))
    a = phase + np.angle(weight)
    n = np.array([np.cos(a), np.sign(fs) * np.sin(a), 0.0])
    expected = np.cross(n, [0, 0, -0.5])                               # pi/2 about n applied to (0, 0, -1/2)
    assert np.allclose([res[f"s{c}[d0]"][0] for c in "xyz"], expected, atol=1e-9)


def test_free_precession_under_a_detuning_pulse():
    """Ramsey with ideal pulses: a detuning df between them precesses the spin by 2 pi df tau about +z,
    so <S_x> = -sin(2 pi df tau)/2 before the second pulse and P_up = cos^2(pi df tau) after it."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    for df, tau in [(0.004, 30.0), (-0.0025, 70.0), (0.011, 55.0)]:
        sch = (qd.Schedule().add(qd.Drive("d0", f, qd.Constant(5, 0.05)))
               .add(qd.Detuning("d0", qd.Constant(tau, df), t0=5.0))
               .add(qd.Drive("d0", f, qd.Constant(5, 0.05), t0=5.0 + tau)))
        res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), [5.0 + tau, 10.0 + tau], sch,
                                        frame=qd.qubit_frame(dev),
                                        observables=[ob.spin("d0", "x"), ob.up_probability("d0")]))
        assert res["sx[d0]"][0] == pytest.approx(-0.5 * np.sin(2 * np.pi * df * tau), abs=1e-9)
        assert res["P_up[d0]"][1] == pytest.approx(np.cos(np.pi * df * tau) ** 2, abs=1e-9)


@pytest.mark.parametrize("p_target", [0.3, 0.7])
def test_landau_zener_transition_probability(p_target):
    """Sweeping the detuning linearly through resonance at rate r (GHz/ns) under a drive W leaves the spin
    in its bare state with probability exp(-pi^2 W^2 / r). The drive is ramped on and off while far
    detuned, which removes the finite-sweep corrections of order W/span that a sudden switch-on adds."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    omega, span = 0.004, 0.2
    rate = np.pi ** 2 * omega ** 2 / -np.log(p_target)
    T = 2 * span / rate
    wave = [qd.Ramp(T / 4, 0, omega), qd.Constant(T / 2, omega), qd.Ramp(T / 4, omega, 0)]
    sch = qd.Schedule().add(qd.Drive("d0", f, wave)).add(qd.Detuning("d0", qd.Ramp(T, -span, span)))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), [T], sch, frame=qd.qubit_frame(dev),
                                    observables=[ob.up_probability("d0")]))
    assert 1 - res["P_up[d0]"][0] == pytest.approx(p_target, abs=1e-3)
