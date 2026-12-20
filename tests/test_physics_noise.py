"""Noise and gate physics against analytic results.

Classical noise: Gaussian averages and filter functions. With phase phi = 2 pi int s(t) df(t) dt and a
one-sided spectrum S(f), the coherence is exp(-2 pi^2 int S(f) |Y(f)|^2 df), where Y is the Fourier
transform of the sign function s: |Y|^2 = sin^2(pi f t)/(pi f)^2 for Ramsey over t and
16 sin^4(pi f tau)/(2 pi f)^2 for a Hahn echo with the pi pulse at tau.
Markovian noise: the optical Bloch equations. Circuits: an independent state-vector simulator.
"""

from functools import reduce

import numpy as np
import pytest
from scipy.integrate import quad

import qdraw as qd
from qdraw import observables as ob

OMEGA = 0.25                                    # 1 ns pi/2 and 2 ns pi pulses: nearly ideal


def qubit():
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    return dev, float(dev.larmor_frequencies()[0])


def pulse(f, turns, t0):
    return qd.Drive("d0", f, qd.Constant(turns / OMEGA, OMEGA), t0=t0)


def coherence(source, t_free, echo, realizations=2000, seed=5, dev=None):
    """Signed coherence after Ramsey (pi/2, t, pi/2) or Hahn echo (pi/2, t/2, pi, t/2, pi/2) from |down>:
    2<S_z> for Ramsey, -2<S_z> for the echo, and its standard error."""
    dev, f = (dev, float(dev.larmor_frequencies()[0])) if dev else qubit()
    sch = qd.Schedule().add(pulse(f, 0.25, 0))
    if echo:
        sch.add(pulse(f, 0.5, 1 + t_free / 2)).add(pulse(f, 0.25, 3 + t_free))
        end, sign = 4 + t_free, -2
    else:
        sch.add(pulse(f, 0.25, 1 + t_free))
        end, sign = 2 + t_free, 2
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), [end], sch, frame=qd.qubit_frame(dev),
                                    noise=qd.NoiseModel([source], realizations=realizations, seed=seed),
                                    observables=[ob.spin("d0")]))
    return sign * res["sz[d0]"][0], 2 * res.std_errors["sz[d0]"][0]


def filter_function_coherence(amplitude, f_min, f_max, t_free, echo):
    if echo:
        def y2(f):
            return 16 * np.sin(np.pi * f * t_free / 2) ** 4 / (2 * np.pi * f) ** 2
    else:
        def y2(f):
            return np.sin(np.pi * f * t_free) ** 2 / (np.pi * f) ** 2
    # integrate S(f) |Y|^2 df = amplitude/f |Y|^2 df over u = ln f
    chi = quad(lambda u: amplitude * y2(np.exp(u)), np.log(f_min), np.log(f_max), limit=500)[0]
    return np.exp(-2 * np.pi ** 2 * chi)


@pytest.mark.parametrize("t_free,echo", [(100, False), (200, False), (200, True), (400, True), (600, True),
                                         (1200, True)])
def test_one_over_f_decay_follows_the_filter_function(t_free, echo):
    """1/f noise with T2* ~ 300 ns. Ramsey decays fast; the echo cancels the slow part and decays only
    through the fast tail. Short echoes probe the band's top, longer ones the bulk."""
    a, f_min, f_max = 4e-8, 1e-9, 1e-3
    got, se = coherence(qd.OneOverF(a, f_min=f_min, f_max=f_max), t_free, echo)
    expected = filter_function_coherence(a, f_min, f_max, t_free, echo)
    assert abs(got - expected) < 4 * se + 1e-3


def test_echo_removes_quasistatic_noise():
    sigma = np.sqrt(2) / (2 * np.pi * 300)                              # T2* = 300 ns
    ramsey, _ = coherence(qd.QuasiStaticFrequency(sigma), 600, echo=False)
    echo, _ = coherence(qd.QuasiStaticFrequency(sigma), 1200, echo=True)
    assert ramsey == pytest.approx(np.exp(-(600 / 300) ** 2), abs=0.03)
    assert echo > 0.999                                                  # left: dephasing during 4 ns of pulses


def test_echo_does_not_refocus_markovian_dephasing():
    """Markovian dephasing has no memory, so the echo decays as exp(-t/Tphi) like a free spin."""
    tphi, t_free = 500.0, 400.0
    got, _ = coherence(qd.Dephasing(tphi), t_free, echo=True, realizations=1)
    assert got == pytest.approx(np.exp(-(t_free + 4) / tphi), abs=2e-3)


def test_quasistatic_exchange_noise_swap_error():
    """J -> J (1 + e), e ~ N(0, s^2): a SWAP pulse fails with probability <sin^2(pi e / 2)>
    = (1 - exp(-pi^2 s^2 / 2)) / 2."""
    s, J = 0.2, 0.01
    dev = qd.lattice.chain(2)
    sch = qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), qd.Constant(1 / (2 * J), J)))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("ud"), [1 / (2 * J)], sch,
                                    noise=qd.NoiseModel([qd.QuasiStaticExchange(s)], realizations=4000, seed=2),
                                    observables=[ob.projector({"d0": "u", "d1": "d"})]))
    expected = (1 - np.exp(-np.pi ** 2 * s ** 2 / 2)) / 2
    assert abs(res["P[ud]"][0] - expected) < 4 * res.std_errors["P[ud]"][0]


def test_charge_noise_reaches_exchange_and_frequency_through_the_sensitivities():
    """Slow charge noise (1 Hz - 1 kHz) is static on these time scales: sigma_eps^2 = S(1 Hz) ln(f_max/f_min).
    Through d ln J/d eps it gives the SWAP error above; through d f/d eps a Gaussian Ramsey decay."""
    sqrt_s, f_min, f_max = 1.0, 1e-9, 1e-6
    sigma_eps = sqrt_s * np.sqrt(np.log(f_max / f_min))                 # 2.63 ueV
    src = qd.ChargeNoise(sqrt_s, f_min=f_min, f_max=f_max)

    J, dlnj = 0.01, 0.05
    dev = qd.lattice.chain(2)
    dev.couplings[0].charge_sensitivity = dlnj
    sch = qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), qd.Constant(1 / (2 * J), J)))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("ud"), [1 / (2 * J)], sch,
                                    noise=qd.NoiseModel([src], realizations=4000, seed=3),
                                    observables=[ob.projector({"d0": "u", "d1": "d"})]))
    s = dlnj * sigma_eps
    assert abs(res["P[ud]"][0] - (1 - np.exp(-np.pi ** 2 * s ** 2 / 2)) / 2) < 4 * res.std_errors["P[ud]"][0]

    dfde = 2e-4                                                          # GHz per ueV
    dev, _ = qubit()
    dev.dots[0].charge_sensitivity = dfde
    for t in (300.0, 600.0):
        got, se = coherence(src, t, echo=False, dev=dev)
        assert abs(got - np.exp(-2 * np.pi ** 2 * (dfde * sigma_eps * t) ** 2)) < 4 * se + 2e-3


@pytest.mark.parametrize("detuning", [0.0, 0.002])
def test_driven_steady_state_follows_the_bloch_equations(detuning):
    """With drive w1 = 2 pi Omega, detuning D = 2 pi delta, T1 and T2 = (1/(2 T1) + 1/Tphi)^-1, and
    M0 = -1/2 (relaxation to |down>):
        M_z = M0 (1 + D^2 T2^2) / d,   |M_perp| = |M0| w1 T2 sqrt(1 + D^2 T2^2) / d,
        d = 1 + D^2 T2^2 + w1^2 T1 T2."""
    t1, tphi, omega = 200.0, 300.0, 0.002
    t2 = 1 / (1 / (2 * t1) + 1 / tphi)
    dev, f = qubit()
    sch = qd.Schedule().add(qd.Drive("d0", f - detuning, qd.Constant(4000, omega)))
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("u"), [4000.0], sch, frame=qd.qubit_frame(dev),
                                    noise=qd.NoiseModel([qd.Relaxation(t1), qd.Dephasing(tphi)]),
                                    observables=[ob.spin("d0", a) for a in "xyz"]))
    w1, d_ = 2 * np.pi * omega, 2 * np.pi * detuning
    d = 1 + (d_ * t2) ** 2 + w1 ** 2 * t1 * t2
    assert res["sz[d0]"][0] == pytest.approx(-0.5 * (1 + (d_ * t2) ** 2) / d, abs=1e-6)
    assert np.hypot(res["sx[d0]"][0], res["sy[d0]"][0]) == pytest.approx(
        0.5 * w1 * t2 * np.sqrt(1 + (d_ * t2) ** 2) / d, abs=1e-6)


# -- circuits against an independent state-vector simulator -----------------------------------------------

H = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
GATES_1Q = {
    "h": lambda: H, "x": lambda: np.array([[0, 1], [1, 0]]), "y": lambda: np.array([[0, -1j], [1j, 0]]),
    "z": lambda: np.diag([1, -1]), "s": lambda: np.diag([1, 1j]), "sdg": lambda: np.diag([1, -1j]),
    "t": lambda: np.diag([1, np.exp(1j * np.pi / 4)]),
    "sx": lambda: np.array([[1 + 1j, 1 - 1j], [1 - 1j, 1 + 1j]]) / 2,
    "rx": lambda a: np.array([[np.cos(a / 2), -1j * np.sin(a / 2)], [-1j * np.sin(a / 2), np.cos(a / 2)]]),
    "ry": lambda a: np.array([[np.cos(a / 2), -np.sin(a / 2)], [np.sin(a / 2), np.cos(a / 2)]]),
    "rz": lambda a: np.diag([np.exp(-0.5j * a), np.exp(0.5j * a)]),
}


def apply_1q(psi, u, k, n):
    return reduce(np.kron, [u if j == k else np.eye(2) for j in range(n)]) @ psi


def apply_2q(psi, name, a, b, n):
    out = psi.copy()
    for idx in range(2 ** n):
        bits = [(idx >> (n - 1 - j)) & 1 for j in range(n)]                # qubit 0 is the leftmost factor
        if name == "cz" and bits[a] and bits[b]:
            out[idx] = -psi[idx]
        if name == "cx" and bits[a]:
            flipped = idx ^ (1 << (n - 1 - b))
            out[idx] = psi[flipped]
    return out


def random_circuit(rng, n, depth):
    lines, psi = [f"qubit[{n}] q;"], np.eye(2 ** n)[0].astype(complex)
    for _ in range(depth):
        if n > 1 and rng.random() < 0.3:
            a = int(rng.integers(n - 1))
            a, b = (a, a + 1) if rng.random() < 0.5 else (a + 1, a)
            name = str(rng.choice(["cz", "cx"]))
            lines.append(f"{name} q[{a}], q[{b}];")
            psi = apply_2q(psi, name, a, b, n)
        else:
            k, name = int(rng.integers(n)), str(rng.choice(list(GATES_1Q)))
            if name in ("rx", "ry", "rz"):
                angle = float(rng.uniform(-np.pi, np.pi))
                lines.append(f"{name}({angle!r}) q[{k}];")
                psi = apply_1q(psi, GATES_1Q[name](angle), k, n)
            else:
                lines.append(f"{name} q[{k}];")
                psi = apply_1q(psi, GATES_1Q[name](), k, n)
    return " ".join(lines), psi


def logical_paulis(n):
    """Z_L on each qubit and on neighbouring pairs; |0>_L = |down>, so Z_L = -sigma_z of the dot."""
    out = []
    for k in range(n):
        z = np.zeros(n, int)
        z[k] = 1
        out.append(z)
    for k in range(n - 1):
        z = np.zeros(n, int)
        z[k] = z[k + 1] = 1
        out.append(z)
    return out


@pytest.mark.parametrize("seed,n,basis", [(1, 2, ""), (2, 2, "h"), (3, 2, "sdg h"), (4, 3, ""), (5, 3, "h"),
                                          (6, 3, "sdg h")])
def test_random_ld_circuits_match_an_independent_simulator(seed, n, basis):
    """Random circuits, measured in Z, X or Y (via a final basis change), against numpy matrices. The
    compiled pulses are physical (CZ from exchange at a finite Zeeman gradient), so agreement is ~1e-5."""
    rng = np.random.default_rng(seed)
    qasm, psi = random_circuit(rng, n, 12)
    for gate in basis.split():
        qasm += "".join(f" {gate} q[{k}];" for k in range(n))
        for k in range(n):
            psi = apply_1q(psi, GATES_1Q[gate](), k, n)
    dev = qd.lattice.set_field_gradient(qd.lattice.chain(n, magnetic_field=(0, 0, 0.3)), (0, 0, 1e-4))
    zs = logical_paulis(n)
    obs = [ob.pauli({f"d{k}": "Z" for k in np.flatnonzero(z)}, coeff=(-1.0) ** int(z.sum()), name=str(i))
           for i, z in enumerate(zs)]
    res = qd.simulate(qd.Simulation.for_circuit(dev, qasm, points=2, observables=obs))
    zl = np.diag([1, -1])
    for i, z in enumerate(zs):
        op = reduce(np.kron, [zl if z[k] else np.eye(2) for k in range(n)])
        assert res[str(i)][-1] == pytest.approx(float(np.real(psi.conj() @ op @ psi)), abs=5e-5), qasm
