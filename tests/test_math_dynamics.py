"""The equations of motion and their transformations, checked as mathematics.

The frame change against U H U^dag - F, the rotating-wave and secular approximations against their
derivations, the Lindblad solver against a Liouvillian built here from the documented equation and
against complete positivity, and the compiler's analytic shifts against exact diagonalization and the
high-frequency (Van Vleck) expansion.
"""

import math
from functools import reduce

import numpy as np
import pytest
from scipy.linalg import expm

import qdraw as qd
from qdraw import circuits as C
from qdraw import observables as ob
from qdraw.backends.scipy_backend import conserves_sz
from qdraw.hamiltonian import build_hamiltonian
from qdraw.pauli import PauliSum, exchange_operator, make_key, spin_op, total_sz

I2 = np.eye(2)
SX = np.array([[0, 1], [1, 0]], complex) / 2
SY = np.array([[0, 1j], [-1j, 0]], complex) / 2
SZ = np.diag([-0.5, 0.5]).astype(complex)
DOWN_FROM_UP = np.array([[0, 1], [0, 0]], complex)          # |down><up| in the (down, up) basis
UP_FROM_DOWN = DOWN_FROM_UP.T


def embed(op, k, n):
    return reduce(np.kron, [op if j == k else I2 for j in range(n)])


def frame_operator(freqs):
    n = len(freqs)
    return sum(f * embed(SZ, k, n) for k, f in enumerate(freqs))


def pair_device(g1=1.7, dm=(0.004, -0.003, 0.002)):
    return qd.Device([qd.Dot("d0", g=((2.0, 0, 0), (0, 2.0, 0), (0.25, 0, 2.1))),       # tilted: transverse Zeeman
                      qd.Dot("d1", (100, 0), g=g1)],
                     [qd.Coupling(("d0", "d1"), J=0.02, dm_vector=dm)], magnetic_field=(0.004, 0.0, 0.3))


def busy_schedule(dev):
    f0 = float(dev.zeeman_frequencies()[0])
    return (qd.Schedule()
            .add(qd.Drive({"d0": 1.0, "d1": 0.3 * np.exp(0.5j)}, abs(f0) + 0.002, qd.Hann(40, 0.01), phase=0.4, t0=2))
            .add(qd.ExchangePulse(("d0", "d1"), qd.Ramp(30, 0.0, 0.01), t0=5))
            .add(qd.Detuning("d1", qd.Constant(20, 0.003), t0=10)))


# -- frames -----------------------------------------------------------------------------------------

@pytest.mark.parametrize("g1", [1.7, -0.44], ids=["g>0", "g<0"])
@pytest.mark.parametrize("per_dot", [True, False])
def test_rotating_frame_is_the_unitary_transformation(g1, per_dot):
    """With rwa = secular = False, H_rot(t) = U H_lab(t) U^dag - F with U = exp(2 pi i t F),
    F = sum_k f_k S_z,k (physics.md, Frames), for static terms, drives, exchange and detuning pulses."""
    dev = pair_device(g1)
    sch = busy_schedule(dev)
    f = [float(x) for x in dev.zeeman_frequencies()]
    freqs = {"d0": f[0], "d1": f[1]} if per_dot else float(np.mean(f))
    frame = qd.RotatingFrame(freqs, rwa=False, secular=False)
    fv = frame.frequencies(dev)
    lab, rot = build_hamiltonian(dev, sch), build_hamiltonian(dev, sch, frame)
    big_f = frame_operator(fv)
    for t in (0.0, 3.3, 11.7, 24.1, 39.9):
        u = expm(2j * np.pi * t * big_f)
        expected = u @ lab.at(t).to_dense(2) @ u.conj().T - big_f
        assert np.allclose(rot.at(t).to_dense(2), expected, atol=1e-11), t


def test_frame_states_are_related_by_the_same_unitary():
    """psi_rot(t) = U(t) psi_lab(t): the exact rotating frame reproduces the lab evolution."""
    dev = pair_device()
    sch = busy_schedule(dev)
    frame = qd.qubit_frame(dev, rwa=False, secular=False)
    t = 31.0
    lab = qd.simulate(qd.Simulation(dev, qd.ProductState("+d"), [0, t], sch)).final_state
    rot = qd.simulate(qd.Simulation(dev, qd.ProductState("+d"), [0, t], sch, frame=frame)).final_state
    u = expm(2j * np.pi * t * frame_operator(frame.frequencies(dev)))
    assert abs(np.vdot(u @ lab, rot)) ** 2 == pytest.approx(1.0, abs=1e-8)


@pytest.mark.parametrize("g", [2.0, -0.44])
def test_rwa_keeps_exactly_the_co_rotating_drive(g):
    """Lab drive 2 A cos(theta_d) S_x in the frame of the spin: with a = 2 pi f t,
        U S_x U^dag = S_x cos a - S_y sin a,
    so the drive is A[cos(theta_d - a) + cos(theta_d + a)] S_x - A[sin(theta_d + a) - sin(theta_d - a)] S_y.
    The RWA keeps the slow part A[cos Theta S_x + sgn(f) sin Theta S_y], Theta = 2 pi (f_d - |f|) t + phi + arg w,
    and drops A[cos Theta' S_x - sgn(f) sin Theta' S_y], Theta' = 2 pi (f_d + |f|) t + phi + arg w."""
    dev = qd.lattice.chain(1, g=g, magnetic_field=(0, 0, 0.3))
    f = float(dev.zeeman_frequencies()[0])
    w, phi, fd, amp = 0.6 * np.exp(0.7j), -0.3, abs(f) + 0.004, 0.01
    sch = qd.Schedule().add(qd.Drive({"d0": w}, fd, qd.Constant(100, amp), phase=phi))
    rwa = build_hamiltonian(dev, sch, qd.qubit_frame(dev, rwa=True, secular=False))
    exact = build_hamiltonian(dev, sch, qd.qubit_frame(dev, rwa=False, secular=False))
    a_ = amp * abs(w)
    for t in (0.7, 13.1, 58.4):
        th = 2 * np.pi * (fd - abs(f)) * t + phi + np.angle(w)
        th2 = 2 * np.pi * (fd + abs(f)) * t + phi + np.angle(w)
        slow = a_ * (np.cos(th) * SX + np.sign(f) * np.sin(th) * SY)
        fast = a_ * (np.cos(th2) * SX - np.sign(f) * np.sin(th2) * SY)
        assert np.allclose(rwa.at(t).to_dense(1), slow, atol=1e-13)
        assert np.allclose(exact.at(t).to_dense(1), slow + fast, atol=1e-12)


def test_secular_frame_drops_exactly_the_fast_components():
    """secular=True keeps the ladder components with |nu| below half the smallest |frame frequency|:
    flip-flops at f0 - f1 (MHz) stay, transverse Zeeman terms (f0) and double flips (f0 + f1) go."""
    dev = pair_device(g1=1.99)
    f = [float(x) for x in dev.zeeman_frequencies()]
    frame = qd.qubit_frame(dev, rwa=True, secular=True)
    cutoff = frame.secular_cutoff(dev)
    assert cutoff == pytest.approx(0.5 * min(abs(x) for x in f))
    lab_static = build_hamiltonian(dev).static
    comps = lab_static.ladder_components()
    nus = {c: sum(s * f[site] for site, s in c) for c in comps}
    assert any(0 < abs(nu) < cutoff for nu in nus.values())              # a slow flip-flop exists
    assert any(abs(nu) >= cutoff for nu in nus.values())                 # and fast terms exist
    sec = build_hamiltonian(dev, frame=frame)
    big_f = frame_operator(f)
    for t in (0.0, 1.3, 7.9):
        expected = sum(np.exp(2j * np.pi * nus[c] * t) * p.to_dense(2) for c, p in comps.items()
                       if abs(nus[c]) < cutoff) - big_f
        assert np.allclose(sec.at(t).to_dense(2), expected, atol=1e-12)


# -- pulse envelopes ----------------------------------------------------------------------------------

def coefficient(h, t, key):
    return h.at(t).terms.get(key, 0.0)


def test_exchange_modulation_and_chirp():
    """Delta J(t) = w(t) [1 + cos(2 pi f t + phi + chirp int_{t0}^{t} w^2)], read off the Hamiltonian's
    S_x S_x coefficient (J/4); for a Hann w the chirp integral has a closed form."""
    dev = qd.lattice.chain(2)
    xx = make_key({0: "X", 1: "X"})
    t0, T, w0, f, phi, chirp = 3.0, 60.0, 0.008, 0.11, 0.4, 250.0
    hann = qd.Hann(T, w0)
    for c in (0.0, chirp):
        sch = qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), hann, t0=t0, frequency=f, phase=phi, chirp=c))
        h = build_hamiltonian(dev, sch)
        for t in (t0 + 7.0, t0 + 31.0, t0 + 55.5):
            tau = t - t0
            w = 0.5 * w0 * (1 - np.cos(2 * np.pi * tau / T))
            # int_0^tau (w0/2)^2 (1 - cos x)^2 dt, x = 2 pi t / T
            k = 2 * np.pi / T
            acc = (w0 / 2) ** 2 * (1.5 * tau - 2 * np.sin(k * tau) / k + np.sin(2 * k * tau) / (4 * k))
            expected = w * (1 + np.cos(2 * np.pi * f * t + phi + c * acc))
            assert 4 * coefficient(h, t, xx).real == pytest.approx(expected, rel=1e-6, abs=1e-12)


# -- Lindblad -----------------------------------------------------------------------------------------

def liouvillian(h, ls):
    """Column-stacking superoperator of d rho/dt = -2 pi i [H, rho] + sum (L rho L^dag - {L^dag L, rho}/2),
    with sqrt(gamma) folded into each L; vec(A rho B) = (B^T kron A) vec(rho)."""
    d = h.shape[0]
    eye = np.eye(d)
    out = -2j * np.pi * (np.kron(eye, h) - np.kron(h.T, eye))
    for l in ls:
        ll = l.conj().T @ l
        out += np.kron(l.conj(), l) - 0.5 * (np.kron(eye, ll) + np.kron(ll.T, eye))
    return out


@pytest.mark.parametrize("p", [0.0, 0.15])
def test_master_equation_matches_the_documented_lindblad_form(p):
    """Two dots with g > 0 and g < 0 (opposite ground states), exchange, DM, a tilted g-tensor, T1 with a
    thermal population p, and T_phi on both: the solver's rho(t) equals exp(L t) rho(0), with
    L built from physics.md: sigma^- into the ground state at (1-p)/T1, sigma^+ at p/T1, sigma_z at 1/(2 T_phi)."""
    dev = pair_device(g1=-0.44)
    t1, tphi, t = 300.0, 450.0, 137.0
    noise = qd.NoiseModel([qd.Relaxation(t1, excited_population=p), qd.Dephasing(tphi)])
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("+r"), [0, t], noise=noise))
    h = build_hamiltonian(dev).static.to_dense(2)
    ls = []
    for k, g_sign in ((0, 1), (1, -1)):                       # ground state |down> for g > 0, |up> for g < 0
        lower = DOWN_FROM_UP if g_sign > 0 else UP_FROM_DOWN
        ls.append(math.sqrt((1 - p) / t1) * embed(lower, k, 2))
        if p > 0:
            ls.append(math.sqrt(p / t1) * embed(lower.T, k, 2))
        ls.append(math.sqrt(0.5 / tphi) * embed(2 * SZ, k, 2))
    psi0 = qd.ProductState("+r").vector(dev)
    rho0 = np.outer(psi0, psi0.conj())
    rho = (expm(liouvillian(h, ls) * t) @ rho0.reshape(-1, order="F")).reshape(4, 4, order="F")
    assert np.allclose(res.final_state, rho, atol=1e-9)


@pytest.mark.parametrize("g", [2.0, -0.44])
@pytest.mark.parametrize("p,start", [(0.0, "excited"), (0.2, "excited"), (0.2, "ground")])
def test_relaxation_approaches_the_thermal_population(g, p, start):
    """P_excited(t) = p + (P_excited(0) - p) exp(-t/T1), whichever spin state is the ground state."""
    dev = qd.lattice.chain(1, g=g, magnetic_field=(0, 0, 0.3))
    excited = "u" if g > 0 else "d"
    ground = "d" if g > 0 else "u"
    t1 = 250.0
    times = np.linspace(0, 1000, 11)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState(excited if start == "excited" else ground), times,
                                    noise=qd.NoiseModel([qd.Relaxation(t1, excited_population=p)]),
                                    observables=[ob.projector({"d0": excited})]))
    p0 = 1.0 if start == "excited" else 0.0
    assert np.allclose(res[f"P[{excited}]"], p + (p0 - p) * np.exp(-times / t1), atol=1e-9)


def test_noisy_dynamics_is_completely_positive_and_trace_preserving():
    """The map rho(0) -> rho(t) of a driven, detuned spin with T1 (thermal p) and T_phi, reconstructed from
    six pure inputs: its Choi matrix is positive semidefinite and it preserves trace and Hermiticity."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    sch = qd.Schedule().add(qd.Drive("d0", f + 0.003, qd.Constant(200, 0.008), phase=0.3))
    noise = qd.NoiseModel([qd.Relaxation(120.0, excited_population=0.1), qd.Dephasing(90.0)])
    ins, outs = [], []
    for ch in "du+-rl":
        psi = qd.ProductState(ch).vector(dev)
        res = qd.simulate(qd.Simulation(dev, qd.ProductState(ch), [0, 77.0], sch, frame=qd.qubit_frame(dev),
                                        noise=noise))
        ins.append(np.outer(psi, psi.conj()).reshape(-1, order="F"))
        outs.append(res.final_state.reshape(-1, order="F"))
    sup = np.linalg.lstsq(np.array(ins), np.array(outs), rcond=None)[0].T     # vec(out) = sup @ vec(in)
    assert np.allclose(sup @ np.array(ins).T, np.array(outs).T, atol=1e-10)  # the six inputs are consistent
    basis = [np.outer(np.eye(2)[i], np.eye(2)[j]) for i in range(2) for j in range(2)]
    images = {(i, j): (sup @ basis[2 * i + j].reshape(-1, order="F")).reshape(2, 2, order="F")
              for i in range(2) for j in range(2)}
    choi = sum(np.kron(basis[2 * i + j], images[(i, j)]) for i in range(2) for j in range(2))
    assert np.linalg.eigvalsh(choi).min() > -1e-10
    for (i, j), m in images.items():
        assert np.trace(m) == pytest.approx(1.0 if i == j else 0.0, abs=1e-10)
        assert np.allclose(images[(j, i)], m.conj().T, atol=1e-10)


# -- analytic shifts used by the compiler ------------------------------------------------------------

@pytest.mark.parametrize("delta", [0.12, -0.12])
@pytest.mark.parametrize("J", [0.002, 0.01, 0.04])
def test_adiabatic_cphase_energies_match_exact_diagonalization(delta, J):
    """On {|ud>, |du>} with Zeeman difference Delta = f0 - f1, H = diag(Delta/2, -Delta/2) - J/2 + (J/2) X has
    eigenvalues -J/2 +- sqrt(Delta^2 + J^2)/2; the state continuously connected to |ud> is shifted from
    Delta/2 by -J/2 + sgn(Delta)(sqrt(Delta^2 + J^2) - |Delta|)/2 (the compiler's formula). The conditional
    phase of a CZ, phi_uu + phi_dd - phi_ud - phi_du, is -2 pi * area."""
    T = 25.0
    a, b = C._adiabatic_phases(qd.Waveform([qd.Constant(T, J)]), delta)
    block = np.array([[delta / 2 - J / 2, J / 2], [J / 2, -delta / 2 - J / 2]])
    w, v = np.linalg.eigh(block)
    e_ud = w[np.argmax(abs(v[0]))]                                      # eigenstate mostly |ud>
    e_du = w[np.argmax(abs(v[1]))]
    assert a == pytest.approx(2 * np.pi * T * (e_ud - delta / 2), rel=1e-9)
    assert b == pytest.approx(2 * np.pi * T * (e_du + delta / 2), rel=1e-9)
    assert a + b == pytest.approx(-2 * np.pi * J * T, rel=1e-9)        # E_uu = E_dd = 0


@pytest.mark.parametrize("delta", [0.1, -0.1])
def test_st_resonant_exchange_second_order_shift_is_9_over_32(delta):
    """J(t) = w (1 + cos(2 pi |Delta| t + phi)) on two dots with Zeeman difference Delta. The code's exact
    rotating-frame Hamiltonian, Fourier-decomposed over one period as sum_m A_m exp(2 pi i m |Delta| t),
    gives the first-order (time-averaged) coupling A_0 and the second-order Van Vleck term
    sum_{m >= 1} [A_m, A_-m] / (m |Delta|). On {|du>, |ud>}: the resonant coupling is w/4 (rotation by
    pi * area(w)) and the second-order term widens the splitting by 2 * (9/32) w^2 / |Delta| - the
    compiler's _ST_SHIFT."""
    w = 0.002
    dev = qd.Device([qd.Dot("d0", frequency_offset=delta / 2), qd.Dot("d1", (100, 0), frequency_offset=-delta / 2)],
                    [qd.Coupling(("d0", "d1"), J=0.0)])
    period = 1 / abs(delta)
    sch = qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), qd.Constant(50 * period, w), frequency=abs(delta),
                                             phase=0.3))
    h = build_hamiltonian(dev, sch, qd.qubit_frame(dev, rwa=False, secular=False))
    ts = 10 * period + np.arange(64) * period / 64
    hs = np.array([h.at(t).to_dense(2)[1:3, 1:3] for t in ts])            # |du>, |ud>
    amp = {m: np.mean(hs * np.exp(-2j * np.pi * m * abs(delta) * ts)[:, None, None], axis=0) for m in range(-4, 5)}
    assert abs(amp[0][0, 1]) == pytest.approx(w / 4, rel=1e-12)
    second = sum((amp[m] @ amp[-m] - amp[-m] @ amp[m]) / (m * abs(delta)) for m in range(1, 5))
    widening = np.sign(delta) * (second[1, 1] - second[0, 0]).real       # lab splitting E_ud - E_du = Delta
    assert widening == pytest.approx(2 * C._ST_SHIFT * w ** 2 / abs(delta), rel=1e-9)
    assert C._ST_SHIFT == 9 / 32


# -- symmetries and observables ------------------------------------------------------------------------

@pytest.mark.parametrize("seed", range(6))
def test_sz_conservation_check_is_the_commutator(seed):
    rng = np.random.default_rng(seed)
    n = 3
    op = PauliSum()
    for _ in range(4):
        ops = {s: rng.choice(list("IXYZ")) for s in range(n)}
        op = op + PauliSum({make_key(ops): rng.normal()})
    if seed % 2:
        op = sum((exchange_operator(i, j) for i, j in ((0, 1), (1, 2))), PauliSum()) + 0.3 * spin_op(2, "Z")
    m, sz = op.to_dense(n), total_sz(n).to_dense(n)
    assert conserves_sz(op) == np.allclose(m @ sz - sz @ m, 0)


def test_singlet_probability_takes_its_documented_values():
    """P_S = 1/4 - <S_i.S_j>: 1 for the singlet, 1/2 for |ud>, 0 for every triplet."""
    dev = qd.lattice.chain(2)
    cases = [(qd.SingletPairs([("d0", "d1")]), 1.0), (qd.ProductState("ud"), 0.5), (qd.ProductState("uu"), 0.0),
             (qd.ProductState("dd"), 0.0), (qd.StateVector(np.array([0, 1, 1, 0]) / math.sqrt(2)), 0.0)]
    for state, value in cases:
        res = qd.simulate(qd.Simulation(dev, state, [0.0], observables=[ob.singlet_probability("d0", "d1")]))
        assert res["P_singlet[d0,d1]"][0] == pytest.approx(value, abs=1e-14)
