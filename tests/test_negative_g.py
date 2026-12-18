"""Negative g-factors (GaAs, InGaAs electrons): frames and the compiler follow the sign of g."""

import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob


def chain(n, g, gradient=0.0, field=0.5):
    dev = qd.lattice.chain(n, magnetic_field=(0, 0, field))
    for k, d in enumerate(dev.dots):
        dev.dots[k] = qd.Dot(d.id, d.position, g=g)
    dev.validate()
    return qd.lattice.set_field_gradient(dev, (0, 0, gradient))


def test_signed_zeeman_frequencies():
    pos, neg = chain(1, 2.0), chain(1, -0.44)
    assert pos.zeeman_frequencies()[0] == pytest.approx(pos.larmor_frequencies()[0])
    assert neg.zeeman_frequencies()[0] == pytest.approx(-neg.larmor_frequencies()[0])
    assert neg.larmor_frequencies()[0] == pytest.approx(0.44 * qd.units.MU_B_OVER_H * 0.5)
    h = qd.build_hamiltonian(neg).static.to_dense(1)
    assert h[1, 1].real < h[0, 0].real                    # g < 0: spin up (|1>) is the ground state


@pytest.mark.parametrize("g", [2.0, -0.44])
def test_rotating_frames_match_the_lab_frame(g):
    dev = chain(2, g, gradient=1e-4)
    dev.couplings[0].J = 0.002
    f = [float(x) for x in dev.larmor_frequencies()]
    sch = (qd.Schedule().add(qd.Drive("d0", f[0], qd.Constant(60, 0.008), phase=0.7))
           .add(qd.ExchangePulse(("d0", "d1"), qd.Hann(30, 0.01), t0=40)))
    obs = [ob.spin("d0"), ob.spin("d1"), ob.pauli({"d0": "Z", "d1": "Z"})]
    times = np.linspace(0, 80, 9)
    lab = qd.simulate(qd.Simulation(dev, qd.ProductState("d+"), times, sch, observables=obs))
    exact = qd.simulate(qd.Simulation(dev, qd.ProductState("d+"), times, sch, observables=obs,
                                      frame=qd.qubit_frame(dev, rwa=False, secular=False)))
    rwa = qd.simulate(qd.Simulation(dev, qd.ProductState("d+"), times, sch, observables=obs, frame=qd.qubit_frame(dev)))
    for o in obs:
        assert np.allclose(lab[o.name], exact[o.name], atol=1e-7), o.name
        assert np.allclose(lab[o.name], rwa[o.name], atol=5e-3), o.name


def test_resonant_pi_pulse_and_drive_phase_for_negative_g():
    dev = chain(1, -0.44)
    f, fz = float(dev.larmor_frequencies()[0]), float(dev.zeeman_frequencies()[0])
    sch = qd.Schedule().add(qd.Drive("d0", f, qd.Constant(100, 0.005), phase=0.3))
    obs = [ob.up_probability("d0"), ob.spin("d0", "X"), ob.spin("d0", "Y")]
    t = np.linspace(0, 100, 11)
    rwa = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), t, sch, frame=qd.RotatingFrame(fz), observables=obs))
    exact = qd.simulate(qd.Simulation(dev, qd.ProductState("d"), t, sch, observables=obs,
                                      frame=qd.RotatingFrame(fz, rwa=False, secular=False)))
    assert rwa["P_up[d0]"][-1] == pytest.approx(1.0, abs=1e-9)
    for o in obs:                                         # the transverse phase is right too, not only P_up
        assert np.allclose(rwa[o.name], exact[o.name], atol=2e-3), o.name


@pytest.mark.parametrize("enc,n,gradient,qasm,bound", [
    ("ld", 2, 2e-4, "qubit[2] q; h q[0]; cx q[0], q[1];", 1e-6),
    ("ld", 2, 2e-4, "qubit[2] q; ry(0.4) q[0]; h q[1]; cp(pi/3) q[0], q[1]; t q[1];", 1e-6),
    ("st", 2, 2e-4, "qubit[1] q; ry(2.9) q[0]; t q[0]; sx q[0];", 1e-4),
    ("st", 2, -2e-4, "qubit[1] q; ry(2.9) q[0]; t q[0]; sx q[0];", 1e-4),
    ("st", 4, 2e-4, "qubit[2] q; h q[0]; cx q[0], q[1];", 1e-3),
    ("eo", 3, 0.0, "qubit[1] q; h q[0]; t q[0]; sx q[0];", 1e-8),
    ("eo", 6, 0.0, "qubit[2] q; h q[0]; cx q[0], q[1];", 1e-8),
])
def test_circuits_with_negative_g(enc, n, gradient, qasm, bound):
    r = qd.simulate(qd.Simulation.for_circuit(chain(n, -0.44, gradient), qasm, encoding=enc, points=2))
    assert 1 - r.circuit_fidelity < bound
    assert r.circuit_leakage < 1e-7


def test_secular_frame_still_applies_for_negative_frequencies():
    dev = chain(1, -0.44)
    frame = qd.qubit_frame(dev)
    assert frame.secular_cutoff(dev) == pytest.approx(0.5 * dev.larmor_frequencies()[0])


def gaas_dot():
    return qd.lattice.chain(1, magnetic_field=(0, 0, 0.5), material="GaAs")


@pytest.mark.parametrize("make,ground", [(lambda: chain(1, 2.0), "d"), (lambda: chain(1, -0.44), "u"),
                                         (gaas_dot, "u")])
def test_relaxation_goes_to_the_ground_state(make, ground):
    """T1 used to relax |up> -> |down> for every g, i.e. into the excited state for g < 0."""
    dev = make()
    excited = "d" if ground == "u" else "u"
    p_up_ground = 1.0 if ground == "u" else 0.0
    noise = qd.NoiseModel([qd.Relaxation(100.0)])
    times, obs = [0.0, 100.0, 3000.0], [ob.up_probability("d0")]
    frame = qd.qubit_frame(dev)                           # relaxation is frame independent; this is fast
    stay = qd.simulate(qd.Simulation(dev, qd.ProductState(ground), times, noise=noise, observables=obs, frame=frame))
    decay = qd.simulate(qd.Simulation(dev, qd.ProductState(excited), times, noise=noise, observables=obs, frame=frame))
    assert np.allclose(stay["P_up[d0]"], p_up_ground, atol=1e-9)
    assert abs(decay["P_up[d0]"][1] - p_up_ground) == pytest.approx(np.exp(-1.0), abs=1e-6)
    assert decay["P_up[d0]"][2] == pytest.approx(p_up_ground, abs=1e-6)


@pytest.mark.parametrize("g", [2.0, -0.44])
def test_thermal_population_is_that_of_the_excited_state(g):
    noise = qd.NoiseModel([qd.Relaxation(100.0, excited_population=0.2)])
    dev = chain(1, g)
    r = qd.simulate(qd.Simulation(dev, qd.ProductState("+"), [5000.0], noise=noise, frame=qd.qubit_frame(dev),
                                  observables=[ob.up_probability("d0")]))
    p_up = r["P_up[d0]"][0]
    assert (p_up if g > 0 else 1.0 - p_up) == pytest.approx(0.2, abs=1e-6)
