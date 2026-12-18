"""The speed-ups are exact: batched realizations and S_z sectors must reproduce the plain path."""

import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob
from qdraw.backends.scipy_backend import batch_envelope, conserves_sz
from qdraw.pauli import PauliSum, exchange_operator
from qdraw.waveforms import Carrier, Product, Pulse, Sum, Trace, Waveform

PLAIN = qd.ScipyBackend(batch=False, sectors=False)
FAST = qd.ScipyBackend()


def assert_same(sim, tol):
    a, b = qd.simulate(sim, PLAIN), qd.simulate(sim, FAST)
    for k in a.expectations:
        assert np.allclose(a[k], b[k], atol=tol), k
        assert np.allclose(a.std_errors[k], b.std_errors[k], atol=tol), k
    assert np.allclose(a.final_state, b.final_state, atol=tol)
    if a.circuit_fidelity is not None:
        assert a.circuit_fidelity == pytest.approx(b.circuit_fidelity, abs=tol)
    return a, b


# -- envelope batching -------------------------------------------------------------------------

def test_batch_envelope_matches_individual_evaluation():
    wf = Waveform((qd.Hann(30, 0.02),))
    rng = np.random.default_rng(0)
    traces = [Trace(2.5, rng.normal(size=60), scale=s) for s in (1.0, 0.5, 2.0)]
    cases = {
        "identical": [Product((Pulse(wf, 5.0), Carrier(0.1, 0.3)))] * 3,
        "scaled pulses": [Pulse(wf, 5.0, s) for s in (0.9, 1.0, 1.1)],
        "traces": traces,
        "pulse x trace": [Product((Pulse(wf, 5.0, s), t)) for s, t in zip((0.9, 1.0, 1.1), traces)],
        "sum of traces": [Sum((t, traces[0])) for t in traces],
        "mixed types": [Pulse(wf, 5.0), traces[0], Carrier(0.2)],
    }
    for name, envs in cases.items():
        f = batch_envelope(envs)
        for t in rng.uniform(-5, 160, 25):
            want = np.array([float(e(t)) for e in envs])
            got = np.broadcast_to(np.asarray(f(t), dtype=float), (3,))
            assert np.allclose(got, want, atol=1e-12), name


# -- batched realizations ----------------------------------------------------------------------

def test_batched_static_realizations():
    dev = qd.lattice.chain(3, J=0.01, magnetic_field=(0, 0, 0.3))
    assert_same(qd.Simulation(dev, qd.ProductState("udu"), np.linspace(0, 200, 21),
                              noise=qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(300), qd.QuasiStaticExchange(0.05)],
                                                  realizations=25, seed=1),
                              frame=qd.RotatingFrame(float(dev.larmor_frequencies()[0])),
                              observables=[ob.spin(d) for d in dev.dot_ids]), 1e-12)


def test_batched_pulses_with_charge_noise_traces():
    dev = qd.lattice.chain(2, J=0.003, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))
    for d in dev.dots:
        d.charge_sensitivity = 2e-5
    dev.couplings[0].charge_sensitivity = 0.02
    f0 = float(dev.larmor_frequencies()[0])
    sch = (qd.Schedule().add(qd.Drive("d0", f0, qd.Gaussian(50, 0.02, 12.5)))
           .add(qd.ExchangePulse(("d0", "d1"), qd.Hann(40, 0.01), t0=60)))
    a, b = assert_same(qd.Simulation(dev, qd.ProductState("dd"), np.linspace(0, 120, 25), sch, frame=qd.qubit_frame(dev),
                                     noise=qd.NoiseModel([qd.ChargeNoise(1.0, f_max=1e-2, correlation_length=100.0),
                                                          qd.QuasiStaticExchange(0.03)], realizations=12, seed=4),
                                     observables=[ob.spin("d0"), ob.spin("d1")]), 1e-8)
    assert a.metadata["n_realizations"] == b.metadata["n_realizations"] == 12


def test_batched_lindblad():
    dev = qd.lattice.chain(2, J=0.002, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))
    f0 = float(dev.larmor_frequencies()[0])
    assert_same(qd.Simulation(dev, qd.ProductState("dd"), np.linspace(0, 150, 16),
                              qd.Schedule().add(qd.Drive("d0", f0, qd.Gaussian(60, 0.02, 15))), frame=qd.qubit_frame(dev),
                              noise=qd.NoiseModel([qd.Relaxation(2000), qd.Dephasing(800, dots=["d1"]),
                                                   qd.QuasiStaticFrequency.from_t2star(400)], realizations=10, seed=2),
                              observables=[ob.spin("d0"), ob.spin("d1")]), 1e-9)


def test_batched_circuit_fidelity():
    dev = qd.lattice.chain(2, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, 1e-4))
    noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(3000)], realizations=8, seed=5)
    assert_same(qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cx q[0], q[1];", points=3, noise=noise), 1e-8)


def test_batch_size_respects_limits():
    assert FAST.batch_size(2 ** 7, 100, False) == 1                       # above batch_max_dim
    assert qd.ScipyBackend(batch=False).batch_size(4, 100, False) == 1
    assert 1 < FAST.batch_size(4, 100, False) <= 512


# -- symmetry sectors --------------------------------------------------------------------------

def test_conservation_check():
    assert conserves_sz(exchange_operator(0, 1))
    assert conserves_sz(PauliSum({((0, "Z"),): 1.0}))
    assert not conserves_sz(PauliSum({((0, "X"),): 1.0}))
    assert not conserves_sz(qd.pauli.dm_operator(0, 1, (1, 0, 0)))
    assert conserves_sz(qd.pauli.dm_operator(0, 1, (0, 0, 1)))


def chain(n, pulses=False, noise=None, observables=None):
    rng = np.random.default_rng(n)
    dev = qd.lattice.from_edges({f"d{k}": (100.0 * k, 0) for k in range(n)}, [(f"d{k}", f"d{k + 1}") for k in range(n - 1)],
                                rng.uniform(0.003, 0.008, n - 1), magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, 2e-6))
    sch = qd.Schedule()
    if pulses:
        sch.add(qd.ExchangePulse(("d0", "d1"), qd.Hann(40, 0.02), t0=10))
        sch.add(qd.Detuning("d2", qd.Constant(20, 0.003), t0=20))
    obs = observables or [ob.spin(d) for d in dev.dot_ids] + [ob.spin_correlation("d0", "d1")]
    return qd.Simulation(dev, qd.StateVector(rng.normal(size=2 ** n) + 1j * rng.normal(size=2 ** n)),
                         np.linspace(0, 80, 9), sch, frame=qd.RotatingFrame(float(np.mean(dev.larmor_frequencies()))),
                         noise=noise or qd.NoiseModel(), observables=obs)


@pytest.mark.parametrize("pulses", [False, True])
def test_sectors_reproduce_full_evolution(pulses):
    # a random initial state occupies every sector, so all of them are exercised
    assert_same(chain(8, pulses), 1e-9)


def test_sectors_with_quasistatic_noise():
    assert_same(chain(7, True, qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(500), qd.QuasiStaticExchange(0.02)],
                                             realizations=3, seed=1)), 1e-9)


def test_sectors_skipped_when_symmetry_is_broken():
    """A transverse observable, a drive, or a jump operator must fall back to the full path."""
    sim = chain(7, observables=[ob.spin("d0", "X"), ob.spin("d1")])
    assert_same(sim, 1e-9)
    dev = qd.lattice.chain(6, J=0.005, magnetic_field=(0, 0, 0.3))
    f = float(dev.larmor_frequencies()[0])
    driven = qd.Simulation(dev, qd.ProductState("dududu"), np.linspace(0, 60, 7),
                           qd.Schedule().add(qd.Drive("d0", f, qd.Constant(50, 0.01))), frame=qd.RotatingFrame(f),
                           observables=[ob.spin("d0")])
    assert_same(driven, 1e-9)
    jumps = qd.Simulation(dev, qd.ProductState("dududu"), np.linspace(0, 60, 4), frame=qd.RotatingFrame(f),
                          noise=qd.NoiseModel([qd.Relaxation(1000, dots=["d1"])]), observables=[ob.spin("d1")])
    assert_same(jumps, 1e-9)
