import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob
from qdraw.noise import SpectralGrid, _band_power


def phase_integral(trace, times, n=200001):
    t = np.linspace(0, times[-1], n)
    cum = np.concatenate(([0.0], np.cumsum(0.5 * (trace(t[1:]) + trace(t[:-1])) * np.diff(t))))
    return np.interp(times, t, cum)


@pytest.mark.parametrize("f_min,f_max,alpha,duration", [
    (1e-9, 1e-3, 1.0, 500.0),      # 1 Hz - 1 MHz, mostly quasi-static at this duration
    (1e-6, 5e-2, 1.0, 400.0),      # 1 kHz - 50 MHz, mostly synthesized
    (1e-6, 5e-2, 1.5, 300.0),      # steeper spectrum
    (1e-4, 1e-2, 1.0, 0.0),        # zero duration: purely quasi-static
])
def test_spectral_grid_conserves_total_power(f_min, f_max, alpha, duration):
    g = SpectralGrid.build(f_min, f_max, alpha, duration)
    assert g.static_power + g.bin_power.sum() == pytest.approx(float(_band_power(f_min, f_max, alpha)), rel=1e-12)
    if duration:
        assert g.dt <= 1 / (4 * f_max) + 1e-12 and (g.n_points - 1) * g.dt >= duration


def test_synthesized_traces_have_the_right_variance():
    g = SpectralGrid.build(1e-6, 5e-2, 1.0, 400.0)
    x = g.synthesize(np.random.default_rng(0).standard_normal((40000, g.n_normals)))
    expected = float(_band_power(1e-6, 5e-2, 1.0))
    var = x.var(axis=0)
    assert var.mean() == pytest.approx(expected, rel=0.02)
    assert np.std(var) / expected < 0.05            # stationary along the window


def test_one_over_f_trace_enters_hamiltonian_exactly():
    """Each realization's Ramsey signal must equal cos(2 pi * integral of its own trace)."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.1))
    f = float(dev.larmor_frequencies()[0])
    noise = qd.NoiseModel([qd.OneOverF.from_sigma(0.002, f_min=1e-6, f_max=2e-2)], realizations=3, seed=4)
    times = np.linspace(0, 300, 13)
    sim = qd.Simulation(dev, qd.ProductState("+"), times, noise=noise, frame=qd.RotatingFrame(f),
                        observables=[ob.pauli({"d0": "X"}, name="X")])
    res = qd.simulate(sim)
    reals = noise.sample_realizations(dev, np.random.default_rng(4), float(times[-1]))
    expected = np.mean([np.cos(2 * np.pi * phase_integral(r.frequency_traces["d0"], times)) for r in reals], axis=0)
    assert np.allclose(res["X"], expected, atol=1e-6)


def test_one_over_f_exchange_noise_enters_exactly():
    dev = qd.lattice.chain(2, J=0.01)
    noise = qd.NoiseModel([qd.OneOverFExchange(1e-3, f_min=1e-6, f_max=2e-2)], realizations=2, seed=8)
    times = np.linspace(0, 200, 9)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("ud"), times, noise=noise,
                                    observables=[ob.projector({"d0": "u", "d1": "d"})]))
    reals = noise.sample_realizations(dev, np.random.default_rng(8), float(times[-1]))
    eps = [r.exchange_traces[("d0", "d1")] for r in reals]
    expected = np.mean([np.cos(np.pi * 0.01 * (times + phase_integral(e, times))) ** 2 for e in eps], axis=0)
    assert np.allclose(res["P[ud]"], expected, atol=1e-6)


def test_quasistatic_limit_of_one_over_f():
    """With f_max far below 1/T all power is quasi-static: Ramsey is Gaussian with the band variance."""
    dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.1))
    f = float(dev.larmor_frequencies()[0])
    src = qd.OneOverF.from_sigma(0.003, f_min=1e-9, f_max=1e-5)
    times = np.linspace(0, 200, 11)
    res = qd.simulate(qd.Simulation(dev, qd.ProductState("+"), times, frame=qd.RotatingFrame(f),
                                    noise=qd.NoiseModel([src], realizations=3000, seed=1),
                                    observables=[ob.pauli({"d0": "X"}, name="X")]))
    expected = np.exp(-0.5 * (2 * np.pi * 0.003 * times) ** 2)
    assert np.all(np.abs(res["X"] - expected) <= 5 * res.std_errors["X"] + 1e-12)


def test_spatial_correlation_from_distance():
    dev = qd.lattice.chain(3, spacing=100.0)
    src = qd.QuasiStaticFrequency(1.0, correlation_length=150.0)
    rng = np.random.default_rng(0)
    samples = np.array([[s[d] for d in dev.dot_ids] for s in (src.sample(dev, rng) for _ in range(40000))])
    corr = np.corrcoef(samples.T)
    assert corr[0, 1] == pytest.approx(np.exp(-100 / 150), abs=0.02)
    assert corr[0, 2] == pytest.approx(np.exp(-200 / 150), abs=0.02)


def test_correlation_inputs_are_checked():
    dev = qd.lattice.chain(2)
    with pytest.raises(ValueError, match="either"):
        qd.QuasiStaticFrequency(1.0, correlation=[[1, 0], [0, 1]], correlation_length=10.0).sample(dev, np.random.default_rng())
    with pytest.raises(ValueError, match="positive semi-definite"):
        qd.QuasiStaticFrequency(1.0, correlation=[[1, 2], [2, 1]]).sample(dev, np.random.default_rng())
    with pytest.raises(ValueError, match="f_min"):
        qd.OneOverF(1e-6, f_min=1e-2, f_max=1e-3)
