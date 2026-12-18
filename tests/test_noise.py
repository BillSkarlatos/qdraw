import numpy as np
import pytest

import qdraw as ds
from qdraw import observables as ob
from qdraw.units import sigma_from_t2star, tphi_from_t2


def qubit(field=0.1):
    dev = ds.lattice.chain(1, magnetic_field=(0, 0, field))
    return dev, float(dev.larmor_frequencies()[0])


def test_ramsey_quasistatic_gaussian_decay():
    dev, f = qubit()
    t2s = 200.0
    noise = ds.NoiseModel([ds.QuasiStaticFrequency.from_t2star(t2s)], realizations=4000, seed=11)
    times = np.linspace(0, 400, 21)
    sim = ds.Simulation(dev, ds.ProductState("+"), times, noise=noise,
                        frame=ds.RotatingFrame(f), observables=[ob.pauli({"d0": "X"}, name="X")])
    res = ds.simulate(sim)
    expected = np.exp(-(times / t2s) ** 2)
    assert res.metadata["n_realizations"] == 4000
    assert np.all(np.abs(res["X"] - expected) <= 5 * res.std_errors["X"] + 1e-12)


def test_fully_correlated_noise_cancels_in_relative_phase():
    dev = ds.lattice.chain(2, magnetic_field=(0, 0, 0.1))
    f = float(dev.larmor_frequencies()[0])
    times = np.linspace(0, 300, 7)
    obs = [ob.Observable("flipflop", [(1.0, {"d0": "X", "d1": "X"}), (1.0, {"d0": "Y", "d1": "Y"})])]  # = cos(phi0 - phi1)

    def run(corr):
        src = ds.QuasiStaticFrequency(sigma_from_t2star(100.0), correlation=corr)
        sim = ds.Simulation(dev, ds.ProductState("++"), times, frame=ds.RotatingFrame(f),
                            noise=ds.NoiseModel([src], realizations=300, seed=5), observables=obs)
        return ds.simulate(sim)["flipflop"]

    assert np.allclose(run([[1, 1], [1, 1]]), 1.0, atol=1e-9)
    assert run([[1, 0], [0, 1]])[-1] < 0.1


def test_exchange_noise_damps_swap_oscillations():
    J, s = 0.01, 0.05
    times = np.linspace(0, 400, 9)
    noise = ds.NoiseModel([ds.QuasiStaticExchange(s)], realizations=3000, seed=2)
    sim = ds.Simulation(ds.lattice.chain(2, J=J), ds.ProductState("ud"), times, noise=noise,
                        observables=[ob.projector({"d0": "u", "d1": "d"})])
    res = ds.simulate(sim)
    expected = 0.5 + 0.5 * np.cos(2 * np.pi * J * times) * np.exp(-0.5 * (2 * np.pi * J * s * times) ** 2)
    assert np.all(np.abs(res["P[ud]"] - expected) <= 5 * res.std_errors["P[ud]"] + 1e-12)


@pytest.mark.parametrize("t1,tphi", [(500.0, None), (None, 300.0), (800.0, 300.0)])
def test_markovian_t1_tphi_t2(t1, tphi):
    dev, f = qubit()
    sources = []
    if t1:
        sources.append(ds.Relaxation(t1))
    if tphi:
        sources.append(ds.Dephasing(tphi))
    times = np.linspace(0, 600, 13)
    obs = [ob.up_probability("d0"), ob.pauli({"d0": "X"}, name="X")]
    for state, name in (("u", "P_up[d0]"), ("+", "X")):
        sim = ds.Simulation(dev, ds.ProductState(state), times, noise=ds.NoiseModel(sources),
                            frame=ds.RotatingFrame(f), observables=obs)
        res = ds.simulate(sim)
        if name == "P_up[d0]":
            expected = np.exp(-times / t1) if t1 else np.ones_like(times)
        else:
            rate = (0.5 / t1 if t1 else 0.0) + (1.0 / tphi if tphi else 0.0)
            expected = np.exp(-rate * times)
        assert np.allclose(res[name], expected, atol=1e-8), (state, name)


def test_thermal_steady_state_and_t2_helper():
    dev, f = qubit()
    sim = ds.Simulation(dev, ds.ProductState("u"), [0.0, 5000.0],
                        noise=ds.NoiseModel([ds.Relaxation(200.0, excited_population=0.1)]),
                        frame=ds.RotatingFrame(f), observables=[ob.up_probability("d0")])
    assert ds.simulate(sim)["P_up[d0]"][-1] == pytest.approx(0.1, abs=1e-8)
    assert ds.Dephasing.from_t2(300.0, 800.0).Tphi == pytest.approx(tphi_from_t2(300.0, 800.0))


def test_ideal_is_the_empty_noise_model():
    dev = ds.lattice.chain(3, J=0.01)
    times = np.linspace(0, 100, 5)
    obs = [ob.spin("d1")]
    ideal = ds.simulate(ds.Simulation(dev, ds.ProductState("udu"), times, observables=obs))
    zero = ds.simulate(ds.Simulation(dev, ds.ProductState("udu"), times, observables=obs,
                                     noise=ds.NoiseModel([ds.QuasiStaticFrequency(0.0)], realizations=4)))
    assert ideal.metadata["n_realizations"] == 1
    assert zero.metadata["n_realizations"] == 4
    assert np.allclose(ideal["sz[d1]"], zero["sz[d1]"], atol=1e-12)
    assert np.allclose(zero.std_errors["sz[d1]"], 0.0, atol=1e-12)
    assert np.allclose(zero.final_state, np.outer(ideal.final_state, ideal.final_state.conj()))
