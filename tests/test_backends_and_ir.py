import json
import threading
import time

import numpy as np
import pytest

import qdraw as ds
from qdraw import observables as ob


def driven_pair(noise=None):
    dev = ds.lattice.chain(2, J=0.002, magnetic_field=(0, 0, 0.05))
    ds.lattice.set_field_gradient(dev, (0, 0, 2e-4))
    f0, f1 = (float(x) for x in dev.larmor_frequencies())
    sch = (ds.Schedule()
           .add(ds.Drive("d0", f0, ds.Gaussian(40, 0.0125, 10)))
           .add(ds.Drive({"d1": 0.8}, f1, ds.Hann(30, 0.02), t0=10, phase=0.4))
           .add(ds.ExchangePulse(("d0", "d1"), ds.Constant(25, 0.01), t0=45))
           .add(ds.Detuning("d1", ds.Ramp(15, 0.0, 0.004), t0=70)))
    obs = [ob.spin("d0"), ob.spin("d1", "X"), ob.spin_correlation("d0", "d1"),
           ob.singlet_probability("d0", "d1")]
    return ds.Simulation(dev, ds.ProductState("ud"), np.linspace(0, 100, 21), sch,
                         noise=noise or ds.NoiseModel(), frame=ds.RotatingFrame(0.5 * (f0 + f1)),
                         observables=obs)


@pytest.mark.parametrize("noisy", [False, True])
def test_scipy_matches_qutip(noisy):
    pytest.importorskip("qutip")
    noise = ds.NoiseModel([ds.Relaxation(400.0), ds.Dephasing(250.0, dots=["d1"])]) if noisy else None
    sim = driven_pair(noise)
    a = ds.simulate(sim, "scipy")
    b = ds.simulate(sim, "qutip")
    for o in sim.observables:
        assert np.allclose(a[o.name], b[o.name], atol=2e-6), o.name


def test_json_round_trip_reproduces_results():
    noise = ds.NoiseModel([ds.QuasiStaticFrequency({"d0": 0.001, "d1": 0.002}),
                           ds.QuasiStaticExchange(0.02), ds.Relaxation(1e3, excited_population=0.01),
                           ds.Dephasing(500.0)], realizations=3, seed=9)
    sim = driven_pair(noise)
    text = sim.to_json()
    ds.validate_document(json.loads(text))
    again = ds.Simulation.from_json(text)
    assert again.to_dict() == sim.to_dict()
    a, b = ds.simulate(sim), ds.simulate(again)
    for o in sim.observables:
        assert np.array_equal(a[o.name], b[o.name])


def test_all_state_and_waveform_types_serialize():
    dev = ds.lattice.triangular(2, 2, J=0.01)
    dev.dots[0] = ds.Dot("d0_0", (0, 0), g=((2, 0, 0), (0, 2, 0), (0.1, 0, 2)), local_field=(0, 0, 1e-3))
    states = [ds.ProductState("u+rl"), ds.SingletPairs([("d0_0", "d1_0")], others="+"),
              ds.SingletPairs([("d0_0", "d1_0")], spins="ddud"),
              ds.StateVector(np.arange(16) + 1j)]
    sch = ds.Schedule().add(ds.ExchangePulse(("d0_0", "d0_1"), [ds.Ramp(5, 0, 0.01), ds.Samples(1.0, [0.01, 0.02])]))
    for st in states:
        sim = ds.Simulation(dev, st, [0.0, 7.0], sch, observables=[ob.projector({"d0_0": "u", "d1_1": "d"})])
        doc = sim.to_dict()
        ds.validate_document(doc)
        assert ds.Simulation.from_dict(doc).to_dict() == doc


def test_invalid_documents_are_rejected():
    jsonschema = pytest.importorskip("jsonschema")
    doc = driven_pair().to_dict()
    bad = json.loads(json.dumps(doc))
    bad["schedule"]["instructions"][0]["waveform"][0]["sigma"] = -1
    with pytest.raises(jsonschema.ValidationError):
        ds.validate_document(bad)
    bad = json.loads(json.dumps(doc))
    bad["schedule"]["instructions"][2]["dots"] = ["d0", "nope"]
    sim = ds.Simulation.from_dict(bad)
    with pytest.raises(KeyError):
        sim.validate()


def test_exchange_pulse_requires_coupling():
    sim = ds.Simulation(ds.lattice.chain(3), ds.ProductState("udu"), [1.0],
                        ds.Schedule().add(ds.ExchangePulse(("d0", "d2"), ds.Constant(1, 0.01))))
    with pytest.raises(ValueError, match="uncoupled"):
        sim.validate()


def test_jsonschema_is_a_core_dependency():
    """A plain `pip install qdraw` must load and run files; 0.7 needed the [test] extra for that."""
    from importlib.metadata import requires
    core = [r for r in requires("qdraw") or [] if "extra ==" not in r]
    assert any(r.replace(" ", "").startswith("jsonschema") for r in core)


def test_files_with_a_byte_order_mark_load(tmp_path):
    """Windows PowerShell 5 writes UTF-8 with a BOM."""
    path = tmp_path / "bom.qdraw.json"
    path.write_bytes(b"\xef\xbb\xbf" + driven_pair().to_json().encode("utf-8"))
    assert ds.Simulation.from_json(path).device.n_sites == 2


@pytest.mark.parametrize("lindblad", [False, True])
def test_cancel_stops_a_running_integration(lindblad):
    """0.7 only checked between noise realizations, so ideal and T1/Tphi runs could not be stopped."""
    dev = ds.lattice.chain(4, J=0.01, magnetic_field=(0, 0, 1.0))
    sch = ds.Schedule().add(ds.Drive("d0", float(dev.larmor_frequencies()[0]), ds.Constant(2000, 0.001)))
    noise = ds.NoiseModel([ds.Relaxation(1e4)]) if lindblad else ds.NoiseModel()
    sim = ds.Simulation(dev, ds.ProductState("udud"), [0, 2000], sch, noise=noise)   # lab frame, 28 GHz: minutes
    stop = threading.Event()
    threading.Timer(0.3, stop.set).start()
    t0 = time.perf_counter()
    with pytest.raises(ds.Cancelled):
        ds.simulate(sim, cancel=stop.is_set)
    assert time.perf_counter() - t0 < 5
    with pytest.raises(ds.Cancelled):
        ds.simulate(driven_pair(), cancel=lambda: True)


def test_singlets_with_per_dot_spins():
    dev = ds.lattice.chain(4)
    v = ds.SingletPairs([("d1", "d2")], spins="uddd").vector(dev)
    singlet = (np.kron([0, 1], [1, 0]) - np.kron([1, 0], [0, 1])) / np.sqrt(2)   # (|ud> - |du>)/sqrt2
    assert np.allclose(v, np.kron(np.kron([0, 1], singlet), [1, 0]))              # d0 up, d3 down
    with pytest.raises(ValueError, match="3 spins"):
        ds.SingletPairs([("d1", "d2")], spins="udd").vector(dev)
    with pytest.raises(ValueError, match="unknown single-spin"):
        ds.SingletPairs([("d1", "d2")], spins="uxdd")
