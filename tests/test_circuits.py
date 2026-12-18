import copy
import json
import math

import numpy as np
import pytest

import qdraw as qd
from qdraw import observables as ob
from qdraw.circuits import CompilerSpec, parse_qasm


def gradient_chain(n=2, gradient=1e-4, J=0.0):
    dev = qd.lattice.chain(n, J=J, magnetic_field=(0, 0, 0.3))
    return qd.lattice.set_field_gradient(dev, (0, 0, gradient))   # ~280 MHz per 100 nm


CIRCUITS = [
    "qubit[2] q; h q[0]; cx q[0], q[1];",
    "qubit[2] q; x q[0]; rz(pi/3) q[0]; h q[1]; cz q[0], q[1]; sx q[1]; t q[0];",
    "qubit[2] q; h q; cp(pi/2) q[0], q[1]; h q;",
    "qubit[2] q; u(0.3, -1.1, 2.0) q[0]; ry(1.2) q[1]; cy q[0], q[1]; swap q[0], q[1]; rx(-0.7) q[0];",
]


@pytest.mark.parametrize("qasm", CIRCUITS)
def test_compiled_circuits_reach_ideal_output(qasm):
    res = qd.simulate(qd.Simulation.for_circuit(gradient_chain(), qasm, points=2))
    assert res.circuit_fidelity > 1 - 1e-8


def test_ghz_on_three_dot_chain_and_metadata():
    dev = gradient_chain(3)
    sim = qd.Simulation.for_circuit(dev, "qubit[3] q; h q[0]; cx q[0], q[1]; cx q[1], q[2];", points=2,
                                    observables=[ob.projector({"d0": "u", "d1": "u", "d2": "u"}, name="P000")])
    res = qd.simulate(sim)
    assert res.circuit_fidelity > 1 - 1e-7
    assert res["P000"][-1] == pytest.approx(0.5, abs=1e-6)
    assert res.metadata["circuit"]["exchange_pulses"] == 2


def test_virtual_z_bookkeeping_is_needed():
    dev = gradient_chain()
    sim = qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; h q[1]; cz q[0], q[1]; t q[1];", points=2)
    res = qd.simulate(sim)
    comp = sim.compiled()
    psi0 = sim.initial_vector()
    assert res.circuit_fidelity > 1 - 1e-8
    stripped = copy.deepcopy(comp)
    stripped.virtual_phases = {k: 0.0 for k in comp.virtual_phases}
    assert stripped.fidelity(res.final_state, psi0, dev) < 0.99


def test_exchange_area_sets_the_conditional_phase():
    dev = gradient_chain()
    sim = qd.Simulation.for_circuit(dev, "qubit[2] q; h q; cz q[0], q[1];", points=2)
    comp = sim.compiled()
    (ex,) = [i for i in comp.schedule.instructions if isinstance(i, qd.ExchangePulse)]
    assert ex.waveform.area() == pytest.approx(0.5)
    sim.initial_state = qd.StateVector(sim.initial_vector())
    sim.circuit = None
    sim.schedule = qd.Schedule([i if i is not ex else qd.ExchangePulse(ex.dots, qd.Hann(100, 0.005), ex.t0)
                                for i in comp.schedule.instructions])
    res = qd.simulate(sim)
    assert comp.fidelity(res.final_state, sim.initial_vector(), dev) < 0.9


def test_faster_cz_is_less_adiabatic():
    dev = gradient_chain()
    infid = []
    for t in (100, 40, 20):
        sim = qd.Simulation.for_circuit(dev, "qubit[2] q; h q; cz q[0], q[1];", points=2,
                                        compiler=CompilerSpec(two_qubit={"duration": t}))
        infid.append(1 - qd.simulate(sim).circuit_fidelity)
    assert infid[0] < infid[1] < infid[2] < 1e-4


def test_scheduling_delay_barrier_and_crosstalk():
    dev = gradient_chain()
    spec = CompilerSpec(drive_crosstalk={"d0": {"d1": 0.1}})
    comp = qd.Simulation.for_circuit(dev, "qubit[2] q; x q[0]; delay[100ns] q[0]; x q[0]; barrier q; x q[1];",
                                     compiler=spec).compiled()
    drives = comp.schedule.instructions
    assert [d.t0 for d in drives] == [0.0, 150.0, 200.0]
    assert comp.end == pytest.approx(250.0)
    assert drives[0].targets == {"d0": 1.0, "d1": 0.1}


def test_noise_lowers_circuit_fidelity():
    dev = gradient_chain()
    qasm = "qubit[2] q; h q[0]; cx q[0], q[1];"
    noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(2000.0), qd.Relaxation(5e4)],
                          realizations=40, seed=3)
    fid = qd.simulate(qd.Simulation.for_circuit(dev, qasm, points=2, noise=noise)).circuit_fidelity
    assert 0.9 < fid < 0.999


@pytest.mark.parametrize("qasm,match", [
    ("qubit[2] q; foo q[0];", "unsupported gate"),
    ("qubit[2] q; reset q[0];", "reset"),
    ("qubit[2] q; x q[2];", "out of range"),
    ("qubit[2] q; rx q[0];", "parameter"),
    ("qubit[3] q; cz q[0], q[2];", "uncoupled"),
])
def test_compiler_errors(qasm, match):
    dev = gradient_chain(3)
    with pytest.raises(ValueError, match=match):
        qd.Simulation.for_circuit(dev, qasm)


def test_cz_needs_a_frequency_difference():
    with pytest.raises(ValueError, match="adiabatic CPHASE"):
        qd.Simulation.for_circuit(gradient_chain(gradient=0.0), "qubit[2] q; cz q[0], q[1];")


def test_parser_handles_qasm2_registers_and_expressions():
    n, ops = parse_qasm('OPENQASM 2.0; include "qelib1.inc"; qreg a[1]; qreg b[2]; creg c[3];'
                        "u3(pi/2, -(pi)/4, 2*pi^1/8) b[1]; cx a[0], b[0]; measure b -> c;")
    assert n == 3
    assert [o.name for o in ops] == ["u3", "cx"]
    assert ops[0].qubits == (2,) and ops[1].qubits == (0, 1)
    assert ops[0].params == pytest.approx((math.pi / 2, -math.pi / 4, math.pi / 4))


def test_circuit_requires_qubit_frame():
    sim = qd.Simulation.for_circuit(gradient_chain(), "qubit[2] q; x q[0];")
    sim.frame = qd.LabFrame()
    with pytest.raises(ValueError, match="qubit frame"):
        sim.validate()


def test_per_qubit_exact_frame_matches_lab():
    dev = gradient_chain(J=0.003)
    dev.dots[1] = qd.Dot("d1", dev.dots[1].position, g=((2, 0, 0), (0, 2, 0), (0.1, 0, 2)),
                         local_field=dev.dots[1].local_field)
    f0, f1 = (float(x) for x in dev.larmor_frequencies())
    sch = (qd.Schedule().add(qd.Drive("d0", f0, qd.Constant(30, 0.01)))
           .add(qd.Drive("d1", f1, qd.Gaussian(40, 0.012, 8), t0=10))
           .add(qd.ExchangePulse(("d0", "d1"), qd.Hann(30, 0.02), t0=35)))
    # only z-diagonal observables are invariant under rotations at different frequencies
    obs = [ob.spin("d0"), ob.spin("d1"), ob.pauli({"d0": "Z", "d1": "Z"})]
    times = np.linspace(0, 70, 8)
    lab = qd.simulate(qd.Simulation(dev, qd.ProductState("u+"), times, sch, observables=obs))
    rot = qd.simulate(qd.Simulation(dev, qd.ProductState("u+"), times, sch, observables=obs,
                                    frame=qd.qubit_frame(dev, rwa=False, secular=False)))
    for o in obs:
        assert np.allclose(lab[o.name], rot[o.name], atol=1e-7), o.name


def test_secular_qubit_frame_keeps_slow_flip_flops():
    dev = qd.lattice.chain(2, J=0.002, magnetic_field=(0, 0, 0.3))
    dev.dots[1].frequency_offset = 0.004            # 4 MHz difference: flip-flops matter
    obs = [ob.projector({"d0": "u", "d1": "d"})]
    times = np.linspace(0, 400, 9)
    lab = qd.simulate(qd.Simulation(dev, qd.ProductState("ud"), times, observables=obs))
    rot = qd.simulate(qd.Simulation(dev, qd.ProductState("ud"), times, observables=obs,
                                    frame=qd.qubit_frame(dev)))
    assert np.allclose(lab["P[ud]"], rot["P[ud]"], atol=1e-8)
    j, delta = 0.002, 0.004                         # detuned swap: 1 - J^2/W^2 sin^2(pi W t)
    w = np.hypot(j, delta)
    assert np.allclose(rot["P[ud]"], 1 - (j / w) ** 2 * np.sin(np.pi * w * times) ** 2, atol=1e-8)


def test_circuit_document_round_trip_with_layout():
    sim = qd.Simulation.for_circuit(gradient_chain(), CIRCUITS[0], points=3,
                                    compiler=CompilerSpec(drive_crosstalk={"d0": {"d1": 0.05j}}))
    sim.layout = {"labels": {"d0": "P1"}, "view": {"zoom": 1.5}}
    doc = json.loads(sim.to_json())
    qd.validate_document(doc)
    again = qd.Simulation.from_dict(doc)
    assert again.to_dict() == sim.to_dict()
    assert again.layout == sim.layout
    assert qd.simulate(again).circuit_fidelity == pytest.approx(qd.simulate(sim).circuit_fidelity, abs=1e-12)


def test_old_documents_migrate_preserving_the_physical_state():
    doc = qd.Simulation(qd.lattice.chain(2, J=0.01), qd.ProductState("ud"), [0, 10]).to_dict()
    for key in ("circuit", "compiler", "layout"):
        doc.pop(key)
    for c in doc["device"]["couplings"]:
        c.pop("charge_sensitivity")
    for d in doc["device"]["dots"]:
        d.pop("charge_sensitivity")
    doc["schema_version"] = "0.1"
    doc["initial_state"] = {"type": "product", "spins": "01"}          # old: 0 = up, 1 = down
    sim = qd.Simulation.from_dict(doc)
    assert sim.to_dict()["schema_version"] == qd.SCHEMA_VERSION
    assert sim.initial_state.spins == "ud"
    old_vec = [[0, 0], [1, 0], [0, 0], [0, 0]]                          # old index 1 = |up, down>
    doc["initial_state"] = {"type": "vector", "amplitudes": old_vec}
    v = qd.Simulation.from_dict(doc).initial_vector()
    assert np.allclose(v, qd.ProductState("ud").vector(sim.device))
