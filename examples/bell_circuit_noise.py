"""Bell-state circuit on two gradient-split dots: compile, inspect pulses, sweep noise.

Shows the phase-2 pipeline: OpenQASM -> native pulses in the qubit frame ->
state fidelity against the ideal circuit, under quasi-static and 1/f noise.
Writes the IR of the 1/f run to bell_circuit_noise.json.
"""

from pathlib import Path

import qdraw as qd
from qdraw import observables as ob

HERE = Path(__file__).parent
QASM = """OPENQASM 3.0;
include "stdgates.inc";
qubit[2] q;
h q[0];
cx q[0], q[1];
"""

dev = qd.lattice.chain(2, magnetic_field=(0, 0, 0.3))
qd.lattice.set_field_gradient(dev, (0, 0, 1e-4))      # ~280 MHz qubit splitting
obs = [ob.projector({"d0": "u", "d1": "u"}, name="P00"), ob.projector({"d0": "d", "d1": "d"}, name="P11")]
NOTES = [   # editor notes (LaTeX between $...$), saved in layout.gui.notes
    {"text": ("Bell circuit compiled to native pulses in the qubit frame. The script sweeps quasi-"
              "static $T_2^*$ and 1/f noise and prints the circuit fidelity."),
     "position": [-340, 70], "targets": ["d0", "d1"]},
    {"text": ("A gradient puts the dots $\\Delta E_z \\approx 280$ MHz apart, so the CZ is an adiabatic"
              " exchange pulse with $J \\ll \\Delta E_z$."),
     "position": [-70, -210], "targets": [["d0", "d1"]]},
    {"text": ("1/f noise, $S(f) \\propto 1/f$ from 1 Hz to 10 MHz, rms 0.2 MHz, correlated over 150 "
              "nm. Noise slower than one shot acts like a quasi-static offset."),
     "position": [170, 70], "targets": []},
]

sim = qd.Simulation.for_circuit(dev, QASM, observables=obs, points=2)
comp = sim.compiled()
print(f"qubit frequencies: {', '.join(f'{d} {f:.4f} GHz' for d, f in comp.frequencies.items())}")
for ins in comp.schedule.instructions:
    what = f"drive {list(ins.targets)}" if isinstance(ins, qd.Drive) else f"exchange {ins.dots}"
    print(f"  {ins.t0:6.1f} - {ins.end:6.1f} ns  {what}")
print(f"virtual Z left at the end: { {d: round(p, 3) for d, p in comp.virtual_phases.items()} }")
print(f"ideal run: F = {qd.simulate(sim).circuit_fidelity:.10f}\n")

print("T2* (ns)   F (quasi-static)")
for t2s in (20000, 5000, 2000, 1000):
    noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(t2s)], realizations=100, seed=0)
    res = qd.simulate(qd.Simulation.for_circuit(dev, QASM, observables=obs, points=2, noise=noise))
    print(f"{t2s:8d}   {res.circuit_fidelity:.4f}")

print("\nsigma (MHz)  F (1/f, 1 Hz - 10 MHz, correlation length 150 nm)")
for sigma in (0.05, 0.1, 0.2):
    src = qd.OneOverF.from_sigma(sigma * 1e-3, f_min=1e-9, f_max=1e-2, correlation_length=150.0)
    sim_1f = qd.Simulation.for_circuit(dev, QASM, observables=obs, points=2,
                                       noise=qd.NoiseModel([src], realizations=60, seed=0))
    print(f"{sigma:10.2f}   {qd.simulate(sim_1f).circuit_fidelity:.4f}")

sim_1f.layout = {"labels": {"d0": "Q1", "d1": "Q2"}, "gui": {"notes": NOTES}}
sim_1f.to_json(HERE / "bell_circuit_noise.json")
