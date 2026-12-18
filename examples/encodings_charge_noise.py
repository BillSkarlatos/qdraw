"""Single-qubit gates in three encodings under one charge-noise specification.

The environment (sqrt S_eps at 1 Hz, 1/f band, correlation length) is the
same for every encoding; only the device and its sensitivities differ. The
sensitivity values below are illustrative, not calibrated to a device. Note
that logical X rotations of an ST qubit are virtual (native Z), so the
comparison uses RY, which needs a physical pulse in every encoding.
Writes the IR of the ST run to encodings_charge_noise.json.
"""

from pathlib import Path

import qdraw as qd

HERE = Path(__file__).parent
QASM = "qubit[1] q; ry(pi/2) q[0];"   # a physical pulse in every encoding
DF_DEPS = 1e-4      # Larmor shift per potential fluctuation, GHz/ueV (0.1 MHz/ueV)
DLNJ_DEPS = 0.02    # relative exchange sensitivity, 1/ueV
NOTES = [   # editor notes (LaTeX between $...$), saved in layout.gui.notes
    {"text": ("Singlet–triplet qubit: $|0\\rangle = |S\\rangle$, $|1\\rangle = |T_0\\rangle$. The RY is "
              "resonant exchange, $J(t) = w\\,[1 + \\cos(2\\pi f t + \\phi)]$ with $f = \\Delta E_z "
              "\\approx 140$ MHz."),
     "position": [-340, 70], "targets": ["d0", "d1"]},
    {"text": ("Charge noise moves both: the dots by 0.1 MHz/µeV, the exchange by $\\delta J/J = (d\\ln "
              "J/d\\varepsilon)\\,\\delta\\varepsilon$ with $d\\ln J/d\\varepsilon = 0.02$/µeV."),
     "position": [-70, -210], "targets": [["d0", "d1"]]},
    {"text": ("One environment for every encoding: $\\sqrt{S_\\varepsilon(1\\,\\mathrm{Hz})} = "
              "1\\,\\mu\\mathrm{eV}/\\sqrt{\\mathrm{Hz}}$, 1/f up to 10 MHz, 100 nm correlation length. "
              "The script compares LD, ST and EO gate errors."),
     "position": [170, 70], "targets": []},
]


def device(n_dots: int, gradient: float) -> qd.Device:
    dev = qd.lattice.chain(n_dots, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, gradient))
    for d in dev.dots:
        d.charge_sensitivity = DF_DEPS
    for c in dev.couplings:
        c.charge_sensitivity = DLNJ_DEPS
    return dev


setups = {
    "ld": device(1, 0.0),
    "st": device(2, 5e-5),        # ~140 MHz Zeeman difference for resonant exchange control
    "eo": device(3, 0.0),         # exchange-only: uniform field
}

print(f"circuit: {QASM}")
print("sqrt S(1 Hz)   " + "   ".join(f"{e:>14s}" for e in setups))
for amp in (0.0, 0.5, 1.0, 2.0):
    row = []
    for enc, dev in setups.items():
        noise = qd.NoiseModel([qd.ChargeNoise(amp, f_max=1e-2, correlation_length=100.0)] if amp else [],
                              realizations=40, seed=0)
        sim = qd.Simulation.for_circuit(dev, QASM, encoding=enc, points=2, noise=noise)
        res = qd.simulate(sim)
        row.append(f"{max(1 - res.circuit_fidelity, 0.0):.2e} ({res.metadata['circuit']['end']:.0f} ns)")
        if enc == "st" and amp == 1.0:
            sim.layout = {"gui": {"notes": NOTES}}
            sim.to_json(HERE / "encodings_charge_noise.json")
    print(f"{amp:5.1f} ueV/rtHz  " + "   ".join(f"{r:>14s}" for r in row))
print("entries: gate infidelity 1 - F (gate duration)")

# -- two-qubit Bell circuit at one noise level ----------------------------------------------
BELL = "qubit[2] q; h q[0]; cx q[0], q[1];"
two_qubit = {"ld": device(2, 1e-4), "st": device(4, 5e-5), "eo": device(6, 0.0)}
noise = qd.NoiseModel([qd.ChargeNoise(1.0, f_max=1e-2, correlation_length=100.0)], realizations=10, seed=0)
print(f"\ncircuit: {BELL} at 1.0 ueV/rtHz")
for enc, dev in two_qubit.items():
    res = qd.simulate(qd.Simulation.for_circuit(dev, BELL, encoding=enc, points=2, noise=noise))
    m = res.metadata["circuit"]
    print(f"  {enc}: 1 - F = {1 - res.circuit_fidelity:.2e}, leakage {res.circuit_leakage:.1e}, "
          f"{m['end']:.0f} ns, {m['drive_pulses'] + m['exchange_pulses']} pulses")
