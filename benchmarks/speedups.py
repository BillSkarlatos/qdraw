"""Time the plain solver against batched realizations and S_z sectors, and check they agree.

    python benchmarks/speedups.py            # all cases (the 12-dot plain run takes about 2 minutes)
    python benchmarks/speedups.py --quick    # skip the slow plain reference
"""

import sys
import time

import numpy as np

import qdraw as qd
from qdraw import observables as ob

PLAIN = qd.ScipyBackend(batch=False, sectors=False)
FAST = qd.ScipyBackend()


def two_spins_with_charge_noise():
    dev = qd.lattice.chain(2, magnetic_field=(0, 0, 0.3))
    dev.couplings.clear(); dev.validate()
    qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))
    for d in dev.dots:
        d.charge_sensitivity = 2e-5
    f = [float(x) for x in dev.larmor_frequencies()]
    sch = (qd.Schedule().add(qd.Drive("d0", f[0], qd.Gaussian(50, 0.0167, 12.5)))
           .add(qd.Drive("d0", f[0], qd.Gaussian(50, 0.0167, 12.5), t0=250))
           .add(qd.Drive("d1", f[1], qd.Constant(400, 0.005))))
    return qd.Simulation(dev, qd.ProductState("dd"), np.linspace(0, 450, 226), sch, frame=qd.qubit_frame(dev),
                         noise=qd.NoiseModel([qd.ChargeNoise(0.5, correlation_length=100.0),
                                              qd.QuasiStaticFrequency.from_t2star(300)], realizations=40, seed=1),
                         observables=[ob.spin("d0"), ob.spin("d1")])


def bell_with_charge_noise():
    dev = qd.lattice.chain(4, magnetic_field=(0, 0, 0.3))
    qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))
    for d in dev.dots:
        d.charge_sensitivity = 2e-5
    for c in dev.couplings:
        c.charge_sensitivity = 0.02
    noise = qd.NoiseModel([qd.ChargeNoise(0.5, correlation_length=100.0)], realizations=20, seed=3)
    return qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; cx q[0], q[1];", points=101, noise=noise,
                                     observables=[ob.spin(d) for d in dev.dot_ids])


def heisenberg(n, pulsed):
    rng = np.random.default_rng(n)
    dev = qd.lattice.from_edges({f"d{k}": (100.0 * k, 0) for k in range(n)}, [(f"d{k}", f"d{k + 1}") for k in range(n - 1)],
                                rng.uniform(0.003, 0.008, n - 1), magnetic_field=(0, 0, 0.3))
    sch = qd.Schedule()
    if pulsed:
        sch.add(qd.ExchangePulse(("d0", "d1"), qd.Hann(40, 0.02), t0=10))
    return qd.Simulation(dev, qd.ProductState("du" * (n // 2)), np.linspace(0, 100, 21), sch,
                         frame=qd.RotatingFrame(float(np.mean(dev.larmor_frequencies()))),
                         observables=[ob.spin(d) for d in dev.dot_ids])


CASES = [
    ("2 spins, pulses, 1/f charge noise, 40 realizations", two_spins_with_charge_noise, False),
    ("Bell circuit on 4 dots, charge noise, 20 realizations", bell_with_charge_noise, False),
    ("14-dot Heisenberg chain with an exchange pulse", lambda: heisenberg(14, True), False),
    ("12-dot Heisenberg chain, static", lambda: heisenberg(12, False), True),
]

if __name__ == "__main__":
    quick = "--quick" in sys.argv
    for label, build, slow in CASES:
        sim = build()
        t = time.perf_counter(); fast = qd.simulate(sim, FAST); tf = time.perf_counter() - t
        if quick and slow:
            print(f"{label:55s} fast {tf:6.2f} s (plain reference skipped)")
            continue
        t = time.perf_counter(); plain = qd.simulate(sim, PLAIN); tp = time.perf_counter() - t
        diff = max(np.abs(plain[k] - fast[k]).max() for k in plain.expectations)
        if plain.circuit_fidelity is not None:
            diff = max(diff, abs(plain.circuit_fidelity - fast.circuit_fidelity))
        print(f"{label:55s} {tp:7.2f} s -> {tf:5.2f} s  ({tp / tf:5.1f}x)  max difference {diff:.0e}")
