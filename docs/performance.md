[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Performance

Two exact speed-ups are on by default in the built-in solver. Results match the plain solver to the integrator tolerance; `tests/test_speedups.py` checks this.

- **Symmetry sectors.** When the Hamiltonian and every requested observable conserve total S_z (Heisenberg chains, exchange and detuning pulses, z-noise) and there are no jump operators, each magnetization sector is evolved on its own.
- **Batched realizations.** Systems of up to 6 dots integrate chunks of noise realizations as one system. Shared envelopes are evaluated once per step, and 1/f traces are interpolated as one stacked array.

Measured with `python benchmarks/speedups.py`:

| Case | Before | Now |
|---|---|---|
| 2 spins, pulses, 1/f charge noise, 40 realizations | 2.1 s | 0.2 s |
| Bell circuit on 4 dots, charge noise, 20 realizations | 3.0 s | 0.5 s |
| 14-dot Heisenberg chain with an exchange pulse | 0.9 s | 0.2 s |
| 12-dot Heisenberg chain, static | 120 s | 1.0 s |
| 16-dot Heisenberg chain, static (65,536 states) | impractical | 0.6 s |

Both can be switched off with `ScipyBackend(batch=False, sectors=False)`.

T1/Tφ runs integrate the master equation with a sparse Liouvillian (sparse operators on ρ when the Liouvillian would exceed `liouvillian_max_nnz`). A 50 ns run of a chain with T1 takes 0.2 s for 6 dots, 2.7 s for 8 (the QuTiP backend takes 6.7 s) and 70 s for 10.

**Long chains: the `mps` backend.** Use `qd.simulate(sim, "mps")`, or `qd.get_backend("mps", dt=0.1, max_bond=128, cutoff=1e-14)` to set the time step (ns), the largest bond and the truncation.

- **Error:** the default dt gives about 1e-5 for J ~ 10 MHz, falling as dt².
- **Frame:** use a rotating frame; the lab frame needs a far smaller dt.
- **Checks:** halve dt and lower the cutoff; `metadata["mps"]` reports dt, the largest bond and the discarded weight.

| Néel quench, J = 10 MHz, 50 ns, qubit frame | Time | Largest bond | Memory |
|---|---|---|---|
| 60-dot chain | 37 s | 55 | 0.12 GB |
| 100-dot chain | 66 s | 55 | 0.12 GB |
| 2 × 10 ladder (20 ns) | 48 s | 128 (the cap) | |

With T1 on a 40-dot chain, one 50 ns trajectory takes 15 s.

Scope of the MPS backend:

- **Terms:** any one- and two-dot terms. Coupled dots that aren't neighbours in the chain order are brought together with SWAP gates.
- **Dot order:** chosen automatically (reverse Cuthill–McKee: a ladder goes rung by rung, a ring zig-zags); results come back in your dot order.
- **Cost:** the bond dimension grows with the width of a 2D lattice, and a ring needs roughly the square of an open chain's, so wide lattices and long rings are slow.
- **T1/Tφ:** quantum trajectories, one per noise realization (`NoiseModel(..., realizations=300)`), with jump times resolved to dt. The result carries the statistical error bars, and up to 20 dots the averaged density matrix.
- **States:** product initial states work on any number of dots, other states on up to 20. The final state, and so the circuit fidelity, is returned up to 20 dots.
