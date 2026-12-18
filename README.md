# QDraw

Open-source simulator for spin qubits in quantum-dot arrays: Heisenberg chains and arbitrary lattice topologies, ideal and noisy dynamics through one pipeline, and OpenQASM circuits compiled to native pulses for single-spin (LD), singlet-triplet (ST) and exchange-only (EO) qubits.

Version 0.11.1 adds a lattice-protein folding example: the HP model, encoded with two-body terms only, folded by quantum annealing on five dots.

Version 0.11 adds bond physics to the editor and annotated examples. Couplings can start in a singlet, pulses can ramp, and Results shows each coupling's singlet probability. Nine editor examples in `examples/gui/` carry LaTeX notes with the analytic results they show, including a valence-bond model of peptide bond formation.

Version 0.10 adds notes to the editor: text boxes with LaTeX that point at dots and couplings.

Version 0.9.1 gives the editor a dark purple theme.

Version 0.9 extends the MPS backend to rings, ladders and other 2D lattices (swap gates, with an automatic dot order) and to T1/Tφ (quantum trajectories).

Version 0.8 adds an MPS (TEBD) backend: chains of 60–100 dots run in about a minute, where exact methods stop at about 20.

Version 0.7 adds a sourced material database, starting with GaAs, and full support for negative g-factors. It builds on the exact speed-ups, the phase-2 physics and the drag-and-drop schematic editor.

Version 0.7.1 fixes: T1 now relaxes to the ground state for g < 0 (it relaxed into the excited state); short ST pulses use whole modulation periods (small rotations had 1 − F up to 10⁻²); jsonschema is a core dependency (a plain install could not load files); Cancel stops any run and T1/Tφ runs are 3–13× faster; the editor's server refuses requests from other websites. Files with a byte-order mark now load.

Version 0.7.2 fixes the editor's Stop button on Windows: the server answered before reading the request body, the late body reset the connection, and Windows dropped the reply (WinError 10053). Every request is now read in full before the reply.

## Install

```bash
pip install -e .                 # core: numpy, scipy, jsonschema
pip install -e ".[test,plot]"    # + pytest, qutip, matplotlib
pytest                           # 278 tests, about two minutes
```

## Draw and run

```bash
qdraw gui                        # opens the editor at http://127.0.0.1:8765
```

The editor works like a SPICE schematic. Everything runs locally and the page makes no outside requests.

- **Place dots:** drag the dot from the toolbar onto the grid, or press D and click. Lattice… places whole chains, rings, ladders, square or triangular arrays.
- **Couple dots:** press W, then drag from one dot to another. Each coupling is drawn with a barrier bar and its J.
- **Set properties:** select a dot or coupling to edit it on the right: g-factor, local field, charge sensitivity, initial spin (or double-click a dot to cycle it), and J. A coupling can start the run with its two dots in a singlet (dashed, dots marked S). With nothing selected the panel shows the device, where a linear field gradient can be applied.
- **Choose what to run:** in Pulses mode, add exchange, drive or detuning pulses and edit them in the Pulses tab: square, Hann, Gaussian, or a ramp from one value to another. Each pulse shows its effect, such as a rotation angle or SWAP. In Circuit mode, write OpenQASM and pick LD, ST or EO qubits; the compiled pulses appear on the timeline and qubit groupings are outlined, in red if they can't work.
- **Run and probe:** set duration and noise (charge noise, T2*, T1, Tφ), press Run (Ctrl+Enter), then click any dot to probe its trace. Results show ⟨Sz⟩ per dot, the singlet probability P_S = 1/4 − ⟨S_i·S_j⟩ per coupling (Bonds; click a coupling to probe it) and, for circuits, P(|0⟩) per qubit. Results export to CSV. Cancel stops any run.
- **Notes:** the Note tool (N) adds a text box: click a dot or coupling to point at it, or empty grid for a free note. Type in the side panel; LaTeX between `$…$` or `$$…$$` is rendered with KaTeX (bundled, MIT licence, works offline). "Point to dots and couplings" adds or removes targets by clicking, so one note can point at several. Notes move with the Select tool, follow renamed dots, and are saved in the file (`layout.gui.notes`). The editor runs up to 20 dots, or 10 with T1/Tφ; larger systems run from Python.
- **Files:** Save writes a complete `.qdraw.json` simulation file, which also runs from Python or `qdraw run`. Open accepts any QDraw file and keeps content the editor doesn't show, such as g-tensors or chirped pulses.

Shortcuts: S select, D dot, W couple, X delete tool, Delete removes the selection, arrows nudge, F fits the view, Space+drag or middle-drag pans, the wheel zooms, Ctrl+Z / Ctrl+Shift+Z undo and redo.

From the command line: `qdraw run file.qdraw.json` writes `file.qdraw.results.json`, and `qdraw validate file.qdraw.json` checks a file.

## Quickstart

Analog dynamics on a lattice:

```python
import numpy as np
import qdraw as qd
from qdraw import observables as ob

dev = qd.lattice.chain(4, J=0.01, magnetic_field=(0, 0, 0.2))   # J in GHz, B in T
for d in dev.dots:
    d.charge_sensitivity = 1e-4                                  # GHz/ueV
sim = qd.Simulation(
    device=dev,
    initial_state=qd.ProductState("udud"),
    times=np.linspace(0, 200, 101),                              # ns
    schedule=qd.Schedule().add(qd.ExchangePulse(("d1", "d2"), qd.Hann(40, 0.02), t0=20)),
    noise=qd.NoiseModel([qd.ChargeNoise(1.0, correlation_length=150),       # sqrt S(1 Hz) in ueV/rtHz
                         qd.QuasiStaticFrequency.from_t2star(2000), qd.Relaxation(T1=1e4)],
                        realizations=100, seed=0),
    frame=qd.qubit_frame(dev),
    observables=[ob.spin(d) for d in dev.dot_ids],
)
res = qd.simulate(sim)               # or qd.simulate(sim, "qutip")
sim.to_json("run.json")              # the same run as a validated IR document
```

Circuits, in any encoding:

```python
dev = qd.lattice.chain(4, magnetic_field=(0, 0, 0.3))
qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))                # ~140 MHz between neighbours
bell = "qubit[2] q; h q[0]; cx q[0], q[1];"
qd.simulate(qd.Simulation.for_circuit(dev, bell)).circuit_fidelity                 # LD on d0, d1
res = qd.simulate(qd.Simulation.for_circuit(dev, bell, encoding="st"))            # ST on (d0,d1), (d2,d3)
res.circuit_fidelity, res.circuit_leakage
```

The scripts in `examples/` cover a Néel quench on an 8-dot chain, a Bell circuit swept over quasi-static and 1/f noise, and LD, ST and EO single- and two-qubit gates under one charge-noise specification. All three export their IR, with notes for the editor. `peptide_bond_formation.py` checks the peptide model below against its analytic results and plots them. `lattice_protein_folding.py` checks the folding encoding against the geometry of every walk, prints the Ising coefficients, and anneals for several times T.

Open the files in `examples/gui/` in the editor. Each has notes with the physics it shows:

| File | What it shows |
|---|---|
| `rabi_ramsey` | Ramsey fringe decay with T2* and a Rabi oscillation |
| `heisenberg_chain` | Néel quench on 6 dots; short-time melting by coordination number |
| `bell_circuit` | Bell circuit on LD qubits with charge and quasi-static noise |
| `square_4x4_neel_quench` | 16-dot Néel quench; the bond sum Σ P_S = 12 stays fixed |
| `ladder_2x6_rung_singlets` | Rung singlets dressed by the legs; the triplon gap expansion |
| `frustrated_triangles` | A frozen singlet on an equilateral triangle, a resonating one on an isosceles one |
| `ring_12_magnon` | One magnon spreading as Bessel functions around a 12-dot ring |
| `ghz_2x3_circuit` | A 6-qubit GHZ circuit along a snake on a 2 × 3 array |
| `peptide_bond_formation` | Valence-bond model of C–OH + N–H → C–N + O–H: barrier, sudden versus adiabatic, and why the peptide bond is planar and trans |
| `lattice_protein_folding` | HP-model folding of HPPHPPH by quantum annealing: one dot per turn, exchange as J Sz Sz across a gradient, P(fold) = 0.93 in 1.5 µs |

`tests/test_examples.py` loads every example, renders every note with KaTeX, and checks the formulas the notes quote.

## Materials

A device can name its host material; every dot then takes the material's g-factor, and the editor shows the key values with their sources.

```python
dev = qd.lattice.chain(4, J=0.005, magnetic_field=(0, 0, 0.5), material="GaAs")   # g = -0.44 on every dot
gaas = qd.materials.get("GaAs")
gaas.larmor_per_tesla            # 6.158 GHz/T
gaas.band_gap(300)               # 1.4225 eV (Varshni)
gaas.confinement_length(3.0)     # 19.5 nm harmonic-dot length for a 3 meV orbital spacing
gaas["electron_mass"].cite()     # value, temperature, reference and table
```

- **Data.** Each material is a JSON file in `src/qdraw/materials/data/`. Every value records its unit, source, the table or page it comes from, the temperature where it matters, and the values from other sources it was checked against. `docs/materials-GaAs.md` is the generated provenance table.
- **GaAs sources.** Vurgaftman, Meyer and Ram-Mohan (2001) for band parameters, plus Adachi (1985, 1987, 1992) for lattice, dielectric, elastic, piezoelectric and phonon parameters. The measured electron g-factor (−0.44, Weisbuch and Hermann 1977) is the one value not in those sources; the 8-band k·p estimate from them is −0.32.
- **Derived quantities.** Varshni gaps, the k·p electron mass and g-factor, effective Rydberg and Bohr radius, harmonic-dot length versus orbital energy, hole masses, sound velocities and atom density. All are computed from the stored values, not stored.
- **Next materials.** Binary materials are new JSON files. Alloys such as InGaAs use `materials.Alloy`, interpolating two end members with bowing parameters (Vurgaftman's tables give them).
- **Negative g.** Frames and the compiler use signed Zeeman frequencies, so LD, ST and EO circuits run with g < 0. \|0⟩ stays \|↓⟩, which is the excited state when g < 0.

## Performance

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

T1/Tφ runs integrate the master equation with a sparse Liouvillian (sparse operators on ρ when the Liouvillian would exceed `liouvillian_max_nnz`). A 50 ns run of a chain with T1 takes 0.2 s for 6 dots, 2.7 s for 8 (36 s in 0.7; the QuTiP backend takes 6.7 s) and 70 s for 10.

**Long chains: the `mps` backend.** `qd.simulate(sim, "mps")`, or `qd.get_backend("mps", dt=0.1, max_bond=128, cutoff=1e-14)` to set the time step (ns), the largest bond and the truncation. It runs TEBD with a symmetric second-order step, so the error falls as dt². Use it in a rotating frame: there the default dt gives about 1e-5 for J ~ 10 MHz, while the lab frame needs a far smaller dt. Check results by halving dt and lowering the cutoff; `metadata["mps"]` reports dt, the largest bond and the discarded weight.

| Néel quench, J = 10 MHz, 50 ns, qubit frame | Time | Largest bond | Memory |
|---|---|---|---|
| 60-dot chain | 37 s | 55 | 0.12 GB |
| 100-dot chain | 66 s | 55 | 0.12 GB |
| 2 × 10 ladder (20 ns) | 48 s | 128 (the cap) | |

With T1 on a 40-dot chain, one 50 ns trajectory takes 15 s.

Scope: any one- and two-dot terms. Dots that are coupled but not neighbours in the chain order are brought together with SWAP gates; the backend picks the chain order itself (reverse Cuthill–McKee: a ladder goes rung by rung, a ring zig-zags) and reports results in your dot order. The bond dimension grows with the width of a 2D lattice, and a ring needs roughly the square of an open chain's, so wide lattices and long rings are slow. T1/Tφ run as quantum trajectories, one per noise realization (`NoiseModel(..., realizations=300)`), with jump times resolved to dt; the result carries the statistical error bars, and up to 20 dots the averaged density matrix. Product initial states work on any number of dots, other states on up to 20, and the final state (so the circuit fidelity) is returned up to 20 dots.

## Conventions

| Quantity | Unit / convention |
|---|---|
| Frequencies, energies | GHz (E/h); solved equation is dψ/dt = −i 2π H(t) ψ |
| Time, field, length | ns, T, nm |
| Lindblad rates | 1/ns (not angular) |
| Spin operators | S = σ/2, σz\|↑⟩ = +\|↑⟩; Pauli strings are spin operators |
| Computational basis | \|0⟩ = \|↓⟩, \|1⟩ = \|↑⟩ for every material (\|0⟩ is the ground state when g > 0, the excited state when g < 0); ST: \|0⟩ = \|S⟩, \|1⟩ = \|T0⟩; EO (gauge S_z = −1/2): \|0⟩ = singlet on the first pair |
| Tensor order | site 0 = leftmost factor (QuTiP order; Qiskit is reversed) |
| Exchange | J (S_i·S_j − 1/4): singlet at −J; a square pulse of length 1/(2J) is a SWAP |
| Zeeman | μ_B/h · Bᵀ g S per dot, plus `frequency_offset` on S_z |
| Drive | lab: 2\|w\|Ω(t) cos(2πf t + φ + arg w) S_x; under RWA Ω is the Rabi frequency |
| Charge noise | √S_ε at 1 Hz in µeV/√Hz, S_ε ∝ 1/f^α; dot sensitivity d f/dε in GHz/µeV; coupling sensitivity d ln J/dε in 1/µeV |
| Low-level 1/f noise | one-sided S(f) = A / f^α, f in GHz, A in GHz^(1+α) |

## Architecture

- **Pauli-sum core** (`pauli.py`). Every operator is a sum of Pauli strings and never a matrix. Per-site ladder decomposition gives each component its rotation frequency Σₖ sₖfₖ.
- **Device graph** (`device.py`, `lattice.py`). Dots carry g-tensors, local fields and offsets; couplings carry J and DM vectors. Generators cover chains, rings, ladders, square and triangular lattices, edge lists, and micromagnet gradients.
- **Schedule** (`schedule.py`, `waveforms.py`). Exchange, drive (with per-dot complex weights) and detuning instructions, built from constant, ramp, Gaussian, Hann and sampled segments.
- **Frames.** `LabFrame`, a global `RotatingFrame`, or the per-dot qubit frame (`qubit_frame`). `secular=True` drops only terms oscillating at or above half the smallest frame frequency, so MHz flip-flops between qubits with different frequencies are kept. With `rwa=False, secular=False` the frame change is exact.
- **Encodings** (`encodings.py`). Each encoding defines its logical basis, the native basis it is compiled in, and its virtual-Z frame update.
- **Circuits** (`circuits.py`). A dependency-free OpenQASM 2/3 subset is parsed: standard gates, several registers, broadcast, `barrier`, `delay[...]`. Single-qubit gates are merged per qubit before compiling. Two-qubit gates need a coupling; routing is not implemented. `Result.circuit_fidelity` compares the final state, with leftover virtual phases applied, to the ideal circuit output, and `Result.circuit_leakage` reports the population outside the code space.
  - **LD:** one resonant drive pulse plus virtual Z (RZ·RY·RZ).
  - **ST:** the single-qubit pulse is resonant exchange modulation at ΔE_z, J = w(1 + cos(2πft + φ(t))), with a fixed peak, a length that scales with the rotation angle, and a phase chirp that cancels the second-order shift of the unavoidable dc part. Logical X rotations are virtual.
  - **EO:** any single-qubit gate becomes at most 4 exchange pulses on the two pairs (exact to 1e-15).
  - **Two-qubit (LD, ST):** CPHASE is an adiabatic exchange pulse between facing dots, with single-qubit phases computed analytically and cancelled with virtual Z.
  - **Two-qubit (EO):** a stored leakage-free, gauge-independent exchange sequence on a line a1 a2 a3 – b1 b2 b3 (32 pulses, depth 17), packaged as data in `data/eo_cz_sequence.json`. The single-qubit corrections that make it an exact CZ are fitted at first use, and CPHASE(λ) uses two CZs. The sequence was found with QDraw's own search (symmetry-adapted smooth residuals, analytic Jacobian, greedy pruning). It is longer than the published Fong–Wandzura sequence (18 pulses, 13 steps); a shorter verified sequence can replace the data file without code changes.
- **Noise** (`noise.py`). The standard source is `ChargeNoise`: √S_ε at 1 Hz with a 1/f^α band and optional spatial correlation, coupled through each dot's and coupling's charge sensitivity. Hyperfine noise enters as quasi-static noise set by T2*. Lower-level sources are quasi-static frequency and exchange noise, and 1/f^α frequency and exchange noise. Spectra are synthesized per run; the part below the run's resolution becomes an exact quasi-static offset, and total power is conserved exactly. Correlations are given explicitly or as exp(−d/ξ) from dot positions. T1 (with thermal population) and pure dephasing enter as Lindblad channels; T1 relaxes each dot to its ground state along z (\|↓⟩ for g > 0, \|↑⟩ for g < 0). An empty `NoiseModel` is the ideal run, through the same code path.
- **Backends** (`backends/`). The built-in `scipy` backend uses exact eigen-evolution for static H and adaptive DOP853 otherwise, restarting at every waveform breakpoint. `qutip` is the reference backend, using the same interval scheme. `mps` runs TEBD on matrix product states for long chains (see Performance).
- **Editor** (`gui/`). A standard-library HTTP server bound to 127.0.0.1, plus a dependency-free HTML/SVG/JS editor. `model.js` converts editor state to the IR without touching the DOM. Python's `prepare()` derives everything physical (frames, output times, resonant drive frequencies, compiled circuits), so the browser never duplicates physics. Runs execute in background threads with progress and cancel; cancel is polled inside the integrators. The server answers only its own page: a foreign Host or Origin header gets 403, and POST bodies must be JSON.
- **IR** (`simulation.py`, `schema/simulation.schema.json`). Schema 0.3 covers circuits with encodings, logical initial states, compiler settings, per-dot frames, chirped exchange modulation, charge noise and a free-form `layout` block for GUI state. Documents from 0.1 and 0.2 are migrated with their physical initial state preserved; those versions used \|0⟩ = \|↑⟩.

## Validation (in `tests/`)

- **Phase 1 (94 tests).** Pauli algebra; analytic SWAP, Rabi and π pulses; a brute-force 5-spin chain; S_z conservation; lab versus rotating frames; quasi-static Ramsey decay and exchange-noise damping; T1, Tφ and T2; QuTiP agreement to 2×10⁻⁶; IR round-trips.
- **Circuits, ideal.** Four mixed circuits and a 3-dot GHZ reach the ideal output with 1 − F < 10⁻⁷.
- **Circuits, controls.** Removing the virtual-Z bookkeeping breaks fidelity, and halving the exchange area drops F below 0.9. Infidelity grows as the CZ shortens (less adiabatic). Scheduling of `delay`, `barrier` and crosstalk targets is checked, and noise lowers fidelity.
- **Qubit frame.** The exact per-dot frame matches the lab frame with a tilted g-tensor. The secular qubit frame reproduces the analytic detuned swap 1 − (J/W)² sin²(πWt).
- **1/f noise.** Exact power bookkeeping, and correct variance and stationarity of synthesized traces. Each realization's Ramsey and exchange signals match the analytic phase integral of its own trace. The quasi-static limit gives Gaussian decay, and distance-based correlations come out as exp(−d/ξ).
- **IR and errors.** Circuit documents round-trip with `layout` preserved, and 0.1 documents still load. Compiler errors are covered: unsupported gates, `reset`, bad indices, uncoupled pairs, and insufficient ΔE_z.
- **Encodings (0.3).** Code spaces have the right total spin, and the EO exchange axes sit 120° apart.
- **ST and EO circuits (0.3).** ST circuits reach 1 − F < 1e-4 single-qubit and < 1e-3 two-qubit, with leakage < 1e-8, and logical X is virtual. Removing the chirp raises the error more than tenfold. EO single-qubit circuits reach < 1e-8, while Zeeman gradients cause EO leakage, as they should.
- **EO two-qubit gates (0.4).** An independent full 64-dimensional check of the stored sequence shows no leakage in all four gauge sectors (to 1e-12), no singlet–triplet mixing, the same logical action in each, and the CZ Makhlin invariants. Bell and CP(π/3) circuits reach 1 − F and leakage < 1e-8 in both line orientations, and unsupported geometries raise clear errors.
- **Materials and negative g (0.7).** Sources agree with each other: lattice constant, spin–orbit splitting, electron mass, dielectric constants, and the Varshni gap at 300 K against Adachi's room-temperature gaps. The density follows from the lattice constant, and the k·p mass reproduces the tabulated mass. The effective Rydberg matches the donor binding energy, and the Lyddane–Sachs–Teller relation holds. The sound-velocity formulas reproduce Adachi's InP table. Rotating frames match the lab frame for g = −0.44, and LD, ST and EO circuits reach their usual fidelities. Unknown materials are rejected.
- **Speed-ups (0.6).** Batched static, pulsed, Lindblad and circuit runs reproduce one-by-one runs, including standard errors and final states. Sector evolution reproduces full evolution for random initial states that occupy every sector, with pulses and with quasi-static noise. A transverse observable, a drive or a jump operator correctly falls back to the full path. The batched envelope evaluation matches individual evaluation for identical, scaled, trace, product, sum and mixed envelopes.
- **Editor (0.5).** Editor documents generated by the real `model.js` (run in Node) for both modes and all three encodings pass `prepare()` and simulate correctly. Script-made files survive an editor round trip with g-tensors, DM vectors, chirped pulses and extra noise sources intact. The HTTP API is tested for static files, runs with polling, cancel and error messages, and the CLI for validate and run. `tests/gui_smoke.mjs` drives the real editor in jsdom against a live server through 42 checks: placing, coupling, editing, pulses, run and probe, delete and undo, lattice, circuit mode with a gradient (Bell fidelity 1), save, notes, singlet starts, ramps and bond traces. It needs `npm install jsdom`.
- **Fixes (0.7.1).** T1 relaxes to the ground state for g > 0, g < 0 and GaAs, and the thermal population is that of the excited state. Small ST rotations (0.01–0.3 rad) reach 1 − F < 10⁻⁵ for both gradient signs and for ΔE_z = 56 MHz, with whole-period pulses. The sparse Liouvillian matches the matrix form to 10⁻¹⁵ and QuTiP to 10⁻⁷ in the lab and qubit frames. Cancel stops ideal and T1 runs mid-integration, from Python and from the editor; oversized editor runs, cross-site requests and DNS rebinding are refused. jsonschema is a core dependency, and files with a byte-order mark load. Each test fails on 0.7.
- **MPS backend (0.8).** Against the exact backend on a 6-dot chain with a gradient (time-dependent flip-flops in the qubit frame), the error falls by 4.0 per halving of dt and is below 1e-5 at the defaults. LD, ST and EO circuits match the exact final state to 1 − 10⁻⁸, and noise realizations match in means and error bars. One flipped spin in a 40-dot chain matches the analytic one-magnon solution to 1e-5, and a 30-dot Néel quench conserves total S_z to 1e-10. Single dots and large non-product initial states raise clear errors.
- **MPS swap gates and trajectories (0.9).** A ring with a gradient, a 2 × 3 square lattice, a graph with distant couplings (one with a DM vector) and a fully coupled 4-dot graph match the exact backend with the error falling by 4.0 per halving of dt. T1/Tφ trajectories (300, for g = 2 and g = −0.44) average to the exact master equation within 4 standard errors plus the O(dt) jump timing, and a T1 run with one realization is refused.
- **Bonds and examples (0.11).** Singlet starts with per-dot spins for the other dots, ramp pulses and bond traces pass through the editor model and the server. In the examples: Σ P_S is conserved to 10⁻¹³ on the 4 × 4 lattice; ⟨Sz⟩ follows ±½[1 − 2z(πJt)²] at short times for z = 2, 3, 4; the equilateral triangle's singlet stays at 1 and the isosceles one follows 5/8 + 3/8 cos 2π(J − J')t to 10⁻⁹; the ring magnon matches J_n(2πJt)² to 10⁻³ before the fronts meet; rung singlets average 1 − n(3/8)(J_l/J_r)² to 0.02; the peptide model reaches P_S(N–C) > 0.999, its ground energy matches −J_b[1 + √(1 − 3s(1 − s))] to 10⁻¹⁵, and a sudden ramp leaves P_S(N–C) at 1/4. The folding file's exchange values reproduce the HP energy of all 16 self-avoiding folds up to one constant, and the anneal ends in LLRLL with every |⟨Sz⟩| > 0.44.
- **Charge noise (0.3).** The spectral variance matches the specification, one shared ε(t) drives every sensitivity, and noisy encoded circuits round-trip through the IR.

## Roadmap

| Phase | Scope |
|---|---|
| 3b | MPS, optional: TDVP for wider 2D lattices and long rings |
| 3c | QOLE decision-diagram backend for gate-level circuits (needs the QOLE source) |
| 3d | Optional GPU backend (JAX) for many realizations on larger systems |
| 4 | Charge layer (constant-interaction/Hubbard), gate electrodes as GUI components, derived charge sensitivities, virtual gates, PSB readout, shuttling, donor qubits, optimal control |

## License

MIT (see `LICENSE`). The bundled KaTeX is MIT-licensed too (`src/qdraw/gui/static/katex/LICENSE`).
