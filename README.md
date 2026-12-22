# QDraw

[![tests](https://github.com/BillSkarlatos/qdraw/actions/workflows/tests.yml/badge.svg)](https://github.com/BillSkarlatos/qdraw/actions/workflows/tests.yml)

**[Tutorials](docs/tutorials.md)** · **[Editor](docs/editor.md)** · **[Noise](docs/noise.md)** · **[Physics](docs/physics.md)** · **[Examples](docs/examples.md)** · **[Performance](docs/performance.md)** · **[Materials](docs/materials.md)** · **[Development](docs/development.md)** · **[Changelog](CHANGELOG.md)**

---

**Draw a quantum-dot device, press Run, and watch the spins.** QDraw is an open-source simulator for spin qubits in quantum-dot arrays. You can draw Heisenberg chains and any lattice in a SPICE-like editor, drive them with pulses or OpenQASM circuits, and add realistic noise. All runs, ideal or noisy, go through one pipeline that you can also call from Python.

![The QDraw editor: a 4 × 4 Néel quench with LaTeX notes and spin traces](docs/img/editor.png)

- **Devices:** dots with g-factors or g-tensors, local fields and charge sensitivities, coupled by exchange on any graph. There are generators for chains, rings, ladders, square and triangular lattices, plus a sourced material database (GaAs, InAs, and InGaAs at any composition).
- **Control:** exchange, drive and detuning pulses, or OpenQASM 2/3 circuits compiled to native pulses for single-spin (LD), singlet–triplet (ST) and exchange-only (EO) qubits.
- **Noise:** 1/f charge noise, hyperfine T2\*, quasi-static and 1/f frequency and exchange noise, T1 and Tφ, all with spatial correlations.
- **Solvers:** an exact state-vector and master-equation solver, QuTiP as a reference, and matrix product states for chains of 100 dots.
- **Editor:** drag-and-drop schematic, pulse timeline, circuit view, live traces and LaTeX notes, running locally in your browser.

## Documentation

| Page | What's in it |
|---|---|
| [Tutorials](docs/tutorials.md) | Step-by-step: Rabi and dephasing, an exchange SWAP, a Bell circuit, lattices and bonds, notes, and Python and command-line use |
| [Editor guide](docs/editor.md) | Keyboard and mouse shortcuts, panels, pulses, circuits, results and files |
| [Noise modelling](docs/noise.md) | Every noise source with its math, Python and editor use, correlations, and worked examples |
| [Physics model](docs/physics.md) | Units, the Hamiltonian, frames, observables, qubit encodings and gates, numerical methods, conventions |
| [Examples](docs/examples.md) | Ten annotated editor files and five scripts, from a magnon on a ring to peptide bonds and protein folding |
| [Performance](docs/performance.md) | Exact speed-ups, master-equation runs, and the MPS backend for long chains |
| [Materials](docs/materials.md) | The sourced material database and negative g-factors |
| [Development](docs/development.md) | Architecture, validation and roadmap |
| [Changelog](CHANGELOG.md) | What changed in each version |

## Install

QDraw needs Python 3.10 or newer and runs on Windows, macOS and Linux.

```bash
pip install qdraw            # from PyPI
pip install "qdraw[qutip]"   # with the optional QuTiP backend
```

To work on QDraw itself, install it from the project folder:

```bash
python -m venv .venv
.venv/bin/pip install -e .                 # Windows: .venv\Scripts\pip install -e .
.venv/bin/pip install -e ".[test,plot]"    # optional: pytest, qutip, matplotlib
.venv/bin/python -m pytest                 # 510 tests, about three and a half minutes
```

The core needs only numpy, scipy and jsonschema. The editor uses the Python standard library and bundled files (KaTeX for LaTeX), so it works offline.

## A first example

**In the editor.** Run `qdraw gui`, click **Open…**, pick `examples/gui/ring_12_magnon.qdraw.json`, and press **Run** (Ctrl+Enter). One flipped spin spreads around a 12-dot ring, and the notes on the canvas give the analytic result it follows. Click a dot to highlight its trace.

**In Python.** Two dots in 0.3 T start as ↓↑. An exchange pulse of J = 10 MHz for 50 ns swaps them:

```python
import numpy as np
import qdraw as qd
from qdraw import observables as ob

dev = qd.lattice.chain(2, magnetic_field=(0, 0, 0.3))           # two dots, g = 2, B = 0.3 T
swap = qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), [qd.Constant(50, 0.01)]))   # J = 10 MHz for 50 ns
sim = qd.Simulation(dev, qd.ProductState("du"), np.linspace(0, 60, 61), swap,
                    frame=qd.qubit_frame(dev), observables=[ob.spin("d0"), ob.spin("d1")])
res = qd.simulate(sim)
res["sz[d0]"][-1], res["sz[d1]"][-1]                            # (0.5, -0.5): the spins swapped
```

Units are GHz, ns, T and nm, and the exchange term is $J(\mathbf S_0\cdot\mathbf S_1 - \tfrac14)$. A square pulse of length $1/(2J)$ is therefore a SWAP. `sim.to_json("swap.json")` saves the run as a validated document that `qdraw run swap.json` repeats.

## Noise in brief

Real devices fluctuate. QDraw adds two kinds of noise to the same run:

- **Classical noise.** Each realization draws random detunings and exchange errors, static or with a 1/f spectrum, and the result is the mean over realizations with a standard error.
- **Quantum noise.** T1 and Tφ enter as Lindblad terms in a master equation.

| Source | What it models | Python |
|---|---|---|
| Hyperfine T2\* | static random detuning per dot, $\sigma = \sqrt2/(2\pi T_2^\ast)$ | `QuasiStaticFrequency.from_t2star(T2s)` |
| Charge noise | one 1/f potential $\varepsilon(\mathbf r,t)$ that moves Larmor frequencies and exchange through each dot's and coupling's sensitivity | `ChargeNoise(sqrt_psd_1hz, ...)` |
| 1/f frequency or exchange noise | detuning or relative exchange noise with a $1/f^\alpha$ spectrum | `OneOverF`, `OneOverFExchange` |
| Quasi-static exchange | static relative error of J | `QuasiStaticExchange(sigma_rel)` |
| T1, Tφ | relaxation to the ground state and pure dephasing | `Relaxation(T1)`, `Dephasing(Tphi)` |

Adding hyperfine and charge noise to the SWAP:

```python
dev.couplings[0].charge_sensitivity = 0.02                       # d ln J / d eps, per ueV
sim.noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(1000),           # T2* = 1 us
                           qd.ChargeNoise(sqrt_psd_1hz=1.0, correlation_length=100)],  # 1 ueV/sqrt(Hz) at 1 Hz
                          realizations=200, seed=1)
res = qd.simulate(sim)
res["sz[d0]"][-1], res.std_errors["sz[d0]"][-1]                 # (0.485, 0.001): 1.5 % of swaps fail
```

Charge noise of 1 µeV/√Hz at 1 Hz has an rms of $\sqrt{\ln 10^6} \approx 3.7$ µeV between 1 Hz and 1 MHz. With $\partial\ln J/\partial\varepsilon = 0.02$/µeV, that is a 7 % error in J, so the pulse no longer turns the spins by exactly 180°. In the editor, the same sources are fields in the Noise section of the side panel. [Noise modelling](docs/noise.md) gives the full math, the correlations and worked examples.

## Citing QDraw

If you use QDraw in your research, please cite it. `CITATION.cff` holds the citation; GitHub turns it into the "Cite this repository" button, and each release is archived on Zenodo with its own DOI.

## License

MIT (see `LICENSE`). The bundled KaTeX is MIT-licensed too (`src/qdraw/gui/static/katex/LICENSE`).
