# QDraw

**Draw a quantum-dot device, press Run, and watch the spins.** QDraw is an open-source simulator for spin qubits in quantum-dot arrays. You can draw Heisenberg chains and any lattice in a SPICE-like editor, drive them with pulses or OpenQASM circuits, and add realistic noise. All runs, ideal or noisy, go through one pipeline that you can also call from Python.

![The QDraw editor: a 4 × 4 Néel quench with LaTeX notes and spin traces](docs/img/editor.png)

- **Devices:** dots with g-factors (or g-tensors), local fields and charge sensitivities, coupled by exchange (and Dzyaloshinskii–Moriya) on any graph. Generators cover chains, rings, ladders, square and triangular lattices. A sourced material database starts with GaAs.
- **Control:** exchange, drive and detuning pulses, or OpenQASM 2/3 circuits compiled to native pulses for single-spin (LD), singlet–triplet (ST) and exchange-only (EO) qubits.
- **Noise:** 1/f charge noise in the standard specification, hyperfine T2*, quasi-static and 1/f frequency and exchange noise, T1 and Tφ. Noise can be spatially correlated.
- **Solvers:**
  - an exact state-vector and master-equation solver with symmetry sectors and batched realizations;
  - QuTiP as a reference;
  - a matrix-product-state (TEBD) backend for chains of 100 dots.
- **Editor:** drag-and-drop schematic, pulse timeline, circuit compiler view, live traces of spins, bonds and qubits, and LaTeX notes. It runs locally in your browser.
- **Reproducible:** every run is a JSON document checked against a schema. It runs the same from the editor, the command line or Python.

## Contents

1. [Install](#install)
2. [Quick start](#quick-start)
3. [Tutorials](#tutorials): [Rabi and dephasing](#1-rabi-oscillation-and-dephasing), [exchange SWAP](#2-an-exchange-swap), [Bell circuit](#3-a-bell-pair-from-a-circuit), [lattices and bonds](#4-a-lattice-quench-and-the-bonds-view), [notes](#5-notes-with-latex), [Python](#6-python-single-spin-rabi-and-ramsey), [circuits in Python](#7-python-circuits-in-three-encodings), [long chains](#8-python-long-chains-with-mps), [command line](#9-command-line)
4. [Editor reference](#editor-reference): [keyboard and mouse](#keyboard-and-mouse), [panels](#panels), [pulses](#pulses), [circuits](#circuits), [noise](#noise-panel), [results](#results), [files](#files)
5. [Physics model](#physics-model): [Hamiltonian](#hamiltonian), [frames](#frames), [observables](#states-and-observables), [noise](#noise), [qubits and gates](#qubits-and-gates), [numerics](#numerical-methods)
6. [Examples](#examples)
7. [Materials](#materials), [Performance](#performance), [Conventions](#conventions), [Architecture](#architecture), [Validation](#validation)
8. [Changelog](#changelog), [Roadmap](#roadmap), [License](#license)

## Install

QDraw needs Python 3.10 or newer.

From the project folder:

```bash
python -m venv .venv
.venv/bin/pip install -e .                 # Windows: .venv\Scripts\pip install -e .
.venv/bin/pip install -e ".[test,plot]"    # optional: pytest, qutip, matplotlib
.venv/bin/python -m pytest                 # 279 tests, about two and a half minutes
```

The core needs only numpy, scipy and jsonschema. The editor uses the Python standard library and bundled files (KaTeX for LaTeX), so it works offline.

## Quick start

```bash
qdraw gui                       # opens the editor at http://127.0.0.1:8765
```

Click **Open…**, pick `examples/gui/ring_12_magnon.qdraw.json`, and press **Run** (Ctrl+Enter). One flipped spin spreads around a 12-dot ring, and the notes on the canvas give the analytic result it follows. Click a dot to highlight its trace.

From Python, the same pipeline is one call:

```python
import numpy as np
import qdraw as qd
from qdraw import observables as ob

dev = qd.lattice.chain(4, J=0.01, magnetic_field=(0, 0, 0.3))      # J in GHz, B in T
sim = qd.Simulation(dev, qd.ProductState("udud"), np.linspace(0, 200, 201),
                    frame=qd.qubit_frame(dev), observables=[ob.spin(d) for d in dev.dot_ids])
res = qd.simulate(sim)
res["sz[d0]"]                    # <S_z> of dot d0 at each time (ns)
```

## Tutorials

The editor tutorials take a few minutes each. Every step was checked by driving the editor in a browser.

### 1. Rabi oscillation and dephasing

1. Run `qdraw gui`. Press **D** and click the grid: dot `d0` appears. It has g = 2 in 0.3 T, so its Larmor frequency is 8.398 GHz (shown in the side panel).
2. Press **S**, click the dot, then **Add drive** in the side panel. A Gaussian π/2 pulse appears in the **Pulses** tab. Its frequency is blank, which means resonant.
3. In the side panel's **Run** section, set **Duration** to 250 ns.
4. In the pulse table, set **Shape** to square, **Length** to 200 ns and **Amplitude** to 5 MHz. The **Effect** column reads *rotation 360°*, because a resonant drive of amplitude $A$ turns the spin by $\theta = 2\pi\int A\,dt$.
5. Press **Run**. In **Results** you see $\langle S^z\rangle = -\tfrac12\cos(2\pi A t)$: one full Rabi cycle in 200 ns.
6. Now make it noisy. Set the amplitude to 1 MHz, the length and the duration to 2000 ns, **Hyperfine T2\*** to 300 ns, and **Realizations** to 100, then run again. Quasi-static detunings comparable to the drive damp the oscillation, and the shaded band is the standard error of the mean.

![Tutorial 1: a weak Rabi drive damped by T2* = 300 ns](docs/img/tutorial-rabi.png)

### 2. An exchange SWAP

1. **New**, then press **D** and click twice to place `d0` and `d1`. Press **W** and drag from `d0` to `d1` to couple them.
2. Press **S**, click the coupling, and click **Add exchange pulse**. The default is a square 10 MHz pulse for 50 ns, and its effect reads *exchange phase 180° (SWAP at 180°)*. With $H = J(\mathbf S_0\cdot\mathbf S_1 - \tfrac14)$, a square pulse of length $1/(2J)$ swaps the spins.
3. Double-click `d1` to start it in ↑ (each double-click cycles ↓ ↑ → ←). Set **Duration** to 100 ns and **Run**. The spins exchange at 50 ns and stay put once the pulse ends, because the field is uniform.

![Tutorial 2: an exchange pulse swaps ↓↑ into ↑↓](docs/img/tutorial-swap.png)

### 3. A Bell pair from a circuit

1. Keep the two coupled dots and click **Circuit** in the Run section. The **Circuit** tab holds a Bell circuit (`h q[0]; cx q[0], q[1];`) on single-spin (LD) qubits, and the dots are outlined as `q0` and `q1`.
2. Two-qubit gates need different Larmor frequencies. Press Escape to show the device panel, set **Gradient** to 5 mT per 100 nm, and click **Apply gradient to dot fields**. The dots are now 140 MHz apart.
3. Click **Compile**: the status reads *circuit compiles to 200 ns on 2 qubits*, and the compiled pulses appear on the timeline.
4. **Run.** The status reports the circuit fidelity (1 without noise), and **Results → Qubits P(|0⟩)** shows both qubits ending at ½. Add T2* or charge noise to see the fidelity drop.

![Tutorial 3: the compiled Bell circuit](docs/img/circuit-tab.png)

![Tutorial 3: qubit populations and fidelity](docs/img/tutorial-bell.png)

### 4. A lattice quench and the Bonds view

1. **New**, then **Lattice…**, and choose Square with 3 rows, 4 columns and J = 10 MHz. Press **F** to fit the view.
2. Set alternate dots to ↑ (double-click) to make a Néel state, and **Run**.
3. Open **Results → Bonds P(singlet)**. Each coupling's trace is $P_S = \tfrac14 - \langle\mathbf S_i\cdot\mathbf S_j\rangle$. A Néel bond starts at ½, and because $H = -J\sum_b P_S^{(b)}$ plus a conserved Zeeman term, the sum over all bonds stays fixed. Click a coupling on the canvas to highlight its trace.
4. To start a pair in a singlet instead, select a coupling and tick **Start the run with these dots in a singlet**. The wire turns dashed and the dots show **S**.

![The lattice dialog](docs/img/lattice-dialog.png)

![Bond traces in the peptide example: singlets move from C–O and H–N to N–C and O–H](docs/img/bonds.png)

### 5. Notes with LaTeX

Press **N** and click a dot, a coupling or the empty grid. Type in the side panel; text between `$…$` is inline LaTeX and `$$…$$` is displayed on its own line, rendered with KaTeX. **Point to dots and couplings** lets one note point at several items. Notes move with the Select tool, follow renamed dots, and are saved in the file. Every example in `examples/gui/` uses them.

![A selected note and its LaTeX source](docs/img/notes.png)

### 6. Python: single-spin Rabi and Ramsey

```python
import numpy as np
import qdraw as qd
from qdraw import observables as ob

dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))           # one dot, g = 2, 0.3 T
f = dev.larmor_frequencies()[0]                                  # 8.398 GHz

rabi = qd.Schedule().add(qd.Drive({"d0": 1.0}, f, [qd.Constant(200, 0.005)]))   # 5 MHz for 200 ns
sim = qd.Simulation(dev, qd.ProductState("d"), np.linspace(0, 250, 251), rabi,
                    frame=qd.qubit_frame(dev), observables=[ob.spin("d0")])
res = qd.simulate(sim)                       # res["sz[d0]"] = -cos(2 pi 0.005 t)/2 to 1e-10

def ramsey(tau, t2star=300.0):
    half = [qd.Constant(50, 0.005)]                              # pi/2: a quarter turn
    sch = qd.Schedule().add(qd.Drive({"d0": 1.0}, f, half)).add(qd.Drive({"d0": 1.0}, f, half, t0=50 + tau))
    noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(t2star)], realizations=400, seed=1)
    sim = qd.Simulation(dev, qd.ProductState("d"), [0, 100 + tau], sch, noise=noise,
                        frame=qd.qubit_frame(dev), observables=[ob.up_probability("d0")])
    return qd.simulate(sim)["P_up[d0]"][-1]

[round(ramsey(tau), 2) for tau in (0, 150, 300, 450)]            # 0.98, 0.83, 0.66, 0.56
```

The Ramsey signal follows $P_\uparrow \approx \tfrac12\left[1 + e^{-(\tau/T_2^\ast)^2}\right]$. `sim.to_json("ramsey.json")` writes any run as a validated document, and `qd.Simulation.from_json` reads it back.

### 7. Python: circuits in three encodings

```python
dev = qd.lattice.chain(6, magnetic_field=(0, 0, 0.3))
qd.lattice.set_field_gradient(dev, (0, 0, 5e-5))                 # ~140 MHz between neighbours
bell = "qubit[2] q; h q[0]; cx q[0], q[1];"

ld = qd.simulate(qd.Simulation.for_circuit(dev, bell))                    # qubits on d0, d1
st = qd.simulate(qd.Simulation.for_circuit(dev, bell, encoding="st"))     # (d0,d1), (d2,d3)
eo = qd.simulate(qd.Simulation.for_circuit(qd.lattice.chain(6, magnetic_field=(0, 0, 0.3)),
                                           bell, encoding="eo"))           # (d0,d1,d2), (d3,d4,d5)
ld.circuit_fidelity, st.circuit_fidelity, eo.circuit_fidelity            # 1 - F < 1e-4 for each
st.metadata["circuit"]["end"]                                            # circuit length, ns
```

EO qubits need a uniform field; ST and LD need a Zeeman difference across each two-qubit gate. Add `noise=qd.NoiseModel([...], realizations=...)` to any of them.

### 8. Python: long chains with MPS

```python
n = 40
dev = qd.lattice.chain(n, J=0.01, magnetic_field=(0, 0, 0.3))
sim = qd.Simulation(dev, qd.ProductState("du" * (n // 2)), np.linspace(0, 40, 41),
                    frame=qd.qubit_frame(dev), observables=[ob.spin(f"d{k}") for k in range(n)])
res = qd.simulate(sim, "mps")                 # under 10 s; exact methods stop near 20 dots
res.metadata["mps"]                           # dt, largest bond (36 here), discarded weight
```

Check an MPS result by halving `dt` and lowering `cutoff`: `qd.get_backend("mps", dt=0.05, cutoff=1e-16)`.

### 9. Command line

```bash
qdraw validate run.json                 # schema and physics checks
qdraw run run.json                      # writes run.results.json
qdraw run examples/gui/ring_12_magnon.qdraw.json --backend mps -o ring.json
qdraw gui --port 8800 --no-browser      # serve the editor without opening a browser
```

`qdraw run` treats editor files as the editor does: it derives the frame, output times and default observables before running.

## Editor reference

### Keyboard and mouse

| Key | Action |
|---|---|
| S or V | Select tool: select, move and probe |
| D | Dot tool: click the grid to place a dot (or drag the Dot button onto the grid) |
| W | Couple tool: drag from one dot to another |
| N | Note tool: click a dot, a coupling or the empty grid |
| X | Delete tool: click what to delete |
| Delete or Backspace | Delete the selection |
| Arrow keys | Nudge the selected dot by one grid step (25 nm) |
| F | Fit the view to the dots and notes |
| Escape | Stop pointing a note; clear the selection and return to Select |
| Ctrl+Enter | Run |
| Ctrl+S | Save |
| Ctrl+O | Open |
| Ctrl+Z | Undo |
| Ctrl+Shift+Z or Ctrl+Y | Redo |

On macOS, ⌘ works wherever Ctrl is listed. Run, Save and Open work while you type in a field; the other keys apply to the canvas.

| Mouse | Action |
|---|---|
| Double-click a dot | Cycle its initial spin: ↓, ↑, → (+x), ← (−x) |
| Drag a dot | Move it (snaps to 25 nm) |
| Wheel | Zoom about the pointer (0.2× to 6×) |
| Middle-drag, or Space + drag | Pan |
| Click a dot or coupling after a run | Highlight its trace |
| Click a legend entry | Highlight that trace; the checkbox hides it |

The editor keeps your schematic in the browser between sessions, so a refresh doesn't lose work. **New** starts over.

### Panels

- **Canvas.** Dots are drawn with their initial spin, couplings with a barrier bar and their J. A pulsed coupling has a purple barrier bar, and a coupling that starts in a singlet is dashed. Circuit qubits are outlined, in red if a grouping can't work.
- **Side panel, top: the selection.**
  - A dot: name, position, g-factor, local Bz, frequency offset, charge sensitivity, Larmor frequency, initial spin.
  - A coupling: static J, charge sensitivity d ln J/dε, singlet start.
  - A note: its text and targets.
  - Nothing selected: the device, with its name, material, field, a linear gradient to apply, and the state size.
- **Side panel, bottom: the run.** Pulses or Circuit mode, duration (or extra time after a circuit), output points, and noise.
- **Bottom tabs.**
  - **Pulses:** timeline and pulse table.
  - **Circuit:** OpenQASM, qubit type, qubit dots and input bits.
  - **Results:** traces and CSV export.

### Pulses

Each pulse targets a coupling (exchange), or a dot (drive or detuning), and has a start time, a shape, a length and an amplitude in MHz. Pulses on the same target add.

| Shape | Waveform over length T | Area (sets the Effect column) |
|---|---|---|
| square | $A$ | $AT$ |
| hann | $\tfrac{A}{2}\left[1 - \cos(2\pi t/T)\right]$ | $AT/2$ |
| gaussian | $A\,e^{-(t - T/2)^2/2\sigma^2}$, $\sigma = T/4$, truncated | $\approx 0.598\,AT$ |
| ramp | linear from a start value to $A$ | $\tfrac12(A_0 + A)T$ |

- **Exchange** adds $\Delta J(t)$ to the coupling's static J. The effect is the exchange phase $360^\circ \times \text{area}$; a SWAP is 180°.
- **Drive** is a resonant field on one dot. The amplitude is the Rabi frequency, and the effect is the rotation $360^\circ \times \text{area}$. Leave **Frequency** blank for resonance with the dot, or give a value in GHz. **Phase** sets the rotation axis in the xy-plane.
- **Detuning** adds $\delta f(t)\,S^z$ to one dot. It shifts the dot's frequency, which a drive sees as a detuning.

Files may hold pulses the table can't edit, such as sampled waveforms, chirps or several segments. They show as *custom pulse from file* and are kept as they are.

![Ramp pulses in the peptide example](docs/img/pulses-ramps.png)

### Circuits

- **Code:** OpenQASM 2 or 3. The supported subset is standard gates, several registers, broadcast, `barrier`, and `delay[...]`.
- **Qubit type:** single spin (LD, one dot), singlet–triplet (ST, two dots) or exchange-only (EO, three dots).
- **Qubit dots:** separate qubits with `;` and the dots of one qubit with commas, for example `d0, d1; d2, d3`. If you leave it blank, dots are taken in order.
- **Input bits:** for example `01`; the default is all 0.
- **Compile:** shows the length, the pulse count and the qubit groups. Two-qubit gates need a coupling between the qubits; there is no routing.

### Noise panel

| Field | What it adds (see [Noise](#noise)) |
|---|---|
| Charge noise (1/f) | $\sqrt{S_\varepsilon}$ at 1 Hz (µeV/√Hz), exponent α, upper frequency (MHz), correlation length (nm). It acts through each dot's and coupling's charge sensitivity. |
| Hyperfine T2* | Quasi-static Gaussian frequency offsets with $\sigma = \sqrt2/(2\pi T_2^\ast)$ |
| Relaxation T1 | Lindblad decay to each dot's ground state |
| Dephasing Tφ | Lindblad pure dephasing, coherences decay as $e^{-t/T_\varphi}$ |
| Realizations, Seed | Noise samples averaged; the error band is the standard error |

**Check setup** compiles and validates without running. The editor runs up to 20 dots, or 10 when T1 or Tφ is on; larger systems run from Python.

### Results

- **Spins ⟨Sz⟩:** one trace per dot.
- **Bonds P(singlet):** one trace per coupling.
- **Qubits P(|0⟩):** one trace per circuit qubit, in circuit mode. In LD this is the spin-down probability; in ST and EO it is the singlet probability of the qubit's first pair.

Circuit runs also report fidelity and leakage. **Export CSV** writes every trace with its standard error.

### Files

**Save** writes a complete `.qdraw.json` simulation file with the editor's layout and notes. **Open** reads any QDraw file, including ones written from Python. Content the editor doesn't show is kept: g-tensors, DM vectors, extra noise sources, chirped pulses and compiler settings.

## Physics model

### Units and equations of motion

Frequencies and energies are in GHz ($E/h$), times in ns, fields in T, lengths in nm. Closed systems follow

$$
\frac{d}{dt}\lvert\psi\rangle = -2\pi i\,H(t)\,\lvert\psi\rangle ,
$$

so a term $f\,S^z$ precesses at $f$ GHz. With T1 or Tφ the density matrix follows the Lindblad equation, with rates $\gamma_k$ in 1/ns (not angular):

$$
\frac{d\rho}{dt} = -2\pi i\,[H,\rho] + \sum_k \gamma_k\left(L_k\rho L_k^\dagger - \tfrac12\lbrace L_k^\dagger L_k,\rho\rbrace\right).
$$

Spin operators are $\mathbf S = \boldsymbol\sigma/2$, and the computational basis is $\lvert 0\rangle = \lvert\downarrow\rangle$, $\lvert 1\rangle = \lvert\uparrow\rangle$. Site 0 is the leftmost tensor factor, as in QuTiP.

### Hamiltonian

$$
H(t) = \sum_i\Big[\tfrac{\mu_B}{h}\,\mathbf B_i^{\mathsf T} g_i\,\mathbf S_i + \delta f_i(t)\,S^z_i\Big]
     + \sum_{\langle ij\rangle}\Big[J_{ij}(t)\big(\mathbf S_i\cdot\mathbf S_j - \tfrac14\big) + \mathbf D_{ij}\cdot(\mathbf S_i\times\mathbf S_j)\Big]
     + H_{\rm drive}(t)
$$

- **Zeeman.**
  - $\mathbf B_i$ is the global field plus the dot's local (micromagnet) field, and $g_i$ is a scalar or a 3 × 3 tensor; $\mu_B/h = 13.996$ GHz/T.
  - $\delta f_i$ collects the static frequency offset and detuning pulses.
  - With g = 2 at 0.3 T, $f = 8.398$ GHz.
- **Exchange.**
  - $J(\mathbf S_i\cdot\mathbf S_j - \tfrac14)$ puts the singlet at $-J$ and the triplets at 0, so a square pulse of length $1/(2J)$ is a SWAP.
  - $J_{ij}(t)$ is the static value plus pulses. Optional modulation makes $\Delta J(t) = w(t)\,[1 + \cos(2\pi f t + \phi)]$, which drives ST qubits.
  - $\mathbf D_{ij}$ is the Dzyaloshinskii–Moriya vector.
- **Drive.**
  - In the lab frame, target $k$ with complex weight $w_k$ (crosstalk is explicit) sees $2\lvert w_k\rvert\,\Omega(t)\cos(2\pi f t + \phi + \arg w_k)\,S^x_k$.
  - In the rotating-wave approximation this becomes $\lvert w_k\rvert\,\Omega(t)\left[\cos\Theta\,S^x_k + \operatorname{sgn}(f_k)\sin\Theta\,S^y_k\right]$ with $\Theta = 2\pi(f - \lvert f_k\rvert)t + \phi + \arg w_k$.
  - On resonance it rotates about x by $\theta = 2\pi\int\Omega\,dt$, so $\Omega$ is the Rabi frequency.

### Frames

A rotating frame removes $\sum_i f_i S^z_i$ with $U(t) = \exp\big(2\pi i\,t\sum_i f_i S^z_i\big)$. Each term of $H$ is split into ladder components that rotate at $\nu = \sum_k s_k f_k$ ($s_k = 0, \pm1$).

- **`LabFrame`:** no transformation. Exact, but every Larmor period must be resolved.
- **`RotatingFrame(f)`:** one frequency for all dots. The editor uses the mean Zeeman frequency in Pulses mode.
- **`qubit_frame(dev)`:** each dot at its own signed Zeeman frequency. Circuits and virtual-Z gates live here; for g < 0 the frame follows the reversed precession.
- **`rwa=True`:** drives keep only their co-rotating part.
- **`secular=True`:** drops components with $\lvert\nu\rvert$ at or above half the smallest frame frequency. GHz-scale terms such as transverse Zeeman components go; MHz flip-flops between qubits with different frequencies stay.
- **Exact frame change:** `rwa=False, secular=False`.

With $\lvert\Delta E_z\rvert \gg J$ the flip-flop part of exchange averages out, leaving the Ising form

$$
J\big(\mathbf S_i\cdot\mathbf S_j - \tfrac14\big) \;\to\; J\big(S^z_iS^z_j - \tfrac14\big),
$$

which is the basis of the adiabatic CPHASE and of the annealing example.

### States and observables

- **Initial states:**
  - product states, one character per dot (`d`/`u`/`0`/`1`, `+`/`-` along ±x, `r`/`l` along ±y);
  - singlet pairs, with the other dots in their own states;
  - arbitrary vectors;
  - logical bits for circuits.
- **Observables:** sums of Pauli strings. Helpers include
  - $\langle S^a\rangle$ (`spin`);
  - $\langle\mathbf S_i\cdot\mathbf S_j\rangle$ (`spin_correlation`);
  - spin-configuration projectors (`projector`);
  - the singlet probability (`singlet_probability`)

$$
P_S^{(ij)} = \tfrac14 - \langle\mathbf S_i\cdot\mathbf S_j\rangle ,
$$

which is 1 for a singlet, ½ for $\lvert\uparrow\downarrow\rangle$, and 0 for a triplet.

### Noise

Classical noise is sampled once per realization, and results are realization means with standard errors.

- **Quasi-static frequency (T2\*).**
  - $\delta f_i \sim \mathcal N(0,\sigma^2)$ with $\sigma = \sqrt2/(2\pi T_2^\ast)$, so a Ramsey signal decays as $\langle e^{2\pi i\,\delta f\,t}\rangle = e^{-(t/T_2^\ast)^2}$.
  - Offsets can be correlated, explicitly or as $e^{-d/\xi}$ from dot positions.
- **1/f frequency and exchange noise.** One-sided $S(f) = A/f^\alpha$ on $[f_{\min}, f_{\max}]$, synthesized per run.
  - The part below the run's frequency resolution becomes an exact quasi-static offset.
  - The total power $\int S\,df$ is kept exactly.
  - Exchange noise is relative: $J \to J(1+\epsilon)$.
- **T1.** Two jump operators move each dot between its ground state ($\lvert\downarrow\rangle$ for g > 0, $\lvert\uparrow\rangle$ for g < 0) and its excited state: $L = \sigma^-$ toward the ground state at rate $(1-p)/T_1$, and $\sigma^+$ away from it at rate $p/T_1$. Here $p$ is the thermal excited population.
- **Tφ.** $L = \sigma^z$ at rate $1/(2T_\varphi)$, so coherences decay as $e^{-t/T_\varphi}$. Together with T1, $1/T_2 = 1/(2T_1) + 1/T_\varphi$ (`Dephasing.from_t2`).

**Charge noise** is the standard specification: one potential fluctuation $\varepsilon(\mathbf r,t)$ with

$$
S_\varepsilon(f) = S_\varepsilon(1\,\mathrm{Hz})\left(\frac{1\,\mathrm{Hz}}{f}\right)^{\alpha},\qquad f\in[f_{\min}, f_{\max}]\ (\text{default }1\ \mathrm{Hz}\text{ to }1\ \mathrm{MHz}),
$$

sampled at every dot and at every coupling's midpoint. Its spatial correlation is $e^{-\lvert\mathbf r-\mathbf r'\rvert/\xi}$, or independent if no length is given. It moves each dot and each coupling by

$$
\delta f_i(t) = \frac{\partial f_i}{\partial\varepsilon}\,\varepsilon(\mathbf r_i,t),\qquad
J_{ij}(t) \to J_{ij}(t)\left[1 + \frac{\partial\ln J_{ij}}{\partial\varepsilon}\,\varepsilon(\mathbf r_{ij},t)\right].
$$

An empty `NoiseModel` is the ideal run, through the same code.

### Qubits and gates

| Encoding | Dots | Logical states |
|---|---|---|
| LD (Loss–DiVincenzo) | 1 | $\lvert0\rangle = \lvert\downarrow\rangle$, $\lvert1\rangle = \lvert\uparrow\rangle$ |
| ST (singlet–triplet) | 2 | $\lvert0\rangle = \lvert S\rangle = \tfrac{1}{\sqrt2}(\lvert\uparrow\downarrow\rangle - \lvert\downarrow\uparrow\rangle)$, $\lvert1\rangle = \lvert T_0\rangle = \tfrac{1}{\sqrt2}(\lvert\uparrow\downarrow\rangle + \lvert\downarrow\uparrow\rangle)$ |
| EO (exchange-only, $S^z = -\tfrac12$) | 3 | $\lvert0\rangle = \lvert S\rangle_{12}\lvert\downarrow\rangle_3$, $\lvert1\rangle = \sqrt{\tfrac23}\,\lvert T_-\rangle_{12}\lvert\uparrow\rangle_3 - \sqrt{\tfrac13}\,\lvert T_0\rangle_{12}\lvert\downarrow\rangle_3$ |

Circuits are parsed, neighbouring single-qubit gates are merged, and each gate is compiled to native pulses in the qubit frame:

- **LD, single-qubit.** Each gate becomes $R_Z R_Y R_Z$: $R_Y(\gamma)$ is a resonant pulse of area $\gamma/2\pi$ with phase π/2, and $R_Z$ is a zero-duration frame update (virtual Z).
- **LD and ST, CPHASE.** An adiabatic exchange pulse with $J \ll \lvert\Delta E_z\rvert$ and area $A = \int J\,dt$ gives the conditional phase $-2\pi A$, so a CZ needs $A = \tfrac12$ (50 ns at 10 MHz). The adiabatic energies $-\tfrac J2 \pm \tfrac12\big(\sqrt{\Delta^2+J^2} - \lvert\Delta\rvert\big)$ fix the single-qubit phases, which virtual Z cancels.
- **ST, single-qubit.** Resonant exchange $J(t) = w\,[1 + \cos(2\pi\,\Delta E_z\,t + \phi(t))]$ with a phase chirp that cancels the second-order shift of its dc part. Logical X rotations are virtual.
- **EO.** Any single-qubit gate is at most four exchange pulses on the two pairs. The CZ is a stored leakage-free sequence of 32 pulses on a line a1 a2 a3 – b1 b2 b3.

The **circuit fidelity** is $F = \lvert\langle\psi_{\rm ideal}\vert\psi\rangle\rvert^2$, or $\langle\psi_{\rm ideal}\rvert\rho\lvert\psi_{\rm ideal}\rangle$ with T1/Tφ, after applying the virtual phases left at the end. The **leakage** is $1 - \mathrm{Tr}(P_{\rm code}\,\rho)$.

### Numerical methods

- **`scipy` (default).**
  - Static Hamiltonians use exact eigen-evolution; time-dependent ones use adaptive DOP853, restarting at every waveform breakpoint.
  - When $H$ and every observable conserve total $S^z$, each magnetization sector is evolved on its own.
  - Small systems integrate many noise realizations as one batched system.
  - T1/Tφ use a sparse Liouvillian.
- **`qutip`.** A reference backend using the same interval scheme.
- **`mps`.** Time-evolving block decimation on a matrix product state. Each step of length $dt$ applies the two-dot gates $e^{-i\pi\,dt\,h_b}$ forward and then in reverse, a symmetric product with an $O(dt^2)$ error.
  - **Distant couplings:** they are brought together with SWAP gates, and the chain order comes from reverse Cuthill–McKee.
  - **Truncation:** each SVD keeps at most `max_bond` values and drops a relative tail weight up to `cutoff`.
  - **T1/Tφ:** these run as quantum trajectories with $H_{\rm eff} = H - \tfrac{i}{4\pi}\sum_k\gamma_k L_k^\dagger L_k$, one trajectory per realization.

## Examples

Open the files in `examples/gui/` in the editor, or run them with `qdraw run`. Each file's notes explain the physics it shows, and `tests/test_examples.py` checks the formulas they quote.

| File | What it shows |
|---|---|
| `rabi_ramsey` | Ramsey fringe decay with T2* and a Rabi oscillation |
| `heisenberg_chain` | Néel quench on 6 dots; short-time melting by coordination number |
| `bell_circuit` | Bell circuit on LD qubits with charge and quasi-static noise |
| `square_4x4_neel_quench` | 16-dot Néel quench; the bond sum Σ P_S = 12 stays fixed |
| `ladder_2x6_rung_singlets` | Rung singlets dressed by the legs; the spin-gap expansion |
| `frustrated_triangles` | A frozen singlet on an equilateral triangle, a resonating one on an isosceles one |
| `ring_12_magnon` | One magnon spreading as Bessel functions around a 12-dot ring |
| `ghz_2x3_circuit` | A 6-qubit GHZ circuit along a snake on a 2 × 3 array |
| `peptide_bond_formation` | Valence-bond model of C–OH + N–H → C–N + O–H: barrier, sudden versus adiabatic, and why the peptide bond is planar and trans |
| `lattice_protein_folding` | HP-model folding of HPPHPPH by quantum annealing: one dot per turn, exchange as Ising couplings across a gradient |

![Lattice-protein folding: the spins end ↑↑↓↑↑, the fold LLRLL](docs/img/folding.png)

The scripts in `examples/` run the same physics from Python and make figures:

| Script | Output |
|---|---|
| `heisenberg_chain_quench.py` | Néel quench on 8 dots: uniform field, a gradient, and quasi-static noise |
| `bell_circuit_noise.py` | Bell fidelity against T2* and 1/f noise |
| `encodings_charge_noise.py` | LD, ST and EO gate errors under one charge-noise specification |
| `peptide_bond_formation.py` | Bond traces, sudden-to-adiabatic crossover, and the ground-energy barrier against its formula |
| `lattice_protein_folding.py` | The HP encoding checked against every walk, the anneal's spectrum and its success against time |

![Peptide model: bonds during the ramp, the crossover from 1/4 to 1, and the barrier](examples/peptide_bond_formation.png)

![Folding: the ground-state fold, the lowest levels during the anneal, and P(fold) against anneal time](examples/lattice_protein_folding.png)

![Néel quench on an 8-dot chain in three settings](examples/heisenberg_chain_quench.png)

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
- **Negative g.** Frames and the compiler use signed Zeeman frequencies, so LD, ST and EO circuits run with g < 0. $\lvert0\rangle$ stays $\lvert\downarrow\rangle$, which is the excited state when g < 0.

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

## Conventions

| Quantity | Unit / convention |
|---|---|
| Frequencies, energies | GHz (E/h); the solved equation is dψ/dt = −i 2π H(t) ψ |
| Time, field, length | ns, T, nm |
| Lindblad rates | 1/ns (not angular) |
| Spin operators | S = σ/2, σz\|↑⟩ = +\|↑⟩; Pauli strings in observables are products of σ's, so ⟨S_z⟩ = ½⟨σ_z⟩ |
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
- **Frames.** `LabFrame`, a global `RotatingFrame`, or the per-dot qubit frame (`qubit_frame`); see [Frames](#frames).
- **Encodings** (`encodings.py`). Each encoding defines its logical basis, the native basis it is compiled in, and its virtual-Z frame update.
- **Circuits** (`circuits.py`). A dependency-free OpenQASM 2/3 parser and compiler, described in [Qubits and gates](#qubits-and-gates). It works as follows:
  - **Single-qubit gates** are merged per qubit before compiling.
  - **Two-qubit gates** need a coupling; routing is not implemented.
  - **The EO CZ** is stored as data in `data/eo_cz_sequence.json`. It was found with QDraw's own search: symmetry-adapted smooth residuals, an analytic Jacobian and greedy pruning. The single-qubit corrections that make it an exact CZ are fitted at first use, and CPHASE(λ) uses two CZs.
  - **A shorter sequence** can replace that data file without code changes. The stored one is longer than the published Fong–Wandzura sequence (18 pulses, 13 steps).
- **Noise** (`noise.py`). The sources of [Noise](#noise). Spectra are synthesized per run, and correlations are given explicitly or as exp(−d/ξ).
- **Backends** (`backends/`). `scipy`, `qutip` and `mps`; see [Numerical methods](#numerical-methods).
- **Editor** (`gui/`).
  - **Server:** a standard-library HTTP server bound to 127.0.0.1. It answers only its own page: a foreign Host or Origin header gets 403, and POST bodies must be JSON.
  - **Page:** a dependency-free HTML/SVG/JS editor. `model.js` converts editor state to the IR without touching the DOM.
  - **Physics stays in Python:** `prepare()` derives frames, output times, resonant drive frequencies and compiled circuits, so the browser never duplicates physics.
  - **Runs:** they execute in background threads with progress and cancel; cancel is polled inside the integrators.
- **IR** (`simulation.py`, `schema/simulation.schema.json`).
  - **Contents:** circuits with encodings, logical and singlet-pair initial states, compiler settings, per-dot frames, chirped exchange modulation, charge noise, and a free-form `layout` block for editor state and notes.
  - **Old documents:** 0.1 and 0.2 are migrated with their physical initial state preserved; those versions used \|0⟩ = \|↑⟩.

## Validation

`tests/` holds 279 tests, and `tests/gui_smoke.mjs` drives the editor in jsdom through 44 checks (needs `npm install jsdom`).

- **Phase 1 (94 tests).** Pauli algebra; analytic SWAP, Rabi and π pulses; a brute-force 5-spin chain; S_z conservation; lab versus rotating frames; quasi-static Ramsey decay and exchange-noise damping; T1, Tφ and T2; QuTiP agreement to 2×10⁻⁶; IR round-trips.
- **Circuits, ideal.** Four mixed circuits and a 3-dot GHZ reach the ideal output with 1 − F < 10⁻⁷.
- **Circuits, controls.** Removing the virtual-Z bookkeeping breaks fidelity, and halving the exchange area drops F below 0.9. Infidelity grows as the CZ shortens (less adiabatic). Scheduling of `delay`, `barrier` and crosstalk targets is checked, and noise lowers fidelity.
- **Qubit frame.** The exact per-dot frame matches the lab frame with a tilted g-tensor. The secular qubit frame reproduces the analytic detuned swap 1 − (J/W)² sin²(πWt).
- **1/f noise.** Exact power bookkeeping, and correct variance and stationarity of synthesized traces. Each realization's Ramsey and exchange signals match the analytic phase integral of its own trace. The quasi-static limit gives Gaussian decay, and distance-based correlations come out as exp(−d/ξ).
- **IR and errors.** Circuit documents round-trip with `layout` preserved, and 0.1 documents still load. Compiler errors are covered: unsupported gates, `reset`, bad indices, uncoupled pairs, and insufficient ΔE_z.
- **Encodings.** Code spaces have the right total spin, and the EO exchange axes sit 120° apart.
- **ST and EO circuits.** ST circuits reach 1 − F < 1e-4 single-qubit and < 1e-3 two-qubit, with leakage < 1e-8, and logical X is virtual. Removing the chirp raises the error more than tenfold. EO single-qubit circuits reach < 1e-8, while Zeeman gradients cause EO leakage, as they should.
- **EO two-qubit gates.** An independent full 64-dimensional check of the stored sequence shows no leakage in all four gauge sectors (to 1e-12), no singlet–triplet mixing, the same logical action in each, and the CZ Makhlin invariants. Bell and CP(π/3) circuits reach 1 − F and leakage < 1e-8 in both line orientations, and unsupported geometries raise clear errors.
- **Materials and negative g.**
  - The sources agree with each other: lattice constant, spin–orbit splitting, electron mass, dielectric constants, and the Varshni gap at 300 K against Adachi's room-temperature gaps.
  - The density follows from the lattice constant, and the k·p mass reproduces the tabulated mass.
  - The effective Rydberg matches the donor binding energy, the Lyddane–Sachs–Teller relation holds, and the sound-velocity formulas reproduce Adachi's InP table.
  - Rotating frames match the lab frame for g = −0.44, and LD, ST and EO circuits reach their usual fidelities. Unknown materials are rejected.
- **Speed-ups.** Batched static, pulsed, Lindblad and circuit runs reproduce one-by-one runs, including standard errors and final states. Sector evolution reproduces full evolution for random initial states in every sector, with pulses and with quasi-static noise. A transverse observable, a drive or a jump operator correctly falls back to the full path.
- **Editor.**
  - Editor documents made by the real `model.js` (run in Node), for both modes and all three encodings, pass `prepare()` and simulate correctly.
  - Script-made files survive an editor round trip with g-tensors, DM vectors, chirped pulses and extra noise sources intact.
  - The HTTP API is tested for static files, runs with polling, cancel, cross-site refusal and error messages. The CLI is tested for validate and run, including editor files.
  - The jsdom smoke test covers placing, coupling, double-click spins, editing, pulses, run and probe, delete and undo, lattices, circuit mode (Bell fidelity 1), save, notes, singlet starts, ramps and bond traces.
- **Fixes in 0.7.1.** T1 relaxes to the ground state for g > 0, g < 0 and GaAs. Small ST rotations reach 1 − F < 10⁻⁵. The sparse Liouvillian matches the matrix form to 10⁻¹⁵ and QuTiP to 10⁻⁷. Cancel stops runs mid-integration. Each test fails on 0.7.
- **MPS.**
  - Against the exact backend, the error falls by 4.0 per halving of dt on chains with a gradient, rings, 2 × 3 lattices, distant couplings and DM vectors.
  - LD, ST and EO circuits match the exact final state to 1 − 10⁻⁸.
  - One magnon in a 40-dot chain matches the analytic solution to 1e-5.
  - T1/Tφ trajectories average to the master equation within 4 standard errors plus the O(dt) jump timing.
- **Charge noise.** The spectral variance matches the specification, one shared ε(t) drives every sensitivity, and noisy encoded circuits round-trip through the IR.
- **Bonds and examples.**
  - Singlet starts, ramp pulses and bond traces pass through the editor model and the server.
  - Σ P_S is conserved to 10⁻¹³ on the 4 × 4 lattice, and ⟨Sz⟩ follows ±½[1 − 2z(πJt)²] at short times for z = 2, 3, 4.
  - The equilateral triangle's singlet stays at 1, and the isosceles one follows 5/8 + 3/8 cos 2π(J − J′)t to 10⁻⁹.
  - The ring magnon matches J_n(2πJt)² to 10⁻³ before the fronts meet, and rung singlets average 1 − n(3/8)(J_l/J_r)² to 0.02.
  - The peptide model reaches P_S(N–C) > 0.999, its ground energy matches −J_b[1 + √(1 − 3s(1 − s))] to 10⁻¹⁵, and a sudden ramp leaves P_S(N–C) at 1/4.
  - The folding file's exchange values reproduce the HP energy of all 16 self-avoiding folds up to one constant, and the anneal ends in LLRLL.

## Changelog

- **0.11.2.**
  - A real double-click on a dot now cycles its spin. The browser never sent the event, because the first click redraws the dot; the editor now counts presses instead.
  - The status line no longer wraps onto a second row, which moved the canvas under the pointer.
  - Results with three views no longer push the chart off screen.
  - `qdraw run` prepares editor files the way the editor does.
  - The README has been rewritten.
- **0.11.1.** Lattice-protein folding example: the HP model, encoded with two-body terms only, folded by quantum annealing on five dots. MIT licence.
- **0.11.** Bond physics in the editor: singlet starts on couplings, ramp pulses, and singlet-probability traces. Nine annotated editor examples, including a valence-bond model of peptide bond formation.
- **0.10.** Notes: text boxes with LaTeX that point at dots and couplings.
- **0.9.1.** Dark purple theme.
- **0.9.** The MPS backend handles rings, ladders and 2D lattices (SWAP gates, automatic dot order) and T1/Tφ (quantum trajectories).
- **0.8.** MPS (TEBD) backend: chains of 60–100 dots in about a minute.
- **0.7.2.** The editor's Stop button works on Windows: every request body is read before replying.
- **0.7.1.**
  - T1 relaxes to the ground state for g < 0.
  - Short ST pulses use whole modulation periods.
  - jsonschema is a core dependency.
  - Cancel stops any run, and T1/Tφ runs are 3–13× faster.
  - The editor refuses requests from other websites.
  - Files with a byte-order mark load.
- **0.7.** Sourced material database (GaAs) and full support for negative g-factors.
- **0.6.** Exact speed-ups: symmetry sectors and batched realizations.
- **0.5.** The drag-and-drop schematic editor.

## Roadmap

| Phase | Scope |
|---|---|
| 3b | MPS, optional: TDVP for wider 2D lattices and long rings |
| 3c | QOLE decision-diagram backend for gate-level circuits |
| 3d | Optional GPU backend (JAX) for many realizations on larger systems |
| 4 | Charge layer (constant-interaction/Hubbard), gate electrodes as editor components, derived charge sensitivities, virtual gates, PSB readout, shuttling, donor qubits, optimal control |

## License

MIT (see `LICENSE`). The bundled KaTeX is MIT-licensed too (`src/qdraw/gui/static/katex/LICENSE`).
