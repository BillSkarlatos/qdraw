[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Tutorials

Five tutorials in the editor and four in Python or on the command line, a few minutes each. Every editor step was checked by driving the editor in a browser, and every code block was run; the numbers in the comments come from those runs.

- Editor: [1. Rabi and dephasing](#1-rabi-oscillation-and-dephasing) · [2. Exchange SWAP](#2-an-exchange-swap) · [3. Bell circuit](#3-a-bell-pair-from-a-circuit) · [4. Lattices and bonds](#4-a-lattice-quench-and-the-bonds-view) · [5. Notes](#5-notes-with-latex)
- Python and CLI: [6. Rabi and Ramsey](#6-python-single-spin-rabi-and-ramsey) · [7. Circuits](#7-python-circuits-in-three-encodings) · [8. Long chains](#8-python-long-chains-with-mps) · [9. Command line](#9-command-line)


## 1. Rabi oscillation and dephasing

1. Run `qdraw gui`. Press **D** and click the grid: dot `d0` appears. It has g = 2 in 0.3 T, so its Larmor frequency is 8.398 GHz (shown in the side panel).
2. Press **S**, click the dot, then **Add drive** in the side panel. A Gaussian π/2 pulse appears in the **Pulses** tab. Its frequency is blank, which means resonant.
3. In the side panel's **Run** section, set **Duration** to 250 ns.
4. In the pulse table, set **Shape** to square, **Length** to 200 ns and **Amplitude** to 5 MHz. The **Effect** column reads *rotation 360°*, because a resonant drive of amplitude $A$ turns the spin by $\theta = 2\pi\int A\,dt$.
5. Press **Run**. In **Results** you see $\langle S^z\rangle = -\tfrac12\cos(2\pi A t)$: one full Rabi cycle in 200 ns.
6. Now make it noisy. Set the amplitude to 1 MHz, the length and the duration to 2000 ns, **Hyperfine T2\*** to 300 ns, and **Realizations** to 100, then run again. Quasi-static detunings comparable to the drive damp the oscillation, and the shaded band is the standard error of the mean.

![Tutorial 1: a weak Rabi drive damped by T2* = 300 ns](img/tutorial-rabi.png)

## 2. An exchange SWAP

1. **New**, then press **D** and click twice to place `d0` and `d1`. Press **W** and drag from `d0` to `d1` to couple them.
2. Press **S**, click the coupling, and click **Add exchange pulse**. The default is a square 10 MHz pulse for 50 ns, and its effect reads *exchange phase 180° (SWAP at 180°)*. With $H = J(\mathbf S_0\cdot\mathbf S_1 - \tfrac14)$, a square pulse of length $1/(2J)$ swaps the spins.
3. Double-click `d1` to start it in ↑ (each double-click cycles ↓ ↑ → ←). Set **Duration** to 100 ns and **Run**. The spins exchange at 50 ns and stay put once the pulse ends, because the field is uniform.

![Tutorial 2: an exchange pulse swaps ↓↑ into ↑↓](img/tutorial-swap.png)

## 3. A Bell pair from a circuit

1. Keep the two coupled dots and click **Circuit** in the Run section. The **Circuit** tab holds a Bell circuit (`h q[0]; cx q[0], q[1];`) on single-spin (LD) qubits, and the dots are outlined as `q0` and `q1`.
2. Two-qubit gates need different Larmor frequencies. Press Escape to show the device panel, set **Gradient** to 5 mT per 100 nm, and click **Apply gradient to dot fields**. The dots are now 140 MHz apart.
3. Click **Compile**: the status reads *circuit compiles to 200 ns on 2 qubits*, and the compiled pulses appear on the timeline.
4. **Run.** The status reports the circuit fidelity (1 without noise), and **Results → Qubits P(|0⟩)** shows both qubits ending at ½. Add T2* or charge noise to see the fidelity drop.

![Tutorial 3: the compiled Bell circuit](img/circuit-tab.png)

![Tutorial 3: qubit populations and fidelity](img/tutorial-bell.png)

## 4. A lattice quench and the Bonds view

1. **New**, then **Lattice…**, and choose Square with 3 rows, 4 columns and J = 10 MHz. Press **F** to fit the view.
2. Set alternate dots to ↑ (double-click) to make a Néel state, and **Run**.
3. Open **Results → Bonds P(singlet)**. Each coupling's trace is $P_S = \tfrac14 - \langle\mathbf S_i\cdot\mathbf S_j\rangle$. A Néel bond starts at ½, and because $H = -J\sum_b P_S^{(b)}$ plus a conserved Zeeman term, the sum over all bonds stays fixed. Click a coupling on the canvas to highlight its trace.
4. To start a pair in a singlet instead, select a coupling and tick **Start the run with these dots in a singlet**. The wire turns dashed and the dots show **S**.

![The lattice dialog](img/lattice-dialog.png)

![Bond traces in the peptide example: singlets move from C–O and H–N to N–C and O–H](img/bonds.png)

## 5. Notes with LaTeX

Press **N** and click a dot, a coupling or the empty grid. Type in the side panel; text between `$…$` is inline LaTeX and `$$…$$` is displayed on its own line, rendered with KaTeX. **Point to dots and couplings** lets one note point at several items. Notes move with the Select tool, follow renamed dots, and are saved in the file. Every example in `examples/gui/` uses them.

![A selected note and its LaTeX source](img/notes.png)

## 6. Python: single-spin Rabi and Ramsey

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

## 7. Python: circuits in three encodings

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

## 8. Python: long chains with MPS

```python
n = 40
dev = qd.lattice.chain(n, J=0.01, magnetic_field=(0, 0, 0.3))
sim = qd.Simulation(dev, qd.ProductState("du" * (n // 2)), np.linspace(0, 40, 41),
                    frame=qd.qubit_frame(dev), observables=[ob.spin(f"d{k}") for k in range(n)])
res = qd.simulate(sim, "mps")                 # under 10 s; exact methods stop near 20 dots
res.metadata["mps"]                           # dt, largest bond (36 here), discarded weight
```

Check an MPS result by halving `dt` and lowering `cutoff`: `qd.get_backend("mps", dt=0.05, cutoff=1e-16)`.

## 9. Command line

```bash
qdraw validate run.json                 # schema and physics checks
qdraw run run.json                      # writes run.results.json
qdraw run examples/gui/ring_12_magnon.qdraw.json --backend mps -o ring.json
qdraw gui --port 8800 --no-browser      # serve the editor without opening a browser
```

`qdraw run` treats editor files as the editor does: it derives the frame, output times and default observables before running.
