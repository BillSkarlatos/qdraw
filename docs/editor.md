[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Editor guide

Start the editor with `qdraw gui`. It opens at http://127.0.0.1:8765 and runs on your machine only.

## Keyboard and mouse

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

## Panels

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

## Pulses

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

![Ramp pulses in the peptide example](img/pulses-ramps.png)

## Circuits

- **Code:** OpenQASM 2 or 3. The supported subset is standard gates, several registers, broadcast, `barrier`, and `delay[...]`.
- **Qubit type:** single spin (LD, one dot), singlet–triplet (ST, two dots) or exchange-only (EO, three dots).
- **Qubit dots:** separate qubits with `;` and the dots of one qubit with commas, for example `d0, d1; d2, d3`. If you leave it blank, dots are taken in order.
- **Input bits:** for example `01`; the default is all 0.
- **Compile:** shows the length, the pulse count and the qubit groups. Two-qubit gates need a coupling between the qubits; there is no routing.

## Noise panel

| Field | What it adds (see [Noise](noise.md)) |
|---|---|
| Charge noise (1/f) | $\sqrt{S_\varepsilon}$ at 1 Hz (µeV/√Hz), exponent α, upper frequency (MHz), correlation length (nm). It acts through each dot's and coupling's charge sensitivity. |
| Hyperfine T2* | Quasi-static Gaussian frequency offsets with $\sigma = \sqrt2/(2\pi T_2^\ast)$ |
| Relaxation T1 | Lindblad decay to each dot's ground state |
| Dephasing Tφ | Lindblad pure dephasing, coherences decay as $e^{-t/T_\varphi}$ |
| Realizations, Seed | Noise samples averaged; the error band is the standard error |

**Check setup** compiles and validates without running. The editor runs up to 20 dots, or 10 when T1 or Tφ is on; larger systems run from Python.

## Results

- **Spins ⟨Sz⟩:** one trace per dot.
- **Bonds P(singlet):** one trace per coupling.
- **Qubits P(|0⟩):** one trace per circuit qubit, in circuit mode. In LD this is the spin-down probability; in ST and EO it is the singlet probability of the qubit's first pair.

Circuit runs also report fidelity and leakage. **Export CSV** writes every trace with its standard error.

## Files

**Save** writes a complete `.qdraw.json` simulation file with the editor's layout and notes. **Open** reads any QDraw file, including ones written from Python. Content the editor doesn't show is kept: g-tensors, DM vectors, extra noise sources, chirped pulses and compiler settings.
