[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Examples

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

![Lattice-protein folding: the spins end ↑↑↓↑↑, the fold LLRLL](img/folding.png)

The scripts in `examples/` run the same physics from Python and make figures:

| Script | Output |
|---|---|
| `heisenberg_chain_quench.py` | Néel quench on 8 dots: uniform field, a gradient, and quasi-static noise |
| `bell_circuit_noise.py` | Bell fidelity against T2* and 1/f noise |
| `encodings_charge_noise.py` | LD, ST and EO gate errors under one charge-noise specification |
| `peptide_bond_formation.py` | Bond traces, sudden-to-adiabatic crossover, and the ground-energy barrier against its formula |
| `lattice_protein_folding.py` | The HP encoding checked against every walk, the anneal's spectrum and its success against time |

![Peptide model: bonds during the ramp, the crossover from 1/4 to 1, and the barrier](../examples/peptide_bond_formation.png)

![Folding: the ground-state fold, the lowest levels during the anneal, and P(fold) against anneal time](../examples/lattice_protein_folding.png)

![Néel quench on an 8-dot chain in three settings](../examples/heisenberg_chain_quench.png)
