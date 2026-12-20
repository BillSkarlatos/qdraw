[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Materials

A device can name its host material; every dot then takes the material's g-factor, and the editor shows the key values with their sources.

```python
import qdraw as qd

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
