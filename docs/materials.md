[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Materials

A device can name its host material. Every dot then takes the material's g-factor, and the editor shows the key values with their sources. Three materials are available: GaAs, InAs and the alloy InGaAs at any composition.

| Material | g | Larmor per tesla | Γ gap (0 K / 300 K) | m* | Provenance |
|---|---|---|---|---|---|
| GaAs | −0.44 | 6.16 GHz/T | 1.519 / 1.422 eV | 0.067 | [materials-GaAs.md](materials-GaAs.md) |
| InAs | −14.7 | 205.7 GHz/T | 0.417 / 0.354 eV | 0.026 | [materials-InAs.md](materials-InAs.md) |
| In₀.₅₃Ga₀.₄₇As (lattice-matched to InP) | −4.07 | 56.96 GHz/T | 0.816 / 0.737 eV | 0.043 | [materials-InGaAs.md](materials-InGaAs.md) |

```python
import qdraw as qd

dev = qd.lattice.chain(4, J=0.005, magnetic_field=(0, 0, 0.5), material="GaAs")   # g = -0.44 on every dot
gaas = qd.materials.get("GaAs")
gaas.larmor_per_tesla            # 6.158 GHz/T
gaas.band_gap(300)               # 1.4225 eV (Varshni)
gaas.confinement_length(3.0)     # 19.5 nm harmonic-dot length for a 3 meV orbital spacing
gaas["electron_mass"].cite()     # value, temperature, reference and table

ingaas = qd.materials.get("InGaAs")            # In0.53Ga0.47As, lattice-matched to InP
ingaas.id, ingaas.g_factor                     # ('InGaAs(x=0.53)', -4.07)
qd.materials.get("InGaAs(x=0.2)").g_factor     # -1.29: any In fraction x
qd.lattice.chain(2, material="InGaAs(x=0.2)")  # devices and files accept the same ids
```

## Sources

- **Data.** Each material is a JSON file in `src/qdraw/materials/data/`. Every value records its unit, source, the table or page it comes from, the temperature where it matters, and the values from other sources it was checked against. The `materials-*.md` pages linked above are generated from these files.
- **GaAs.** Band parameters come from Vurgaftman, Meyer and Ram-Mohan (2001). Lattice, dielectric, elastic, piezoelectric and phonon parameters come from Adachi (1985, 1987, 1992). The measured electron g-factor (−0.44, Weisbuch and Hermann 1977) is the one value not in those sources; the 8-band k·p estimate from them is −0.32. Every value was re-checked against the source tables for this release.
- **InAs.**
  - Band parameters come from Vurgaftman 2001, Table III. Its elastic constants are printed as 832.9, 452.6 and 395.9 "GPa"; these are kbar, as for GaAs in Table I, so the values are 83.29, 45.26 and 39.59 GPa.
  - Density, dielectric, piezoelectric and Fröhlich constants, the split-off mass and the exciton Rydberg come from Adachi 1992. That book gives only |e₁₄|, so the sign is taken equal to GaAs's (stated in the file).
  - The g-factor, −14.7 (conduction-electron spin resonance, Konopka 1967), is quoted from Gawarecki and Zieliński (2020); k·p gives −14.6.
- **InGaAs (In_x Ga₁₋ₓ As).**
  - **Interpolation.** Q(x) = x Q(InAs) + (1 − x) Q(GaAs) − x(1 − x) C, with Vurgaftman's bowing parameters (Table XIII). Band gaps at T bow the end members' gaps at T.
  - **Hole masses.** These bow through m_hh(001), m_lh(001) and γ₃ − γ₂, and the Luttinger parameters are recovered from them.
  - **d₁₄.** This is e₁₄ / c₄₄, as Adachi 1992 tabulates it.
  - **g-factor.** k·p with the bowed gap, Δ_so and E_P, plus the remote-band correction g − g_k·p interpolated between the end members. At x = 0.53 the measured −4.070 (Kowalski et al. 1996) is used.
- **Derived quantities.** Varshni gaps, the k·p electron mass and g-factor, effective Rydberg and Bohr radius, harmonic-dot length versus orbital energy, hole masses, sound velocities and atom density. All are computed from the stored values, not stored.

## How well the alloy model holds up

Vurgaftman fixed the GaInAs bowing parameters at the InP-matched composition. Adachi 1992 tabulates that alloy separately, and two groups measured its g-factor. At x = 0.53 the model gives:

| Quantity | Model | Source value |
|---|---|---|
| Lattice-matched composition | x = 0.534 | x = 0.53 (InP: 5.8697 Å, Vurgaftman Table VI) |
| E_g at 0 K | 0.816 eV | 0.816 eV (Vurgaftman, composite of 810–821 meV) |
| E_g at 300 K | 0.737 eV | 0.717–0.75 eV (Adachi 1992 Table 6.3, eight studies) |
| m* | 0.0430; 0.0430 from k·p | 0.043 (Vurgaftman); 0.041 (Adachi 1992) |
| E_P | 25.3 eV | 25.3 eV (Vurgaftman); 24.0 eV (Beerens 1995) |
| γ₁, γ₂, γ₃ | 11.01, 4.18, 4.84 | 11.01, 4.18, 4.84 (Alavi et al., quoted by Vurgaftman) |
| c₁₁, c₁₂, c₄₄ | 99.98, 49.27, 48.90 GPa | 99.9, 49.3, 48.9 GPa (Adachi 1992 Table 3.1) |
| ε_s, ε_∞ | 13.93, 11.61 | 13.94, 11.61 (Adachi 1992 Table 5.1) |
| \|d₁₄\| | 2.03 × 10⁻¹² m/V | 2.03 × 10⁻¹² m/V (Adachi 1992 Table 5.3) |
| g | −4.05 | −4.070 (Kowalski 1996), −4.04 (Beerens 1995) |

For InAs, the Varshni gaps at 300 K (Γ 0.354, L 1.070, X 1.370 eV) match Adachi 1987's room-temperature values (0.36, 1.07, 1.37 eV). k·p reproduces the electron mass, 0.026. `tests/test_materials_inas_ingaas.py` checks all of these.

## Using a material

- **g-factors in dots.** Bulk values are a starting point. Confinement and strain reduce |g| strongly in InAs and InGaAs dots and nanowires, so set the dot g directly when you have a measured value.
- **Negative g.** Frames and the compiler use signed Zeeman frequencies, so LD, ST and EO circuits run with g < 0. $\lvert0\rangle$ stays $\lvert\downarrow\rangle$, which is the excited state when g < 0.
- **Nuclear spins.** Ga and As isotopes carry spin 3/2 and In isotopes 9/2, so hyperfine dephasing is strong in all three materials. Nuclear parameters are not in the provided sources yet; set T2\* in the noise model.
- **Next materials.** A binary is a new JSON file. A ternary is a JSON file of kind `alloy` naming its end members, bowing parameters and any measured points (see `InGaAs.json`).
