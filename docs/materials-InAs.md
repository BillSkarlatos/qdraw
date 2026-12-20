# Indium arsenide (InAs)

- Narrow direct gap (0.417 eV at 0 K) with a light electron (0.026 m0) and a large negative g-factor (-14.7): Zeeman splittings are 33 times those of GaAs at the same field.
- Every stable In isotope (113In, 115In) carries nuclear spin 9/2 and As carries 3/2, so hyperfine dephasing is strong; nuclear parameters are not in the provided sources and are not included yet.
- Values marked with a temperature are quoted at that temperature; band parameters without one are T = 0 K values (Vurgaftman 2001).
- Vurgaftman 2001 Table III repeats the GaAs ranges for the Luttinger parameters (e.g. gamma1 6.79-7.20); only the recommended values are used here.

| Parameter | Value | Unit | T (K) | Source | Where | Cross-checks |
|---|---|---|---|---|---|---|
| `lattice_constant` | 6.0583 | angstrom | 300 | Vurgaftman 2001 | Table III | 6.0584 (Adachi 1987, Table I, 300 K); 6.059 (Adachi 1992, p. 12 (Nahory et al., +-0.0001), 300 K) |
| `lattice_thermal_coefficient` | 2.74e-05 | angstrom/K |  | Vurgaftman 2001 | Table III |  |
| `density` | 5.666 | g/cm3 | 300 | Adachi 1992 | p. 13 (computed from Nahory's lattice constant) |  |
| `band_gap_gamma` | 0.417 | eV | 0 | Vurgaftman 2001 | Table III; Sec. III C | 0.36 (Adachi 1987, Table I (E0), 300 K) |
| `varshni_alpha_gamma` | 0.276 | meV/K |  | Vurgaftman 2001 | Table III |  |
| `varshni_beta_gamma` | 93 | K |  | Vurgaftman 2001 | Table III |  |
| `band_gap_l` | 1.133 | eV | 0 | Vurgaftman 2001 | Table III | 1.07 (Adachi 1987, Table I, 300 K) |
| `varshni_alpha_l` | 0.276 | meV/K |  | Vurgaftman 2001 | Table III |  |
| `varshni_beta_l` | 93 | K |  | Vurgaftman 2001 | Table III |  |
| `band_gap_x` | 1.433 | eV | 0 | Vurgaftman 2001 | Table III | 1.37 (Adachi 1987, Table I, 300 K) |
| `varshni_alpha_x` | 0.276 | meV/K |  | Vurgaftman 2001 | Table III |  |
| `varshni_beta_x` | 93 | K |  | Vurgaftman 2001 | Table III |  |
| `spin_orbit_splitting` | 0.39 | eV |  | Vurgaftman 2001 | Table III; Sec. III C (average of 0.37-0.41) | 0.4 (Adachi 1987, Table I, 300 K) |
| `kane_energy` | 21.5 | eV |  | Vurgaftman 2001 | Table III |  |
| `remote_band_f` | -2.9 | 1 |  | Vurgaftman 2001 | Table III |  |
| `electron_mass` | 0.026 | m0 | 0 | Vurgaftman 2001 | Table III | 0.023 (Adachi 1992, Appendix A, p. 290 (binary mass used for interpolation)) |
| `luttinger_gamma1` | 20 | 1 |  | Vurgaftman 2001 | Table III |  |
| `luttinger_gamma2` | 8.5 | 1 |  | Vurgaftman 2001 | Table III |  |
| `luttinger_gamma3` | 9.2 | 1 |  | Vurgaftman 2001 | Table III |  |
| `split_off_mass` | 0.14 | m0 |  | Vurgaftman 2001 | Table III | 0.14 (Adachi 1992, Sec. 6.2, pp. 95-96 (interband magneto-optics, +-0.01)) |
| `valence_band_offset` | -0.59 | eV |  | Vurgaftman 2001 | Table III |  |
| `deformation_potential_ac` | -5.08 | eV |  | Vurgaftman 2001 | Table III |  |
| `deformation_potential_av` | -1 | eV |  | Vurgaftman 2001 | Table III |  |
| `deformation_potential_b` | -1.8 | eV |  | Vurgaftman 2001 | Table III |  |
| `deformation_potential_d` | -3.6 | eV |  | Vurgaftman 2001 | Table III |  |
| `elastic_c11` | 83.29 | GPa |  | Vurgaftman 2001 | Table III |  |
| `elastic_c12` | 45.26 | GPa |  | Vurgaftman 2001 | Table III |  |
| `elastic_c44` | 39.59 | GPa |  | Vurgaftman 2001 | Table III |  |
| `dielectric_static` | 14.6 | 1 | 300 | Adachi 1992 | Table 5.1, p. 66 |  |
| `dielectric_high_frequency` | 12.25 | 1 | 300 | Adachi 1992 | Table 5.1, p. 66 |  |
| `piezoelectric_e14` | -0.045 | C/m2 |  | Adachi 1992 | Table 5.3, p. 70 |  |
| `piezoelectric_d14` | -1.14e-12 | m/V |  | Adachi 1992 | Table 5.3, p. 70 |  |
| `frohlich_coupling` | 0.052 | 1 |  | Adachi 1992 | Table 5.4, p. 72 (from Devreese) |  |
| `exciton_rydberg` | 1.7 | meV | 4.2 | Adachi 1992 | Table 8.1, p. 155 (Varfolomeev et al., +-0.1) |  |
| `electron_g_factor` | -14.7 | 1 |  | Gawarecki 2020 | Introduction, quoting Konopka 1967 (conduction-electron spin resonance) |  |

## Notes

- `lattice_constant`: a(T) = 6.0583 + 2.74e-5 (T - 300) angstrom
- `density`: Matches 4 M(InAs) / (N_A a^3) = 5.666 g/cm3 for a = 6.0590 angstrom (5.668 for a = 6.0583).
- `varshni_alpha_l`: Taken equal to the Gamma-gap value; no determinations available (Sec. III C).
- `varshni_alpha_x`: Taken equal to the Gamma-gap value; no determinations available (Sec. III C).
- `elastic_c11`: Table III prints 832.9 with unit GPa; the value is in kbar, i.e. 83.29 GPa (as for GaAs in Table I). Adachi 1992's In0.53Ga0.47As column (Table 3.1) is interpolated from the same InAs values.
- `elastic_c12`: Printed as 452.6 (kbar).
- `elastic_c44`: Printed as 395.9 (kbar).
- `piezoelectric_e14`: Adachi 1992 lists |e14| = 0.045 only; the negative sign is assumed to match GaAs (Adachi 1985, Table IV) and is not stated in the provided sources.
- `piezoelectric_d14`: |d14| = 1.14e-12 m/V; sign as for e14. Equals e14 / c44 with the c44 above.
- `electron_g_factor`: Bulk conduction-band value. The 8-band k.p estimate from the Vurgaftman parameters is -14.6 (Material.g_factor_kp); remote bands matter less than in GaAs because the gap is narrow. Confinement and strain reduce |g| strongly in InAs dots and nanowires, so set the dot g directly when you have a measured value.

## Derived

- Larmor frequency per tesla: 205.7448 GHz/T
- 8-band k.p g-factor (0 K): -14.611
- k.p electron mass at 0 K / 300 K: 0.0260 / 0.0221 m0
- Band gap at 300 K (Varshni): 0.3538 eV
- Effective Rydberg / Bohr radius: 1.66 meV / 29.72 nm
- Harmonic dot length for 1 / 3 meV orbital spacing: 54.1 / 31.3 nm
- Sound velocities (m/s): L[100] 3834, T[100] 2643, L[110] 4282, T[110]_001 2643, T[110]_1-10 1832, L[111] 4421, T[111] 2137
- Atom density: 3.598e+22 cm^-3

## Sources

- **Vurgaftman 2001**: I. Vurgaftman, J. R. Meyer, and L. R. Ram-Mohan, "Band parameters for III-V compound semiconductors and their alloys", J. Appl. Phys. 89, 5815 (2001), doi:10.1063/1.1368156
- **Adachi 1987**: S. Adachi, "Band gaps and refractive indices of AlGaAsSb, GaInAsSb, and InPAsSb: Key properties for a variety of the 2-4 um optoelectronic device applications", J. Appl. Phys. 61, 4869 (1987), doi:10.1063/1.338352
- **Adachi 1992**: S. Adachi, Physical Properties of III-V Semiconductor Compounds: InP, InAs, GaAs, GaP, InGaAs, and InGaAsP (Wiley, New York, 1992), ISBN 0-471-57329-9
- **Gawarecki 2020**: K. Gawarecki and M. Zielinski, "Electron g-factor in nanostructures: continuum media and atomistic approach", Sci. Rep. 10 (2020); the bulk InAs value is quoted from J. Konopka, "Conduction electron spin resonance in InAs", Phys. Lett. A 26, 29 (1967), doi:10.1038/s41598-020-79133-0 (not among the provided sources)
