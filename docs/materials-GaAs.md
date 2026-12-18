# Gallium arsenide (GaAs)

- Single conduction-band minimum at Gamma (no valley degeneracy): the L and X minima lie about 0.3 eV and 0.46 eV higher.
- Every stable Ga and As isotope carries nuclear spin 3/2, so hyperfine dephasing is strong; nuclear parameters are not in the provided sources and are not included yet.
- Values marked with a temperature are quoted at that temperature; band parameters without one are T = 0 K values (Vurgaftman 2001).

| Parameter | Value | Unit | T (K) | Source | Where | Cross-checks |
|---|---|---|---|---|---|---|
| `lattice_constant` | 5.65325 | angstrom | 300 | Vurgaftman 2001 | Table I | 5.6533 (Adachi 1985, Table I, 300 K); 5.6533 (Adachi 1987, Table I, 300 K); 5.6533 (Adachi 1992, Sec. 2.1, p. 4, 300 K) |
| `lattice_thermal_coefficient` | 3.88e-05 | angstrom/K |  | Vurgaftman 2001 | Table I |  |
| `density` | 5.317 | g/cm3 | 300 | Adachi 1992 | p. 13 (computed from the lattice constant) | 5.36 (Adachi 1985, Table I, 300 K) |
| `band_gap_gamma` | 1.519 | eV | 0 | Vurgaftman 2001 | Table I; Sec. III A | 1.424 (Adachi 1985, Table II, 300 K); 1.42 (Adachi 1987, Table I, 300 K) |
| `varshni_alpha_gamma` | 0.5405 | meV/K |  | Vurgaftman 2001 | Table I |  |
| `varshni_beta_gamma` | 204 | K |  | Vurgaftman 2001 | Table I |  |
| `band_gap_l` | 1.815 | eV | 0 | Vurgaftman 2001 | Table I | 1.73 (Adachi 1987, Table I, 300 K) |
| `varshni_alpha_l` | 0.605 | meV/K |  | Vurgaftman 2001 | Table I |  |
| `varshni_beta_l` | 204 | K |  | Vurgaftman 2001 | Table I |  |
| `band_gap_x` | 1.981 | eV | 0 | Vurgaftman 2001 | Table I | 1.91 (Adachi 1987, Table I, 300 K) |
| `varshni_alpha_x` | 0.46 | meV/K |  | Vurgaftman 2001 | Table I |  |
| `varshni_beta_x` | 204 | K |  | Vurgaftman 2001 | Table I |  |
| `spin_orbit_splitting` | 0.341 | eV |  | Vurgaftman 2001 | Table I | 0.34 (Adachi 1985, Table II (E0 + Delta0 - E0 = 1.765 - 1.425), 300 K); 0.34 (Adachi 1987, Table I, 300 K) |
| `kane_energy` | 28.8 | eV |  | Vurgaftman 2001 | Table I |  |
| `remote_band_f` | -1.94 | 1 |  | Vurgaftman 2001 | Table I |  |
| `electron_mass` | 0.067 | m0 | 0 | Vurgaftman 2001 | Table I; Sec. III A | 0.067 (Adachi 1985, Table II); 0.0636 (Adachi 1992, Sec. 6.4 (magnetophonon data), 300 K) |
| `luttinger_gamma1` | 6.98 | 1 |  | Vurgaftman 2001 | Table I |  |
| `luttinger_gamma2` | 2.06 | 1 |  | Vurgaftman 2001 | Table I |  |
| `luttinger_gamma3` | 2.93 | 1 |  | Vurgaftman 2001 | Table I |  |
| `split_off_mass` | 0.172 | m0 |  | Vurgaftman 2001 | Table I | 0.15 (Adachi 1985, Table II) |
| `valence_band_offset` | -0.8 | eV |  | Vurgaftman 2001 | Table I |  |
| `deformation_potential_ac` | -7.17 | eV |  | Vurgaftman 2001 | Table I |  |
| `deformation_potential_av` | -1.16 | eV |  | Vurgaftman 2001 | Table I |  |
| `deformation_potential_b` | -2 | eV |  | Vurgaftman 2001 | Table I | -1.7 (Adachi 1985, Table III) |
| `deformation_potential_d` | -4.8 | eV |  | Vurgaftman 2001 | Table I | -4.55 (Adachi 1985, Table III) |
| `acoustic_deformation_potential_electron` | 6.8 | eV |  | Adachi 1985 | Table III (intravalley, Gamma valley) |  |
| `elastic_c11` | 118.8 | GPa | 300 | Adachi 1985 | Table I | 122.1 (Vurgaftman 2001, Table I) |
| `elastic_c12` | 53.8 | GPa | 300 | Adachi 1985 | Table I | 56.6 (Vurgaftman 2001, Table I) |
| `elastic_c44` | 59.4 | GPa | 300 | Adachi 1985 | Table I | 60 (Vurgaftman 2001, Table I) |
| `dielectric_static` | 13.18 | 1 | 300 | Adachi 1985 | Table IV | 13.18 (Adachi 1992, Table 5.1, p. 66, 300 K) |
| `dielectric_high_frequency` | 10.89 | 1 | 300 | Adachi 1985 | Table IV | 10.89 (Adachi 1992, Table 5.1, p. 66, 300 K) |
| `piezoelectric_e14` | -0.16 | C/m2 |  | Adachi 1985 | Table IV | 0.16 (Adachi 1992, Table 5.3, p. 70) |
| `piezoelectric_d14` | -2.69e-12 | m/V |  | Adachi 1985 | Table IV | 2.69e-12 (Adachi 1992, Table 5.3, p. 70) |
| `lo_phonon_energy` | 36.25 | meV |  | Adachi 1985 | Table I |  |
| `to_phonon_energy` | 33.29 | meV |  | Adachi 1985 | Table I |  |
| `frohlich_coupling` | 0.068 | 1 |  | Adachi 1985 | Table IV (Gamma valley) |  |
| `donor_binding_energy` | 5.2 | meV |  | Adachi 1985 | Table IV (Gamma valley) |  |
| `exciton_rydberg` | 4.7 | meV |  | Adachi 1985 | Table IV | 4.7 (Adachi 1992, Table 8.1, p. 155, 1.4 K) |
| `exciton_bohr_radius` | 115 | angstrom |  | Adachi 1985 | Table IV |  |
| `electron_g_factor` | -0.44 | 1 | 4 | Weisbuch 1977 | abstract (optically detected CESR) | -0.44 (Oestreich 1996, abstract, 4 K) |

## Notes

- `lattice_constant`: a(T) = 5.65325 + 3.88e-5 (T - 300) angstrom
- `density`: Matches 4 M(GaAs) / (N_A a^3) = 5.3176 g/cm3.
- `band_gap_gamma`: Varshni: Eg(T) = Eg(0) - alpha T^2 / (T + beta)
- `kane_energy`: E_P, from the ESR analysis of Hermann and Weisbuch adopted by Vurgaftman et al.
- `remote_band_f`: F, remote-band contribution to the electron mass (Eq. 2.15).
- `electron_mass`: Band-edge mass; 0.0635 at 300 K.
- `valence_band_offset`: Valence-band maximum on Vurgaftman's absolute scale, for heterostructure offsets.
- `deformation_potential_ac`: Conduction-band hydrostatic deformation potential (Vurgaftman's sign convention).
- `acoustic_deformation_potential_electron`: Electron-acoustic-phonon coupling, the quantity used in phonon-limited relaxation.
- `dielectric_static`: Decreases on cooling (Adachi 1992, Sec. 5.1); no low-temperature value in these sources.
- `electron_g_factor`: Bulk conduction-band value; it rises to about -0.30 at 280 K (Oestreich et al. 1996). Confinement and AlGaAs penetration make |g| smaller in GaAs/AlGaAs dots, so set the dot g directly when you have a measured value. The 8-band k.p estimate from the Vurgaftman parameters is -0.32 (see Material.g_factor_kp).

## Derived

- Larmor frequency per tesla: 6.1583 GHz/T
- 8-band k.p g-factor (0 K): -0.317
- k.p electron mass at 0 K / 300 K: 0.0670 / 0.0623 m0
- Band gap at 300 K (Varshni): 1.4225 eV
- Effective Rydberg / Bohr radius: 5.25 meV / 10.41 nm
- Harmonic dot length for 1 / 3 meV orbital spacing: 33.7 / 19.5 nm
- Sound velocities (m/s): L[100] 4727, T[100] 3342, L[110] 5235, T[110]_001 3342, T[110]_1-10 2472, L[111] 5393, T[111] 2793
- Atom density: 4.428e+22 cm^-3

## Sources

- **Vurgaftman 2001**: I. Vurgaftman, J. R. Meyer, and L. R. Ram-Mohan, "Band parameters for III-V compound semiconductors and their alloys", J. Appl. Phys. 89, 5815 (2001), doi:10.1063/1.1368156
- **Adachi 1985**: S. Adachi, "GaAs, AlAs, and AlxGa1-xAs: Material parameters for use in research and device applications", J. Appl. Phys. 58, R1 (1985), doi:10.1063/1.336070
- **Adachi 1987**: S. Adachi, "Band gaps and refractive indices of AlGaAsSb, GaInAsSb, and InPAsSb: Key properties for a variety of the 2-4 um optoelectronic device applications", J. Appl. Phys. 61, 4869 (1987), doi:10.1063/1.338352
- **Adachi 1992**: S. Adachi, Physical Properties of III-V Semiconductor Compounds: InP, InAs, GaAs, GaP, InGaAs, and InGaAsP (Wiley, New York, 1992), ISBN 0-471-57329-9
- **Weisbuch 1977**: C. Weisbuch and C. Hermann, "Optical detection of conduction-electron spin resonance in GaAs, Ga1-xInxAs, and Ga1-xAlxAs", Phys. Rev. B 15, 816 (1977), doi:10.1103/PhysRevB.15.816 (not among the provided sources)
- **Oestreich 1996**: M. Oestreich, S. Hallstein, A. P. Heberle, K. Eberl, E. Bauser, and W. W. Ruhle, "Temperature and density dependence of the electron Lande g factor in semiconductors", Phys. Rev. B 53, 7911 (1996), doi:10.1103/PhysRevB.53.7911 (not among the provided sources)
