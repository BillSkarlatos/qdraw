# In0.53Ga0.47As (lattice-matched to InP) (InGaAs(x=0.53))

- InAs fraction x = 0.53.
- Q(x) = x Q(InAs) + (1 - x) Q(GaAs) - x (1 - x) C with the bowing parameters C of Vurgaftman 2001, Table XIII; parameters without one are interpolated linearly (Sec. IV A 2).
- Band gaps at temperature T bow the end-member gaps at that T (the bowing is taken to be temperature independent, Sec. IV A 2), so no alloy Varshni parameters are listed.
- Hole masses: m_hh(001), m_lh(001) and gamma3 - gamma2 are interpolated with their bowing parameters and the Luttinger parameters are recovered from them; at x = 0.53 this reproduces the set of Alavi et al. quoted by Vurgaftman 2001.
- Electron g-factor: the 8-band k.p (Roth) value from the interpolated E_g, Delta_so and E_P, plus the measured-minus-k.p remote-band correction interpolated linearly between GaAs and InAs; at x = 0.53 the measured value (Kowalski et al. 1996) is used.
- piezoelectric_d14 is derived as e14 / c44 (Adachi 1992 tabulates d14 that way, Table 5.3); the exciton Rydberg is not interpolated.
- Composition x is the In fraction: InGaAs(x=0.3) is In0.3Ga0.7As. The default, x = 0.53, is lattice-matched to InP.

| Parameter | Value | Unit | T (K) | Source | Where | Cross-checks |
|---|---|---|---|---|---|---|
| `band_gap_gamma` | 0.816119 | eV | 0 | Vurgaftman 2001 | bowing 0.477 eV (Table XIII; Sec. IV A 2 (fit to E_g(0) = 816 meV at x = 0.53)); end members: InAs Table III; Sec. III C, GaAs Table I; Sec. III A | 0.816 (Vurgaftman 2001, Sec. IV A 2 (composite average of 810-821 meV), 0 K) |
| `band_gap_l` | 1.37134 | eV | 0 | Vurgaftman 2001 | bowing 0.33 eV (Table XIII); end members: InAs Table III, GaAs Table I |  |
| `band_gap_x` | 1.34182 | eV | 0 | Vurgaftman 2001 | bowing 1.4 eV (Table XIII); end members: InAs Table III, GaAs Table I |  |
| `deformation_potential_ac` | -6.71245 | eV |  | Vurgaftman 2001 | bowing 2.61 eV (Table XIII); end members: InAs Table III, GaAs Table I |  |
| `deformation_potential_av` | -1.0752 | eV |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I |  |
| `deformation_potential_b` | -1.894 | eV |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I |  |
| `deformation_potential_d` | -4.164 | eV |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I |  |
| `density` | 5.50197 | g/cm3 |  | Adachi 1992 | interpolated: InAs p. 13 (computed from Nahory's lattice constant); GaAs p. 13 (computed from the lattice constant) | 5.504 (Adachi 1992, Table 2.1, p. 11, 300 K) |
| `dielectric_high_frequency` | 11.6108 | 1 |  | Adachi 1992 | interpolated: InAs Table 5.1, p. 66; GaAs Table IV | 11.61 (Adachi 1992, Table 5.1, p. 66, 300 K) |
| `dielectric_static` | 13.9326 | 1 |  | Adachi 1992 | interpolated: InAs Table 5.1, p. 66; GaAs Table IV | 13.94 (Adachi 1992, Table 5.1, p. 66, 300 K) |
| `elastic_c11` | 99.9797 | GPa |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I | 99.9 (Adachi 1992, Table 3.1, p. 23 (9.99e11 dyn/cm2), 300 K) |
| `elastic_c12` | 49.2738 | GPa |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I | 49.3 (Adachi 1992, Table 3.1, p. 23, 300 K) |
| `elastic_c44` | 48.9007 | GPa |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I | 48.9 (Adachi 1992, Table 3.1, p. 23, 300 K) |
| `electron_mass` | 0.0430032 | m0 |  | Vurgaftman 2001 | bowing 0.0091 m0 (Table XIII); end members: InAs Table III, GaAs Table I; Sec. III A | 0.043 (Vurgaftman 2001, Sec. IV A 2 (low temperature)); 0.041 (Adachi 1992, Sec. 6.2, p. 90 (Pearsall et al.)) |
| `frohlich_coupling` | 0.05952 | 1 |  | Adachi 1992 | interpolated: InAs Table 5.4, p. 72 (from Devreese); GaAs Table IV (Gamma valley) | 0.059 (Adachi 1992, Table 5.4, p. 72) |
| `kane_energy` | 25.2997 | eV |  | Vurgaftman 2001 | bowing -1.48 eV (Table XIII); end members: InAs Table III, GaAs Table I | 25.3 (Vurgaftman 2001, Sec. IV A 2 (most studies)); 24 (Beerens 1995, abstract (+-0.3)) |
| `lattice_constant` | 5.86793 | angstrom |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I | 5.8688 (Adachi 1992, Table 2.1, p. 11 (lattice-matched to InP), 300 K) |
| `lattice_thermal_coefficient` | 3.2758e-05 | angstrom/K |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I |  |
| `piezoelectric_e14` | -0.09905 | C/m2 |  | Adachi 1992 | interpolated: InAs Table 5.3, p. 70; GaAs Table IV | 0.099 (Adachi 1992, Table 5.3, p. 70) |
| `remote_band_f` | -2.88971 | 1 |  | Vurgaftman 2001 | bowing 1.77 1 (Table XIII); end members: InAs Table III, GaAs Table I |  |
| `spin_orbit_splitting` | 0.329605 | eV |  | Vurgaftman 2001 | bowing 0.15 eV (Table XIII); end members: InAs Table III; Sec. III C (average of 0.37-0.41), GaAs Table I |  |
| `split_off_mass` | 0.15504 | m0 |  | Vurgaftman 2001 | interpolated: InAs Table III; GaAs Table I |  |
| `valence_band_offset` | -0.594042 | eV |  | Vurgaftman 2001 | bowing -0.38 eV (Table XIII); end members: InAs Table III, GaAs Table I |  |
| `luttinger_gamma1` | 11.0092 | 1 |  | Vurgaftman 2001 | derived from bowed m_hh(001), m_lh(001) and gamma3 - gamma2 (hole_bowing) | 11.01 (Vurgaftman 2001, Sec. IV A 2 (Alavi et al.)) |
| `luttinger_gamma2` | 4.17878 | 1 |  | Vurgaftman 2001 | derived from bowed m_hh(001), m_lh(001) and gamma3 - gamma2 (hole_bowing) | 4.18 (Vurgaftman 2001, Sec. IV A 2 (Alavi et al.)) |
| `luttinger_gamma3` | 4.83886 | 1 |  | Vurgaftman 2001 | derived from bowed m_hh(001), m_lh(001) and gamma3 - gamma2 (hole_bowing) | 4.84 (Vurgaftman 2001, Sec. IV A 2 (Alavi et al.)) |
| `piezoelectric_d14` | -2.02553e-12 | m/V |  | Adachi 1992 | derived: d14 = e14 / c44 from the interpolated e14 and c44 | 2.03e-12 (Adachi 1992, Table 5.3, p. 70) |
| `electron_g_factor` | -4.07 | 1 |  | Kowalski 1996 | abstract (EPR and optically detected spin resonance, bulk) | -4.04 (Beerens 1995, abstract (far-infrared spin-flip)) |

## Notes

- `electron_g_factor`: +-0.005. Beerens et al. 1995 find -4.04 +- 0.02 from far-infrared spin-flip transitions. The alloy k.p model gives -4.05 (see notes).

## Derived

- Larmor frequency per tesla: 56.9647 GHz/T
- 8-band k.p g-factor (0 K): -3.945
- k.p electron mass at 0 K / 300 K: 0.0430 / 0.0385 m0
- Band gap at 300 K (Varshni): 0.7373 eV
- Effective Rydberg / Bohr radius: 3.01 meV / 17.14 nm
- Harmonic dot length for 1 / 3 meV orbital spacing: 42.1 / 24.3 nm
- Sound velocities (m/s): L[100] 4263, T[100] 2981, L[110] 4738, T[110]_001 2981, T[110]_1-10 2147, L[111] 4887, T[111] 2457
- Atom density: 3.959e+22 cm^-3

## Sources

- **Vurgaftman 2001**: I. Vurgaftman, J. R. Meyer, and L. R. Ram-Mohan, "Band parameters for III-V compound semiconductors and their alloys", J. Appl. Phys. 89, 5815 (2001), doi:10.1063/1.1368156
- **Adachi 1992**: S. Adachi, Physical Properties of III-V Semiconductor Compounds: InP, InAs, GaAs, GaP, InGaAs, and InGaAsP (Wiley, New York, 1992), ISBN 0-471-57329-9
- **Kowalski 1996**: B. Kowalski, H. Linke, and P. Omling, "Spin-resonance determination of the electron effective g value of In0.53Ga0.47As", Phys. Rev. B 54, 8551 (1996), doi:10.1103/PhysRevB.54.8551 (not among the provided sources)
- **Beerens 1995**: J. Beerens, C. J. Miner, and N. Puetz, "Electron spin resonance in In0.53Ga0.47As", Semicond. Sci. Technol. 10, 1233 (1995), doi:10.1088/0268-1242/10/9/005 (not among the provided sources)

## Bowing parameters

| Parameter | C | Unit | Source | Where | Other values |
|---|---|---|---|---|---|
| `band_gap_gamma` | 0.477 | eV | vurgaftman2001 | Table XIII; Sec. IV A 2 (fit to E_g(0) = 816 meV at x = 0.53) | 0.6 (adachi1987, Table II (C0)) |
| `band_gap_x` | 1.4 | eV | vurgaftman2001 | Table XIII | 1.4 (adachi1987, Table II (CX)) |
| `band_gap_l` | 0.33 | eV | vurgaftman2001 | Table XIII | 0.72 (adachi1987, Table II (CL)) |
| `spin_orbit_splitting` | 0.15 | eV | vurgaftman2001 | Table XIII | 0.2 (adachi1987, Table II (C Delta0)) |
| `electron_mass` | 0.0091 | m0 | vurgaftman2001 | Table XIII |  |
| `kane_energy` | -1.48 | eV | vurgaftman2001 | Table XIII |  |
| `remote_band_f` | 1.77 | 1 | vurgaftman2001 | Table XIII |  |
| `valence_band_offset` | -0.38 | eV | vurgaftman2001 | Table XIII |  |
| `deformation_potential_ac` | 2.61 | eV | vurgaftman2001 | Table XIII |  |
| `heavy_hole_mass_001` | -0.145 | m0 | vurgaftman2001 | Table XIII |  |
| `light_hole_mass_001` | 0.0202 | m0 | vurgaftman2001 | Table XIII |  |
| `gamma3_minus_gamma2` | 0.481 | 1 | vurgaftman2001 | Table XIII |  |

- **adachi1987**: S. Adachi, "Band gaps and refractive indices of AlGaAsSb, GaInAsSb, and InPAsSb: Key properties for a variety of the 2-4 um optoelectronic device applications", J. Appl. Phys. 61, 4869 (1987)
- **vurgaftman2001**: I. Vurgaftman, J. R. Meyer, and L. R. Ram-Mohan, "Band parameters for III-V compound semiconductors and their alloys", J. Appl. Phys. 89, 5815 (2001)
