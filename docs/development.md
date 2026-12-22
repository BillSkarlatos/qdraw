[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Development

How QDraw is built, how it is tested, and what comes next.

## Architecture

- **Pauli-sum core** (`pauli.py`). Every operator is a sum of Pauli strings and never a matrix. Per-site ladder decomposition gives each component its rotation frequency Σₖ sₖfₖ.
- **Device graph** (`device.py`, `lattice.py`). Dots carry g-tensors, local fields and offsets; couplings carry J and DM vectors. Generators cover chains, rings, ladders, square and triangular lattices, edge lists, and micromagnet gradients.
- **Schedule** (`schedule.py`, `waveforms.py`). Exchange, drive (with per-dot complex weights) and detuning instructions, built from constant, ramp, Gaussian, Hann and sampled segments.
- **Frames.** `LabFrame`, a global `RotatingFrame`, or the per-dot qubit frame (`qubit_frame`); see [Frames](physics.md#frames).
- **Encodings** (`encodings.py`). Each encoding defines its logical basis, the native basis it is compiled in, and its virtual-Z frame update.
- **Circuits** (`circuits.py`). A dependency-free OpenQASM 2/3 parser and compiler, described in [Qubits and gates](physics.md#qubits-and-gates). It works as follows:
  - **Single-qubit gates** are merged per qubit before compiling.
  - **Two-qubit gates** need a coupling; routing is not implemented.
  - **The EO CZ** is stored as data in `data/eo_cz_sequence.json`. It was found with QDraw's own search: symmetry-adapted smooth residuals, an analytic Jacobian and greedy pruning. The single-qubit corrections that make it an exact CZ are fitted at first use, and CPHASE(λ) uses two CZs.
  - **A shorter sequence** can replace that data file without code changes. The stored one is longer than the published Fong–Wandzura sequence (18 pulses, 13 steps).
- **Noise** (`noise.py`). The sources of [Noise](noise.md). Spectra are synthesized per run, and correlations are given explicitly or as exp(−d/ξ).
- **Backends** (`backends/`). `scipy`, `qutip` and `mps`; see [Numerical methods](physics.md#numerical-methods).
- **Editor** (`gui/`).
  - **Server:** a standard-library HTTP server bound to 127.0.0.1. It answers only its own page: a foreign Host or Origin header gets 403, and POST bodies must be JSON.
  - **Page:** a dependency-free HTML/SVG/JS editor. `model.js` converts editor state to the IR without touching the DOM.
  - **Physics stays in Python:** `prepare()` derives frames, output times, resonant drive frequencies and compiled circuits, so the browser never duplicates physics.
  - **Runs:** they execute in background threads with progress and cancel; cancel is polled inside the integrators.
- **IR** (`simulation.py`, `schema/simulation.schema.json`).
  - **Contents:** circuits with encodings, logical and singlet-pair initial states, compiler settings, per-dot frames, chirped exchange modulation, charge noise, and a free-form `layout` block for editor state and notes.
  - **Old documents:** 0.1 and 0.2 are migrated with their physical initial state preserved; those versions used \|0⟩ = \|↑⟩.

## Validation

`tests/` holds 510 tests, and `tests/gui_smoke.mjs` drives the editor in jsdom through 45 checks (needs `npm install jsdom`). The [formula index](#formula-index) below lists, for every equation in the physics, noise and materials pages, the tests that check it.

- **Mathematics (131 tests).** The three `test_math_*.py` files test the formulas themselves: no expected value is computed by qdraw.
  - *Algebra* (`test_math_algebra.py`). Pauli sums form a matrix algebra (sums, products, adjoints, site order) and satisfy su(2). Ladder components rotate at their charge frequency. Exchange is (SWAP − 1)/2, and DM is antisymmetric with the two-spin spectrum {0, 0, −J/2 ± √(J² + D²)/2}. LD, ST and EO states have their defining spin quantum numbers, and the EO axes are 120° apart. Gates follow the OpenQASM definitions, and lowered two-qubit gates multiply back out. ZYZ and EO decompositions reconstruct random unitaries. The stored EO CZ has the Makhlin invariants of CZ. Fidelity and leakage follow their definitions, and lattice generators have the right graphs.
  - *Dynamics* (`test_math_dynamics.py`). The rotating frame is H_rot = U H U† − F with U = exp(2πi t F), including pulses and both signs of g. The RWA keeps exactly the co-rotating drive, and the secular frame drops exactly the components above half the smallest frame frequency. The master equation equals exp(𝓛t) of a Liouvillian built from the documented Lindblad form, and the noisy map is completely positive and trace preserving. Relaxation approaches the thermal population. The adiabatic-CPHASE energies match exact diagonalization. The ST shift constant 9/32 equals the Van Vleck second-order term of the code's own Hamiltonian.
  - *Formulas* (`test_math_formulas.py`). Band-power integrals match quadrature for any exponent, and the spectral grid partitions the band exactly. Synthesized traces equal their defining sum of sinusoids. The charge-noise Hz → GHz conversion, the σ–T2\* and T2–Tφ relations, the Gaussian characteristic function and correlated draws are all checked, and the reported means and standard errors match the realizations. Physical constants match CODATA. The k·p mass and Roth g reduce correctly, the hydrogenic scales and dot length agree with SI constants, sound velocities solve the Christoffel equation, hole masses come from the Luttinger Hamiltonian, densities follow from the lattice constant, and alloy interpolation is symmetric. Waveform shapes and areas match quadrature.
  - *Sensitivity.* Twenty deliberate errors, one at a time, each fail between 1 and 18 of these tests. Among them: a Pauli phase, an exchange coefficient, a DM sign, the EO state sign, swapped u3 angles, a ZYZ angle, the frame and RWA signs, the secular cutoff, the dephasing and thermal rates, the band-power exponent, the synthesis phase, σ(T2\*), the k·p mass, a sound velocity, the hole masses, the Gaussian area, the CPHASE split and the standard-error denominator.
- **InAs and InGaAs (25 tests).** `test_materials_inas_ingaas.py` compares computed values with numbers printed in sources they were not computed from.
  - *InAs.* Lattice constants agree across three sources. The density follows from the lattice constant. Room-temperature Γ, L and X gaps match Adachi 1987. k·p reproduces m* and comes within 0.1 of the measured g, and d14 = e14 / c44.
  - *Alloy end points and bowing.* The end points are the binaries at every temperature, and bowing follows Vurgaftman's Table XIII.
  - *In0.53Ga0.47As.* It is lattice-matched to InP. It reproduces Vurgaftman's anchors (E_g = 816 meV, m* = 0.043, E_P = 25.3 eV, Alavi's Luttinger set) and Adachi 1992's column (elastic and dielectric constants, Fröhlich, e14, d14, density). Its 300 K gap lies within Adachi's eight expressions. The g-factor model, which was not fitted to InGaAs, predicts −4.05 against −4.070 and −4.04 measured.
  - *Devices.* Devices, documents and circuits run with each material.
  - *Sensitivity.* A wrong bowing sign, Luttinger parameters interpolated linearly, or a linearly interpolated g each fails a test.
- **Physics against independent references (72 tests).** The three `test_physics_*.py` files take every expected value from a textbook formula or from matrices built in the test with numpy, never from qdraw.
  - *Hamiltonian.* μ_B/h matches CODATA. The full lab-frame Hamiltonian, with non-symmetric g-tensors, local fields, offsets, exchange and DM terms (one pair in reversed order), equals a Kronecker-product build to 10⁻¹². Evolution matches the matrix exponential.
  - *Single spin.* Larmor precession about gᵀB for a tilted, anisotropic g. The lab-frame drive, with a complex crosstalk weight, phase, detuning and trapezoid envelope, matches `solve_ivp` to 10⁻⁷. The off-resonant Rabi formula holds for both signs of g. Five pulse shapes rotate by 2π × area. Drive phase sets the rotation axis. Free precession under a detuning pulse has the right sign. Landau–Zener sweeps give exp(−π²Ω²/r) to 10⁻³.
  - *Exchange.* The SWAP oscillation with a Zeeman difference, S–T₀ precession with exchange, and DM rotating the exchange axis follow their closed forms to 10⁻⁹. The Ising limit gives the CPHASE phases. Dimer, triangle and 4-ring spectra match their total-spin formulas. An engineered chain transfers a spin perfectly, and fails without the diagonal exchange correction. Energy, S_z and S² are conserved when they should be, and S² is not with a gradient or DM. Singlet, correlation and projector observables match their definitions.
  - *Noise.* Ramsey and Hahn-echo decay under 1/f noise follow the filter-function integral. An echo removes quasi-static noise but not Markovian dephasing. Quasi-static exchange noise gives the SWAP error (1 − e^(−π²σ²/2))/2, and charge noise reaches J and f through its sensitivities with the right size. A driven spin with T1 and Tφ reaches the optical-Bloch steady state, on and off resonance, to 10⁻⁶.
  - *Circuits.* Random 2- and 3-qubit LD circuits, read out in Z, X and Y, match an independent state-vector simulator to 5 × 10⁻⁵, the residual error of exchange CZ pulses at a finite gradient.
  - *Sensitivity.* Each of these faults fails at least one test: the old 1/f grid, a flipped DM sign, a flipped RWA phase sign, and a dephasing rate twice too large.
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

### Formula index

| Formula | Documented in | Tests |
|---|---|---|
| $d\psi/dt = -2\pi i H\psi$; units GHz, ns | [physics](physics.md#units-and-equations-of-motion) | `physics_single_spin`: evolution matches the matrix exponential, Larmor precession |
| Lindblad equation, rates in 1/ns | [physics](physics.md#units-and-equations-of-motion), [noise](noise.md) | `math_dynamics`: documented Lindblad form, complete positivity |
| $\mathbf S = \boldsymbol\sigma/2$, $\lvert0\rangle = \lvert\downarrow\rangle$, site 0 leftmost | [physics](physics.md#units-and-equations-of-motion) | `math_algebra`: sigma products, matrix algebra, su(2) |
| Zeeman $\mu_B/h\,\mathbf B^{\mathsf T} g\,\mathbf S + \delta f S^z$ | [physics](physics.md#hamiltonian) | `physics_single_spin`: independent Hamiltonian, Larmor about $g^{\mathsf T}\mathbf B$; `math_formulas`: CODATA |
| Exchange $J(\mathbf S_i\cdot\mathbf S_j - \tfrac14)$, SWAP at $1/(2J)$ | [physics](physics.md#hamiltonian) | `math_algebra`: (SWAP − 1)/2; `physics_exchange`: SWAP oscillation, cluster spectra |
| DM $\mathbf D\cdot(\mathbf S_i\times\mathbf S_j)$ | [physics](physics.md#hamiltonian) | `math_algebra`: DM operator and spectrum; `physics_exchange`: DM rotation |
| $\Delta J(t) = w(t)[1 + \cos(2\pi f t + \phi(t))]$, chirp | [physics](physics.md#hamiltonian) | `math_dynamics`: exchange modulation and chirp; `math_formulas`: chirped carrier |
| Lab drive $2\lvert w\rvert\Omega\cos(2\pi f t + \phi + \arg w) S^x$ | [physics](physics.md#hamiltonian) | `physics_single_spin`: lab drive against `solve_ivp` |
| RWA drive with $\operatorname{sgn}(f_k)$ | [physics](physics.md#hamiltonian) | `math_dynamics`: co-rotating drive; `physics_single_spin`: drive phase sets the axis |
| $\theta = 2\pi\int\Omega\,dt$ | [physics](physics.md#hamiltonian) | `physics_single_spin`: rotation angle; `math_formulas`: segment areas |
| $U = \exp(2\pi i t\sum f_k S^z_k)$, components at $\nu = \sum s_k f_k$ | [physics](physics.md#frames) | `math_dynamics`: unitary transformation, frame states; `math_algebra`: ladder components |
| Secular cutoff at half the smallest frame frequency | [physics](physics.md#frames) | `math_dynamics`: secular frame |
| Ising limit $J(S^zS^z - \tfrac14)$ | [physics](physics.md#frames) | `physics_exchange`: Ising-limit phases |
| $P_S = \tfrac14 - \langle\mathbf S_i\cdot\mathbf S_j\rangle$ | [physics](physics.md#states-and-observables) | `math_dynamics`: documented values; `physics_exchange`: observables match definitions |
| LD, ST, EO logical states | [physics](physics.md#qubits-and-gates) | `math_algebra`: quantum numbers, EO axes at 120° |
| $R_Z R_Y R_Z$, virtual Z | [physics](physics.md#qubits-and-gates) | `math_algebra`: ZYZ, virtual Z, gate definitions, lowering |
| CPHASE phase $-2\pi A$, adiabatic energies | [physics](physics.md#qubits-and-gates) | `math_dynamics`: exact diagonalization; `physics_exchange`: Ising phases |
| ST resonant exchange, shift $\tfrac{9}{32} w^2/\Delta$ | [physics](physics.md#qubits-and-gates) | `math_dynamics`: Van Vleck second order |
| EO single-qubit pulses, stored CZ | [physics](physics.md#qubits-and-gates) | `math_algebra`: EO sequences, exchange closed form, Makhlin invariants |
| $F$ and leakage | [physics](physics.md#qubits-and-gates) | `math_algebra`: fidelity and leakage definitions |
| Strang splitting $O(dt^2)$, $H_{\rm eff}$ trajectories | [physics](physics.md#numerical-methods) | `mps`: second-order convergence, trajectories average to the master equation |
| $S^z$ sectors | [physics](physics.md#numerical-methods) | `math_dynamics`: conservation check; `speedups`: sectors reproduce full evolution |
| $\sigma = \sqrt2/(2\pi T_2^\ast)$, Gaussian decay | [noise](noise.md#quasi-static-frequency-noise-hyperfine-t2) | `math_formulas`: conversions, characteristic function |
| $S(f) = A/f^\alpha$, band power, synthesis grid | [noise](noise.md#1f-frequency-noise) | `math_formulas`: band power, grid, sum of sinusoids; `physics_noise`: filter function |
| Charge noise $S_\varepsilon$, $\delta f$ and $J$ through sensitivities | [noise](noise.md#charge-noise) | `math_formulas`: Hz → GHz; `physics_noise`: sensitivities |
| $1/T_2 = 1/(2T_1) + 1/T_\varphi$ | [noise](noise.md#dephasing-tφ) | `math_formulas`: conversions; `physics_noise`: Bloch steady state |
| Relaxation to the thermal population $p$ | [noise](noise.md#relaxation-t1) | `math_dynamics`: thermal population, Lindblad form |
| Correlations $e^{-d/\xi}$, protected singlet | [noise](noise.md#correlations) | `math_formulas`: correlated draws, singlet formula |
| Mean and standard error | [noise](noise.md#how-a-noisy-run-works) | `math_formulas`: mean and standard error |
| Varshni, k·p mass (Eq. 2.15), Roth $g$ | [materials](materials.md#sources) | `math_formulas`: Varshni, k·p formulas; `materials_inas_ingaas`: InAs k·p |
| $Ry^\ast$, $a^\ast$, dot length, sound velocities, hole masses, densities | [materials](materials.md#sources) | `math_formulas`: SI constants, Christoffel, Luttinger, densities |
| Alloy bowing, hole-mass bowing, alloy $g$ | [materials](materials.md#sources) | `materials_inas_ingaas`; `math_formulas`: symmetry |

Test files are named without the `test_` prefix.

## Releases

### Continuous integration

`.github/workflows/tests.yml` runs on every push to `main` and on every pull request:

- **pytest** on Windows, macOS and Linux with Python 3.10, 3.11, 3.12 and 3.13 (12 jobs), with Node installed so the editor-model tests run;
- **editor smoke test**: starts `qdraw gui` and drives it in jsdom (`tests/gui_smoke.mjs`);
- **package**: builds the sdist and wheel, checks them with `twine check --strict`, installs the wheel into a clean environment and runs the whole suite against it, so missing package data fails here and not on a user's machine.

The badge at the top of the README shows the state of `main`.

### Publishing a release

1. Set the new version in `src/qdraw/__init__.py` (the only place it lives) and in `CITATION.cff`, and add the changelog entry. `tests/test_release.py` fails until all three agree.
2. Push to `main` and wait for the tests to pass.
3. On GitHub, draft a release with a new tag `vX.Y.Z` (the same version) and publish it.

`.github/workflows/release.yml` then checks that the tag matches the version and `CITATION.cff`, builds the package with the README's links pinned to that tag, tests the built wheel, and uploads it to PyPI. Zenodo archives the same release and mints its DOI.

### One-time setup

- **PyPI.** At pypi.org, under *Your account → Publishing*, add a pending trusted publisher: project `qdraw`, owner `BillSkarlatos`, repository `qdraw`, workflow `release.yml`, environment `pypi`. No password or token is stored anywhere.
- **GitHub.** Under *Settings → Environments*, create an environment named `pypi`. Adding yourself as a required reviewer makes every upload wait for your approval.
- **Zenodo.** Sign in to zenodo.org with GitHub, open *GitHub* in the account menu, and switch the repository on. The next published release gets a DOI; add the DOI badge to the README and the DOI to `CITATION.cff` afterwards.

## Roadmap

| Phase | Scope |
|---|---|
| 3b | MPS, optional: TDVP for wider 2D lattices and long rings |
| 3c | QOLE decision-diagram backend for gate-level circuits |
| 3d | Optional GPU backend (JAX) for many realizations on larger systems |
| 4 | Charge layer (constant-interaction/Hubbard), gate electrodes as editor components, derived charge sensitivities, virtual gates, PSB readout, shuttling, donor qubits, optimal control |
