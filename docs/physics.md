[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Physics model

## Units and equations of motion

Frequencies and energies are in GHz ($E/h$), times in ns, fields in T, lengths in nm. Closed systems follow

$$
\frac{d}{dt}\lvert\psi\rangle = -2\pi i\,H(t)\,\lvert\psi\rangle ,
$$

so a term $f\,S^z$ precesses at $f$ GHz. With T1 or Tφ the density matrix follows the Lindblad equation, with rates $\gamma_k$ in 1/ns (not angular):

$$
\frac{d\rho}{dt} = -2\pi i\,[H,\rho] + \sum_k \gamma_k\left(L_k\rho L_k^\dagger - \tfrac12\lbrace L_k^\dagger L_k,\rho\rbrace\right).
$$

Spin operators are $\mathbf S = \boldsymbol\sigma/2$, and the computational basis is $\lvert 0\rangle = \lvert\downarrow\rangle$, $\lvert 1\rangle = \lvert\uparrow\rangle$. Site 0 is the leftmost tensor factor, as in QuTiP.

## Hamiltonian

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

## Frames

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

## States and observables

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

## Noise

Noise has its own page: [Noise modelling](noise.md).

## Qubits and gates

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

## Numerical methods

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
