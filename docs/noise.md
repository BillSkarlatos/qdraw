[QDraw](../README.md) · [Tutorials](tutorials.md) · [Editor](editor.md) · [Noise](noise.md) · [Physics](physics.md) · [Examples](examples.md) · [Performance](performance.md) · [Materials](materials.md) · [Development](development.md)

# Noise modelling

QDraw adds noise in two layers, and both go through the same solver as an ideal run:

- **Classical noise.** Each realization draws random detunings and exchange errors, either static or with a $1/f^\alpha$ spectrum, and the Hamiltonian of that realization is solved exactly. The result is the mean over realizations, with a standard error.
- **Markovian noise.** T1 and Tφ add Lindblad terms, so the state becomes a density matrix.

The density matrix follows

$$
\frac{d\rho}{dt} = -2\pi i\,[H,\rho] + \sum_k \gamma_k\left(L_k\rho L_k^\dagger - \tfrac12\lbrace L_k^\dagger L_k,\rho\rbrace\right),
$$

with rates $\gamma_k$ in 1/ns (not angular). Units throughout are GHz, ns, T, nm and µeV; see the [physics model](physics.md). An empty `NoiseModel()` is the ideal run. The snippets assume `import numpy as np`, `import qdraw as qd` and `from qdraw import observables as ob`, and a device `dev`.

- [How a noisy run works](#how-a-noisy-run-works)
- [The sources](#the-sources): [T2\*](#quasi-static-frequency-noise-hyperfine-t2), [1/f frequency](#1f-frequency-noise), [charge noise](#charge-noise), [exchange](#exchange-noise), [T1](#relaxation-t1), [Tφ](#dephasing-tφ)
- [Correlations](#correlations)
- [Worked examples](#worked-examples): [echo against 1/f](#ramsey-and-hahn-echo-quasi-static-against-1f), [a protected singlet](#a-singlet-protected-by-correlated-noise), [T1 and Tφ](#t1-and-tφ), [gate errors](#gate-errors-under-one-charge-noise-specification)
- [Noise in the editor](#noise-in-the-editor) · [Noise in files](#noise-in-files)

## How a noisy run works

```python
noise = qd.NoiseModel([source, ...], realizations=200, seed=1)
sim = qd.Simulation(dev, state, times, schedule, noise=noise, frame=qd.qubit_frame(dev), observables=[...])
res = qd.simulate(sim)
res["sz[d0]"], res.std_errors["sz[d0]"]          # mean over realizations, and its standard error
```

- **Realizations.** Every classical source is drawn once per realization; 1/f traces are synthesized for the length of the run. Observables are averaged, and `std_errors` is the standard error of the mean ($s/\sqrt N$). It falls as $1/\sqrt N$, so 100 realizations put it at a tenth of the spread between them.
- **Seed.** The same seed gives the same draws, so a run is reproducible and two settings can be compared on identical noise.
- **Lindblad only.** With only T1 and Tφ, the master equation is exact and one realization is run, whatever `realizations` says.
- **Classical and Lindblad together.** Each realization solves the master equation of its own Hamiltonian.
- **MPS backend.** T1 and Tφ run as quantum trajectories, one per realization, so `realizations` sets the trajectory count too. See [performance](performance.md).
- **Speed.** Systems of up to 6 dots integrate chunks of realizations as one batched system.

## The sources

| Source | Python | Editor field |
|---|---|---|
| Quasi-static frequency (hyperfine T2\*) | `QuasiStaticFrequency(sigma)`, `.from_t2star(T2s)` | Hyperfine T2\* |
| 1/f frequency noise | `OneOverF(amplitude, ...)`, `.from_sigma(sigma, ...)` | (kept from files) |
| Charge noise | `ChargeNoise(sqrt_psd_1hz, ...)` + sensitivities on dots and couplings | Charge noise (1/f) |
| Quasi-static exchange | `QuasiStaticExchange(sigma_rel)` | (kept from files) |
| 1/f exchange noise | `OneOverFExchange(amplitude, ...)` | (kept from files) |
| Relaxation T1 | `Relaxation(T1, excited_population=0)` | Relaxation T1 |
| Dephasing Tφ | `Dephasing(Tphi)`, `.from_t2(T2, T1)` | Dephasing Tφ |

Sources that act on dots take `dots=[...]` (default all); exchange sources take `couplings=[(a, b), ...]` (default all).

### Quasi-static frequency noise (hyperfine T2\*)

Each realization gives each dot a constant detuning $\delta f_i \sim \mathcal N(0,\sigma^2)$, which adds $\delta f_i S^z_i$ to the Hamiltonian. This is the usual model of nuclear (Overhauser) fields, which change slowly compared with a run. A Ramsey experiment then decays as a Gaussian,

$$
\left\langle e^{2\pi i\,\delta f\,t}\right\rangle = e^{-(2\pi\sigma t)^2/2} = e^{-(t/T_2^\ast)^2},\qquad \sigma = \frac{\sqrt2}{2\pi T_2^\ast}.
$$

```python
qd.QuasiStaticFrequency.from_t2star(300)                    # T2* = 300 ns: sigma = 0.75 MHz
qd.QuasiStaticFrequency(7.5e-4, dots=["d0"], correlation_length=100)
```

### 1/f frequency noise

A detuning $\delta f_i(t)$ with one-sided spectrum $S(f) = A/f^\alpha$ on $[f_{\min}, f_{\max}]$ (default 1 Hz to 1 MHz, $\alpha = 1$). Frequencies are in GHz, so $A$ is in GHz$^{1+\alpha}$.

- **Synthesis.** Each realization synthesizes a fresh trace for the run's length, and the total power $\int S\,df$ is kept exactly.
- **Grid.** Each trace is one stretch of a periodic signal 8 times as long as the run, sampled at 8 $f_{\max}$ or faster and interpolated linearly. Content below $1/(16\,T_{\rm run})$ barely varies within the run, so it enters as an exact quasi-static offset. Echo decay then matches the filter-function integral (see [the worked example](#ramsey-and-hahn-echo-quasi-static-against-1f)).
- **Setting it by size.** `from_sigma` picks the amplitude that gives a total rms `sigma` over the band.

```python
qd.OneOverF.from_sigma(7.5e-4, f_min=1e-9, f_max=1e-3)       # rms 0.75 MHz between 1 Hz and 1 MHz
qd.OneOverF({"d0": 1e-12, "d1": 2e-12})                       # amplitude per dot
```

The same rms as quasi-static noise gives nearly the same Ramsey decay but a very different echo. [The worked example](#ramsey-and-hahn-echo-quasi-static-against-1f) shows both.

### Charge noise

Charge noise uses the standard specification: one fluctuating potential $\varepsilon(\mathbf r,t)$ with

$$
S_\varepsilon(f) = S_\varepsilon(1\,\mathrm{Hz})\left(\frac{1\,\mathrm{Hz}}{f}\right)^{\alpha},\qquad f\in[f_{\min}, f_{\max}],
$$

given by $\sqrt{S_\varepsilon(1\,\mathrm{Hz})}$ in µeV/√Hz. It is sampled at every dot and at every coupling's midpoint, and moves each through its sensitivity:

$$
\delta f_i(t) = \frac{\partial f_i}{\partial\varepsilon}\,\varepsilon(\mathbf r_i,t),\qquad
J_{ij}(t) \to J_{ij}(t)\left[1 + \frac{\partial\ln J_{ij}}{\partial\varepsilon}\,\varepsilon(\mathbf r_{ij},t)\right].
$$

- **Dot sensitivity.** `Dot.charge_sensitivity` is $\partial f/\partial\varepsilon$ in GHz/µeV. In real devices it comes from, for example, a micromagnet gradient or spin–orbit coupling.
- **Coupling sensitivity.** `Coupling.charge_sensitivity` is $\partial\ln J/\partial\varepsilon$ in 1/µeV.
- **Default.** Both are 0, so charge noise does nothing until you set them.
- **Size.** For $\alpha = 1$ the rms potential is $\sigma_\varepsilon = \sqrt{S_\varepsilon(1\,\mathrm{Hz})\cdot 1\,\mathrm{Hz}\cdot\ln(f_{\max}/f_{\min})}$. That is 3.7 µeV for 1 µeV/√Hz between 1 Hz and 1 MHz. With $\partial\ln J/\partial\varepsilon = 0.02$/µeV, J then fluctuates by 7 %.

```python
dev.dots[0].charge_sensitivity = 1e-4          # 0.1 MHz per ueV
dev.couplings[0].charge_sensitivity = 0.02     # 2 % of J per ueV
qd.ChargeNoise(sqrt_psd_1hz=1.0, exponent=1.0, f_min=1e-9, f_max=1e-3, correlation_length=100)
```

Because one $\varepsilon$ drives every sensitivity, a single specification compares encodings fairly. A dot-defined LD qubit, an ST pair and an EO triple see the same environment; `examples/encodings_charge_noise.py` does this comparison.

### Exchange noise

Relative fluctuations of J, applied to static exchange, DM terms and exchange pulses of the selected couplings:

- `QuasiStaticExchange(sigma_rel)`: $J \to J(1+\epsilon)$ with $\epsilon \sim \mathcal N(0, \sigma_{\rm rel}^2)$, constant within a realization. A SWAP then misses by $\sin^2(\pi\epsilon/2)$ on average.
- `OneOverFExchange(amplitude, f_min, f_max, exponent)`: $J(t) \to J(t)[1+\epsilon(t)]$ with $S_\epsilon(f) = A/f^\alpha$.

Use these when you want exchange noise without a spatial model; `ChargeNoise` produces the same effect from a potential.

### Relaxation (T1)

Each dot decays toward its spin ground state: $\lvert\downarrow\rangle$ for g > 0, $\lvert\uparrow\rangle$ for g < 0 (GaAs, InGaAs electrons). Two jump operators set this up:

- $L = \sigma^-$ toward the ground state at rate $(1-p)/T_1$;
- $L = \sigma^+$ away from it at rate $p/T_1$.

Here $p$ = `excited_population` is the thermal excited population, so the steady state has population $p$ in the excited state.

```python
qd.Relaxation(T1=20_000)                                   # 20 us, to the ground state
qd.Relaxation(T1=20_000, excited_population=0.05)          # a warm spin bath
```

### Dephasing (Tφ)

Pure dephasing uses $L = \sigma^z$ at rate $1/(2T_\varphi)$, so coherences decay as $e^{-t/T_\varphi}$ without changing populations. With T1 as well,

$$
\frac{1}{T_2} = \frac{1}{2T_1} + \frac{1}{T_\varphi}.
$$

```python
qd.Dephasing(Tphi=1000)
qd.Dephasing.from_t2(T2=800, T1=2000)                      # the Tphi that gives T2 = 800 ns: 1000 ns
```

Tφ is Markovian (white) dephasing, so an echo can't undo it. For the slow noise of real devices, use the quasi-static or 1/f sources.

## Correlations

Dots near each other see the same fluctuations. Quasi-static and 1/f frequency noise, and charge noise, accept a spatial correlation:

- `correlation_length=xi` (nm) gives correlation coefficients $c_{ij} = e^{-d_{ij}/\xi}$ from the dot positions. For charge noise the sites are the dots and the coupling midpoints, all correlated with each other.
- `correlation=[[1, c], [c, 1]]` gives the matrix explicitly (quasi-static and 1/f frequency noise). It must be symmetric, positive semi-definite and have a unit diagonal.
- Without either, the sites are independent.

Correlation matters most for encoded qubits, because they store information in differences between dots. A worked example [follows](#a-singlet-protected-by-correlated-noise).

## Worked examples

Each result below was computed with the code shown.

### Ramsey and Hahn echo: quasi-static against 1/f

Two noise sources have the same total rms (T2\* = 300 ns). One is static, the other spreads its power over 1 Hz to 1 MHz. A Ramsey sequence ($\tfrac\pi2$, wait $2\tau$, $\tfrac\pi2$) can't tell them apart, but a Hahn echo ($\tfrac\pi2$, $\tau$, $\pi$, $\tau$, $\tfrac\pi2$) can:

```python
import numpy as np
import qdraw as qd
from qdraw import observables as ob

dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
f = dev.larmor_frequencies()[0]

def pulse(turns, t0):                                       # resonant x rotation at 10 MHz
    return qd.Drive({"d0": 1.0}, f, [qd.Constant(100 * turns, 0.01)], t0=t0)

def coherence(source, tau, echo=True):
    sch = qd.Schedule().add(pulse(0.25, 0))
    if echo:
        sch.add(pulse(0.5, 25 + tau)).add(pulse(0.25, 75 + 2 * tau)); end = 100 + 2 * tau
    else:
        sch.add(pulse(0.25, 25 + 2 * tau)); end = 50 + 2 * tau
    sim = qd.Simulation(dev, qd.ProductState("d"), [0, end], sch, frame=qd.qubit_frame(dev),
                        noise=qd.NoiseModel([source], realizations=300, seed=3),
                        observables=[ob.up_probability("d0")])
    return abs(2 * qd.simulate(sim)["P_up[d0]"][-1] - 1)    # 1: coherent, 0: dephased

sigma = np.sqrt(2) / (2 * np.pi * 300)
static, pink = qd.QuasiStaticFrequency(sigma), qd.OneOverF.from_sigma(sigma, f_min=1e-9, f_max=1e-3)
```

| Free time 2τ | Ramsey, static | Ramsey, 1/f | Echo, static | Echo, 1/f |
|---|---|---|---|---|
| 200 ns | 0.55 | 0.59 | 0.99 | 0.99 |
| 600 ns | 0.07 | 0.00 | 0.99 | 0.86 |
| 1200 ns | 0.03 | 0.04 | 0.99 | 0.43 |
| 2000 ns | 0.03 | 0.04 | 0.99 | 0.13 |

- **Ramsey.** Both sources decay at the same rate; the differences, and what is left near 0.03, are the sampling noise of 300 realizations.
- **Echo, static noise.** The π pulse reverses a static detuning exactly, so the echo keeps the coherence at any delay.
- **Echo, 1/f noise.** Only the components slower than about $1/(2\tau)$ cancel, so the echo decays as the delay grows into the band.

This is the main difference between the two models, and the reason to choose 1/f when echo or dynamical-decoupling sequences matter.

### A singlet protected by correlated noise

A singlet on two dots dephases into $T_0$ only through the difference of their detunings. With quasi-static noise of correlation $c$, that difference has variance $2\sigma^2(1-c)$, so

$$
P_S(t) = \tfrac12\left[1 + e^{-2(1-c)\,(t/T_2^\ast)^2}\right],\qquad c = e^{-d/\xi}.
$$

```python
dev = qd.lattice.chain(2, spacing=100, magnetic_field=(0, 0, 0.3))      # dots 100 nm apart
for xi in (None, 100, 1000):                                             # independent, c = 0.37, c = 0.90
    noise = qd.NoiseModel([qd.QuasiStaticFrequency.from_t2star(500, correlation_length=xi)],
                          realizations=2000, seed=2)
    sim = qd.Simulation(dev, qd.SingletPairs([("d0", "d1")]), np.linspace(0, 1000, 11), noise=noise,
                        frame=qd.qubit_frame(dev), observables=[ob.singlet_probability("d0", "d1")])
    res = qd.simulate(sim)                       # res["P_singlet[d0,d1]"] follows the formula to 0.008
```

Fully correlated noise ($c = 1$) leaves the singlet untouched: a decoherence-free subspace. ST and EO qubits rely on this.

### T1 and Tφ

A spin starting along +x keeps its transverse component as $\tfrac12 e^{-t/T_2}$ while its populations relax with T1:

```python
dev = qd.lattice.chain(1, magnetic_field=(0, 0, 0.3))
t = np.linspace(0, 2000, 11)
noise = qd.NoiseModel([qd.Relaxation(T1=2000), qd.Dephasing(Tphi=1000)])
sim = qd.Simulation(dev, qd.ProductState("+"), t, noise=noise, frame=qd.qubit_frame(dev),
                    observables=[ob.spin("d0", "x"), ob.up_probability("d0")])
res = qd.simulate(sim)
# res["sx[d0]"] = exp(-t / 800) / 2      (T2 = 800 ns, to 1e-10)
# res["P_up[d0]"] = exp(-t / 2000) / 2   (to 1e-13)
```

### Gate errors under one charge-noise specification

Two scripts in `examples/` apply charge noise to circuits:

- `bell_circuit_noise.py` sweeps T2\* and 1/f noise for a Bell circuit and prints the fidelity.
- `encodings_charge_noise.py` runs LD, ST and EO single- and two-qubit gates under one $\sqrt{S_\varepsilon}$, with dot sensitivities of 0.1 MHz/µeV and $\partial\ln J/\partial\varepsilon = 0.02$/µeV, and compares their errors.

In the editor, `examples/gui/bell_circuit.qdraw.json` shows the same Bell circuit with charge noise and T2\*.

## Noise in the editor

The **Noise** section of the side panel maps to the sources above:

| Field | Source |
|---|---|
| Charge noise (1/f): √S at 1 Hz (µeV/√Hz), exponent, upper frequency (MHz), correlation length (nm) | `ChargeNoise`, with $f_{\min}$ = 1 Hz. Sensitivities are set per dot and per coupling in their panels. |
| Hyperfine T2\* (ns) | `QuasiStaticFrequency.from_t2star` |
| Relaxation T1 (ns) | `Relaxation` |
| Dephasing Tφ (ns) | `Dephasing` |
| Realizations, Seed | `NoiseModel(realizations, seed)` |

- **Error bands.** Results show the standard error as a band around each trace, and **Export CSV** writes it with the means.
- **Size limit.** With T1 or Tφ, the editor runs up to 10 dots.
- **Other sources.** Sources the panel doesn't show, such as 1/f frequency noise and exchange noise, are kept when a file is opened and saved.

## Noise in files

Every run is a JSON document, and its `noise` block lists the sources with their parameters in the units above:

```json
"noise": {
  "sources": [
    {"type": "quasistatic_frequency", "sigma": 0.000225, "dots": null, "correlation": null, "correlation_length": null},
    {"type": "charge_noise", "sqrt_psd_1hz": 1.0, "exponent": 1.0, "f_min": 1e-09, "f_max": 0.001, "correlation_length": 100},
    {"type": "relaxation", "T1": 20000.0, "dots": null, "excited_population": 0.0}
  ],
  "realizations": 200,
  "seed": 1
}
```

`NoiseModel.to_dict()` writes this block and `sim.to_json(...)` the whole run; the schema is `src/qdraw/schema/simulation.schema.json`.
