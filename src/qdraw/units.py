"""Units and conventions used everywhere in qdraw.

Units
    Frequencies and energies: GHz (energies expressed as E/h).
    Times: ns.  Magnetic fields: T.  Lengths: nm.
    Lindblad rates: 1/ns (ordinary, not angular, rates).

Dynamics
    The solved equation is  d|psi>/dt = -i 2*pi H(t) |psi>  with H in GHz and
    t in ns, so a term f*S_z precesses at f GHz.

Spins and basis
    Spin operators are S = sigma/2 with sigma_z |up> = +|up>. Computational
    |0> = |down>, |1> = |up>, for every material: with g > 0 (Si, Ge holes along
    some axes) |0> is the ground state; with g < 0 (GaAs, InGaAs electrons) it
    is the excited state. Encoded qubits are defined by spin states and do not
    depend on the sign of g (ST: |0> = |S>, EO: |0> = singlet on the first pair).
    Frames and the compiler use signed Zeeman frequencies, so both signs of g
    are simulated correctly. Site 0 is the leftmost tensor
    factor (most significant bit), as in QuTiP; Qiskit orders qubits the
    opposite way.

Exchange
    H_J = J (S_i . S_j - 1/4): the singlet sits at -J, the triplets at 0, and a
    square exchange pulse of duration 1/(2J) implements a SWAP.
"""

from __future__ import annotations

import math

import numpy as np

MU_B_OVER_H = 13.9962449171  # Bohr magneton / Planck constant, GHz/T (CODATA 2022)
TWO_PI = 2.0 * math.pi


def larmor_frequency(g: float, field_tesla: float) -> float:
    """Larmor frequency in GHz for an isotropic g-factor and field magnitude in T."""
    return abs(g) * MU_B_OVER_H * field_tesla


def sigma_from_t2star(t2star_ns: float) -> float:
    """Std (GHz) of a quasi-static Gaussian frequency offset giving Ramsey decay exp(-(t/T2*)^2)."""
    if t2star_ns <= 0:
        raise ValueError("T2* must be positive")
    return math.sqrt(2.0) / (TWO_PI * t2star_ns)


def t2star_from_sigma(sigma_ghz: float) -> float:
    if sigma_ghz <= 0:
        return math.inf
    return math.sqrt(2.0) / (TWO_PI * sigma_ghz)


def tphi_from_t2(t2_ns: float, t1_ns: float = math.inf) -> float:
    """Pure-dephasing time from 1/T2 = 1/(2 T1) + 1/Tphi."""
    rate = 1.0 / t2_ns - 0.5 / t1_ns
    if rate <= 0:
        raise ValueError("T2 must be shorter than 2*T1")
    return 1.0 / rate


def vec3(value) -> tuple[float, float, float]:
    arr = tuple(float(x) for x in np.asarray(value, dtype=float).ravel())
    if len(arr) != 3:
        raise ValueError(f"expected a 3-vector, got {value!r}")
    return arr
