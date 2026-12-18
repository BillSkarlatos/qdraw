"""Qubit encodings: how one logical qubit lives in the spins of one or more dots.

Every encoding defines, on its own dots (computational ordering, |0> = |down>):
    logical basis   the isometry E whose columns are |0_L>, |1_L>; |0_L> is the initialized state (the ground state for g > 0)
    native basis    the basis in which the compiler's native operations are simple
    virtual Z       the frame-phase unitary used for zero-duration Z rotations, if any

Encodings
    ld  Loss-DiVincenzo, one spin:      |0> = |down>, |1> = |up>
    st  singlet-triplet, two spins:     |0> = |S>, |1> = |T0> (defined in the qubit frame);
        native basis = Zeeman states |down,up>, |up,down>, driven by resonant exchange
    eo  exchange-only, three spins:     gauge S_z = -1/2,
        |0> = |S>_ab |down>_c,  |1> = sqrt(2/3)|T->_ab |up>_c - sqrt(1/3)|T0>_ab |down>_c
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .pauli import exchange_operator, total_sz

_R2, _R3 = math.sqrt(2.0), math.sqrt(3.0)


def _ket(bits: str) -> np.ndarray:
    """Product state from 'd'/'u' characters over the encoding's dots."""
    v = np.zeros(2 ** len(bits), complex)
    v[int("".join("1" if b == "u" else "0" for b in bits), 2)] = 1.0
    return v


@dataclass(frozen=True)
class Encoding:
    name: str
    n_dots: int
    virtual_z: bool
    frame: str                        # "per_dot" (qubit frame) or "global"

    def logical(self) -> np.ndarray:
        raise NotImplementedError

    def native(self) -> np.ndarray:
        return self.logical()

    def native_from_logical(self) -> np.ndarray:
        """W such that a logical 2x2 gate G acts as W G W^dag in native coordinates."""
        return self.native().conj().T @ self.logical()

    def native_spins(self, k: int) -> tuple[int, ...]:
        """sigma_z of each dot in native basis state k (product native bases only)."""
        raise NotImplementedError(f"{self.name} has no product native basis")

    def virtual_z_diag(self, theta: float) -> np.ndarray:
        """Diagonal (over the dots' computational basis) of the native RZ(theta) frame update."""
        raise NotImplementedError(f"{self.name} has no virtual Z")

    def embed(self, gate: np.ndarray) -> np.ndarray:
        """Physical unitary on the encoding's dots: E G E^dag on the code space, identity elsewhere."""
        e = self.logical()
        return e @ gate @ e.conj().T + (np.eye(e.shape[0]) - e @ e.conj().T)

    def code_projector(self) -> np.ndarray:
        e = self.logical()
        return e @ e.conj().T


class LossDiVincenzo(Encoding):
    def __init__(self):
        super().__init__("ld", 1, True, "per_dot")

    def logical(self) -> np.ndarray:
        return np.stack([_ket("d"), _ket("u")], axis=1)

    def native_spins(self, k: int) -> tuple[int, ...]:
        return ((-1,), (1,))[k]

    def virtual_z_diag(self, theta: float) -> np.ndarray:
        return np.array([np.exp(-0.5j * theta), np.exp(0.5j * theta)])


class SingletTriplet(Encoding):
    def __init__(self):
        super().__init__("st", 2, True, "per_dot")

    def logical(self) -> np.ndarray:
        singlet = (_ket("ud") - _ket("du")) / _R2
        triplet0 = (_ket("ud") + _ket("du")) / _R2
        return np.stack([singlet, triplet0], axis=1)

    def native(self) -> np.ndarray:
        return np.stack([_ket("du"), _ket("ud")], axis=1)

    def native_spins(self, k: int) -> tuple[int, ...]:
        return ((-1, 1), (1, -1))[k]

    def virtual_z_diag(self, theta: float) -> np.ndarray:
        # |dd>, |du>, |ud>, |uu>: native |0> = |du>, |1> = |ud>, leakage states untouched
        return np.array([1.0, np.exp(-0.5j * theta), np.exp(0.5j * theta), 1.0])


class ExchangeOnly(Encoding):
    def __init__(self):
        super().__init__("eo", 3, False, "global")

    def logical(self) -> np.ndarray:
        singlet_ab = (np.kron(_ket("ud"), _ket("d")) - np.kron(_ket("du"), _ket("d"))) / _R2
        t_minus_up = np.kron(_ket("dd"), _ket("u"))
        t0_down = (np.kron(_ket("ud"), _ket("d")) + np.kron(_ket("du"), _ket("d"))) / _R2
        one = math.sqrt(2.0 / 3.0) * t_minus_up - (1 / _R3) * t0_down
        return np.stack([singlet_ab, one], axis=1)

    def generators(self) -> dict[tuple[int, int], np.ndarray]:
        """Logical 2x2 action of S_i.S_j - 1/4 for the pairs (0, 1) and (1, 2)."""
        e = self.logical()
        return {p: e.conj().T @ exchange_operator(*p).to_dense(3) @ e for p in ((0, 1), (1, 2))}


ENCODINGS: dict[str, Encoding] = {e.name: e for e in (LossDiVincenzo(), SingletTriplet(), ExchangeOnly())}


def get_encoding(name: str) -> Encoding:
    try:
        return ENCODINGS[name]
    except KeyError:
        raise ValueError(f"unknown encoding {name!r}; available {sorted(ENCODINGS)}") from None


def total_spin_squared(n: int) -> np.ndarray:
    """S_tot^2 on n spins (dense), for checks of encoded subspaces."""
    from .pauli import PauliSum, spin_op
    s2 = PauliSum()
    for a in "XYZ":
        s_a = sum((spin_op(k, a) for k in range(n)), PauliSum())
        s2 = s2 + s_a * s_a
    return s2.to_dense(n)


__all__ = ["ENCODINGS", "Encoding", "ExchangeOnly", "LossDiVincenzo", "SingletTriplet",
           "get_encoding", "total_spin_squared", "total_sz"]
