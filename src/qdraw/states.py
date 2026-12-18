"""Initial-state specifications. They resolve to vectors only when given a device."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .device import Device

_S = 1 / np.sqrt(2)
# computational ordering per dot: (|0>, |1>) = (|down>, |up>)
SINGLE_SPIN = {
    "0": np.array([1, 0], complex), "d": np.array([1, 0], complex), "↓": np.array([1, 0], complex),
    "1": np.array([0, 1], complex), "u": np.array([0, 1], complex), "↑": np.array([0, 1], complex),
    "+": np.array([_S, _S], complex), "-": np.array([_S, -_S], complex),        # spin +x / -x
    "r": np.array([_S, -1j * _S], complex), "l": np.array([_S, 1j * _S], complex),  # spin +y / -y
}
_SINGLET = np.array([0, -1, 1, 0], complex) * _S  # (|ud> - |du>)/sqrt(2); |ud> = |10>, |du> = |01>


def _assemble(n: int, factors: list[tuple[tuple[int, ...], np.ndarray]]) -> np.ndarray:
    order: list[int] = []
    psi = np.ones(1, complex)
    for sites, vec in factors:
        psi = np.multiply.outer(psi, vec.reshape((2,) * len(sites))).reshape(-1)
        order.extend(sites)
    if sorted(order) != list(range(n)):
        raise ValueError("state factors must cover every site exactly once")
    psi = psi.reshape((2,) * n)
    return np.transpose(psi, np.argsort(order)).reshape(-1)


def _spin(ch: str) -> np.ndarray:
    if ch not in SINGLE_SPIN:
        raise ValueError(f"unknown single-spin state {ch!r}; use one of {''.join(SINGLE_SPIN)}")
    return SINGLE_SPIN[ch]


@dataclass
class ProductState:
    """One character per dot in device order: 0/d/↓, 1/u/↑, spin +x/-x as +/-, spin +y/-y as r/l."""

    spins: str
    kind = "product"

    def spin_vectors(self, device: Device) -> list[np.ndarray]:
        if len(self.spins) != device.n_sites:
            raise ValueError(f"product state has {len(self.spins)} spins, device has {device.n_sites}")
        return [_spin(c) for c in self.spins]

    def vector(self, device: Device) -> np.ndarray:
        return _assemble(device.n_sites, [((k,), v) for k, v in enumerate(self.spin_vectors(device))])

    def to_dict(self) -> dict:
        return {"type": self.kind, "spins": self.spins}


@dataclass
class SingletPairs:
    """Singlets on the given dot pairs; every other dot in state ``others`` (one character),
    or, if ``spins`` is given (one character per dot, device order), in its own state.
    The characters of paired dots in ``spins`` are ignored."""

    pairs: list[tuple[str, str]]
    others: str = "d"
    spins: str | None = None
    kind = "singlets"

    def __post_init__(self):
        self.pairs = [tuple(str(x) for x in p) for p in self.pairs]
        for ch in self.others + (self.spins or ""):
            _spin(ch)

    def vector(self, device: Device) -> np.ndarray:
        if self.spins is not None and len(self.spins) != device.n_sites:
            raise ValueError(f"singlet state has {len(self.spins)} spins, device has {device.n_sites}")
        used: set[int] = set()
        factors = []
        for a, b in self.pairs:
            i, j = device.index(a), device.index(b)
            if {i, j} & used or i == j:
                raise ValueError("singlet pairs must not overlap")
            used |= {i, j}
            factors.append(((i, j), _SINGLET))
        rest = self.spins or self.others * device.n_sites
        factors += [((k,), _spin(rest[k])) for k in range(device.n_sites) if k not in used]
        return _assemble(device.n_sites, factors)

    def to_dict(self) -> dict:
        d = {"type": self.kind, "pairs": [list(p) for p in self.pairs], "others": self.others}
        if self.spins is not None:
            d["spins"] = self.spins
        return d


@dataclass
class StateVector:
    """Arbitrary state in the computational basis (normalized on use)."""

    amplitudes: np.ndarray
    kind = "vector"

    def __post_init__(self):
        self.amplitudes = np.asarray(self.amplitudes, dtype=complex).ravel()

    def vector(self, device: Device) -> np.ndarray:
        if self.amplitudes.size != 2 ** device.n_sites:
            raise ValueError("state vector dimension does not match the device")
        norm = np.linalg.norm(self.amplitudes)
        if norm == 0:
            raise ValueError("state vector is zero")
        return self.amplitudes / norm

    def to_dict(self) -> dict:
        return {"type": self.kind, "amplitudes": [[a.real, a.imag] for a in self.amplitudes]}


@dataclass
class LogicalState:
    """Logical bits of the circuit qubits, encoded per the circuit's encoding; other dots |0>.

    Resolved by the Simulation, which knows the circuit.
    """

    bits: str
    kind = "logical"

    def __post_init__(self):
        if not self.bits or set(self.bits) - {"0", "1"}:
            raise ValueError("logical bits must be a non-empty string of 0/1")

    def vector(self, device: Device) -> np.ndarray:
        raise ValueError("a logical initial state needs a circuit; use Simulation.initial_vector()")

    def to_dict(self) -> dict:
        return {"type": self.kind, "bits": self.bits}


InitialState = ProductState | SingletPairs | StateVector | LogicalState


def state_from_dict(d: dict) -> InitialState:
    d = dict(d)
    kind = d.pop("type")
    if kind == "product":
        return ProductState(**d)
    if kind == "singlets":
        return SingletPairs(**d)
    if kind == "vector":
        return StateVector([complex(*a) for a in d["amplitudes"]])
    if kind == "logical":
        return LogicalState(**d)
    raise ValueError(f"unknown initial state type {kind!r}")
