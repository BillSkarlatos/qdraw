"""Observables, defined by dot id and resolved to Pauli sums against a device."""

from __future__ import annotations

import itertools
from dataclasses import dataclass

from .device import Device
from .pauli import PauliSum


@dataclass
class Observable:
    """``sum_k coeff_k * prod_{dot} op_{dot}``; must be Hermitian."""

    name: str
    terms: list[tuple[complex, dict[str, str]]]

    def __post_init__(self):
        self.terms = [(complex(c), {str(k): str(v).upper() for k, v in ops.items()})
                      for c, ops in self.terms]

    def resolve(self, device: Device) -> PauliSum:
        out = PauliSum()
        for c, ops in self.terms:
            out = out + PauliSum({tuple((device.index(d), op) for d, op in ops.items()): c})
        out = out.simplify()
        if not out.is_hermitian():
            raise ValueError(f"observable {self.name!r} is not Hermitian")
        return out

    def to_dict(self) -> dict:
        return {"name": self.name,
                "terms": [{"coeff": [c.real, c.imag], "ops": ops} for c, ops in self.terms]}

    @classmethod
    def from_dict(cls, d: dict) -> Observable:
        return cls(d["name"], [(complex(*t["coeff"]), t["ops"]) for t in d["terms"]])


def pauli(ops: dict[str, str], coeff: float = 1.0, name: str | None = None) -> Observable:
    """A single Pauli string, e.g. ``pauli({"d0": "X", "d1": "X"})``."""
    label = "".join(f"{op}[{d}]" for d, op in ops.items()) or "I"
    return Observable(name or label, [(coeff, dict(ops))])


def spin(dot: str, axis: str = "Z", name: str | None = None) -> Observable:
    """<S_axis> of one dot (in units of hbar)."""
    return Observable(name or f"s{axis.lower()}[{dot}]", [(0.5, {dot: axis})])


def total_spin_z(device: Device, name: str = "sz_total") -> Observable:
    return Observable(name, [(0.5, {d: "Z"}) for d in device.dot_ids])


def spin_correlation(a: str, b: str, name: str | None = None) -> Observable:
    """<S_a . S_b>."""
    return Observable(name or f"SS[{a},{b}]", [(0.25, {a: p, b: p}) for p in "XYZ"])


def singlet_probability(a: str, b: str, name: str | None = None) -> Observable:
    """Projector onto the singlet of (a, b): 1/4 - S_a . S_b."""
    terms = [(0.25, {})] + [(-0.25, {a: p, b: p}) for p in "XYZ"]
    return Observable(name or f"P_singlet[{a},{b}]", terms)


def up_probability(dot: str, name: str | None = None) -> Observable:
    return Observable(name or f"P_up[{dot}]", [(0.5, {}), (0.5, {dot: "Z"})])


def projector(config: dict[str, str], name: str | None = None) -> Observable:
    """Projector onto a spin configuration of a subset of dots, e.g. {"d0": "u", "d1": "d"}.

    "0"/"d"/"↓" select spin down (|0>), "1"/"u"/"↑" spin up (|1>).
    """
    signs = {}
    for d, s in config.items():
        if s in ("1", "u", "↑"):
            signs[d] = 1.0
        elif s in ("0", "d", "↓"):
            signs[d] = -1.0
        else:
            raise ValueError(f"projector state must be up or down, got {s!r}")
    dots = list(signs)
    terms = []
    for r in range(len(dots) + 1):
        for subset in itertools.combinations(dots, r):
            c = 2.0 ** -len(dots)
            for d in subset:
                c *= signs[d]
            terms.append((c, {d: "Z" for d in subset}))
    label = "".join(config[d] for d in dots)
    return Observable(name or f"P[{label}]", terms)
