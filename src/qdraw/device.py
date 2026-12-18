"""Device description: a graph of quantum dots (nodes) and exchange couplings (edges)."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .units import MU_B_OVER_H, vec3


def pair_key(a: str, b: str) -> tuple[str, str]:
    """Order-independent key for a pair of dots."""
    return (a, b) if a <= b else (b, a)


@dataclass
class Dot:
    """A singly occupied quantum dot hosting one spin.

    g: scalar g-factor or 3x3 g-tensor (H = mu_B B^T g S).
    local_field: extra field at this dot in T (e.g. micromagnet stray field).
    frequency_offset: additional z-frequency in GHz (e.g. calibrated Stark shift).
    position: (x, y) in nm, used for layout, field gradients and noise correlations.
    charge_sensitivity: d f_Larmor / d epsilon in GHz/ueV, coupling the dot to charge noise.
    """

    id: str
    position: tuple[float, float] = (0.0, 0.0)
    g: float | tuple = 2.0
    local_field: tuple[float, float, float] = (0.0, 0.0, 0.0)
    frequency_offset: float = 0.0
    charge_sensitivity: float = 0.0

    def __post_init__(self):
        self.id = str(self.id)
        if not self.id:
            raise ValueError("dot id must be non-empty")
        pos = tuple(float(x) for x in self.position)
        if len(pos) != 2:
            raise ValueError("position must be (x, y)")
        self.position = pos
        g = np.asarray(self.g, dtype=float)
        if g.ndim == 0:
            self.g = float(g)
        elif g.shape == (3, 3):
            self.g = tuple(tuple(float(v) for v in row) for row in g)
        else:
            raise ValueError("g must be a scalar or a 3x3 tensor")
        self.local_field = vec3(self.local_field)
        self.frequency_offset = float(self.frequency_offset)
        self.charge_sensitivity = float(self.charge_sensitivity)

    def g_tensor(self) -> np.ndarray:
        g = np.asarray(self.g, dtype=float)
        return g * np.eye(3) if g.ndim == 0 else g

    def zeeman_vector(self, magnetic_field) -> np.ndarray:
        """Coefficients (GHz) of (S_x, S_y, S_z) in the Zeeman Hamiltonian."""
        b = np.asarray(magnetic_field, dtype=float) + np.asarray(self.local_field)
        v = MU_B_OVER_H * self.g_tensor().T @ b
        v[2] += self.frequency_offset
        return v

    def to_dict(self) -> dict:
        g = self.g if isinstance(self.g, float) else [list(r) for r in self.g]
        return {
            "id": self.id,
            "position": list(self.position),
            "g": g,
            "local_field": list(self.local_field),
            "frequency_offset": self.frequency_offset,
            "charge_sensitivity": self.charge_sensitivity,
        }

    @classmethod
    def from_dict(cls, d: dict) -> Dot:
        return cls(**d)


@dataclass
class Coupling:
    """Exchange coupling between two dots.

    J: static (residual) exchange in GHz; exchange pulses add to it.
    dm_vector: Dzyaloshinskii-Moriya vector D in GHz, term D . (S_a x S_b)
    with a, b in the order given by ``dots``.
    charge_sensitivity: d ln J / d epsilon in 1/ueV, coupling the exchange to charge noise.
    """

    dots: tuple[str, str]
    J: float = 0.0
    dm_vector: tuple[float, float, float] = (0.0, 0.0, 0.0)
    charge_sensitivity: float = 0.0

    def __post_init__(self):
        a, b = (str(x) for x in self.dots)
        if a == b:
            raise ValueError(f"a dot cannot couple to itself ({a})")
        self.dots = (a, b)
        self.J = float(self.J)
        self.dm_vector = vec3(self.dm_vector)
        self.charge_sensitivity = float(self.charge_sensitivity)

    @property
    def key(self) -> tuple[str, str]:
        return pair_key(*self.dots)

    def to_dict(self) -> dict:
        return {"dots": list(self.dots), "J": self.J, "dm_vector": list(self.dm_vector),
                "charge_sensitivity": self.charge_sensitivity}

    @classmethod
    def from_dict(cls, d: dict) -> Coupling:
        return cls(**d)


@dataclass
class Device:
    """Quantum-dot device: dots in tensor-product order plus their couplings."""

    dots: list[Dot]
    couplings: list[Coupling] = field(default_factory=list)
    magnetic_field: tuple[float, float, float] = (0.0, 0.0, 0.0)
    name: str = "device"
    material: str | None = None
    """Host material id (see qdraw.materials), recorded for provenance; dots keep explicit g values."""

    def __post_init__(self):
        self.dots = list(self.dots)
        self.couplings = list(self.couplings)
        self.magnetic_field = vec3(self.magnetic_field)
        self.validate()

    # -- lookups ----------------------------------------------------------
    @property
    def n_sites(self) -> int:
        return len(self.dots)

    @property
    def dot_ids(self) -> list[str]:
        return [d.id for d in self.dots]

    def index(self, dot_id: str) -> int:
        try:
            return self._index[dot_id]
        except KeyError:
            raise KeyError(f"unknown dot {dot_id!r}") from None

    def dot(self, dot_id: str) -> Dot:
        return self.dots[self.index(dot_id)]

    def coupling(self, a: str, b: str) -> Coupling | None:
        return self._couplings.get(pair_key(a, b))

    def neighbors(self, dot_id: str) -> list[str]:
        out = []
        for c in self.couplings:
            if dot_id in c.dots:
                out.append(c.dots[1] if c.dots[0] == dot_id else c.dots[0])
        return out

    def larmor_frequencies(self) -> np.ndarray:
        """Bare Larmor (precession) frequency of each dot (GHz, always >= 0), ignoring exchange.

        This is the physical frequency a resonant drive must have.
        """
        return np.array([np.linalg.norm(d.zeeman_vector(self.magnetic_field)) for d in self.dots])

    def zeeman_frequencies(self) -> np.ndarray:
        """Signed Zeeman frequency of each dot (GHz): the Larmor frequency carrying the sign of the
        S_z coefficient of the Zeeman term, so it is negative for g < 0 (e.g. GaAs electrons).

        Rotating frames and the circuit compiler use these: a frame at the signed frequency removes
        the Zeeman term exactly, whatever the sign of g.
        """
        out = []
        for d in self.dots:
            v = d.zeeman_vector(self.magnetic_field)
            out.append(math.copysign(float(np.linalg.norm(v)), v[2]) if v[2] != 0 else float(np.linalg.norm(v)))
        return np.array(out)

    # -- validation -------------------------------------------------------
    def validate(self) -> None:
        if not self.dots:
            raise ValueError("a device needs at least one dot")
        ids = [d.id for d in self.dots]
        if len(set(ids)) != len(ids):
            raise ValueError("dot ids must be unique")
        self._index = {d: k for k, d in enumerate(ids)}
        if self.material is not None:
            from .materials import get as get_material
            self.material = get_material(self.material).id
        self._couplings = {}
        for c in self.couplings:
            for d in c.dots:
                if d not in self._index:
                    raise ValueError(f"coupling references unknown dot {d!r}")
            if c.key in self._couplings:
                raise ValueError(f"duplicate coupling between {c.dots}")
            self._couplings[c.key] = c

    # -- serialization ----------------------------------------------------
    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "magnetic_field": list(self.magnetic_field),
            "dots": [d.to_dict() for d in self.dots],
            "couplings": [c.to_dict() for c in self.couplings],
            "material": self.material,
        }

    @classmethod
    def from_dict(cls, d: dict) -> Device:
        return cls(
            dots=[Dot.from_dict(x) for x in d["dots"]],
            couplings=[Coupling.from_dict(x) for x in d.get("couplings", [])],
            magnetic_field=d.get("magnetic_field", (0.0, 0.0, 0.0)),
            name=d.get("name", "device"),
            material=d.get("material"),
        )
