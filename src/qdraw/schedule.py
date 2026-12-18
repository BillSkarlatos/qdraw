"""Control schedule: time-placed instructions acting on dots and couplings.

The schedule is the core control object. Circuits will compile down to it
(phase 2); analog experiments such as Heisenberg-chain quenches are written
directly as schedules.
"""

from __future__ import annotations

import cmath
from dataclasses import dataclass, field

import numpy as np

from .device import Device
from .waveforms import Waveform


def _check_t0(t0: float) -> float:
    t0 = float(t0)
    if t0 < 0:
        raise ValueError("instructions cannot start before t = 0")
    return t0


@dataclass
class ExchangePulse:
    """Adds Delta J(t) (GHz) to the exchange of an existing coupling.

    With frequency f > 0 the pulse is modulated, Delta J(t) = w(t) (1 + cos(2 pi f t + phi(t))),
    which stays non-negative and resonantly drives flip-flops between dots whose
    Zeeman frequencies differ by f (singlet-triplet single-qubit control). The phase is
    phi(t) = phase + chirp * integral_{t0}^{t} w^2 dt' (chirp in rad / (GHz^2 ns)), which can
    track the second-order shift caused by the modulation's dc part.
    """

    dots: tuple[str, str]
    waveform: Waveform
    t0: float = 0.0
    frequency: float = 0.0
    phase: float = 0.0
    chirp: float = 0.0
    kind = "exchange"

    def __post_init__(self):
        self.dots = tuple(str(d) for d in self.dots)
        self.waveform = Waveform.coerce(self.waveform)
        self.t0 = _check_t0(self.t0)
        self.frequency, self.phase, self.chirp = float(self.frequency), float(self.phase), float(self.chirp)
        if self.chirp and not self.frequency:
            raise ValueError("chirp needs a modulation frequency")
        if self.frequency < 0:
            raise ValueError("modulation frequency must be non-negative")

    @property
    def end(self) -> float:
        return self.t0 + self.waveform.duration

    def validate(self, device: Device) -> None:
        for d in self.dots:
            device.index(d)
        if device.coupling(*self.dots) is None:
            raise ValueError(f"exchange pulse on uncoupled pair {self.dots}; add a Coupling first")

    def to_dict(self) -> dict:
        d = {"type": self.kind, "dots": list(self.dots), "t0": self.t0, "waveform": self.waveform.to_list()}
        if self.frequency:
            d.update(frequency=self.frequency, phase=self.phase)
        if self.chirp:
            d["chirp"] = self.chirp
        return d


@dataclass
class Drive:
    """Resonant drive (ESR/EDSR) with Rabi-frequency envelope Omega(t) in GHz.

    In the lab frame each target k sees 2 |w_k| Omega(t) cos(2 pi f t + phase + arg w_k) S_x,
    which in the rotating-wave approximation gives Rabi frequency |w_k| Omega(t).
    ``targets`` maps dot ids to complex weights, so drive crosstalk is explicit.
    """

    targets: dict[str, complex]
    frequency: float
    waveform: Waveform
    phase: float = 0.0
    t0: float = 0.0
    kind = "drive"

    def __post_init__(self):
        if isinstance(self.targets, str):
            self.targets = {self.targets: 1.0}
        self.targets = {str(k): complex(v) for k, v in self.targets.items()}
        if not self.targets:
            raise ValueError("a drive needs at least one target")
        self.frequency = float(self.frequency)
        self.phase = float(self.phase)
        self.waveform = Waveform.coerce(self.waveform)
        self.t0 = _check_t0(self.t0)

    @property
    def end(self) -> float:
        return self.t0 + self.waveform.duration

    def target_amplitudes(self) -> list[tuple[str, float, float]]:
        """(dot, |w|, phase + arg w) per target."""
        return [(d, abs(w), self.phase + cmath.phase(w)) for d, w in self.targets.items() if w != 0]

    def validate(self, device: Device) -> None:
        for d in self.targets:
            device.index(d)

    def to_dict(self) -> dict:
        return {"type": self.kind,
                "targets": {k: [v.real, v.imag] for k, v in self.targets.items()},
                "frequency": self.frequency, "phase": self.phase, "t0": self.t0,
                "waveform": self.waveform.to_list()}


@dataclass
class Detuning:
    """Adds delta_f(t) S_z (GHz) on one dot, e.g. a plunger-induced Stark shift."""

    dot: str
    waveform: Waveform
    t0: float = 0.0
    kind = "detuning"

    def __post_init__(self):
        self.dot = str(self.dot)
        self.waveform = Waveform.coerce(self.waveform)
        self.t0 = _check_t0(self.t0)

    @property
    def end(self) -> float:
        return self.t0 + self.waveform.duration

    def validate(self, device: Device) -> None:
        device.index(self.dot)

    def to_dict(self) -> dict:
        return {"type": self.kind, "dot": self.dot, "t0": self.t0,
                "waveform": self.waveform.to_list()}


Instruction = ExchangePulse | Drive | Detuning
_INSTRUCTIONS = {c.kind: c for c in (ExchangePulse, Drive, Detuning)}


@dataclass
class Schedule:
    instructions: list = field(default_factory=list)

    def add(self, instruction: Instruction) -> Schedule:
        self.instructions.append(instruction)
        return self

    @property
    def duration(self) -> float:
        return max((i.end for i in self.instructions), default=0.0)

    def validate(self, device: Device) -> None:
        for ins in self.instructions:
            ins.validate(device)

    def to_dict(self) -> dict:
        return {"instructions": [i.to_dict() for i in self.instructions]}

    @classmethod
    def from_dict(cls, d: dict) -> Schedule:
        out = cls()
        for raw in d.get("instructions", []):
            raw = dict(raw)
            kind = raw.pop("type")
            if kind not in _INSTRUCTIONS:
                raise ValueError(f"unknown instruction type {kind!r}")
            if kind == "drive":
                raw["targets"] = {k: complex(*v) for k, v in raw["targets"].items()}
            out.add(_INSTRUCTIONS[kind](**raw))
        return out


# -- frames -------------------------------------------------------------------

@dataclass(frozen=True)
class LabFrame:
    kind = "lab"

    def validate(self, device: Device) -> None:
        pass

    def to_dict(self) -> dict:
        return {"type": "lab"}


@dataclass(frozen=True)
class RotatingFrame:
    """Frame rotating about z: one frequency for all dots, or one per dot (GHz).

    A per-dot frame at each qubit frequency is the qubit frame used by the
    circuit compiler (virtual-Z gates live there).
    rwa: drives keep only their co-rotating component.
    Frequencies are signed: a frame at a negative frequency follows a spin with g < 0.
    secular: drop terms oscillating at or above half the smallest nonzero |frame
    frequency| (Larmor-scale terms such as transverse Zeeman components),
    while keeping slow ones such as MHz-scale flip-flops between qubits with
    different frequencies. With rwa=False and secular=False the frame change
    is exact.
    """

    frequency: float | dict
    rwa: bool = True
    secular: bool = True
    kind = "rotating"

    def __post_init__(self):
        if isinstance(self.frequency, dict):
            object.__setattr__(self, "frequency", {str(k): float(v) for k, v in self.frequency.items()})
        else:
            object.__setattr__(self, "frequency", float(self.frequency))

    @property
    def per_dot(self) -> bool:
        return isinstance(self.frequency, dict)

    def frequencies(self, device: Device) -> np.ndarray:
        """Frame frequency of every site, in device order."""
        if not self.per_dot:
            return np.full(device.n_sites, self.frequency)
        missing = set(device.dot_ids) - set(self.frequency)
        extra = set(self.frequency) - set(device.dot_ids)
        if missing or extra:
            raise ValueError(f"per-dot frame must list every dot exactly (missing {sorted(missing)}, "
                             f"unknown {sorted(extra)})")
        return np.array([self.frequency[d] for d in device.dot_ids])

    def secular_cutoff(self, device: Device) -> float | None:
        if not self.secular:
            return None
        nonzero = [abs(f) for f in self.frequencies(device) if f != 0]
        return 0.5 * min(nonzero) if nonzero else None

    def validate(self, device: Device) -> None:
        self.frequencies(device)

    def to_dict(self) -> dict:
        freq = dict(self.frequency) if self.per_dot else self.frequency
        return {"type": "rotating", "frequency": freq, "rwa": self.rwa, "secular": self.secular}


def qubit_frame(device: Device, frequencies: dict | None = None, *, rwa: bool = True,
                secular: bool = True) -> RotatingFrame:
    """Per-dot frame at each dot's signed Zeeman frequency (or the given frequencies).

    Signed means negative for g < 0, so the frame removes the Zeeman term for any g.
    """
    if frequencies is None:
        frequencies = dict(zip(device.dot_ids, (float(f) for f in device.zeeman_frequencies())))
    return RotatingFrame(dict(frequencies), rwa=rwa, secular=secular)


Frame = LabFrame | RotatingFrame


def frame_from_dict(d: dict) -> Frame:
    d = dict(d)
    kind = d.pop("type")
    if kind == "lab":
        return LabFrame()
    if kind == "rotating":
        return RotatingFrame(**d)
    raise ValueError(f"unknown frame type {kind!r}")
