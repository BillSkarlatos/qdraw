"""Waveforms and time-dependent coefficient envelopes.

Every ``evaluate(t, xp)`` takes an array module ``xp`` (numpy by default) so
the same envelope objects can later be traced by JAX-based backends.
"""

from __future__ import annotations

import math
from abc import ABC, abstractmethod
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

# -- segments ---------------------------------------------------------------

_SEGMENTS: dict[str, type] = {}


def _register(cls):
    _SEGMENTS[cls.kind] = cls
    return cls


class Segment(ABC):
    """One piece of a waveform, defined on local time tau in [0, duration)."""

    kind: str = ""
    duration: float

    def _check(self):
        if not self.duration > 0:
            raise ValueError(f"{self.kind} segment needs a positive duration")

    @abstractmethod
    def evaluate(self, tau, xp=np): ...

    @abstractmethod
    def area(self) -> float: ...

    @abstractmethod
    def scalar(self, tau: float) -> float:
        """Value at one local time (fast path used by the integrators)."""

    def to_dict(self) -> dict:
        d = {"type": self.kind}
        d.update({k: (list(v) if isinstance(v, tuple) else v) for k, v in self.__dict__.items()})
        return d

    @staticmethod
    def from_dict(d: dict) -> Segment:
        d = dict(d)
        kind = d.pop("type")
        if kind not in _SEGMENTS:
            raise ValueError(f"unknown segment type {kind!r}")
        return _SEGMENTS[kind](**d)


@_register
@dataclass
class Constant(Segment):
    duration: float
    value: float
    kind = "constant"

    def __post_init__(self):
        self._check()

    def evaluate(self, tau, xp=np):
        return xp.zeros_like(tau) + self.value

    def scalar(self, tau: float) -> float:
        return self.value

    def area(self) -> float:
        return self.value * self.duration


@_register
@dataclass
class Ramp(Segment):
    duration: float
    start: float
    stop: float
    kind = "ramp"

    def __post_init__(self):
        self._check()

    def evaluate(self, tau, xp=np):
        return self.start + (self.stop - self.start) * tau / self.duration

    def scalar(self, tau: float) -> float:
        return self.start + (self.stop - self.start) * tau / self.duration

    def area(self) -> float:
        return 0.5 * (self.start + self.stop) * self.duration


@_register
@dataclass
class Gaussian(Segment):
    """Gaussian centred in the segment, truncated at its edges."""

    duration: float
    amplitude: float
    sigma: float
    kind = "gaussian"

    def __post_init__(self):
        self._check()
        if not self.sigma > 0:
            raise ValueError("gaussian sigma must be positive")

    def evaluate(self, tau, xp=np):
        x = (tau - 0.5 * self.duration) / self.sigma
        return self.amplitude * xp.exp(-0.5 * x * x)

    def scalar(self, tau: float) -> float:
        x = (tau - 0.5 * self.duration) / self.sigma
        return self.amplitude * math.exp(-0.5 * x * x)

    def area(self) -> float:
        half = 0.5 * self.duration / (math.sqrt(2.0) * self.sigma)
        return self.amplitude * self.sigma * math.sqrt(2 * math.pi) * math.erf(half)


@_register
@dataclass
class Hann(Segment):
    """Raised-cosine pulse amplitude * (1 - cos(2 pi tau / T)) / 2."""

    duration: float
    amplitude: float
    kind = "hann"

    def __post_init__(self):
        self._check()

    def evaluate(self, tau, xp=np):
        return 0.5 * self.amplitude * (1.0 - xp.cos(2 * math.pi * tau / self.duration))

    def scalar(self, tau: float) -> float:
        return 0.5 * self.amplitude * (1.0 - math.cos(2 * math.pi * tau / self.duration))

    def area(self) -> float:
        return 0.5 * self.amplitude * self.duration


@_register
@dataclass
class Samples(Segment):
    """Piecewise-constant samples spaced by dt (e.g. an AWG waveform)."""

    dt: float
    values: tuple
    kind = "samples"

    def __post_init__(self):
        self.values = tuple(float(v) for v in self.values)
        if not self.values or not self.dt > 0:
            raise ValueError("samples need dt > 0 and at least one value")

    @property
    def duration(self) -> float:  # type: ignore[override]
        return self.dt * len(self.values)

    def evaluate(self, tau, xp=np):
        idx = xp.clip(xp.floor(tau / self.dt).astype(int), 0, len(self.values) - 1)
        return xp.asarray(self.values)[idx]

    def scalar(self, tau: float) -> float:
        return self.values[min(max(int(tau // self.dt), 0), len(self.values) - 1)]

    def area(self) -> float:
        return self.dt * sum(self.values)

    def to_dict(self) -> dict:
        return {"type": self.kind, "dt": self.dt, "values": list(self.values)}


# -- waveform ---------------------------------------------------------------

@dataclass(frozen=True)
class Waveform:
    """A sequence of segments starting at local time 0; zero outside."""

    segments: tuple[Segment, ...]

    def __post_init__(self):
        if not self.segments:
            raise ValueError("a waveform needs at least one segment")

    @classmethod
    def coerce(cls, value) -> Waveform:
        if isinstance(value, Waveform):
            return value
        if isinstance(value, Segment):
            return cls((value,))
        if isinstance(value, Sequence):
            return cls(tuple(s if isinstance(s, Segment) else Segment.from_dict(s) for s in value))
        raise TypeError(f"cannot build a waveform from {type(value).__name__}")

    @property
    def duration(self) -> float:
        return sum(s.duration for s in self.segments)

    def boundaries(self) -> list[float]:
        out, t = [0.0], 0.0
        for s in self.segments:
            t += s.duration
            out.append(t)
        return out

    def area(self) -> float:
        return sum(s.area() for s in self.segments)

    def evaluate(self, t, xp=np):
        if xp is np and np.ndim(t) == 0:      # fast path for scalar calls from the integrator
            tau = float(t)
            for seg in self.segments:
                if 0.0 <= tau < seg.duration:
                    return seg.scalar(tau)
                tau -= seg.duration
            return 0.0
        t = xp.asarray(t, dtype=float)
        out = xp.zeros_like(t)
        start = 0.0
        for seg in self.segments:
            tau = t - start
            inside = (tau >= 0) & (tau < seg.duration)
            val = seg.evaluate(xp.clip(tau, 0.0, seg.duration), xp)
            out = out + xp.where(inside, val, 0.0)
            start += seg.duration
        return out

    __call__ = evaluate

    def evaluate_closed(self, t):
        """Values on the closed interval [0, duration], the end point taken as the limit from the left.

        :meth:`evaluate` is zero from ``duration`` on (pulses are half-open), which would drop the last
        sample of a quadrature over ``np.linspace(0, duration, n)``.
        """
        return self.evaluate(np.minimum(np.asarray(t, dtype=float), np.nextafter(self.duration, 0.0)))

    def to_list(self) -> list[dict]:
        return [s.to_dict() for s in self.segments]


# -- envelopes: real coefficient functions of time ---------------------------

class Envelope(ABC):
    @abstractmethod
    def evaluate(self, t, xp=np): ...

    def breakpoints(self) -> list[float]:
        return []

    def __call__(self, t):
        return self.evaluate(t)


@dataclass(frozen=True)
class Pulse(Envelope):
    """``scale * waveform(t - t0)``."""

    waveform: Waveform
    t0: float = 0.0
    scale: float = 1.0

    def evaluate(self, t, xp=np):
        if xp is np and np.ndim(t) == 0:
            return self.scale * self.waveform.evaluate(float(t) - self.t0)
        return self.scale * self.waveform.evaluate(xp.asarray(t, dtype=float) - self.t0, xp)

    def breakpoints(self) -> list[float]:
        return [self.t0 + b for b in self.waveform.boundaries()]


@dataclass(frozen=True)
class Carrier(Envelope):
    """``offset + cos`` or ``offset + sin`` of ``2 pi f t + phase``."""

    frequency: float
    phase: float = 0.0
    kind: str = "cos"
    offset: float = 0.0

    def evaluate(self, t, xp=np):
        if xp is np and np.ndim(t) == 0:
            arg = 2 * math.pi * self.frequency * float(t) + self.phase
            return self.offset + (math.cos(arg) if self.kind == "cos" else math.sin(arg))
        arg = 2 * math.pi * self.frequency * xp.asarray(t, dtype=float) + self.phase
        return self.offset + (xp.cos(arg) if self.kind == "cos" else xp.sin(arg))


@dataclass(frozen=True)
class Product(Envelope):
    factors: tuple[Envelope, ...]

    def evaluate(self, t, xp=np):
        out = self.factors[0].evaluate(t, xp)
        for f in self.factors[1:]:
            if isinstance(out, float) and out == 0.0:
                return 0.0
            out = out * f.evaluate(t, xp)
        return out

    def breakpoints(self) -> list[float]:
        return sorted({b for f in self.factors for b in f.breakpoints()})


def product(*envelopes: Envelope | None) -> Envelope | None:
    """Flattened product; ``None`` stands for the constant 1."""
    flat: list[Envelope] = []
    for e in envelopes:
        if e is None:
            continue
        flat.extend(e.factors if isinstance(e, Product) else [e])
    if not flat:
        return None
    return flat[0] if len(flat) == 1 else Product(tuple(flat))


@dataclass(frozen=True)
class Trace(Envelope):
    """Sampled noise trace on a uniform grid from t = 0, linearly interpolated.

    Continuous (no breakpoints), so the adaptive integrator needs no restarts.
    """

    dt: float
    values: np.ndarray
    scale: float = 1.0

    def __post_init__(self):
        object.__setattr__(self, "values", np.asarray(self.values, dtype=float))
        object.__setattr__(self, "_grid", np.arange(len(self.values)) * self.dt)

    def evaluate(self, t, xp=np):
        if xp is np and np.ndim(t) == 0:      # fast path for scalar calls from the integrator
            return self.scale * float(np.interp(float(t), self._grid, self.values))
        return self.scale * xp.interp(xp.asarray(t, dtype=float), xp.asarray(self._grid), xp.asarray(self.values))


@dataclass(frozen=True)
class Sum(Envelope):
    terms: tuple[Envelope, ...]

    def evaluate(self, t, xp=np):
        out = self.terms[0].evaluate(t, xp)
        for e in self.terms[1:]:
            out = out + e.evaluate(t, xp)
        return out

    def breakpoints(self) -> list[float]:
        return sorted({b for e in self.terms for b in e.breakpoints()})


@dataclass(frozen=True)
class ChirpedCarrier(Envelope):
    """offset + cos(2 pi f t + phase + chirp * integral_{t0}^{t} w(t')^2 dt').

    The phase follows the accumulated squared envelope of ``waveform`` (started
    at ``t0``); this tracks a second-order shift proportional to w^2.
    """

    frequency: float
    phase: float
    chirp: float
    waveform: Waveform
    t0: float = 0.0
    offset: float = 0.0
    samples: int = 4001

    def __post_init__(self):
        grid = np.linspace(0.0, self.waveform.duration, self.samples)
        w2 = self.waveform.evaluate_closed(grid) ** 2
        cum = np.concatenate(([0.0], np.cumsum(0.5 * (w2[1:] + w2[:-1]) * np.diff(grid))))
        object.__setattr__(self, "_grid", grid)
        object.__setattr__(self, "_cum", cum)

    def evaluate(self, t, xp=np):
        grid, cum = self._grid, self._cum
        if xp is np and np.ndim(t) == 0:
            acc = float(np.interp(float(t) - self.t0, grid, cum))
            return self.offset + math.cos(2 * math.pi * self.frequency * float(t) + self.phase + self.chirp * acc)
        t = xp.asarray(t, dtype=float)
        acc = xp.interp(t - self.t0, xp.asarray(grid), xp.asarray(cum))
        return self.offset + xp.cos(2 * math.pi * self.frequency * t + self.phase + self.chirp * acc)
