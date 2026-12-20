"""Noise model.

Quasi-static sources are sampled once per realization and enter the
Hamiltonian; Markovian sources become Lindblad collapse operators. An empty
NoiseModel is the ideal simulation, run through exactly the same pipeline.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .device import Device, pair_key
from .pauli import PauliSum
from .units import sigma_from_t2star, tphi_from_t2
from .waveforms import Envelope, Sum, Trace


def _select(device: Device, dots) -> list[str]:
    if dots is None:
        return device.dot_ids
    for d in dots:
        device.index(d)
    return [str(d) for d in dots]


def correlation_matrix(device: Device, ids: list[str], correlation=None,
                       correlation_length: float | None = None) -> np.ndarray | None:
    """Explicit correlation matrix, or exp(-distance / correlation_length) from dot positions (nm)."""
    if correlation is not None and correlation_length is not None:
        raise ValueError("give either correlation or correlation_length, not both")
    if correlation_length is not None:
        if not correlation_length > 0:
            raise ValueError("correlation_length must be positive")
        pos = np.array([device.dot(d).position for d in ids])
        dist = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
        return np.exp(-dist / correlation_length)
    if correlation is None:
        return None
    c = np.asarray(correlation, dtype=float)
    if c.shape != (len(ids), len(ids)):
        raise ValueError("correlation matrix size must match the selected dots")
    if not np.allclose(c, c.T) or not np.allclose(np.diag(c), 1.0):
        raise ValueError("correlation matrix must be symmetric with unit diagonal")
    if np.linalg.eigvalsh(c).min() < -1e-10:
        raise ValueError("correlation matrix must be positive semi-definite")
    return c


def correlated_normals(rng: np.random.Generator, corr: np.ndarray | None, n: int, size: int) -> np.ndarray:
    """(n, size) standard normals whose rows have correlation matrix ``corr``."""
    z = rng.standard_normal((n, size))
    if corr is None:
        return z
    w, v = np.linalg.eigh(corr)
    return (v * np.sqrt(np.clip(w, 0.0, None))) @ v.T @ z


def _per_dot(value, ids: list[str], what: str) -> np.ndarray:
    if isinstance(value, dict):
        return np.array([float(value.get(d, 0.0)) for d in ids])
    return np.full(len(ids), float(value))


def _check_nonnegative(value, what: str):
    vals = value.values() if isinstance(value, dict) else [value]
    if any(float(v) < 0 for v in vals):
        raise ValueError(f"{what} must be non-negative")


@dataclass
class QuasiStaticFrequency:
    """Gaussian quasi-static Larmor-frequency offsets (GHz), e.g. nuclear or slow charge noise.

    sigma: one std for all selected dots, or a dict per dot.
    correlation / correlation_length: optional correlation across the selected dots,
    explicit or exp(-d / correlation_length) from dot positions in nm.
    """

    sigma: float | dict[str, float]
    dots: list[str] | None = None
    correlation: list[list[float]] | None = None
    correlation_length: float | None = None
    kind = "quasistatic_frequency"

    def __post_init__(self):
        if isinstance(self.sigma, dict):
            self.sigma = {str(k): float(v) for k, v in self.sigma.items()}
            if self.dots is None:
                self.dots = list(self.sigma)
        else:
            self.sigma = float(self.sigma)
        _check_nonnegative(self.sigma, "sigma")

    @classmethod
    def from_t2star(cls, t2star: float, dots=None, correlation=None,
                    correlation_length=None) -> QuasiStaticFrequency:
        return cls(sigma_from_t2star(t2star), dots, correlation, correlation_length)

    def sample(self, device: Device, rng: np.random.Generator) -> dict[str, float]:
        ids = _select(device, self.dots)
        corr = correlation_matrix(device, ids, self.correlation, self.correlation_length)
        x = correlated_normals(rng, corr, len(ids), 1)[:, 0] * _per_dot(self.sigma, ids, "sigma")
        return dict(zip(ids, x))

    def apply(self, r: Realization, device: Device, rng, duration: float) -> None:
        for d, x in self.sample(device, rng).items():
            r.frequency_offsets[d] = r.frequency_offsets.get(d, 0.0) + x

    def to_dict(self) -> dict:
        return {"type": self.kind, "sigma": self.sigma, "dots": self.dots,
                "correlation": self.correlation, "correlation_length": self.correlation_length}


@dataclass
class QuasiStaticExchange:
    """Relative quasi-static exchange fluctuation: J -> J (1 + eps), eps ~ N(0, sigma_rel).

    Applied to static exchange, DM terms and exchange pulses of each selected coupling.
    """

    sigma_rel: float
    couplings: list[tuple[str, str]] | None = None
    kind = "quasistatic_exchange"

    def __post_init__(self):
        self.sigma_rel = float(self.sigma_rel)
        _check_nonnegative(self.sigma_rel, "sigma_rel")
        if self.couplings is not None:
            self.couplings = [tuple(str(x) for x in c) for c in self.couplings]

    def sample(self, device: Device, rng: np.random.Generator) -> dict[tuple[str, str], float]:
        keys = _coupling_keys(device, self.couplings)
        eps = rng.normal(0.0, self.sigma_rel, len(keys))
        return {k: 1.0 + e for k, e in zip(keys, eps)}

    def apply(self, r: Realization, device: Device, rng, duration: float) -> None:
        for k, x in self.sample(device, rng).items():
            r.exchange_scales[k] = r.exchange_scales.get(k, 1.0) * x

    def to_dict(self) -> dict:
        cps = None if self.couplings is None else [list(c) for c in self.couplings]
        return {"type": self.kind, "sigma_rel": self.sigma_rel, "couplings": cps}


def _coupling_keys(device: Device, couplings) -> list[tuple[str, str]]:
    if couplings is None:
        return [c.key for c in device.couplings]
    keys = []
    for a, b in couplings:
        if device.coupling(a, b) is None:
            raise ValueError(f"noise references uncoupled pair {(a, b)}")
        keys.append(pair_key(a, b))
    return keys


# -- 1/f^alpha noise ------------------------------------------------------------

def _band_power(f_lo: np.ndarray, f_hi: np.ndarray, exponent: float) -> np.ndarray:
    """Integral of f^-alpha over [f_lo, f_hi] (zero where f_hi <= f_lo)."""
    f_lo, f_hi = np.asarray(f_lo, float), np.asarray(f_hi, float)
    valid = f_hi > f_lo
    lo, hi = np.where(valid, f_lo, 1.0), np.where(valid, f_hi, 1.0)
    if exponent == 1.0:
        out = np.log(hi / lo)
    else:
        out = (hi ** (1 - exponent) - lo ** (1 - exponent)) / (1 - exponent)
    return np.where(valid, out, 0.0)


@dataclass(frozen=True)
class SpectralGrid:
    """Discretization of S(f) = f^-alpha on [f_min, f_max] for a run of length ``duration``.

    Frequencies below 1/(16 duration) form one quasi-static offset; the rest are
    synthesized on a periodic window of eight times the run, each bin carrying the
    exact integrated power of its band. Total variance is exact. The window length
    keeps bins narrow enough that slow noise still varies within short runs, and
    sampling at 8 f_max or faster keeps the linearly interpolated trace's spectrum
    within 10 % of S(f) up to f_max. Echo decay then follows the filter-function
    integral (tests/test_physics_noise.py).
    """

    WINDOW = 8.0        # periodic window / run length
    OVERSAMPLE = 8.0    # samples per 1/f_max

    dt: float
    n_points: int
    window: int
    static_power: float
    bin_power: np.ndarray       # power of rfft bins 1 .. window/2 - 1

    @classmethod
    def build(cls, f_min: float, f_max: float, exponent: float, duration: float) -> SpectralGrid:
        if duration <= 0:
            return cls(1.0, 1, 2, float(_band_power(f_min, f_max, exponent)), np.zeros(0))
        length = cls.WINDOW * duration
        df = 1.0 / length
        m = 1 << int(np.ceil(np.log2(max(length * cls.OVERSAMPLE * f_max, 8.0))))
        dt = length / m
        k = np.arange(1, m // 2)
        lo = np.maximum((k - 0.5) * df, f_min)
        hi = np.minimum((k + 0.5) * df, f_max)
        static = float(_band_power(f_min, min(0.5 * df, f_max), exponent))
        n_points = int(np.ceil(duration / dt)) + 2
        return cls(dt, n_points, m, static, _band_power(lo, hi, exponent))

    def synthesize(self, unit_normals: np.ndarray) -> np.ndarray:
        """Unit-amplitude traces from rows of 2*len(bin_power)+1 standard normals."""
        nb = self.bin_power.size
        static = unit_normals[:, :1] * np.sqrt(self.static_power)
        if nb == 0:
            return np.repeat(static, self.n_points, axis=1)
        a = unit_normals[:, 1:1 + nb] * np.sqrt(self.bin_power)
        b = unit_normals[:, 1 + nb:1 + 2 * nb] * np.sqrt(self.bin_power)
        spec = np.zeros((unit_normals.shape[0], self.window // 2 + 1), complex)
        spec[:, 1:1 + nb] = 0.5 * self.window * (a - 1j * b)
        traces = np.fft.irfft(spec, n=self.window, axis=1)[:, :self.n_points]
        return traces + static

    @property
    def n_normals(self) -> int:
        return 1 + 2 * self.bin_power.size


@dataclass
class OneOverF:
    """Classical 1/f^alpha Larmor-frequency noise: one-sided S(f) = amplitude / f^alpha.

    Units: f in GHz, frequency noise in GHz, so amplitude is in GHz^(1+alpha)
    (GHz^2 for alpha = 1). The band [f_min, f_max] defaults to 1 Hz - 1 MHz.
    Spectral content below 1/(16 run length) enters as a quasi-static offset (see SpectralGrid).
    """

    amplitude: float | dict[str, float]
    f_min: float = 1e-9
    f_max: float = 1e-3
    exponent: float = 1.0
    dots: list[str] | None = None
    correlation: list[list[float]] | None = None
    correlation_length: float | None = None
    kind = "one_over_f"

    def __post_init__(self):
        if isinstance(self.amplitude, dict):
            self.amplitude = {str(k): float(v) for k, v in self.amplitude.items()}
            if self.dots is None:
                self.dots = list(self.amplitude)
        else:
            self.amplitude = float(self.amplitude)
        _check_nonnegative(self.amplitude, "amplitude")
        self.f_min, self.f_max, self.exponent = float(self.f_min), float(self.f_max), float(self.exponent)
        if not 0 < self.f_min < self.f_max:
            raise ValueError("need 0 < f_min < f_max")

    @classmethod
    def from_sigma(cls, sigma: float, f_min: float = 1e-9, f_max: float = 1e-3, exponent: float = 1.0,
                   **kwargs) -> OneOverF:
        """Amplitude giving total frequency std ``sigma`` (GHz) over the band."""
        amp = sigma ** 2 / float(_band_power(f_min, f_max, exponent))
        return cls(amp, f_min, f_max, exponent, **kwargs)

    def variance(self) -> float:
        a = max(self.amplitude.values()) if isinstance(self.amplitude, dict) else self.amplitude
        return a * float(_band_power(self.f_min, self.f_max, self.exponent))

    def traces(self, device: Device, rng, duration: float) -> tuple[list[str], SpectralGrid, np.ndarray]:
        ids = _select(device, self.dots)
        corr = correlation_matrix(device, ids, self.correlation, self.correlation_length)
        grid = SpectralGrid.build(self.f_min, self.f_max, self.exponent, duration)
        unit = grid.synthesize(correlated_normals(rng, corr, len(ids), grid.n_normals))
        return ids, grid, unit * np.sqrt(_per_dot(self.amplitude, ids, "amplitude"))[:, None]

    def apply(self, r: Realization, device: Device, rng, duration: float) -> None:
        ids, grid, values = self.traces(device, rng, duration)
        for d, v in zip(ids, values):
            _add_trace(r.frequency_traces, d, Trace(grid.dt, v))

    def to_dict(self) -> dict:
        return {"type": self.kind, "amplitude": self.amplitude, "f_min": self.f_min,
                "f_max": self.f_max, "exponent": self.exponent, "dots": self.dots,
                "correlation": self.correlation, "correlation_length": self.correlation_length}


@dataclass
class OneOverFExchange:
    """Relative 1/f^alpha exchange noise: J(t) -> J(t) (1 + eps(t)), S_eps(f) = amplitude / f^alpha."""

    amplitude: float
    f_min: float = 1e-9
    f_max: float = 1e-3
    exponent: float = 1.0
    couplings: list[tuple[str, str]] | None = None
    kind = "one_over_f_exchange"

    def __post_init__(self):
        self.amplitude = float(self.amplitude)
        _check_nonnegative(self.amplitude, "amplitude")
        self.f_min, self.f_max, self.exponent = float(self.f_min), float(self.f_max), float(self.exponent)
        if not 0 < self.f_min < self.f_max:
            raise ValueError("need 0 < f_min < f_max")
        if self.couplings is not None:
            self.couplings = [tuple(str(x) for x in c) for c in self.couplings]

    def apply(self, r: Realization, device: Device, rng, duration: float) -> None:
        keys = _coupling_keys(device, self.couplings)
        grid = SpectralGrid.build(self.f_min, self.f_max, self.exponent, duration)
        values = grid.synthesize(rng.standard_normal((len(keys), grid.n_normals))) * np.sqrt(self.amplitude)
        for k, v in zip(keys, values):
            _add_trace(r.exchange_traces, k, Trace(grid.dt, v))

    def to_dict(self) -> dict:
        cps = None if self.couplings is None else [list(c) for c in self.couplings]
        return {"type": self.kind, "amplitude": self.amplitude, "f_min": self.f_min,
                "f_max": self.f_max, "exponent": self.exponent, "couplings": cps}


@dataclass
class ChargeNoise:
    """Charge noise in the standard specification.

    sqrt_psd_1hz: sqrt(S_eps) at 1 Hz in ueV/sqrt(Hz), with S_eps(f) proportional to 1/f^exponent
    over [f_min, f_max] (GHz; default 1 Hz - 1 MHz). Each dot's Larmor frequency moves by
    dot.charge_sensitivity (GHz/ueV) times the potential fluctuation at the dot; each coupling's
    exchange by J * coupling.charge_sensitivity (d ln J / d eps, 1/ueV) times the fluctuation at
    its midpoint. correlation_length (nm) correlates all these sites as exp(-d / xi); without it
    they are independent.
    """

    sqrt_psd_1hz: float
    exponent: float = 1.0
    f_min: float = 1e-9
    f_max: float = 1e-3
    correlation_length: float | None = None
    kind = "charge_noise"

    def __post_init__(self):
        self.sqrt_psd_1hz = float(self.sqrt_psd_1hz)
        _check_nonnegative(self.sqrt_psd_1hz, "sqrt_psd_1hz")
        self.f_min, self.f_max, self.exponent = float(self.f_min), float(self.f_max), float(self.exponent)
        if not 0 < self.f_min < self.f_max:
            raise ValueError("need 0 < f_min < f_max")
        if self.correlation_length is not None and not self.correlation_length > 0:
            raise ValueError("correlation_length must be positive")

    @property
    def amplitude(self) -> float:
        """A in S_eps(f) = A / f^alpha with f in GHz (ueV^2 GHz^(alpha-1))."""
        return self.sqrt_psd_1hz ** 2 * 1e9 * (1e-9) ** self.exponent

    def sites(self, device: Device) -> list[tuple[str, object, np.ndarray, float]]:
        out = [("dot", d.id, np.array(d.position), d.charge_sensitivity)
               for d in device.dots if d.charge_sensitivity]
        for c in device.couplings:
            if c.charge_sensitivity:
                mid = 0.5 * (np.array(device.dot(c.dots[0]).position) + np.array(device.dot(c.dots[1]).position))
                out.append(("coupling", c.key, mid, c.charge_sensitivity))
        return out

    def apply(self, r: Realization, device: Device, rng, duration: float) -> None:
        sites = self.sites(device)
        if not sites or self.sqrt_psd_1hz == 0:
            return
        corr = None
        if self.correlation_length is not None:
            pos = np.array([s[2] for s in sites])
            corr = np.exp(-np.linalg.norm(pos[:, None] - pos[None, :], axis=-1) / self.correlation_length)
        grid = SpectralGrid.build(self.f_min, self.f_max, self.exponent, duration)
        eps = grid.synthesize(correlated_normals(rng, corr, len(sites), grid.n_normals)) * np.sqrt(self.amplitude)
        for (kind, key, _, sens), e in zip(sites, eps):
            store = r.frequency_traces if kind == "dot" else r.exchange_traces
            _add_trace(store, key, Trace(grid.dt, sens * e))

    def to_dict(self) -> dict:
        return {"type": self.kind, "sqrt_psd_1hz": self.sqrt_psd_1hz, "exponent": self.exponent,
                "f_min": self.f_min, "f_max": self.f_max, "correlation_length": self.correlation_length}


def _add_trace(store: dict, key, trace: Envelope) -> None:
    store[key] = Sum((store[key], trace)) if key in store else trace


@dataclass
class Relaxation:
    """Energy relaxation to the spin ground state with time T1 (ns).

    The ground state follows the sign of each dot's Zeeman frequency: |down> for g > 0,
    |up> for g < 0 (GaAs, InGaAs electrons). The quantization axis is z, as for frames and
    the compiler. excited_population p sets the thermal steady state: rates (1-p)/T1 into
    the ground state, p/T1 out of it.
    """

    T1: float
    dots: list[str] | None = None
    excited_population: float = 0.0
    kind = "relaxation"

    def __post_init__(self):
        self.T1 = float(self.T1)
        if not self.T1 > 0:
            raise ValueError("T1 must be positive")
        if not 0.0 <= self.excited_population <= 1.0:
            raise ValueError("excited_population must be in [0, 1]")

    def collapse_operators(self, device: Device) -> list[tuple[PauliSum, float]]:
        out = []
        p = self.excited_population
        freqs = device.zeeman_frequencies()
        for d in _select(device, self.dots):
            k = device.index(d)
            to_down = PauliSum({((k, "X"),): 0.5, ((k, "Y"),): -0.5j})  # |up> -> |down>
            to_up = PauliSum({((k, "X"),): 0.5, ((k, "Y"),): 0.5j})
            lower, raise_ = (to_up, to_down) if freqs[k] < 0 else (to_down, to_up)
            if p < 1:
                out.append((lower, (1 - p) / self.T1))
            if p > 0:
                out.append((raise_, p / self.T1))
        return out

    def to_dict(self) -> dict:
        return {"type": self.kind, "T1": self.T1, "dots": self.dots,
                "excited_population": self.excited_population}


@dataclass
class Dephasing:
    """Markovian pure dephasing: coherences decay as exp(-t/Tphi)."""

    Tphi: float
    dots: list[str] | None = None
    kind = "dephasing"

    def __post_init__(self):
        self.Tphi = float(self.Tphi)
        if not self.Tphi > 0:
            raise ValueError("Tphi must be positive")

    @classmethod
    def from_t2(cls, T2: float, T1: float = math.inf, dots=None) -> Dephasing:
        return cls(tphi_from_t2(T2, T1), dots)

    def collapse_operators(self, device: Device) -> list[tuple[PauliSum, float]]:
        return [(PauliSum.single(device.index(d), "Z"), 0.5 / self.Tphi)
                for d in _select(device, self.dots)]

    def to_dict(self) -> dict:
        return {"type": self.kind, "Tphi": self.Tphi, "dots": self.dots}


_SOURCES = {c.kind: c for c in (ChargeNoise, QuasiStaticFrequency, QuasiStaticExchange, OneOverF,
                                OneOverFExchange, Relaxation, Dephasing)}


@dataclass
class Realization:
    """One sample of all classical noise: static offsets and time-dependent traces."""

    frequency_offsets: dict[str, float] = field(default_factory=dict)
    exchange_scales: dict[tuple[str, str], float] = field(default_factory=dict)
    frequency_traces: dict[str, Envelope] = field(default_factory=dict)
    exchange_traces: dict[tuple[str, str], Envelope] = field(default_factory=dict)


@dataclass
class NoiseModel:
    sources: list = field(default_factory=list)
    realizations: int = 100
    seed: int | None = None

    def __post_init__(self):
        self.realizations = int(self.realizations)
        if self.realizations < 1:
            raise ValueError("realizations must be >= 1")

    @property
    def is_ideal(self) -> bool:
        return not self.sources

    @property
    def classical(self) -> list:
        """Sources sampled once per realization (quasi-static and 1/f)."""
        return [s for s in self.sources if hasattr(s, "apply")]

    @property
    def markovian(self) -> list:
        return [s for s in self.sources if isinstance(s, (Relaxation, Dephasing))]

    def validate(self, device: Device) -> None:
        rng = np.random.default_rng(0)
        for s in self.classical:
            s.apply(Realization(), device, rng, 0.0)
        self.collapse_operators(device)

    def sample_realizations(self, device: Device, rng: np.random.Generator,
                            duration: float = 0.0) -> list[Realization]:
        """One Realization per run; ``duration`` (ns) sets the 1/f trace length."""
        if not self.classical:
            return [Realization()]
        out = []
        for _ in range(self.realizations):
            r = Realization()
            for s in self.classical:
                s.apply(r, device, rng, duration)
            out.append(r)
        return out

    def collapse_operators(self, device: Device) -> list[tuple[PauliSum, float]]:
        return [c for s in self.markovian for c in s.collapse_operators(device)]

    def to_dict(self) -> dict:
        return {"sources": [s.to_dict() for s in self.sources],
                "realizations": self.realizations, "seed": self.seed}

    @classmethod
    def from_dict(cls, d: dict) -> NoiseModel:
        sources = []
        for raw in d.get("sources", []):
            raw = dict(raw)
            kind = raw.pop("type")
            if kind not in _SOURCES:
                raise ValueError(f"unknown noise source {kind!r}")
            sources.append(_SOURCES[kind](**raw))
        return cls(sources, d.get("realizations", 100), d.get("seed"))
