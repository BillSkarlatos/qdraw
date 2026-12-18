"""Backend contract: every solver implements ``evolve`` on a compiled Hamiltonian.

``Backend.run`` owns everything that is backend-independent: validation,
sampling quasi-static realizations, building H(t) per realization, and
averaging. Backends only integrate one realization.
"""

from __future__ import annotations

import time
from abc import ABC, abstractmethod
from dataclasses import dataclass, field

import numpy as np

from ..hamiltonian import Hamiltonian, build_hamiltonian
from ..pauli import PauliSum
from ..simulation import SCHEMA_VERSION, Simulation


@dataclass
class Result:
    times: np.ndarray
    expectations: dict[str, np.ndarray]
    std_errors: dict[str, np.ndarray]
    final_state: np.ndarray | None
    """Vector or density matrix at the last time; None when the backend keeps no dense state."""
    metadata: dict = field(default_factory=dict)
    circuit_fidelity: float | None = None
    """State fidelity with the ideal circuit output (circuit runs reaching the circuit end)."""
    circuit_leakage: float | None = None
    """Final probability outside the code space of the circuit qubits."""

    def __getitem__(self, name: str) -> np.ndarray:
        return self.expectations[name]


def integration_grid(times: np.ndarray, breakpoints: list[float]) -> np.ndarray:
    """Sorted points [0, ..., t_max] at which the integrator must restart."""
    t_max = float(times[-1])
    pts = {0.0, t_max} | {b for b in breakpoints if 0.0 < b < t_max}
    return np.array(sorted(pts))


def clamped(fn, a: float, b: float, rel: float = 1e-9):
    """Evaluate ``fn`` with t clamped strictly inside (a, b).

    Waveforms are piecewise; clamping makes each integration interval see the
    smooth branch that belongs to it, including at its endpoints.
    """
    eps = rel * (b - a)
    lo, hi = a + eps, b - eps

    def wrapped(t):
        return fn(min(max(t, lo), hi))
    return wrapped


class Cancelled(Exception):
    """Raised out of :meth:`Backend.run` when its ``cancel`` check returns True."""


class Backend(ABC):
    """A backend instance runs one simulation at a time."""

    name = "base"
    trajectories = False
    """True if T1/Tphi are sampled as quantum trajectories, one per realization."""
    _cancel = None

    def run(self, sim: Simulation, *, seed: int | None = None, progress=None, cancel=None) -> Result:
        """Run all realizations. ``progress(done, total)`` is called after each one; it may
        raise an exception, which propagates out of ``run``. ``cancel()`` is polled between
        realizations and during integration; once it returns True the run raises :class:`Cancelled`."""
        self._cancel = cancel
        try:
            return self._run(sim, seed, progress)
        finally:
            self._cancel = None

    def check_cancel(self) -> None:
        if self._cancel is not None and self._cancel():
            raise Cancelled("run cancelled")

    def _run(self, sim: Simulation, seed: int | None, progress) -> Result:
        sim.validate()
        seed = sim.noise.seed if seed is None else seed
        rng = np.random.default_rng(seed)
        realizations = sim.noise.sample_realizations(sim.device, rng, float(sim.times[-1]))
        observables = {o.name: o.resolve(sim.device) for o in sim.observables}
        collapse = sim.noise.collapse_operators(sim.device)
        if collapse and self.trajectories and not sim.noise.classical:
            realizations = realizations * sim.noise.realizations
        self.rng = rng
        compiled = sim.compiled()
        psi0 = self.initial_state(sim, compiled)
        schedule = sim.effective_schedule(compiled)

        start = time.perf_counter()
        # Welford's online mean and variance: stable even when realizations nearly agree
        means = {k: np.zeros(sim.times.size) for k in observables}
        m2 = {k: np.zeros(sim.times.size) for k in observables}
        count = 0
        final_acc = None
        total = len(realizations)
        if progress is not None:
            progress(0, total)
        chunk = 1
        if total > 1:
            chunk = max(1, int(self.batch_size(2 ** sim.device.n_sites, sim.times.size, bool(collapse))))
        done = 0
        while done < total:
            self.check_cancel()
            part = realizations[done:done + chunk]
            hams = [build_hamiltonian(sim.device, schedule, sim.frame, real) for real in part]
            outs = self.evolve_batch(hams, psi0, sim.times, observables, collapse) if len(hams) > 1 else None
            if outs is None:
                outs = [self.evolve(ham, psi0, sim.times, observables, collapse) for ham in hams]
            for values, final in outs:
                count += 1
                for k, v in values.items():
                    delta = v - means[k]
                    means[k] += delta / count
                    m2[k] += delta * (v - means[k])
                if total == 1 or final is None:
                    final_acc = final
                else:
                    rho = final if final.ndim == 2 else np.outer(final, final.conj())
                    final_acc = rho if final_acc is None else final_acc + rho
            done += len(part)
            if progress is not None:
                progress(done, total)

        n = len(realizations)
        if n > 1:
            errors = {k: np.sqrt(np.maximum(m2[k], 0.0) / (n - 1) / n) for k in m2}
            final_state = None if final_acc is None else final_acc / n
        else:
            errors = {k: np.zeros_like(v) for k, v in means.items()}
            final_state = final_acc
        meta = {
            "backend": self.name,
            "n_realizations": n,
            "seed": seed,
            "markovian": bool(collapse),
            "frame": sim.frame.to_dict(),
            "schema_version": SCHEMA_VERSION,
            "wall_time_s": time.perf_counter() - start,
            **self.info(),
        }
        fidelity = leakage = None
        if compiled is not None:
            meta["circuit"] = {"start": compiled.start, "end": compiled.end,
                               "virtual_phases": compiled.virtual_phases,
                               "drive_pulses": compiled.n_drive_pulses,
                               "exchange_pulses": compiled.n_exchange_pulses}
            meta["circuit"]["encoding"] = compiled.encoding
            if sim.times[-1] >= compiled.end - 1e-9 and final_state is not None:
                fidelity = compiled.fidelity(final_state, sim.initial_vector(compiled), sim.device)
                leakage = compiled.leakage(final_state, sim.device)
        return Result(sim.times.copy(), means, errors, final_state, meta, fidelity, leakage)

    def initial_state(self, sim: Simulation, compiled):
        """The state handed to :meth:`evolve`: a vector by default."""
        return sim.initial_vector(compiled)

    def info(self) -> dict:
        """Backend-specific entries for the result metadata of the last run."""
        return {}

    def batch_size(self, dim: int, n_times: int, markovian: bool) -> int:
        """How many realizations to hand to :meth:`evolve_batch` at once (1 = no batching)."""
        return 1

    def evolve_batch(self, hamiltonians, psi0, times, observables, collapse):
        """Integrate several realizations together; return a list of (values, final) or None
        to fall back to one-by-one :meth:`evolve`."""
        return None

    @abstractmethod
    def evolve(
        self,
        hamiltonian: Hamiltonian,
        psi0: np.ndarray,
        times: np.ndarray,
        observables: dict[str, PauliSum],
        collapse: list[tuple[PauliSum, float]],
    ) -> tuple[dict[str, np.ndarray], np.ndarray]:
        """Integrate one realization.

        Returns real expectation values at ``times`` and the state (vector or
        density matrix) at ``times[-1]``. The simulation starts at t = 0.
        """
