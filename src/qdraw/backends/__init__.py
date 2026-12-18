"""Solver backends. All implement :class:`Backend` and are interchangeable."""

from .base import Backend, Cancelled, Result
from .scipy_backend import ScipyBackend


def get_backend(name: str = "scipy", **options) -> Backend:
    """Instantiate a backend by name: ``"scipy"`` (built-in), ``"qutip"`` (reference) or ``"mps"`` (long chains)."""
    if name == "scipy":
        return ScipyBackend(**options)
    if name == "qutip":
        from .qutip_backend import QutipBackend
        return QutipBackend(**options)
    if name == "mps":
        from .mps_backend import MPSBackend
        return MPSBackend(**options)
    raise ValueError(f"unknown backend {name!r}")


__all__ = ["Backend", "Cancelled", "Result", "ScipyBackend", "get_backend"]
