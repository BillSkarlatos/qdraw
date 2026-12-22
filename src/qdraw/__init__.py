"""QDraw: open-source simulator for spin qubits in quantum-dot arrays.

Units: GHz, ns, T, nm. See :mod:`qdraw.units` for all conventions.
"""

from . import circuits, encodings, lattice, materials, observables, units
from .backends import Backend, Cancelled, Result, ScipyBackend, get_backend
from .circuits import Circuit, CompiledCircuit, CompilerSpec, compile_circuit
from .device import Coupling, Device, Dot
from .hamiltonian import Hamiltonian, build_hamiltonian
from .encodings import get_encoding
from .noise import (ChargeNoise, Dephasing, NoiseModel, OneOverF, OneOverFExchange, QuasiStaticExchange,
                    QuasiStaticFrequency, Realization, Relaxation)
from .pauli import PauliSum
from .schedule import Detuning, Drive, ExchangePulse, LabFrame, RotatingFrame, Schedule, qubit_frame
from .simulation import SCHEMA_VERSION, Simulation, schema, validate_document
from .states import LogicalState, ProductState, SingletPairs, StateVector
from .waveforms import Constant, Gaussian, Hann, Ramp, Samples, Waveform

__version__ = "0.13.0"


def simulate(sim: Simulation, backend: str | Backend = "scipy", *, seed: int | None = None,
             progress=None, cancel=None) -> Result:
    """Run a simulation on the named backend (or a Backend instance).

    progress(done, total) is called after each noise realization; cancel() is polled during
    the run, and once it returns True the run stops with :class:`Cancelled`.
    """
    b = get_backend(backend) if isinstance(backend, str) else backend
    return b.run(sim, seed=seed, progress=progress, cancel=cancel)


__all__ = [
    "ChargeNoise", "LogicalState", "encodings", "get_encoding", "materials",
    "Backend", "Cancelled", "Circuit", "CompiledCircuit", "CompilerSpec", "OneOverF", "OneOverFExchange",
    "circuits", "compile_circuit", "qubit_frame", "Constant", "Coupling", "Dephasing", "Detuning", "Device", "Dot", "Drive",
    "ExchangePulse", "Gaussian", "Hamiltonian", "Hann", "LabFrame", "NoiseModel", "PauliSum",
    "ProductState", "QuasiStaticExchange", "QuasiStaticFrequency", "Ramp", "Realization",
    "Relaxation", "Result", "RotatingFrame", "SCHEMA_VERSION", "Samples", "Schedule",
    "ScipyBackend", "Simulation", "SingletPairs", "StateVector", "Waveform",
    "build_hamiltonian", "get_backend", "lattice", "observables", "schema", "simulate",
    "units", "validate_document",
]
