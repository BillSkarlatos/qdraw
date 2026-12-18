"""The Simulation object: the root of the serializable intermediate representation (IR).

A Simulation fully specifies a run (device, initial state, schedule, noise,
frame, observables, output times). It round-trips through JSON, which is the
contract between the Python core, the GUI and any remote executor.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

import numpy as np

from .circuits import Circuit, CompiledCircuit, CompilerSpec, compile_circuit
from .device import Device
from .noise import NoiseModel
from .observables import Observable
from .schedule import Frame, LabFrame, RotatingFrame, Schedule, frame_from_dict, qubit_frame
from .encodings import get_encoding
from .states import InitialState, LogicalState, ProductState, state_from_dict

SCHEMA_VERSION = "0.4"
SUPPORTED_VERSIONS = ("0.1", "0.2", "0.3", "0.4")   # 0.4 adds the optional device material


@dataclass
class Simulation:
    device: Device
    initial_state: InitialState
    times: np.ndarray
    schedule: Schedule = field(default_factory=Schedule)
    noise: NoiseModel = field(default_factory=NoiseModel)
    frame: Frame = field(default_factory=LabFrame)
    observables: list[Observable] = field(default_factory=list)
    circuit: Circuit | None = None
    compiler: CompilerSpec = field(default_factory=CompilerSpec)
    layout: dict = field(default_factory=dict)
    """GUI-only state (labels, canvas view, groups); ignored by the physics."""

    def __post_init__(self):
        self.times = np.atleast_1d(np.asarray(self.times, dtype=float))

    @classmethod
    def for_circuit(cls, device: Device, qasm: str, *, encoding: str = "ld", qubits: list | None = None,
                    initial_state: InitialState | None = None, observables=(), noise=None,
                    compiler: CompilerSpec | None = None, points: int = 101, rwa: bool = True,
                    tail: float = 0.0) -> Simulation:
        """A circuit run from logical |0...0>, sampled from t = 0 to the circuit end (+ tail ns).

        ld and st run in the per-dot qubit frame; eo in a global frame at the mean Larmor frequency.
        """
        compiler = compiler or CompilerSpec()
        circuit = Circuit(qasm, qubits, encoding=encoding)
        comp = compile_circuit(circuit, device, compiler)
        if get_encoding(encoding).frame == "per_dot":
            frame = qubit_frame(device, compiler.frequencies(device), rwa=rwa)
        else:
            frame = RotatingFrame(float(np.mean(device.zeeman_frequencies())), rwa=rwa)
        end = comp.end + tail
        times = np.linspace(0.0, end, points) if end > 0 else np.zeros(1)   # all-virtual circuits take no time
        return cls(device, initial_state or LogicalState("0" * len(comp.groups)),
                   times, noise=noise or NoiseModel(), frame=frame,
                   observables=list(observables), circuit=circuit, compiler=compiler)

    def initial_vector(self, compiled: CompiledCircuit | None = None) -> np.ndarray:
        """The initial state as a vector; logical states are encoded through the circuit."""
        if isinstance(self.initial_state, LogicalState):
            compiled = compiled or self.compiled()
            if compiled is None:
                raise ValueError("a logical initial state needs a circuit")
            return compiled.encode(self.initial_state.bits, self.device.n_sites)
        return self.initial_state.vector(self.device)

    def compiled(self) -> CompiledCircuit | None:
        return compile_circuit(self.circuit, self.device, self.compiler) if self.circuit else None

    def _check_frame(self, compiled: CompiledCircuit) -> None:
        enc = get_encoding(compiled.encoding)
        rotating = isinstance(self.frame, RotatingFrame)
        frame_f = dict(zip(self.device.dot_ids, self.frame.frequencies(self.device))) if rotating else None
        if enc.frame == "per_dot":
            if not (rotating and self.frame.per_dot) or any(
                    abs(frame_f[d] - f) > 1e-9 for d, f in compiled.frequencies.items()):
                raise ValueError(f"{enc.name} circuits need the per-dot qubit frame at the compiler's "
                                 "qubit frequencies; use Simulation.for_circuit or qubit_frame()")
        elif rotating:
            for g in compiled.groups:
                if len({round(frame_f[d], 12) for d in g}) > 1:
                    raise ValueError(f"{enc.name} qubits need one frame frequency across their dots")

    def effective_schedule(self, compiled: CompiledCircuit | None = None) -> Schedule:
        """The explicit schedule plus the pulses of the compiled circuit."""
        if compiled is None:
            return self.schedule
        return Schedule(list(self.schedule.instructions) + list(compiled.schedule.instructions))

    def validate(self) -> None:
        t = self.times
        if t.ndim != 1 or t.size == 0:
            raise ValueError("times must be a non-empty 1-D array")
        if np.any(t < 0) or np.any(np.diff(t) <= 0):
            raise ValueError("times must be non-negative and strictly increasing")
        self.device.validate()
        self.schedule.validate(self.device)
        self.frame.validate(self.device)
        self.noise.validate(self.device)
        compiled = self.compiled()
        if isinstance(self.initial_state, ProductState):
            self.initial_state.spin_vectors(self.device)     # checked without the 2^n vector
        else:
            self.initial_vector(compiled)
        if compiled is not None:
            self._check_frame(compiled)
        names = [o.name for o in self.observables]
        if len(set(names)) != len(names):
            raise ValueError("observable names must be unique")
        for o in self.observables:
            o.resolve(self.device)

    # -- serialization ----------------------------------------------------
    def to_dict(self) -> dict:
        return {
            "schema_version": SCHEMA_VERSION,
            "device": self.device.to_dict(),
            "initial_state": self.initial_state.to_dict(),
            "times": [float(x) for x in self.times],
            "schedule": self.schedule.to_dict(),
            "noise": self.noise.to_dict(),
            "frame": self.frame.to_dict(),
            "observables": [o.to_dict() for o in self.observables],
            "circuit": self.circuit.to_dict() if self.circuit else None,
            "compiler": self.compiler.to_dict(),
            "layout": self.layout,
        }

    @classmethod
    def from_dict(cls, d: dict, *, validate_schema: bool = True) -> Simulation:
        d = upgrade(d)
        if validate_schema:
            validate_document(d)
        return cls(
            device=Device.from_dict(d["device"]),
            initial_state=state_from_dict(d["initial_state"]),
            times=d["times"],
            schedule=Schedule.from_dict(d.get("schedule", {})),
            noise=NoiseModel.from_dict(d.get("noise", {})),
            frame=frame_from_dict(d.get("frame", {"type": "lab"})),
            observables=[Observable.from_dict(o) for o in d.get("observables", [])],
            circuit=Circuit.from_dict(d["circuit"]) if d.get("circuit") else None,
            compiler=CompilerSpec.from_dict(d.get("compiler", {})),
            layout=dict(d.get("layout", {})),
        )

    def to_json(self, path: str | Path | None = None, indent: int = 2) -> str:
        text = json.dumps(self.to_dict(), indent=indent, ensure_ascii=False)
        if path is not None:
            Path(path).write_text(text, encoding="utf-8")
        return text

    @classmethod
    def from_json(cls, source: str | Path) -> Simulation:
        p = Path(source) if not str(source).lstrip().startswith("{") else None
        text = p.read_text(encoding="utf-8-sig") if p is not None else str(source)   # tolerate a BOM
        return cls.from_dict(json.loads(text))


def upgrade(doc: dict) -> dict:
    """Return ``doc`` at the current schema version.

    Up to 0.2 the computational basis was |0> = |up>. Product states written
    with 0/1 are rewritten as u/d and state vectors re-ordered, so the
    physical initial state is preserved. Logical circuit labels follow the
    0.3 convention (|0> = |down>).
    """
    version = doc.get("schema_version")
    if version not in SUPPORTED_VERSIONS:
        raise ValueError(f"unsupported schema_version {version!r}; supported {SUPPORTED_VERSIONS}")
    doc = {**doc, "schema_version": SCHEMA_VERSION}
    if version in ("0.1", "0.2") and "initial_state" in doc:
        st = dict(doc["initial_state"])
        if st.get("type") == "product":
            st["spins"] = st["spins"].translate(str.maketrans({"0": "u", "1": "d"}))
        elif st.get("type") == "vector":
            amps = st["amplitudes"]
            mask = len(amps) - 1
            st["amplitudes"] = [amps[i ^ mask] for i in range(len(amps))]
        doc["initial_state"] = st
    return doc


def schema() -> dict:
    """The JSON Schema (draft 2020-12) of the IR."""
    text = resources.files("qdraw").joinpath("schema/simulation.schema.json").read_text("utf-8")
    return json.loads(text)


def validate_document(doc: dict) -> None:
    """Validate a document against the IR schema (requires ``jsonschema``)."""
    try:
        import jsonschema
    except ImportError as exc:  # pragma: no cover
        raise ImportError("schema validation needs `pip install jsonschema`; "
                          "pass validate_schema=False to skip") from exc
    jsonschema.validate(upgrade(doc), schema())
