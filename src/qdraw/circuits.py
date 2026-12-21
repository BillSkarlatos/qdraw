"""Circuit layer: OpenQASM 2/3 subset -> native gates -> pulse schedule.

Native gate set for single-spin qubits, in the per-dot qubit frame:
    RY(gamma)     resonant drive pulse with area gamma / (2 pi), phase pi/2
    RZ(theta)     virtual: tracked as a frame phase, zero duration
    CPHASE(lam)   adiabatic exchange pulse in the |Delta E_z| >> J regime

Any single-qubit gate is merged with its neighbours and decomposed as
RZ RY RZ. An adiabatic exchange pulse of area A (GHz ns) gives the
conditional phase -2 pi A; the accompanying single-qubit phases follow from the
adiabatic energies -J/2 +/- (sqrt(Delta^2 + J^2) - |Delta|)/2 and are cancelled
with virtual Z gates. Phases left over at the end are reported so the
simulated state can be compared with the ideal circuit.
"""

from __future__ import annotations

import ast
import json
import math
import operator
import re
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources

import numpy as np

from .device import Device
from .encodings import Encoding, get_encoding
from .schedule import Drive, ExchangePulse, Schedule
from .waveforms import Constant, Gaussian, Hann, Waveform

# -- gate matrices (|0> = |up>, first qubit = most significant) ------------------

I2 = np.eye(2, dtype=complex)


def rx(t):
    return np.array([[math.cos(t / 2), -1j * math.sin(t / 2)], [-1j * math.sin(t / 2), math.cos(t / 2)]])


def ry(t):
    return np.array([[math.cos(t / 2), -math.sin(t / 2)], [math.sin(t / 2), math.cos(t / 2)]], dtype=complex)


def rz(t):
    return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])


def u3(theta, phi, lam):
    c, s = math.cos(theta / 2), math.sin(theta / 2)
    return np.array([[c, -np.exp(1j * lam) * s], [np.exp(1j * phi) * s, np.exp(1j * (phi + lam)) * c]])


def phase(lam):
    return np.diag([1.0, np.exp(1j * lam)])


_SX = 0.5 * np.array([[1 + 1j, 1 - 1j], [1 - 1j, 1 + 1j]])
_H = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)

SINGLE_QUBIT = {
    "id": (0, lambda: I2), "x": (0, lambda: np.array([[0, 1], [1, 0]], complex)),
    "y": (0, lambda: np.array([[0, -1j], [1j, 0]])), "z": (0, lambda: np.diag([1.0 + 0j, -1.0])),
    "h": (0, lambda: _H), "s": (0, lambda: phase(math.pi / 2)), "sdg": (0, lambda: phase(-math.pi / 2)),
    "t": (0, lambda: phase(math.pi / 4)), "tdg": (0, lambda: phase(-math.pi / 4)),
    "sx": (0, lambda: _SX), "sxdg": (0, lambda: _SX.conj().T),
    "rx": (1, rx), "ry": (1, ry), "rz": (1, rz), "p": (1, phase), "u1": (1, phase),
    "u2": (2, lambda phi, lam: u3(math.pi / 2, phi, lam)), "u3": (3, u3), "u": (3, u3), "U": (3, u3),
}
TWO_QUBIT = {"cx": 0, "CX": 0, "cy": 0, "cz": 0, "cp": 1, "cphase": 1, "cu1": 1, "swap": 0}


def cphase_matrix(lam):
    return np.diag([1.0, 1.0, 1.0, np.exp(1j * lam)])


# -- OpenQASM subset ------------------------------------------------------------

_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.Pow: operator.pow, ast.USub: operator.neg, ast.UAdd: operator.pos}
_CONSTS = {"pi": math.pi, "π": math.pi, "tau": 2 * math.pi, "τ": 2 * math.pi, "euler": math.e}


def _eval(expr: str) -> float:
    def ev(node):
        if isinstance(node, ast.Expression):
            return ev(node.body)
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in _CONSTS:
            return _CONSTS[node.id]
        if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
            return _OPS[type(node.op)](ev(node.left), ev(node.right))
        if isinstance(node, ast.UnaryOp) and type(node.op) in _OPS:
            return _OPS[type(node.op)](ev(node.operand))
        raise ValueError(f"unsupported expression {expr!r}")
    return ev(ast.parse(expr.strip().replace("π", "pi").replace("τ", "tau").replace("^", "**"), mode="eval"))


@dataclass
class Op:
    name: str
    qubits: tuple[int, ...]
    params: tuple[float, ...] = ()
    matrix: np.ndarray | None = None


def _split_call(stmt: str) -> tuple[str, str | None, str]:
    """'name(args...) targets' or 'name[dur] targets' -> (name, bracket, targets); balanced brackets."""
    m = re.match(r"([A-Za-z_]\w*)\s*", stmt)
    if not m:
        raise ValueError(f"cannot parse statement {stmt!r}")
    name, rest = m.group(1), stmt[m.end():]
    if not rest or rest[0] not in "([":
        return name, None, rest
    close = {"(": ")", "[": "]"}[rest[0]]
    depth = 0
    for i, ch in enumerate(rest):
        if ch == rest[0]:
            depth += 1
        elif ch == close:
            depth -= 1
            if depth == 0:
                return name, rest[:i + 1], rest[i + 1:].strip()
    raise ValueError(f"unbalanced brackets in {stmt!r}")


def _split_args(inner: str) -> list[str]:
    """Split on top-level commas only."""
    parts, depth, cur = [], 0, ""
    for ch in inner:
        depth += ch == "("
        depth -= ch == ")"
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    return parts + [cur]


_TIME_UNITS = {"ns": 1.0, "us": 1e3, "µs": 1e3, "ms": 1e6, "s": 1e9}


def parse_qasm(source: str) -> tuple[int, list[Op]]:
    """Parse an OpenQASM 2/3 subset; returns (number of qubits, operations).

    Supported: qubit/qreg declarations (several registers), the standard gates
    above, register broadcast for single-qubit gates, barrier, delay[...]
    (ns, us, ms, s). bit/creg and measurement are accepted and ignored.
    """
    text = re.sub(r"/\*.*?\*/", " ", source, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    registers: dict[str, tuple[int, int]] = {}
    n = 0
    ops: list[Op] = []

    def qubit_refs(arg: str) -> list[int]:
        arg = arg.strip()
        m = re.fullmatch(r"([A-Za-z_]\w*)\s*\[\s*(\d+)\s*\]", arg)
        if m:
            reg, idx = m.group(1), int(m.group(2))
            if reg not in registers:
                raise ValueError(f"unknown register {reg!r}")
            start, size = registers[reg]
            if idx >= size:
                raise ValueError(f"index {idx} out of range for {reg}[{size}]")
            return [start + idx]
        if arg in registers:
            start, size = registers[arg]
            return list(range(start, start + size))
        raise ValueError(f"cannot parse qubit argument {arg!r}")

    for raw in text.split(";"):
        stmt = " ".join(raw.split())
        if not stmt or re.match(r"^(OPENQASM|include)\b", stmt):
            continue
        if re.match(r"^(bit|creg)\b", stmt) or "measure" in stmt:
            continue
        m = re.fullmatch(r"qubit\s*(?:\[\s*(\d+)\s*\])?\s+([A-Za-z_]\w*)", stmt) or \
            re.fullmatch(r"qreg\s+([A-Za-z_]\w*)\s*\[\s*(\d+)\s*\]", stmt)
        if m:
            if stmt.startswith("qreg"):
                name, size = m.group(1), int(m.group(2))
            else:
                name, size = m.group(2), int(m.group(1) or 1)
            registers[name] = (n, size)
            n += size
            continue
        name, bracket, args = _split_call(stmt)
        if name == "reset":
            raise ValueError("reset is not supported in a unitary simulation")
        targets = [qubit_refs(a) for a in args.split(",")] if args.strip() else []
        if name == "barrier":
            flat = [q for t in targets for q in t] or list(range(n))
            ops.append(Op("barrier", tuple(flat)))
            continue
        if name == "delay":
            dm = re.fullmatch(r"\[\s*([0-9.eE+-]+)\s*(ns|us|µs|ms|s)\s*\]", bracket or "")
            if not dm:
                raise ValueError(f"delay needs a duration with units, e.g. delay[100ns], got {stmt!r}")
            dur = float(dm.group(1)) * _TIME_UNITS[dm.group(2)]
            for t in targets:
                for q in t:
                    ops.append(Op("delay", (q,), (dur,)))
            continue
        params = ()
        if bracket and bracket.startswith("("):
            inner = bracket[1:-1].strip()
            params = tuple(_eval(p) for p in _split_args(inner)) if inner else ()
        if name in SINGLE_QUBIT:
            nparams = SINGLE_QUBIT[name][0]
            if len(params) != nparams or len(targets) != 1:
                raise ValueError(f"{name} takes {nparams} parameter(s) and one qubit argument")
            for q in targets[0]:
                ops.append(Op(name, (q,), params))
        elif name in TWO_QUBIT:
            if len(params) != TWO_QUBIT[name] or len(targets) != 2 or any(len(t) != 1 for t in targets):
                raise ValueError(f"{name} takes {TWO_QUBIT[name]} parameter(s) and two indexed qubits")
            a, b = targets[0][0], targets[1][0]
            if a == b:
                raise ValueError(f"{name} needs two different qubits")
            ops.append(Op(name, (a, b), params))
        else:
            raise ValueError(f"unsupported gate {name!r}")
    if n == 0:
        raise ValueError("no qubits declared")
    return n, ops


def lower(ops: list[Op]) -> list[Op]:
    """Rewrite into single-qubit unitaries ('u1q' with a matrix), CPHASE, barrier and delay."""
    out: list[Op] = []

    def one(name, q, *params):
        out.append(Op("u1q", (q,), (), SINGLE_QUBIT[name][1](*params)))

    for op in ops:
        if op.name in SINGLE_QUBIT:
            one(op.name, op.qubits[0], *op.params)
        elif op.name in ("barrier", "delay"):
            out.append(op)
        elif op.name in ("cz",):
            out.append(Op("cphase", op.qubits, (math.pi,)))
        elif op.name in ("cp", "cphase", "cu1"):
            out.append(Op("cphase", op.qubits, op.params))
        elif op.name in ("cx", "CX"):
            c, t = op.qubits
            one("h", t)
            out.append(Op("cphase", (c, t), (math.pi,)))
            one("h", t)
        elif op.name == "cy":
            c, t = op.qubits
            one("sdg", t)
            one("h", t)
            out.append(Op("cphase", (c, t), (math.pi,)))
            one("h", t)
            one("s", t)
        elif op.name == "swap":
            a, b = op.qubits
            out.extend(lower([Op("cx", (a, b)), Op("cx", (b, a)), Op("cx", (a, b))]))
        else:
            raise ValueError(f"cannot lower {op.name!r}")
    return out


def zyz(u: np.ndarray) -> tuple[float, float, float]:
    """Angles (beta, gamma, delta) with u = e^{i alpha} RZ(beta) RY(gamma) RZ(delta), gamma in [0, pi]."""
    v = u / np.sqrt(np.linalg.det(u))
    a, b = v[0, 0], v[1, 0]
    gamma = 2 * math.atan2(abs(b), abs(a))
    if abs(b) < 1e-12:
        return -2 * np.angle(a), 0.0, 0.0
    if abs(a) < 1e-12:
        return 2 * np.angle(b), math.pi, 0.0
    return float(np.angle(b) - np.angle(a)), gamma, float(-np.angle(a) - np.angle(b))


# -- IR objects -----------------------------------------------------------------

@dataclass
class Circuit:
    """OpenQASM source, the qubit encoding, and the dots hosting each qubit.

    qubits: one entry per circuit qubit: a dot id (ld) or a list of dot ids
    (st: 2, eo: 3). Default: consecutive dots in device order.
    """

    qasm: str
    qubits: list | None = None
    t0: float = 0.0
    encoding: str = "ld"

    def __post_init__(self):
        get_encoding(self.encoding)
        if self.qubits is not None:
            self.qubits = [q if isinstance(q, str) else list(q) for q in self.qubits]

    def groups(self, device: Device, n_qubits: int) -> list[tuple[str, ...]]:
        enc = get_encoding(self.encoding)
        if self.qubits is None:
            ids = device.dot_ids
            if len(ids) < n_qubits * enc.n_dots:
                raise ValueError(f"{n_qubits} {enc.name} qubits need {n_qubits * enc.n_dots} dots, "
                                 f"device has {len(ids)}")
            return [tuple(ids[k * enc.n_dots:(k + 1) * enc.n_dots]) for k in range(n_qubits)]
        groups = [(q,) if isinstance(q, str) else tuple(q) for q in self.qubits]
        if len(groups) != n_qubits:
            raise ValueError(f"circuit has {n_qubits} qubits but {len(groups)} were assigned")
        flat = [d for g in groups for d in g]
        if any(len(g) != enc.n_dots for g in groups):
            raise ValueError(f"each {enc.name} qubit needs exactly {enc.n_dots} dot(s)")
        if len(set(flat)) != len(flat):
            raise ValueError("each dot can belong to only one qubit")
        for d in flat:
            device.index(d)
        return groups

    def to_dict(self) -> dict:
        return {"qasm": self.qasm, "encoding": self.encoding, "qubits": self.qubits, "t0": self.t0}

    @classmethod
    def from_dict(cls, d: dict) -> Circuit:
        return cls(d["qasm"], d.get("qubits"), d.get("t0", 0.0), d.get("encoding", "ld"))


_SHAPES_1Q = ("gaussian", "hann", "square")
_SHAPES_2Q = ("hann", "square")
DEFAULT_PULSES = {   # (single-qubit, two-qubit) templates per encoding
    "ld": ({"shape": "gaussian", "duration": 50.0}, {"shape": "hann", "duration": 100.0}),
    "st": ({"shape": "gaussian", "duration": 200.0}, {"shape": "hann", "duration": 100.0}),
    "eo": ({"shape": "hann", "duration": 10.0}, {"shape": "hann", "duration": 10.0}),
}


@dataclass
class CompilerSpec:
    """Pulse templates; amplitudes are set from the gate angle.

    single_qubit / two_qubit: {"shape": ..., "duration": ns}, or None for the
    encoding's default (DEFAULT_PULSES). For ld the single-qubit pulse is a
    drive with fixed duration; for eo each exchange pulse of the decomposition
    has fixed duration. For st, ``duration`` is that of a pi rotation: the
    resonantly modulated exchange keeps a fixed peak and scales its length
    with the angle, because its unavoidable dc part (J >= 0) limits fidelity
    through w/|Delta E_z|. The length is rounded up to whole periods of the
    |Delta E_z| modulation, at least two.
    qubit_frequencies: signed per-dot frame frequencies in GHz (default: the signed Zeeman
    frequencies, negative for g < 0).
    drive_crosstalk: {driven dot: {other dot: complex weight}} added to ld drives.
    """

    single_qubit: dict | None = None
    two_qubit: dict | None = None
    qubit_frequencies: dict[str, float] | None = None
    drive_crosstalk: dict[str, dict[str, complex]] = field(default_factory=dict)

    def __post_init__(self):
        for spec, shapes in ((self.single_qubit, _SHAPES_1Q), (self.two_qubit, _SHAPES_2Q)):
            if spec is None:
                continue
            if spec.get("shape", shapes[0]) not in shapes:
                raise ValueError(f"pulse shape must be one of {shapes}")
            if "duration" in spec and not float(spec["duration"]) > 0:
                raise ValueError("gate durations must be positive")
        self.drive_crosstalk = {str(k): {str(d): complex(w) for d, w in v.items()}
                                for k, v in self.drive_crosstalk.items()}

    def pulse(self, kind: str, encoding: str) -> dict:
        default = DEFAULT_PULSES[encoding][0 if kind == "single" else 1]
        given = self.single_qubit if kind == "single" else self.two_qubit
        return {**default, **(given or {})}

    def frequencies(self, device: Device) -> dict[str, float]:
        """Signed qubit (frame) frequency per dot: negative for g < 0."""
        out = dict(zip(device.dot_ids, (float(f) for f in device.zeeman_frequencies())))
        if self.qubit_frequencies is not None:
            out.update({str(k): float(v) for k, v in self.qubit_frequencies.items()})
        return out

    def to_dict(self) -> dict:
        return {"single_qubit": None if self.single_qubit is None else dict(self.single_qubit),
                "two_qubit": None if self.two_qubit is None else dict(self.two_qubit),
                "qubit_frequencies": self.qubit_frequencies,
                "drive_crosstalk": {k: {d: [w.real, w.imag] for d, w in v.items()}
                                    for k, v in self.drive_crosstalk.items()}}

    @classmethod
    def from_dict(cls, d: dict) -> CompilerSpec:
        xt = {k: {dd: complex(*w) for dd, w in v.items()} for k, v in d.get("drive_crosstalk", {}).items()}
        return cls(d.get("single_qubit"), d.get("two_qubit"), d.get("qubit_frequencies"), xt)


def _unit_waveform(shape: str, duration: float, area: float) -> Waveform:
    if shape == "square":
        return Waveform((Constant(duration, area / duration),))
    if shape == "hann":
        return Waveform((Hann(duration, 2 * area / duration),))
    unit = Gaussian(duration, 1.0, duration / 4)
    return Waveform((Gaussian(duration, area / unit.area(), duration / 4),))


def _embed_diagonal(diag: np.ndarray, sites: tuple[int, ...], n: int) -> np.ndarray:
    """Full-space diagonal of a diagonal operator acting on ``sites``."""
    idx = np.arange(2 ** n)
    local = np.zeros_like(idx)
    for s in sites:
        local = (local << 1) | ((idx >> (n - 1 - s)) & 1)
    return diag[local]


@dataclass
class CompiledCircuit:
    schedule: Schedule
    start: float
    end: float
    encoding: str
    groups: list[tuple[str, ...]]
    sites: list[tuple[int, ...]]
    frequencies: dict[str, float]
    virtual_phases: dict[str, float]          # per qubit, keyed by its first dot
    ideal_ops: list[tuple[np.ndarray, tuple[int, ...]]]
    n_drive_pulses: int = 0
    n_exchange_pulses: int = 0

    def encode(self, bits: str, n_sites: int) -> np.ndarray:
        """Physical state for logical bits on the circuit qubits; all other dots |0> (down)."""
        enc = get_encoding(self.encoding)
        if len(bits) != len(self.sites) or set(bits) - {"0", "1"}:
            raise ValueError(f"need {len(self.sites)} logical bits of 0/1, got {bits!r}")
        e = enc.logical()
        used = {s for g in self.sites for s in g}
        factors = [(g, e[:, int(b)]) for g, b in zip(self.sites, bits)]
        factors += [((k,), np.array([1.0, 0.0], complex)) for k in range(n_sites) if k not in used]
        return _assemble_state(n_sites, factors)

    def ideal_state(self, psi0: np.ndarray, n_sites: int) -> np.ndarray:
        psi = psi0.astype(complex)
        for mat, sites in self.ideal_ops:
            psi = apply_local(psi, mat, sites, n_sites)
        return psi

    def correct_state(self, state: np.ndarray, device: Device) -> np.ndarray:
        """Apply the pending virtual-Z phases so the state compares to the ideal circuit."""
        enc = get_encoding(self.encoding)
        if not enc.virtual_z:
            return state
        n = device.n_sites
        u = np.ones(2 ** n, complex)
        for g, sites in zip(self.groups, self.sites):
            u = u * _embed_diagonal(enc.virtual_z_diag(self.virtual_phases.get(g[0], 0.0)), sites, n)
        if state.ndim == 1:
            return u * state
        return (u[:, None] * state) * u.conj()[None, :]

    def fidelity(self, final_state: np.ndarray, psi0: np.ndarray, device: Device) -> float:
        ideal = self.ideal_state(psi0, device.n_sites)
        st = self.correct_state(final_state, device)
        if st.ndim == 1:
            return float(abs(np.vdot(ideal, st)) ** 2)
        return float(np.real(ideal.conj() @ st @ ideal))

    def leakage(self, final_state: np.ndarray, device: Device) -> float:
        """Probability outside the code space of the circuit qubits."""
        proj = get_encoding(self.encoding).code_projector()
        n = device.n_sites
        if final_state.ndim == 1:
            v = final_state
            for sites in self.sites:
                v = apply_local(v, proj, sites, n)
            return float(max(0.0, 1.0 - np.vdot(v, v).real))
        cols = final_state.copy()
        for sites in self.sites:
            cols = np.stack([apply_local(c, proj, sites, n) for c in cols.T], axis=1)
        return float(max(0.0, 1.0 - np.trace(cols).real))


def _assemble_state(n: int, factors) -> np.ndarray:
    from .states import _assemble
    return _assemble(n, [(tuple(s), np.asarray(v, complex)) for s, v in factors])


def apply_local(psi: np.ndarray, mat: np.ndarray, sites: tuple[int, ...], n: int) -> np.ndarray:
    k = len(sites)
    t = psi.reshape((2,) * n)
    t = np.moveaxis(t, sites, range(k))
    shape = t.shape
    t = (mat @ t.reshape(2 ** k, -1)).reshape(shape)
    return np.moveaxis(t, range(k), sites).reshape(-1)


# -- exchange-only single-qubit decomposition -----------------------------------------

def eo_sequence(u: np.ndarray, tol: float = 1e-12) -> list[tuple[tuple[int, int], float]]:
    """Exchange pulses ((pair), area) whose product equals ``u`` up to a global phase.

    Pulse k applies exp(-i 2 pi A_k P_pair) with P the logical action of
    S_i.S_j - 1/4; the two axes are 120 degrees apart, so four alternating
    pulses reach any SU(2) element. Areas are in [0, 1).
    """
    from scipy.optimize import minimize

    gens = get_encoding("eo").generators()
    eig = {p: np.linalg.eigh(m) for p, m in gens.items()}

    def pulse(p, a):
        w, v = eig[p]
        return (v * np.exp(-2j * np.pi * a * w)) @ v.conj().T

    def product(pairs, areas):
        out = I2
        for p, a in zip(pairs, areas):
            out = pulse(p, a) @ out
        return out

    def infidelity(pairs, areas):
        return 1.0 - abs(np.trace(u.conj().T @ product(pairs, areas))) / 2.0

    if infidelity((), ()) < tol:
        return []
    rng = np.random.default_rng(0)
    best = (np.inf, None, None)
    orders = [((0, 1), (1, 2), (0, 1), (1, 2)), ((1, 2), (0, 1), (1, 2), (0, 1))]
    for _ in range(64):
        for pairs in orders:
            res = minimize(lambda x: infidelity(pairs, x), rng.uniform(0, 1, 4), method="BFGS",
                           options={"gtol": 1e-14})
            if res.fun < best[0]:
                best = (res.fun, pairs, np.mod(res.x, 1.0))
        if best[0] < tol:
            break
    if best[0] > 1e-10:
        raise RuntimeError(f"exchange-only decomposition did not converge (infidelity {best[0]:.1e})")
    return [(p, float(a)) for p, a in zip(best[1], best[2]) if 1e-9 < a < 1 - 1e-9]


# -- exchange-only two-qubit gate ------------------------------------------------------

def eo_sequence_unitary(pairs, areas, n: int = 6) -> np.ndarray:
    """Full unitary of exchange pulses exp(-i 2 pi A (S_i.S_j - 1/4)) on n spins (time order)."""
    from .pauli import exchange_operator
    u = np.eye(2 ** n, dtype=complex)
    for (i, j), a in zip(pairs, areas):
        singlet = -exchange_operator(i, j).to_dense(n)
        u = (np.eye(2 ** n) + (np.exp(2j * np.pi * a) - 1) * singlet) @ u
    return u


def _su2(a, b, c):
    return rz(a) @ ry(b) @ rz(c)


def _fit_cz_locals(ul: np.ndarray, tol: float = 1e-7):
    """Single-qubit A1, B1, A2, B2 and phase with ul = e^{i phi} (A1 x B1) CZ (A2 x B2).

    The local invariants are quadratic in the distance from the CZ class, so a sequence
    optimized to invariant residuals of 1e-14 is CZ-equivalent to about 1e-8 in operator
    norm (a fidelity effect of order 1e-16); ``tol`` reflects that.
    """
    from scipy.optimize import least_squares
    cz = cphase_matrix(math.pi)

    def model(x):
        k = [_su2(*x[3 * i:3 * i + 3]) for i in range(4)]
        return np.exp(1j * x[12]) * np.kron(k[0], k[1]) @ cz @ np.kron(k[2], k[3]), k

    def res(x):
        d = (model(x)[0] - ul).ravel()
        return np.concatenate([d.real, d.imag])

    rng = np.random.default_rng(0)
    for _ in range(200):
        sol = least_squares(res, rng.uniform(-math.pi, math.pi, 13), method="lm", xtol=1e-15, ftol=1e-15)
        if np.abs(sol.fun).max() < tol:
            return model(sol.x)[1]
    raise RuntimeError("stored EO sequence is not locally equivalent to CZ")


@lru_cache(maxsize=1)
def eo_cz_sequence():
    """The stored exchange-only CZ sequence and its local corrections.

    Returns (pairs, areas, depth, A1, B1, A2, B2) with dots indexed 0-5 as
    a1 a2 a3 b1 b2 b3 and CZ = e^{-i phi} (A1 x B1)^dag S (A2 x B2)^dag on the code space.
    """
    data = json.loads(resources.files("qdraw").joinpath("data/eo_cz_sequence.json").read_text("utf-8"))
    pairs = [tuple(p) for p in data["pairs"]]
    areas = [float(a) for a in data["areas"]]
    e = get_encoding("eo").logical()
    code = np.kron(e, e)                          # gauge S_z = -1/2 on both qubits
    ul = code.conj().T @ eo_sequence_unitary(pairs, areas) @ code
    a1, b1, a2, b2 = _fit_cz_locals(ul)
    return pairs, areas, _pulse_depth(pairs), a1, b1, a2, b2


def _pulse_depth(pairs) -> int:
    busy: dict[int, int] = {}
    for i, j in pairs:
        busy[i] = busy[j] = max(busy.get(i, 0), busy.get(j, 0)) + 1
    return max(busy.values(), default=0)


def _expand_eo_cphase(ops: list[Op]) -> list[Op]:
    """CPHASE(lam) for EO qubits: drop if trivial, CZ if lam = pi, else two CZs and single-qubit gates."""
    out: list[Op] = []
    h = SINGLE_QUBIT["h"][1]()
    for op in ops:
        if op.name != "cphase":
            out.append(op)
            continue
        lam = op.params[0] % (2 * math.pi)
        c, t = op.qubits
        if min(lam, 2 * math.pi - lam) < 1e-12:
            continue
        if abs(lam - math.pi) < 1e-12:
            out.append(Op("cphase", (c, t), (math.pi,)))
            continue
        # cp(lam) = p(lam/2) c; cx c,t; p(-lam/2) t; cx c,t; p(lam/2) t   with cx = h t; cz; h t
        out += [Op("u1q", (c,), (), phase(lam / 2)), Op("u1q", (t,), (), h),
                Op("cphase", (c, t), (math.pi,)), Op("u1q", (t,), (), h),
                Op("u1q", (t,), (), phase(-lam / 2)), Op("u1q", (t,), (), h),
                Op("cphase", (c, t), (math.pi,)), Op("u1q", (t,), (), h),
                Op("u1q", (t,), (), phase(lam / 2))]
    return out


# -- compiler -----------------------------------------------------------------------

_ST_SHIFT = 9 / 32   # second-order shift coefficient of w(1 + cos) exchange modulation: (1/2)^2 + (1/4)^2 / 2
_ST_MIN_PERIODS = 2    # shortest st single-qubit pulse, in periods of the |Delta E_z| modulation


def compile_circuit(circuit: Circuit, device: Device, spec: CompilerSpec | None = None) -> CompiledCircuit:
    spec = spec or CompilerSpec()
    enc = get_encoding(circuit.encoding)
    n_qubits, ops = parse_qasm(circuit.qasm)
    groups = circuit.groups(device, n_qubits)
    sites = [tuple(device.index(d) for d in g) for g in groups]
    freqs = spec.frequencies(device)
    for d, others in spec.drive_crosstalk.items():
        for x in (d, *others):
            device.index(x)
    for g in groups:
        for a, b in zip(g, g[1:]):
            if device.coupling(a, b) is None:
                raise ValueError(f"{enc.name} qubit {g} needs a coupling between {a} and {b}")
        if enc.name == "st" and not 1e-6 <= abs(freqs[g[0]] - freqs[g[1]]) < math.inf:
            raise ValueError(f"st qubit {g} needs a finite, nonzero Zeeman difference between its dots for "
                             "resonant control")

    w = enc.native_from_logical()
    wd = w.conj().T
    schedule = Schedule()
    clock = {q: float(circuit.t0) for q in range(n_qubits)}
    theta = {q: 0.0 for q in range(n_qubits)}
    pending = {q: I2.copy() for q in range(n_qubits)}
    ideal: list[tuple[np.ndarray, tuple[int, ...]]] = []
    p1, p2 = spec.pulse("single", enc.name), spec.pulse("two", enc.name)
    counts = {"drive": 0, "exchange": 0}

    def native_rotation(q: int, gamma: float) -> None:
        """RY(gamma) in native coordinates, about the axis rotated by the virtual phase."""
        axis = math.pi / 2 - theta[q]
        g = groups[q]
        if enc.name == "ld":
            wf = _unit_waveform(p1["shape"], float(p1["duration"]), gamma / (2 * math.pi))
            targets = {g[0]: 1.0, **spec.drive_crosstalk.get(g[0], {})}
            # the drive frequency is the physical |f|; for g < 0 the rotation sense flips, so the
            # phase flips too (see the RWA drive in hamiltonian.py)
            sense = -1.0 if freqs[g[0]] < 0 else 1.0
            schedule.add(Drive(targets, abs(freqs[g[0]]), wf, phase=-sense * axis, t0=clock[q]))
            counts["drive"] += 1
        else:   # st: J(t) = w(t)(1 + cos(2 pi |Delta| t + phi)) rotates by pi * area(w)
            delta = freqs[g[0]] - freqs[g[1]]
            # whole modulation periods, at least _ST_MIN_PERIODS: the terms at |Delta| and 2|Delta|
            # then average out even for small angles (shorter pulses gave 1 - F up to ~1e-2)
            period = 1.0 / abs(delta)
            duration = max(float(p1["duration"]) * gamma / math.pi, _ST_MIN_PERIODS * period)
            duration = math.ceil(duration / period - 1e-9) * period
            wf = _unit_waveform(p1["shape"], duration, gamma / math.pi)
            peak = float(np.max(wf.evaluate(np.linspace(0, wf.duration, 401))))
            if peak > abs(delta) / 4:
                raise ValueError(f"st qubit {g}: exchange modulation peak {peak * 1e3:.1f} MHz is too large for "
                                 f"|Delta E_z| = {abs(delta) * 1e3:.1f} MHz; lengthen single_qubit.duration "
                                 "or increase the field gradient")
            # off-resonant parts of J (at Delta and 2 Delta) give H_eff = -(9 w^2 / 32 Delta) Z_native
            # (second order, James' effective Hamiltonian). The chirp makes the drive axis follow
            # the accumulated shift; the total shift is then removed with a virtual Z.
            t = np.linspace(0.0, wf.duration, 2001)
            trap = getattr(np, "trapezoid", None) or np.trapz
            shift = -(_ST_SHIFT * 4 * math.pi / delta) * trap(wf.evaluate_closed(t) ** 2, t)
            schedule.add(ExchangePulse(g, wf, t0=clock[q], frequency=abs(delta),
                                       phase=-math.copysign(1.0, delta) * axis,
                                       # the transition magnitude grows by the shift for either sign of
                                       # Delta, so the chirp is positive in both cases
                                       chirp=_ST_SHIFT * 4 * math.pi / abs(delta)))
            theta[q] -= shift
            counts["exchange"] += 1
        clock[q] += wf.duration

    def flush(q: int) -> None:
        u = pending[q]
        pending[q] = I2.copy()
        if np.allclose(u, u[0, 0] * I2, atol=1e-12):
            return
        if enc.virtual_z:
            beta, gamma, delta = zyz(u)
            theta[q] += delta
            if gamma > 1e-12:
                native_rotation(q, gamma)
            theta[q] += beta
            return
        for (i, j), area in eo_sequence(u):
            wf = _unit_waveform(p1["shape"], float(p1["duration"]), area)
            schedule.add(ExchangePulse((groups[q][i], groups[q][j]), wf, t0=clock[q]))
            clock[q] += wf.duration
            counts["exchange"] += 1

    lowered = lower(ops)
    if enc.name == "eo":
        lowered = _expand_eo_cphase(lowered)
    for op in lowered:
        if op.name == "u1q":
            q = op.qubits[0]
            pending[q] = (w @ op.matrix @ wd) @ pending[q]
            ideal.append((enc.embed(op.matrix), sites[q]))
        elif op.name == "delay":
            q = op.qubits[0]
            flush(q)
            clock[q] += op.params[0]
        elif op.name == "barrier":
            for q in op.qubits:
                flush(q)
            t = max(clock[q] for q in op.qubits)
            for q in op.qubits:
                clock[q] = t
        elif op.name == "cphase":
            a, b = op.qubits
            lam = op.params[0]
            ideal.append((_embed_two(enc, cphase_matrix(lam)), sites[a] + sites[b]))
            if enc.name == "eo":
                _native_eo_cz(a, b, groups, device, p2, schedule, clock, pending, flush, counts)
                continue
            pending[a] = wd @ pending[a]
            pending[b] = wd @ pending[b]
            flush(a)
            flush(b)
            _native_cphase(a, b, lam, enc, groups, device, freqs, p2, schedule, clock, theta, counts)
            pending[a] = w.copy()
            pending[b] = w.copy()
        else:
            raise ValueError(f"unexpected lowered op {op.name!r}")
    for q in range(n_qubits):
        flush(q)

    end = max(clock.values()) if clock else float(circuit.t0)
    used = {d for g in groups for d in g}
    return CompiledCircuit(schedule, float(circuit.t0), end, enc.name, groups, sites,
                           {d: freqs[d] for d in used}, {g[0]: theta[q] for q, g in enumerate(groups)},
                           ideal, counts["drive"], counts["exchange"])


def _embed_two(enc: Encoding, gate: np.ndarray) -> np.ndarray:
    e = np.kron(enc.logical(), enc.logical())
    return e @ gate @ e.conj().T + (np.eye(e.shape[0]) - e @ e.conj().T)


def _native_cphase(a, b, lam, enc, groups, device, freqs, p2, schedule, clock, theta, counts) -> None:
    """Adiabatic exchange between one dot of each qubit, diagonal in the product native bases."""
    pairs = [(i, j) for i, x in enumerate(groups[a]) for j, y in enumerate(groups[b])
             if device.coupling(x, y) is not None]
    if not pairs:
        raise ValueError(f"two-qubit gate between uncoupled qubits {groups[a]} and {groups[b]} "
                         "(qubit routing is not implemented)")
    i, j = max(pairs, key=lambda ij: abs(freqs[groups[a][ij[0]]] - freqs[groups[b][ij[1]]]))
    x, y = groups[a][i], groups[b][j]
    delta = freqs[x] - freqs[y]
    spins = {(n1, n2): (enc.native_spins(n1)[i], enc.native_spins(n2)[j]) for n1 in (0, 1) for n2 in (0, 1)}
    sigma = -1 if spins[(0, 0)][0] == spins[(0, 0)][1] else 1      # conditional phase = sigma * 2 pi A
    area = ((sigma * lam) % (2 * math.pi)) / (2 * math.pi)
    if area < 1e-12 or area > 1 - 1e-12:
        return
    t = max(clock[a], clock[b])
    wf = _unit_waveform(p2["shape"], float(p2["duration"]), area)
    j_max = float(np.max(wf.evaluate(np.linspace(0, wf.duration, 401))))
    if abs(delta) < 2 * j_max:
        raise ValueError(f"adiabatic CPHASE needs |f({x}) - f({y})| >> J_max; got "
                         f"{abs(delta) * 1e3:.1f} MHz vs J_max {j_max * 1e3:.1f} MHz. "
                         "Increase the field gradient or the two-qubit gate duration.")
    phase_ud, phase_du = _adiabatic_phases(wf, delta)

    def phi(n1, n2):
        sx, sy = spins[(n1, n2)]
        if sx == sy:
            return 0.0
        return -(phase_ud if sx > 0 else phase_du)

    schedule.add(ExchangePulse((x, y), wf, t0=t))
    counts["exchange"] += 1
    theta[a] += phi(0, 0) - phi(1, 0)
    theta[b] += phi(0, 0) - phi(0, 1)
    clock[a] = clock[b] = t + wf.duration


def _native_eo_cz(a, b, groups, device, p2, schedule, clock, pending, flush, counts) -> None:
    """Stored leakage-free exchange sequence on a line a1 a2 a3 - b1 b2 b3, with local corrections."""
    ga, gb = groups[a], groups[b]
    if device.coupling(ga[2], gb[0]) is not None:
        qa, qb = a, b
    elif device.coupling(gb[2], ga[0]) is not None:
        qa, qb = b, a
    else:
        raise ValueError(f"exchange-only two-qubit gates need the last dot of one qubit coupled to the first "
                         f"dot of the other (a line a1 a2 a3 - b1 b2 b3); got qubits {ga} and {gb}")
    pairs, areas, depth, a1, b1, a2, b2 = eo_cz_sequence()
    pending[qa] = a2.conj().T @ pending[qa]
    pending[qb] = b2.conj().T @ pending[qb]
    flush(qa)
    flush(qb)
    dots = list(groups[qa]) + list(groups[qb])
    t = max(clock[qa], clock[qb])
    duration = float(p2["duration"])
    busy: dict[int, int] = {}
    for (i, j), area in zip(pairs, areas):
        layer = max(busy.get(i, 0), busy.get(j, 0))
        busy[i] = busy[j] = layer + 1
        wf = _unit_waveform(p2["shape"], duration, area)
        schedule.add(ExchangePulse((dots[i], dots[j]), wf, t0=t + layer * duration))
        counts["exchange"] += 1
    clock[qa] = clock[qb] = t + depth * duration
    pending[qa] = a1.conj().T.copy()
    pending[qb] = b1.conj().T.copy()


def _adiabatic_phases(wf: Waveform, delta: float, n: int = 4001) -> tuple[float, float]:
    """2 pi * integral of the adiabatic energy shifts of |up,down> and |down,up> (first dot listed first)."""
    t = np.linspace(0.0, wf.duration, n)
    j = wf.evaluate_closed(t)
    split = 0.5 * np.sign(delta) * (np.sqrt(delta ** 2 + j ** 2) - abs(delta))
    trap = getattr(np, "trapezoid", None) or np.trapz
    a = 2 * math.pi * trap(-0.5 * j + split, t)
    b = 2 * math.pi * trap(-0.5 * j - split, t)
    return float(a), float(b)
