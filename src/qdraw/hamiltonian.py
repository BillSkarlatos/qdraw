"""Build the term-based Hamiltonian H(t) = H_static + sum_k c_k(t) H_k.

All operators are Pauli sums with real coefficients; all c_k(t) are real
envelopes. Units: GHz (see :mod:`qdraw.units`).

Lab-frame model per dot i and coupling (i, j):
    H_Z = (g_i^T B_i) . S_i + delta_f_i S_z,i
    H_J = J_ij (S_i . S_j - 1/4) + D_ij . (S_i x S_j)
    drive:   2 |w| Omega(t) cos(2 pi f_d t + phi) S_x
    pulses:  Delta J(t) (S_i . S_j - 1/4),   delta_f(t) S_z
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .device import Device
from .noise import Realization
from .pauli import PauliSum, dm_operator, exchange_operator, spin_op
from .schedule import Detuning, Drive, ExchangePulse, Frame, LabFrame, RotatingFrame, Schedule
from .waveforms import Carrier, ChirpedCarrier, Envelope, Pulse, product


@dataclass
class Hamiltonian:
    n_sites: int
    static: PauliSum
    dynamic: list[tuple[Envelope, PauliSum]] = field(default_factory=list)

    @property
    def is_time_dependent(self) -> bool:
        return bool(self.dynamic)

    def at(self, t: float) -> PauliSum:
        out = self.static.copy()
        for env, op in self.dynamic:
            out = out + float(env(t)) * op
        return out.simplify()

    def breakpoints(self) -> list[float]:
        return sorted({b for env, _ in self.dynamic for b in env.breakpoints()})


def _rotate(op: PauliSum, freqs, envelope: Envelope | None, cutoff: float | None):
    """Transform a Hermitian term into a frame rotating about z at per-site ``freqs``.

    A ladder component with per-site charges s_k rotates at nu = sum_k s_k f_k.
    Components with nu = 0 stay; a component P at nu > 0 is paired with its
    adjoint at -nu, giving cos(2 pi nu t)(P + P^dag) + sin(2 pi nu t) i(P - P^dag).
    Components with |nu| >= cutoff are dropped (secular approximation).
    """
    still = PauliSum()
    moving: dict[float, PauliSum] = {}
    for charge, part in op.ladder_components().items():
        nu = round(sum(s * freqs[site] for site, s in charge), 12)
        if nu == 0.0:
            still = still + part
        elif nu > 0 and (cutoff is None or nu < cutoff):
            moving[nu] = moving.get(nu, PauliSum()) + part
    out: list[tuple[Envelope, PauliSum]] = []
    for nu, pm in sorted(moving.items()):
        adj = pm.adjoint()
        a = (pm + adj).simplify()
        b = (1j * (pm - adj)).simplify()
        if len(a):
            out.append((product(envelope, Carrier(nu, 0.0, "cos")), a))
        if len(b):
            out.append((product(envelope, Carrier(nu, 0.0, "sin")), b))
    return still.simplify(), out


def build_hamiltonian(
    device: Device,
    schedule: Schedule | None = None,
    frame: Frame | None = None,
    realization: Realization | None = None,
) -> Hamiltonian:
    schedule = schedule or Schedule()
    frame = frame or LabFrame()
    realization = realization or Realization()
    n = device.n_sites

    # -- lab-frame terms ---------------------------------------------------
    static = PauliSum()
    varying: list[tuple[Envelope, PauliSum]] = []     # everything except drives
    for k, dot in enumerate(device.dots):
        v = dot.zeeman_vector(device.magnetic_field)
        v[2] += realization.frequency_offsets.get(dot.id, 0.0)
        for comp, axis in zip(v, "XYZ"):
            if comp != 0.0:
                static = static + comp * spin_op(k, axis)
        if dot.id in realization.frequency_traces:
            varying.append((realization.frequency_traces[dot.id], spin_op(k, "Z")))
    for c in device.couplings:
        i, j = device.index(c.dots[0]), device.index(c.dots[1])
        s = realization.exchange_scales.get(c.key, 1.0)
        op = PauliSum()
        if c.J != 0.0:
            op = op + c.J * exchange_operator(i, j)
        if any(c.dm_vector):
            op = op + dm_operator(i, j, c.dm_vector)
        op = (s * op).simplify()
        static = static + op
        if len(op) and c.key in realization.exchange_traces:
            varying.append((realization.exchange_traces[c.key], op))
    static = static.simplify()

    drives: list[Drive] = []
    for ins in schedule.instructions:
        if isinstance(ins, ExchangePulse):
            i, j = device.index(ins.dots[0]), device.index(ins.dots[1])
            key = device.coupling(*ins.dots).key
            env = Pulse(ins.waveform, ins.t0, realization.exchange_scales.get(key, 1.0))
            if ins.chirp:
                env = product(env, ChirpedCarrier(ins.frequency, ins.phase, ins.chirp, ins.waveform,
                                                  ins.t0, offset=1.0))
            elif ins.frequency:
                env = product(env, Carrier(ins.frequency, ins.phase, "cos", offset=1.0))
            varying.append((env, exchange_operator(i, j)))
            if key in realization.exchange_traces:
                varying.append((product(env, realization.exchange_traces[key]), exchange_operator(i, j)))
        elif isinstance(ins, Detuning):
            varying.append((Pulse(ins.waveform, ins.t0), spin_op(device.index(ins.dot), "Z")))
        elif isinstance(ins, Drive):
            drives.append(ins)
        else:
            raise TypeError(f"unsupported instruction {type(ins).__name__}")

    if isinstance(frame, LabFrame):
        dynamic = list(varying)
        for dr in drives:
            for dot, amp, phase in dr.target_amplitudes():
                env = product(Pulse(dr.waveform, dr.t0, 2 * amp), Carrier(dr.frequency, phase, "cos"))
                dynamic.append((env, spin_op(device.index(dot), "X")))
        return Hamiltonian(n, static, dynamic)

    if not isinstance(frame, RotatingFrame):
        raise TypeError(f"unsupported frame {frame!r}")

    freqs = frame.frequencies(device)
    cutoff = frame.secular_cutoff(device)
    still, dynamic = _rotate(static, freqs, None, cutoff)
    frame_term = sum((float(f) * spin_op(k, "Z") for k, f in enumerate(freqs) if f != 0.0), PauliSum())
    new_static = (still - frame_term).simplify()
    for env, op in varying:
        p0, mov = _rotate(op, freqs, env, cutoff)
        if len(p0):
            dynamic.append((env, p0))
        dynamic.extend(mov)
    for dr in drives:
        for dot, amp, phase in dr.target_amplitudes():
            k = device.index(dot)
            if frame.rwa:
                # keep the component co-rotating with the frame: for a frame at signed frequency f,
                # 2 cos(2 pi f_d t + phi) S_x -> cos(Theta) S_x + sign(f) sin(Theta) S_y,
                # Theta = 2 pi (f_d - |f|) t + phi
                base = Pulse(dr.waveform, dr.t0, amp)
                detuning = dr.frequency - abs(freqs[k])
                ysign = -1.0 if freqs[k] < 0 else 1.0
                dynamic.append((product(base, Carrier(detuning, phase, "cos")), spin_op(k, "X")))
                dynamic.append((product(Pulse(dr.waveform, dr.t0, ysign * amp), Carrier(detuning, phase, "sin")),
                                spin_op(k, "Y")))
            else:
                env = product(Pulse(dr.waveform, dr.t0, 2 * amp), Carrier(dr.frequency, phase, "cos"))
                dynamic.extend(_rotate(spin_op(k, "X"), freqs, env, None)[1])
    return Hamiltonian(n, new_static, dynamic)
