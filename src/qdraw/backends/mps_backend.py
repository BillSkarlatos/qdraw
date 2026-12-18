"""Matrix-product-state backend: TEBD with swap gates and quantum trajectories.

The state is a list of tensors A[k] with shape (left bond, 2, right bond). Between
time steps it is right-canonical with the orthogonality centre, which carries the
norm, at site 0. One step of length dt applies the two-site gates exp(-i pi dt h)
of neighbouring dots over bonds 0..n-2, then those of farther pairs (each moved next
to its partner by SWAP gates and back), then all of them again in reverse order: a
symmetric product, so the error is second order in dt. Coefficients of H(t) are taken
at the step midpoint. Every SVD keeps at most ``max_bond`` singular values and drops
a tail of relative weight up to ``cutoff``.

T1/Tphi are sampled as quantum trajectories (one per noise realization): the gates
include -i/2 sum L^dag L, so the norm decays, and when it falls below a uniform random
number a jump L is applied, chosen with probability proportional to <L^dag L>.

Accuracy: the default dt = 0.1 ns gives about 1e-5 in a rotating frame with J ~ 10 MHz;
the lab frame needs a far smaller dt. The default cutoff adds about 1e-6 over long runs,
and jump times are resolved to dt. Check a result by halving dt and lowering cutoff;
the metadata reports dt, the largest bond and the total discarded weight.

The chain order of the dots is chosen by reverse Cuthill-McKee on the coupling graph,
which keeps coupled dots close (a ladder goes rung by rung, a ring zig-zags); results
are reported in the device's own dot order.

Scope: one- and two-dot terms between any dots, single-dot jump operators, product
initial states on any number of dots, other states on up to 20. The bond dimension
grows with the width of a 2D lattice, as for any MPS.
"""

from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm
from scipy.sparse.csgraph import reverse_cuthill_mckee

from ..hamiltonian import Hamiltonian
from ..pauli import PauliSum
from ..states import ProductState
from .base import Backend, clamped, integration_grid

DENSE_MAX_SITES = 20     # dense initial states and final vectors only up to this size
EYE = np.eye(4)
SWAP = np.eye(4)[[0, 2, 1, 3]]


def _split(op: PauliSum) -> tuple[dict, dict]:
    """4x4 matrices: near[b] on dots (b, b+1), far[(i, j)] on dots (i, j) with j > i + 1.
    A one-dot term on dot k goes to bond max(k - 1, 0), the identity to bond 0."""
    near: dict[int, list] = {}
    far: dict[tuple[int, int], list] = {}
    for key, c in op.terms.items():
        sites = [s for s, _ in key]
        if len(sites) > 2:
            raise ValueError(f"the MPS backend handles one- and two-dot terms; got a term on dots {sites}")
        if len(sites) == 2 and sites[1] - sites[0] > 1:
            far.setdefault((sites[0], sites[1]), []).append((((0, key[0][1]), (1, key[1][1])), c))
            continue
        b = max(sites[0] - 1, 0) if len(sites) == 1 else (sites[0] if sites else 0)
        near.setdefault(b, []).append((tuple((s - b, p) for s, p in key), c))
    return ({b: PauliSum(t).to_dense(2) for b, t in near.items()},
            {ij: PauliSum(t).to_dense(2) for ij, t in far.items()})


def _relabel(op: PauliSum, pos) -> PauliSum:
    return PauliSum({tuple((int(pos[s]), p) for s, p in key): c for key, c in op.terms.items()})


def _local(op: PauliSum) -> tuple[int, np.ndarray]:
    """The dot and 2x2 matrix of a one-dot operator."""
    sites = {s for key in op.terms for s, _ in key}
    if len(sites) != 1:
        raise ValueError("the MPS backend needs jump operators on one dot each")
    (k,) = sites
    return k, PauliSum({tuple((0, p) for _, p in key): c for key, c in op.terms.items()}).to_dense(1)


def _from_dense(psi: np.ndarray, n: int, keep) -> list[np.ndarray]:
    """Right-canonical MPS of a state vector (site 0 is the leftmost tensor factor)."""
    out = []
    m = psi.reshape(-1, 1)
    for _ in range(n - 1):
        chi = m.shape[1]
        u, s, vh = np.linalg.svd(m.reshape(-1, 2 * chi), full_matrices=False)
        k = keep(s)[0]
        out.append(vh[:k].reshape(k, 2, chi))
        m = u[:, :k] * s[:k]
    out.append(m.reshape(1, 2, -1))
    return out[::-1]


def _grow(e: np.ndarray, ket: np.ndarray, bra: np.ndarray) -> np.ndarray:
    """Left environment one site further: sum over l, m, s of e[l, m] ket[l, s, r] conj(bra[m, s, q])."""
    x = (e.T @ ket.reshape(ket.shape[0], -1)).reshape(-1, ket.shape[2])
    return x.T @ bra.reshape(-1, bra.shape[2]).conj()


def _left_envs(mps) -> list[np.ndarray]:
    left = [np.ones((1, 1))]
    for a in mps[:-1]:
        left.append(_grow(left[-1], a, a))
    return left


def _expect(mps, left, ops: dict[int, np.ndarray]) -> complex:
    """<psi| prod_k ops[k] |psi> with the centre at site 0 (unnormalized)."""
    lo, hi = min(ops), max(ops)
    e = left[lo]
    for k in range(lo, hi + 1):
        a = mps[k]
        ket = np.einsum("st,ltr->lsr", ops[k], a) if k in ops else a
        e = _grow(e, ket, a)
    return np.trace(e)


class MPSBackend(Backend):
    name = "mps"
    trajectories = True

    def __init__(self, dt: float = 0.1, max_bond: int = 128, cutoff: float = 1e-14):
        self.dt, self.max_bond, self.cutoff = dt, max_bond, cutoff
        self._discarded = self._bond = 0

    def info(self) -> dict:
        return {"mps": {"dt": self.dt, "max_bond": self.max_bond, "cutoff": self.cutoff,
                        "largest_bond": self._bond, "discarded_weight": self._discarded}}

    def _keep(self, s: np.ndarray) -> tuple[int, float]:
        """How many singular values to keep, and the relative weight dropped."""
        w = s ** 2 / np.sum(s ** 2)
        tail = np.cumsum(w[::-1])[::-1]                  # tail[k] = weight of s[k:]
        k = min(max(int(np.count_nonzero(tail > self.cutoff)), 1), self.max_bond)
        return k, float(tail[k]) if k < s.size else 0.0

    def initial_state(self, sim, compiled):
        n = sim.device.n_sites
        self._discarded = self._bond = 0
        if sim.noise.markovian and sim.noise.realizations < 2:
            raise ValueError("T1/T\u03c6 on the MPS backend average quantum trajectories, one per realization; "
                             "set NoiseModel(realizations=...) to a few hundred")
        dev = sim.device
        ij = np.array([(dev.index(c.dots[0]), dev.index(c.dots[1])) for c in dev.couplings], int).reshape(-1, 2)
        graph = sp.csr_matrix((np.ones(len(ij)), (ij[:, 0], ij[:, 1])), shape=(n, n))
        self._order = reverse_cuthill_mckee(graph, symmetric_mode=False)   # chain position -> dot
        self._pos = np.argsort(self._order)                                  # dot -> chain position
        st = sim.initial_state
        if isinstance(st, ProductState):
            vecs = st.spin_vectors(dev)
            return [np.asarray(vecs[d], complex).reshape(1, 2, 1) for d in self._order]
        if n > DENSE_MAX_SITES:   # minimal-code: other states go through the dense vector
            raise ValueError(f"on more than {DENSE_MAX_SITES} dots the MPS backend starts from product states")
        psi = np.transpose(sim.initial_vector(compiled).reshape((2,) * n), self._order).reshape(-1)
        return _from_dense(psi, n, self._keep)

    def _apply(self, mps, b: int, gate: np.ndarray, rightward: bool) -> None:
        """Gate on dots (b, b+1) with the centre at b or b+1; the centre ends at b+1 or b."""
        cl, cr = mps[b].shape[0], mps[b + 1].shape[2]
        theta = mps[b].reshape(2 * cl, -1) @ mps[b + 1].reshape(-1, 2 * cr)       # rows (a, s), columns (t, c)
        theta = (gate @ theta.reshape(cl, 4, cr).transpose(1, 0, 2).reshape(4, -1))  # gate on (s, t)
        theta = theta.reshape(4, cl, cr).transpose(1, 0, 2).reshape(2 * cl, 2 * cr)
        u, s, vh = np.linalg.svd(theta, full_matrices=False)
        k, dropped = self._keep(s)
        self._discarded += dropped
        self._bond = max(self._bond, k)
        if rightward:
            mps[b], mps[b + 1] = u[:, :k].reshape(cl, 2, k), (s[:k, None] * vh[:k]).reshape(k, 2, cr)
        else:
            mps[b], mps[b + 1] = (u[:, :k] * s[:k]).reshape(cl, 2, k), vh[:k].reshape(k, 2, cr)

    def _move(self, mps, c: int, to: int) -> int:
        for b in range(c, to):
            self._apply(mps, b, EYE, True)
        for b in range(c - 1, to - 1, -1):
            self._apply(mps, b, EYE, False)
        return to

    def _step(self, mps, near: list, far: dict) -> None:
        """One symmetric step: near gates forward, far gates, far gates reversed, near gates back."""
        n = len(mps)
        for b in range(n - 1):
            self._apply(mps, b, near[b], True)
        c = n - 1
        pairs = list(far.items())
        for (i, j), gate in pairs + pairs[::-1]:
            c = self._move(mps, c, j)
            for b in range(j - 1, i, -1):                  # dot j walks to i + 1
                self._apply(mps, b, SWAP, False)
            self._apply(mps, i, gate, True)
            for b in range(i + 1, j):                      # and back; the centre ends at j
                self._apply(mps, b, SWAP, True)
        self._move(mps, c, n - 1)
        for b in range(n - 2, -1, -1):
            self._apply(mps, b, near[b], False)

    def _measure(self, mps, observables) -> dict[str, float]:
        left = _left_envs(mps)
        norm2 = np.vdot(mps[0], mps[0]).real
        out = {}
        for name, op in observables.items():
            total = 0.0
            for key, c in op.terms.items():
                ops = {s: PauliSum({((0, p),): 1}).to_dense(1) for s, p in key}
                total += c * (_expect(mps, left, ops) / norm2 if ops else 1.0)
            out[name] = float(np.real(total))
        return out

    def _jump(self, mps, jumps) -> None:
        """Apply one jump, chosen with probability proportional to <L^dag L>; renormalize."""
        left = _left_envs(mps)
        w = np.array([_expect(mps, left, {k: m.conj().T @ m}).real for k, m in jumps])
        k, m = jumps[self.rng.choice(len(jumps), p=w / w.sum())]
        self._move(mps, 0, k)
        mps[k] = np.einsum("st,ltr->lsr", m, mps[k])
        mps[k] /= np.linalg.norm(mps[k])
        self._move(mps, k, 0)

    def evolve(self, hamiltonian: Hamiltonian, psi0, times, observables, collapse):
        n = hamiltonian.n_sites
        if n < 2:
            raise ValueError("the MPS backend needs at least 2 dots")
        pos = self._pos
        static = _relabel(hamiltonian.static, pos)
        observables = {k: _relabel(op, pos) for k, op in observables.items()}
        jumps = []
        for op, rate in collapse:
            op = _relabel(op, pos)                      # H_eff = H - i/(4 pi) sum rate L^dag L (GHz)
            static = static + (-0.25j * rate / math.pi) * (op.adjoint() * op)
            k, m = _local(op)
            jumps.append((k, math.sqrt(rate) * m))
        near0, far0 = _split(static)
        near0 = [near0.get(b, np.zeros((4, 4))) for b in range(n - 1)]
        dynamic = [(env, *_split(_relabel(op, pos))) for env, op in hamiltonian.dynamic]
        # right end first: the centre starts there, so it walks each way once per step
        pairs = sorted(set(far0) | {ij for _, _, far in dynamic for ij in far}, key=lambda ij: (-ij[1], -ij[0]))
        far0 = {ij: far0.get(ij, np.zeros((4, 4))) for ij in pairs}
        moving = sorted({b for _, near, _ in dynamic for b in near})
        moving_far = sorted({ij for _, _, far in dynamic for ij in far})
        mps = [a.copy() for a in psi0]
        values = {k: np.empty(times.size) for k in observables}
        index = {float(t): i for i, t in enumerate(times)}
        threshold = self.rng.random() if jumps else 0.0

        def record(t):
            if t in index:
                for name, v in self._measure(mps, observables).items():
                    values[name][index[t]] = v

        grid = np.union1d(integration_grid(times, hamiltonian.breakpoints()), times)
        record(float(grid[0]))
        for a, b in zip(grid[:-1], grid[1:]):
            steps = max(1, math.ceil((b - a) / self.dt - 1e-9))
            h = (b - a) / steps
            envs = [(clamped(env, a, b), near, far) for env, near, far in dynamic]
            near = [expm(-1j * math.pi * h * m) for m in near0]          # exp(-i 2 pi (h/2) H)
            far = {ij: expm(-1j * math.pi * h * m) for ij, m in far0.items()}
            for j in range(steps):
                self.check_cancel()
                tm = a + (j + 0.5) * h
                coeffs = [float(env(tm)) for env, _, _ in envs]
                for bond in moving:
                    m = near0[bond] + sum(c * nr[bond] for c, (_, nr, _) in zip(coeffs, envs) if bond in nr)
                    near[bond] = expm(-1j * math.pi * h * m)
                for ij in moving_far:
                    m = far0[ij] + sum(c * fr[ij] for c, (_, _, fr) in zip(coeffs, envs) if ij in fr)
                    far[ij] = expm(-1j * math.pi * h * m)
                self._step(mps, near, far)
                if jumps and np.vdot(mps[0], mps[0]).real < threshold:
                    self._jump(mps, jumps)
                    threshold = self.rng.random()
            record(float(b))
        final = None
        if n <= DENSE_MAX_SITES:
            final = mps[0]
            for a in mps[1:]:
                final = np.tensordot(final, a, axes=(-1, 0))
            final = np.transpose(final.reshape((2,) * n), pos).reshape(-1) / np.linalg.norm(final)
        return values, final
