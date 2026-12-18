"""Built-in backend on NumPy/SciPy, with no heavy dependencies.

Paths:
    static H, pure state      -> exact eigendecomposition (or expm_multiply when large)
    time-dependent, pure      -> piecewise adaptive ODE (DOP853) between waveform breakpoints
    collapse operators        -> Lindblad master equation, same piecewise ODE scheme

Speed-ups (both exact):
    symmetry sectors          -> when H and every observable conserve total S_z (and there are
                                 no jumps), each magnetization sector is evolved on its own
    batched realizations      -> small systems integrate a chunk of noise realizations as one
                                 system, with envelopes evaluated once per step for all of them
"""

from __future__ import annotations

import functools
import operator

import numpy as np
import scipy.sparse as sp
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply

from ..pauli import PauliSum, _popcount
from ..units import TWO_PI
from ..waveforms import Product, Pulse, Sum, Trace
from .base import Backend, clamped, integration_grid


def conserves_sz(op: PauliSum) -> bool:
    """True if the operator commutes with total S_z."""
    return set(op.charge_components()) <= {0}


def _safe_equal(a, b) -> bool:
    try:
        return bool(a == b)
    except (ValueError, TypeError):
        return False


def batch_envelope(envs):
    """t -> array of shape (R,) (or a scalar) evaluating one envelope per realization.

    Shared structure is evaluated once: identical envelopes, pulses that differ only in
    scale, and noise traces on a common grid (interpolated as one stacked array).
    """
    first = envs[0]
    kind = type(first)
    if all(e is first for e in envs) or (kind is not Trace and all(type(e) is kind and _safe_equal(e, first) for e in envs)):
        return lambda t: float(first(t))
    if not all(type(e) is kind for e in envs):
        return lambda t: np.array([float(e(t)) for e in envs])
    if kind is Pulse and all(e.waveform == first.waveform and e.t0 == first.t0 for e in envs):
        base = Pulse(first.waveform, first.t0, 1.0)
        scales = np.array([e.scale for e in envs])
        return lambda t: float(base(t)) * scales
    if kind is Trace and all(e.dt == first.dt and len(e.values) == len(first.values) for e in envs):
        vals = np.stack([np.asarray(e.values) * e.scale for e in envs])
        n, dt = vals.shape[1], first.dt
        if n == 1:
            return lambda t: vals[:, 0]

        def trace(t):
            x = min(max(float(t) / dt, 0.0), n - 1.0)
            i = min(int(x), n - 2)
            w = x - i
            return vals[:, i] * (1.0 - w) + vals[:, i + 1] * w
        return trace
    if kind in (Product, Sum) and all(len(getattr(e, "factors" if kind is Product else "terms")) ==
                                      len(getattr(first, "factors" if kind is Product else "terms")) for e in envs):
        attr = "factors" if kind is Product else "terms"
        parts = [batch_envelope([getattr(e, attr)[k] for e in envs]) for k in range(len(getattr(first, attr)))]
        op = operator.mul if kind is Product else operator.add
        return lambda t: functools.reduce(op, (p(t) for p in parts))
    return lambda t: np.array([float(e(t)) for e in envs])


def _expect_pure(op, psi: np.ndarray) -> np.ndarray:
    """<psi|O|psi> for psi of shape (dim,) or (dim, n_times)."""
    return np.real(np.sum(psi.conj() * (op @ psi), axis=0))


def _expect_rho(op, rho: np.ndarray) -> float:
    if sp.issparse(op):
        return float(np.real(op.multiply(rho.T).sum()))
    return float(np.real(np.sum(op * rho.T)))


class ScipyBackend(Backend):
    name = "scipy"

    def __init__(self, rtol: float = 1e-10, atol: float = 1e-12, method: str = "DOP853",
                 dense_max_dim: int = 256, eig_max_dim: int = 4096, sectors: bool = True,
                 sector_min_sites: int = 6, batch: bool = True, batch_max_dim: int = 64,
                 batch_memory: float = 2e8, liouvillian_max_nnz: float = 6e7):
        self.rtol, self.atol, self.method = rtol, atol, method
        self.liouvillian_max_nnz = liouvillian_max_nnz
        self.dense_max_dim, self.eig_max_dim = dense_max_dim, eig_max_dim
        self.sectors, self.sector_min_sites = sectors, sector_min_sites
        self.batch, self.batch_max_dim, self.batch_memory = batch, batch_max_dim, batch_memory

    # -- batching ------------------------------------------------------------------------
    def batch_size(self, dim, n_times, markovian):
        if not self.batch or dim > self.batch_max_dim:
            return 1
        per = 16.0 * (12 * dim * dim + n_times * dim * (dim if markovian else 1))   # bytes per realization
        return int(max(1, min(512, self.batch_memory // per)))

    def evolve_batch(self, hamiltonians, psi0, times, observables, collapse):
        n = hamiltonians[0].n_sites
        dim = 2 ** n
        n_terms = len(hamiltonians[0].dynamic)
        if dim > self.batch_max_dim or any(len(h.dynamic) != n_terms for h in hamiltonians):
            return None
        r = len(hamiltonians)
        h0 = TWO_PI * np.stack([h.static.to_dense(n) for h in hamiltonians])
        terms = []
        for k in range(n_terms):
            ops = [h.dynamic[k][1] for h in hamiltonians]
            shared = all(op.terms == ops[0].terms for op in ops)
            mat = TWO_PI * (ops[0].to_dense(n) if shared else np.stack([op.to_dense(n) for op in ops]))
            terms.append((batch_envelope([h.dynamic[k][0] for h in hamiltonians]), mat, shared))
        obs = {k: v.to_dense(n) for k, v in observables.items()}
        ls = [np.sqrt(rate) * op.to_dense(n) for op, rate in collapse]
        breaks = sorted({b for h in hamiltonians for b in h.breakpoints()})
        grid = integration_grid(times, breaks)
        if ls:
            vals, finals = self._lindblad_batch(h0, terms, ls, psi0, times, obs, grid, r)
        elif not terms:
            vals, finals = self._static_batch(h0, psi0, times, obs)
        else:
            vals, finals = self._schrodinger_batch(h0, terms, psi0, times, obs, grid, r)
        return [({k: v[i] for k, v in vals.items()}, finals[i]) for i in range(r)]

    def _static_batch(self, h0, psi0, times, obs):
        energies, vecs = np.linalg.eigh(h0)                                   # (R, d), (R, d, d)
        coeffs = np.einsum("rji,j->ri", vecs.conj(), psi0)
        phases = np.exp(-1j * energies[:, :, None] * times[None, None, :])
        states = np.einsum("rij,rjt->rit", vecs, phases * coeffs[:, :, None])  # (R, d, T)
        vals = {k: np.real(np.sum(states.conj() * np.einsum("ij,rjt->rit", o, states), axis=1)) for k, o in obs.items()}
        return vals, states[:, :, -1].copy()

    def _batch_hamiltonian_apply(self, h0, terms, tc, y, r):
        """(H(t) applied to a stack): y has shape (R, d) or (R, d, d)."""
        mat = y.ndim == 3
        out = np.matmul(h0, y) if mat else np.einsum("rij,rj->ri", h0, y)
        for env, m, shared in terms:
            c = np.broadcast_to(np.asarray(env(tc), dtype=float), (r,))
            if not c.any():
                continue
            if mat:
                out = out + c[:, None, None] * np.matmul(m, y)
            else:
                out = out + c[:, None] * (y @ m.T if shared else np.einsum("rij,rj->ri", m, y))
        return out

    def _schrodinger_batch(self, h0, terms, psi0, times, obs, grid, r):
        d = psi0.size
        vals = {k: np.empty((r, times.size)) for k in obs}
        last = {}

        def rhs_for_interval(a, b):
            eps = 1e-9 * (b - a)
            lo, hi = a + eps, b - eps

            def rhs(t, y):
                tc = min(max(t, lo), hi)
                return (-1j * self._batch_hamiltonian_apply(h0, terms, tc, y.reshape(r, d), r)).ravel()
            return rhs

        def record(k, y):
            states = y.reshape(r, d)
            for name, o in obs.items():
                vals[name][:, k] = np.real(np.sum(states.conj() * (states @ o.T), axis=1))
            last[k] = states.copy()

        y0 = np.tile(psi0.astype(complex), r)
        self._piecewise(rhs_for_interval, y0, times, grid, record)
        return vals, last[times.size - 1]

    def _lindblad_batch(self, h0, terms, ls, psi0, times, obs, grid, r):
        d = psi0.size
        vals = {k: np.empty((r, times.size)) for k in obs}
        last = {}
        ls_dag = [l.conj().T for l in ls]
        decay = sum(ld @ l for l, ld in zip(ls, ls_dag))

        def rhs_for_interval(a, b):
            eps = 1e-9 * (b - a)
            lo, hi = a + eps, b - eps

            def rhs(t, y):
                rho = y.reshape(r, d, d)
                x = self._batch_hamiltonian_apply(h0, terms, min(max(t, lo), hi), rho, r)
                g = np.matmul(decay, rho)
                out = -1j * (x - np.conj(np.swapaxes(x, 1, 2))) - 0.5 * (g + np.conj(np.swapaxes(g, 1, 2)))
                for l, ld in zip(ls, ls_dag):
                    out = out + np.matmul(np.matmul(l, rho), ld)
                return out.ravel()
            return rhs

        def record(k, y):
            rho = y.reshape(r, d, d)
            for name, o in obs.items():
                vals[name][:, k] = np.real(np.einsum("ij,rji->r", o, rho))
            last[k] = rho.copy()

        rho0 = np.outer(psi0, psi0.conj()).astype(complex)
        self._piecewise(rhs_for_interval, np.tile(rho0.ravel(), r), times, grid, record)
        return vals, last[times.size - 1]

    # -- single realization -----------------------------------------------------------------
    def evolve(self, hamiltonian, psi0, times, observables, collapse):
        n = hamiltonian.n_sites
        if (self.sectors and not collapse and n >= self.sector_min_sites
                and conserves_sz(hamiltonian.static) and all(conserves_sz(op) for _, op in hamiltonian.dynamic)
                and all(conserves_sz(o) for o in observables.values())):
            return self._evolve_sectors(hamiltonian, psi0, times, observables)
        dim = 2 ** n
        # a dense rho times sparse operators beats dense algebra by orders of magnitude for spins
        dense = dim <= self.dense_max_dim and not collapse

        def compile_op(ps: PauliSum):
            return ps.to_dense(n) if dense else ps.to_sparse(n)

        h0 = TWO_PI * compile_op(hamiltonian.static)
        hk = [(env, TWO_PI * compile_op(op)) for env, op in hamiltonian.dynamic]
        obs = {k: compile_op(v) for k, v in observables.items()}
        ls = [np.sqrt(rate) * compile_op(op) for op, rate in collapse]
        grid = integration_grid(times, hamiltonian.breakpoints())

        if ls:
            return self._lindblad(h0, hk, ls, psi0, times, obs, grid)
        if not hk:
            return self._static(h0, psi0, times, obs)
        return self._schrodinger(h0, hk, psi0, times, obs, grid)

    def _evolve_sectors(self, hamiltonian, psi0, times, observables):
        """Evolve each total-S_z sector separately; exact when everything conserves S_z."""
        n = hamiltonian.n_sites
        dim = 2 ** n
        pop = _popcount(np.arange(dim, dtype=np.int64))
        h0_full = TWO_PI * hamiltonian.static.to_sparse(n)
        hk_full = [(env, TWO_PI * op.to_sparse(n)) for env, op in hamiltonian.dynamic]
        obs_full = {k: v.to_sparse(n) for k, v in observables.items()}
        grid = integration_grid(times, hamiltonian.breakpoints())
        values = {k: np.zeros(times.size) for k in observables}
        final = np.zeros(dim, complex)
        for m in range(n + 1):
            sel = np.nonzero(pop == m)[0]
            v0 = psi0[sel]
            if not np.any(np.abs(v0) > 1e-14):
                continue
            blocks = [mat[sel][:, sel].tocsr() for mat in [h0_full] + [m for _, m in hk_full]]
            # dense only when the sector's operators are not sparse enough to beat dense algebra
            dense = sel.size <= self.dense_max_dim and sel.size ** 2 <= 8 * max(b.nnz for b in blocks)

            def conv(block):
                return block.toarray() if dense else block
            h0 = conv(blocks[0])
            hk = [(env, conv(b)) for (env, _), b in zip(hk_full, blocks[1:])]
            obs = {k: conv(o[sel][:, sel].tocsr()) for k, o in obs_full.items()}
            if hk:
                vals, fin = self._schrodinger(h0, hk, v0.astype(complex), times, obs, grid)
            else:
                vals, fin = self._static(h0, v0.astype(complex), times, obs)
            for k in values:
                values[k] += vals[k]
            final[sel] = fin
        return values, final

    # -- static Hamiltonian, exact --------------------------------------------
    def _static(self, h0, psi0, times, obs):
        dim = psi0.size
        if dim <= self.eig_max_dim:
            mat = h0.toarray() if sp.issparse(h0) else h0
            energies, vecs = np.linalg.eigh(mat)
            coeffs = vecs.conj().T @ psi0
            states = vecs @ (np.exp(-1j * np.outer(energies, times)) * coeffs[:, None])
        else:
            states = np.empty((dim, times.size), complex)
            psi, t_prev = psi0, 0.0
            for k, t in enumerate(times):
                self.check_cancel()
                psi = expm_multiply(-1j * (t - t_prev) * h0, psi)
                states[:, k], t_prev = psi, t
        values = {k: _expect_pure(o, states) for k, o in obs.items()}
        return values, states[:, -1].copy()

    # -- shared piecewise integration -----------------------------------------
    def _piecewise(self, rhs_for_interval, y0, times, grid, record):
        y = y0
        if times[0] == 0.0:
            record(0, y)
        for a, b in zip(grid[:-1], grid[1:]):
            self.check_cancel()
            idx = np.nonzero((times > a) & (times <= b))[0]
            t_eval = np.unique(np.append(times[idx], b))
            fun = rhs_for_interval(a, b)
            if self._cancel is not None:
                def fun(t, y, inner=fun):
                    self.check_cancel()
                    return inner(t, y)
            sol = solve_ivp(fun, (a, b), y, method=self.method,
                            t_eval=t_eval, rtol=self.rtol, atol=self.atol)
            if not sol.success:
                raise RuntimeError(f"integration failed on [{a}, {b}] ns: {sol.message}")
            for k in idx:
                record(k, sol.y[:, np.searchsorted(t_eval, times[k])])
            y = sol.y[:, -1]
        return y

    # -- time-dependent, pure state ---------------------------------------------
    def _schrodinger(self, h0, hk, psi0, times, obs, grid):
        values = {k: np.empty(times.size) for k in obs}
        last = {}

        def rhs_for_interval(a, b):
            envs = [clamped(env, a, b) for env, _ in hk]
            mats = [m for _, m in hk]

            def rhs(t, y):
                out = h0 @ y
                for env, m in zip(envs, mats):
                    c = float(env(t))
                    if c != 0.0:
                        out = out + c * (m @ y)
                return -1j * out
            return rhs

        def record(k, y):
            for name, o in obs.items():
                values[name][k] = _expect_pure(o, y)
            last[k] = y

        self._piecewise(rhs_for_interval, psi0.astype(complex), times, grid, record)
        return values, last[times.size - 1].copy()

    # -- Lindblad master equation -------------------------------------------------
    def _lindblad(self, h0, hk, ls, psi0, times, obs, grid):
        """d rho/dt = -i (K rho - rho K^dag) + sum L rho L^dag with K = H - (i/2) sum L^dag L.

        As a sparse Liouvillian on vec(rho) (row-major, vec(A rho B) = (A kron B^T) vec(rho)) when
        it fits in ``liouvillian_max_nnz`` entries; otherwise as sparse operators on the dense rho,
        using rho K^dag = (K rho)^dag and L rho L^dag = L (L rho)^dag (rho is Hermitian).
        """
        dim = psi0.size
        values = {k: np.empty(times.size) for k in obs}
        last = {}
        k0 = sp.csr_matrix(h0 - 0.5j * sum(l.conj().T @ l for l in ls))
        nnz = 2 * dim * k0.nnz + sum(l.nnz ** 2 for l in ls) + sum(2 * dim * m.nnz for _, m in hk)
        if nnz <= self.liouvillian_max_nnz:
            eye = sp.identity(dim, dtype=complex, format="csr")

            def commutator(m):              # -i (m rho - rho m^dag) for Hermitian m
                return -1j * (sp.kron(m, eye) - sp.kron(eye, m.conj()))
            s0 = (-1j * (sp.kron(k0, eye) - sp.kron(eye, k0.conj()))
                  + sum(sp.kron(l, l.conj()) for l in ls)).tocsr()
            sk = [commutator(sp.csr_matrix(m)).tocsr() for _, m in hk]

            def rhs_for_interval(a, b):
                envs = [clamped(env, a, b) for env, _ in hk]

                def rhs(t, y):
                    out = s0 @ y
                    for env, m in zip(envs, sk):
                        c = float(env(t))
                        if c != 0.0:
                            out += c * (m @ y)
                    return out
                return rhs
        else:
            rhs_for_interval = self._lindblad_matrix_rhs(k0, hk, ls, dim)

        def record(k, y):
            rho = y.reshape(dim, dim)
            for name, o in obs.items():
                values[name][k] = _expect_rho(o, rho)
            last[k] = rho

        rho0 = np.outer(psi0, psi0.conj()).astype(complex)
        self._piecewise(rhs_for_interval, rho0.ravel(), times, grid, record)
        return values, last[times.size - 1].copy()

    @staticmethod
    def _lindblad_matrix_rhs(k0, hk, ls, dim):
        def rhs_for_interval(a, b):
            envs = [clamped(env, a, b) for env, _ in hk]
            mats = [m for _, m in hk]

            def rhs(t, y):
                rho = y.reshape(dim, dim)
                z = k0 @ rho
                for env, m in zip(envs, mats):
                    c = float(env(t))
                    if c != 0.0:
                        z = z + c * (m @ rho)
                z = -1j * np.asarray(z)
                out = z + z.conj().T
                for l in ls:
                    out += l @ np.asarray(l @ rho).conj().T
                return out.ravel()
            return rhs
        return rhs_for_interval
