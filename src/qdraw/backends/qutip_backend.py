"""QuTiP reference backend (optional dependency: ``pip install qutip``).

Used to cross-validate the built-in backend. It integrates the same
piecewise intervals with clamped envelopes, so differences between the two
backends reflect solver error only.
"""

from __future__ import annotations

import importlib.util

import numpy as np

from ..units import TWO_PI
from .base import Backend, clamped, integration_grid


class QutipBackend(Backend):
    name = "qutip"

    def __init__(self, atol: float = 1e-10, rtol: float = 1e-9, nsteps: int = 10**7):
        if importlib.util.find_spec("qutip") is None:
            raise ImportError("QutipBackend needs `pip install qutip` (version 5)")
        self.options = {"atol": atol, "rtol": rtol, "nsteps": nsteps, "store_final_state": True}

    def evolve(self, hamiltonian, psi0, times, observables, collapse):
        import qutip as qt

        n = hamiltonian.n_sites
        dims = [[2] * n, [2] * n]

        def q(ps):
            return qt.Qobj(ps.to_sparse(n), dims=dims)

        h0 = TWO_PI * q(hamiltonian.static)
        hk = [(env, TWO_PI * q(op)) for env, op in hamiltonian.dynamic]
        e_names = list(observables)
        e_ops = [q(observables[k]) for k in e_names]
        c_ops = [np.sqrt(rate) * q(op) for op, rate in collapse]

        state = qt.Qobj(psi0.reshape(-1, 1), dims=[[2] * n, [1] * n])
        if c_ops:
            state = qt.ket2dm(state)
        values = {k: np.empty(times.size) for k in e_names}
        if times[0] == 0.0:
            for k, op in zip(e_names, e_ops):
                values[k][0] = np.real(qt.expect(op, state))

        grid = integration_grid(times, hamiltonian.breakpoints())
        for a, b in zip(grid[:-1], grid[1:]):
            self.check_cancel()                  # QuTiP's solvers can only be stopped between intervals
            idx = np.nonzero((times > a) & (times <= b))[0]
            tlist = np.unique(np.concatenate(([a], times[idx], [b])))
            if hk:
                parts = [h0] + [[m, self._coeff(env, a, b)] for env, m in hk]
                h = qt.QobjEvo(parts)
            else:
                h = h0
            if c_ops:
                res = qt.mesolve(h, state, tlist, c_ops=c_ops, e_ops=e_ops, options=self.options)
            else:
                res = qt.sesolve(h, state, tlist, e_ops=e_ops, options=self.options)
            for k in idx:
                pos = np.searchsorted(tlist, times[k])
                for name, series in zip(e_names, res.expect):
                    values[name][k] = np.real(series[pos])
            state = res.final_state
        final = state.full()
        return values, (final.ravel() if final.shape[1] == 1 else final)

    @staticmethod
    def _coeff(env, a, b):
        f = clamped(env, a, b)
        return lambda t: float(f(t))
