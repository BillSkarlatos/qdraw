"""Pauli-string algebra: the representation-agnostic core of every operator.

Operators are stored as sums of Pauli strings with complex coefficients, never
as matrices. Each backend compiles a :class:`PauliSum` into its own
representation (dense, sparse, and later MPO). X, Y, Z are *spin* Pauli
operators (sigma_z |up> = +|up>). The computational basis follows the
spin-qubit convention of :mod:`qdraw.units`: |0> = |down> (ground state for g > 0),
|1> = |up>, site 0 is the leftmost tensor factor.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterable, Mapping

import numpy as np
import scipy.sparse as sp

PauliKey = tuple[tuple[int, str], ...]

_PRODUCT: dict[tuple[str, str], tuple[complex, str]] = {
    ("X", "X"): (1, ""), ("Y", "Y"): (1, ""), ("Z", "Z"): (1, ""),
    ("X", "Y"): (1j, "Z"), ("Y", "X"): (-1j, "Z"),
    ("Y", "Z"): (1j, "X"), ("Z", "Y"): (-1j, "X"),
    ("Z", "X"): (1j, "Y"), ("X", "Z"): (-1j, "Y"),
}

if hasattr(np, "bitwise_count"):
    def _popcount(x: np.ndarray) -> np.ndarray:
        return np.bitwise_count(x).astype(np.int64)
else:  # numpy < 2.0
    def _popcount(x: np.ndarray) -> np.ndarray:
        x = x.copy()
        count = np.zeros_like(x)
        while np.any(x):
            count += x & 1
            x >>= 1
        return count


def make_key(ops: Mapping[int, str] | Iterable[tuple[int, str]]) -> PauliKey:
    """Canonical key for a Pauli string: sorted ``((site, op), ...)``, identity dropped."""
    items = ops.items() if isinstance(ops, Mapping) else ops
    out: dict[int, str] = {}
    for site, op in items:
        op = str(op).upper()
        if op == "I":
            continue
        if op not in "XYZ" or len(op) != 1:
            raise ValueError(f"invalid Pauli operator {op!r}")
        site = int(site)
        if site < 0:
            raise ValueError("site indices must be non-negative")
        if site in out:
            raise ValueError(f"site {site} appears twice in one Pauli string")
        out[site] = op
    return tuple(sorted(out.items()))


def multiply_keys(a: PauliKey, b: PauliKey) -> tuple[complex, PauliKey]:
    """Product of two Pauli strings: returns ``(phase, key)``."""
    phase: complex = 1.0
    ops = dict(a)
    for site, op in b:
        if site in ops:
            p, r = _PRODUCT[(ops[site], op)]
            phase *= p
            if r:
                ops[site] = r
            else:
                del ops[site]
        else:
            ops[site] = op
    return phase, tuple(sorted(ops.items()))


class PauliSum:
    """A linear combination of Pauli strings, ``sum_k c_k P_k``."""

    __slots__ = ("terms",)

    def __init__(self, terms: Mapping | Iterable | None = None):
        self.terms: dict[PauliKey, complex] = {}
        if terms is None:
            return
        items = terms.items() if isinstance(terms, Mapping) else terms
        for key, coeff in items:
            self._add(make_key(key), coeff)

    # -- construction -----------------------------------------------------
    @classmethod
    def identity(cls, coeff: complex = 1.0) -> PauliSum:
        return cls({(): coeff})

    @classmethod
    def single(cls, site: int, op: str, coeff: complex = 1.0) -> PauliSum:
        return cls({((site, op),): coeff})

    def _add(self, key: PauliKey, coeff: complex) -> None:
        self.terms[key] = self.terms.get(key, 0.0) + complex(coeff)

    def copy(self) -> PauliSum:
        out = PauliSum()
        out.terms = dict(self.terms)
        return out

    # -- arithmetic -------------------------------------------------------
    def __add__(self, other: PauliSum) -> PauliSum:
        if isinstance(other, (int, float)) and other == 0:
            return self.copy()
        if not isinstance(other, PauliSum):
            return NotImplemented
        out = self.copy()
        for k, c in other.terms.items():
            out._add(k, c)
        return out

    __radd__ = __add__

    def __neg__(self) -> PauliSum:
        return -1.0 * self

    def __sub__(self, other: PauliSum) -> PauliSum:
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, PauliSum):
            out = PauliSum()
            for ka, ca in self.terms.items():
                for kb, cb in other.terms.items():
                    phase, key = multiply_keys(ka, kb)
                    out._add(key, phase * ca * cb)
            return out
        if np.isscalar(other):
            out = PauliSum()
            out.terms = {k: c * other for k, c in self.terms.items()}
            return out
        return NotImplemented

    def __rmul__(self, other):
        if np.isscalar(other):
            return self * other
        return NotImplemented

    def adjoint(self) -> PauliSum:
        out = PauliSum()
        out.terms = {k: np.conj(c) for k, c in self.terms.items()}
        return out

    def simplify(self, tol: float = 1e-14) -> PauliSum:
        out = PauliSum()
        out.terms = {k: c for k, c in self.terms.items() if abs(c) > tol}
        return out

    # -- inspection -------------------------------------------------------
    def __len__(self) -> int:
        return len(self.terms)

    def __iter__(self):
        return iter(self.terms.items())

    def __repr__(self) -> str:
        if not self.terms:
            return "PauliSum(0)"
        parts = []
        for k, c in sorted(self.terms.items()):
            label = " ".join(f"{op}{s}" for s, op in k) or "I"
            parts.append(f"({c:.6g})*{label}")
        return "PauliSum(" + " + ".join(parts) + ")"

    def max_site(self) -> int:
        return max((s for k in self.terms for s, _ in k), default=-1)

    def is_hermitian(self, tol: float = 1e-12) -> bool:
        return all(abs(c.imag) <= tol for c in self.terms.values())

    def approx_equal(self, other: PauliSum, tol: float = 1e-12) -> bool:
        return len((self - other).simplify(tol)) == 0

    # -- frame algebra ----------------------------------------------------
    def ladder_components(self) -> dict[tuple[tuple[int, int], ...], PauliSum]:
        """Split into components keyed by their per-site charge vector ((site, +/-1), ...).

        Each X or Y factor is expanded into ladder operators,
        X = s+ + s-, Y = -i s+ + i s-, with s(+/-) = (X +/- iY)/2. Under the
        frame change U = exp(+i 2 pi t sum_k f_k S_z,k), H_rot = U H U^dag - F,
        a component with charges s_k picks up exp(+i 2 pi t sum_k s_k f_k)
        (tests/test_math_dynamics.py and test_math_algebra.py). The components sum
        back to the original operator, and the component with charges -s is
        the adjoint of the one with charges s.
        """
        comps: dict[tuple[tuple[int, int], ...], PauliSum] = {}
        for key, coeff in self.terms.items():
            transverse = [(s, op) for s, op in key if op in "XY"]
            fixed = tuple((s, op) for s, op in key if op == "Z")
            if not transverse:
                comps.setdefault((), PauliSum())._add(key, coeff)
                continue
            for signs in itertools.product((1, -1), repeat=len(transverse)):
                part = PauliSum({fixed: coeff})
                for (site, op), sg in zip(transverse, signs):
                    w = 1.0 if op == "X" else (-1j if sg == 1 else 1j)
                    ladder = PauliSum({((site, "X"),): 0.5 * w, ((site, "Y"),): 0.5j * sg * w})
                    part = part * ladder
                charge = tuple((site, sg) for (site, _), sg in zip(transverse, signs))
                comps[charge] = comps.get(charge, PauliSum()) + part
        return {c: p.simplify() for c, p in comps.items() if len(p.simplify())}

    def charge_components(self) -> dict[int, PauliSum]:
        """Components P_m that change total S_z by m (sum of the per-site charges)."""
        out: dict[int, PauliSum] = {}
        for charge, part in self.ladder_components().items():
            m = sum(s for _, s in charge)
            out[m] = out.get(m, PauliSum()) + part
        return {m: p.simplify() for m, p in out.items() if len(p.simplify())}

    # -- compilation to matrices ------------------------------------------
    def to_sparse(self, n_sites: int) -> sp.csr_matrix:
        """Compile to a sparse matrix on ``n_sites`` spins (site 0 = most significant bit).

        Per site, bit 0 = |down> and bit 1 = |up>, so in that ordering
        sigma_z = diag(-1, 1) and sigma_y = [[0, i], [-i, 0]].
        """
        if self.max_site() >= n_sites:
            raise ValueError(f"operator acts on site {self.max_site()} but n_sites={n_sites}")
        dim = 1 << n_sites
        if not self.terms:
            return sp.csr_matrix((dim, dim), dtype=complex)
        idx = np.arange(dim, dtype=np.int64)
        rows, cols, vals = [], [], []
        for key, coeff in self.terms.items():
            flip = phase_mask = 0
            n_y = n_z = 0
            for site, op in key:
                bit = 1 << (n_sites - 1 - site)
                if op == "X":
                    flip |= bit
                elif op == "Y":
                    flip |= bit
                    phase_mask |= bit
                    n_y += 1
                else:
                    phase_mask |= bit
                    n_z += 1
            # with b = 1 for |up>:  Z|b> = -(-1)^b |b>,  Y|b> = -i (-1)^b |b xor 1>
            sign = 1 - 2 * (_popcount(idx & phase_mask) & 1)
            rows.append(idx ^ flip)
            cols.append(idx)
            vals.append(coeff * ((-1j) ** n_y) * ((-1) ** n_z) * sign)
        mat = sp.coo_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(dim, dim),
        ).tocsr()
        mat.sum_duplicates()
        mat.eliminate_zeros()
        return mat

    def to_dense(self, n_sites: int) -> np.ndarray:
        return self.to_sparse(n_sites).toarray()


# -- common spin operators (S = sigma / 2) ----------------------------------

def spin_op(site: int, axis: str) -> PauliSum:
    """Spin-1/2 operator S_axis on ``site``."""
    return PauliSum.single(site, axis, 0.5)


def total_sz(n_sites: int) -> PauliSum:
    return sum((spin_op(k, "Z") for k in range(n_sites)), PauliSum())


def exchange_operator(i: int, j: int) -> PauliSum:
    """S_i . S_j - 1/4: singlet at -1, triplets at 0."""
    return PauliSum({
        ((i, "X"), (j, "X")): 0.25,
        ((i, "Y"), (j, "Y")): 0.25,
        ((i, "Z"), (j, "Z")): 0.25,
        (): -0.25,
    })


def dm_operator(i: int, j: int, d: Iterable[float]) -> PauliSum:
    """Dzyaloshinskii-Moriya term D . (S_i x S_j)."""
    dx, dy, dz = (float(v) for v in d)
    terms = {
        ((i, "Y"), (j, "Z")): 0.25 * dx, ((i, "Z"), (j, "Y")): -0.25 * dx,
        ((i, "Z"), (j, "X")): 0.25 * dy, ((i, "X"), (j, "Z")): -0.25 * dy,
        ((i, "X"), (j, "Y")): 0.25 * dz, ((i, "Y"), (j, "X")): -0.25 * dz,
    }
    return PauliSum(terms).simplify()
