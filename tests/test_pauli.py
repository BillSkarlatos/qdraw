import itertools
from functools import reduce

import numpy as np
import pytest

from qdraw.pauli import PauliSum, dm_operator, exchange_operator, make_key, total_sz

# spin Pauli matrices in the computational ordering (|down>, |up>)
P = {"I": np.eye(2), "X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, 1j], [-1j, 0]]),
     "Z": np.diag([-1.0, 1.0])}


def kron_string(label: str) -> np.ndarray:
    return reduce(np.kron, [P[c] for c in label])


def test_single_site_products():
    x, y, z = (PauliSum.single(0, a) for a in "XYZ")
    assert (x * y).approx_equal(1j * z)
    assert (y * z).approx_equal(1j * x)
    assert (z * x).approx_equal(1j * y)
    assert (x * x).approx_equal(PauliSum.identity())


@pytest.mark.parametrize("label", ["".join(p) for p in itertools.product("IXYZ", repeat=3)])
def test_matrix_matches_kron(label):
    ps = PauliSum({tuple((k, c) for k, c in enumerate(label)): 1.0})
    assert np.allclose(ps.to_dense(3), kron_string(label))


def test_sum_and_product_compile_consistently():
    rng = np.random.default_rng(1)
    labels = ["".join(rng.choice(list("IXYZ"), 4)) for _ in range(6)]
    a = sum((PauliSum({tuple(enumerate(l)): rng.normal()}) for l in labels[:3]), PauliSum())
    b = sum((PauliSum({tuple(enumerate(l)): rng.normal()}) for l in labels[3:]), PauliSum())
    assert np.allclose((a * b).to_dense(4), a.to_dense(4) @ b.to_dense(4))


def test_invalid_keys():
    with pytest.raises(ValueError):
        make_key({0: "Q"})
    with pytest.raises(ValueError):
        make_key([(0, "X"), (0, "Z")])


def test_charge_components_sum_and_commutator():
    rng = np.random.default_rng(7)
    n = 3
    op = PauliSum()
    for label in itertools.product("IXYZ", repeat=n):
        op = op + PauliSum({tuple(enumerate(label)): rng.normal()})
    comps = op.charge_components()
    assert sum(comps.values(), PauliSum()).approx_equal(op, 1e-12)
    sz = total_sz(n).to_dense(n)
    for m, pm in comps.items():
        mat = pm.to_dense(n)
        assert np.allclose(sz @ mat - mat @ sz, m * mat)
        if -m in comps:
            assert np.allclose(comps[-m].to_dense(n), mat.conj().T)


def test_exchange_spectrum_and_dm_hermitian():
    e = np.linalg.eigvalsh(exchange_operator(0, 1).to_dense(2))
    assert np.allclose(e, [-1, 0, 0, 0])
    assert dm_operator(0, 1, (0.3, -0.2, 0.5)).is_hermitian()
