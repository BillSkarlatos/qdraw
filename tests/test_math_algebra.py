"""The algebra behind QDraw, checked as mathematics.

Operators against matrices built with numpy, encodings against their defining quantum numbers,
gates against the OpenQASM definitions, decompositions by multiplying them back out, and the stored
exchange-only CZ through its local invariants. Nothing here runs a time evolution.
"""

import itertools
import math
from functools import reduce

import numpy as np
import pytest
from scipy.linalg import expm

import qdraw as qd
from qdraw import circuits as C
from qdraw.encodings import get_encoding, total_spin_squared
from qdraw.pauli import PauliSum, dm_operator, exchange_operator, make_key, multiply_keys, spin_op, total_sz

I2 = np.eye(2)
SIG = {"X": np.array([[0, 1], [1, 0]], complex), "Y": np.array([[0, 1j], [-1j, 0]], complex),
       "Z": np.diag([-1.0, 1.0]).astype(complex)}           # basis order (|down>, |up>), sigma_z|up> = +|up>
EPS = {("X", "Y"): ("Z", 1), ("Y", "Z"): ("X", 1), ("Z", "X"): ("Y", 1),
       ("Y", "X"): ("Z", -1), ("Z", "Y"): ("X", -1), ("X", "Z"): ("Y", -1)}
RNG = np.random.default_rng(20261221)


def kron(*ops):
    return reduce(np.kron, ops)


def embed(op, k, n):
    return kron(*[op if j == k else I2 for j in range(n)])


def random_sum(n, terms, rng):
    out = PauliSum()
    for _ in range(terms):
        ops = {s: rng.choice(list("IXYZ")) for s in range(n)}
        out = out + PauliSum({make_key(ops): complex(rng.normal(), rng.normal())})
    return out


def dense(op, n):
    """Independent dense matrix of a PauliSum: Kronecker products of the sigma matrices above."""
    out = np.zeros((2 ** n, 2 ** n), complex)
    for key, c in op.terms.items():
        d = dict(key)
        out += c * kron(*[SIG[d[s]] if s in d else I2 for s in range(n)])
    return out


def unitary_up_to_phase(a, b, tol=1e-10):
    ph = np.vdot(b.ravel(), a.ravel())
    return abs(abs(ph) - a.shape[0]) < tol * a.shape[0] and np.allclose(a, ph / abs(ph) * b, atol=tol)


def random_u2(rng):
    z = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / abs(np.diag(r)))


# -- Pauli algebra --------------------------------------------------------------------------------

def test_single_site_products_follow_sigma_a_sigma_b():
    """sigma_a sigma_b = delta_ab + i eps_abc sigma_c, and every product table entry matches the matrices."""
    for a, b in itertools.product("XYZ", repeat=2):
        phase, key = multiply_keys(make_key({0: a}), make_key({0: b}))
        if a == b:
            assert key == () and phase == 1
        else:
            c, sign = EPS[(a, b)]
            assert key == make_key({0: c}) and phase == pytest.approx(1j * sign)
        expected = SIG[a] @ SIG[b]
        got = phase * (SIG[dict(key)[0]] if key else I2)
        assert np.allclose(got, expected)


@pytest.mark.parametrize("seed", range(4))
def test_pauli_sums_are_a_matrix_algebra(seed):
    """to_dense is a *-homomorphism: sums, products, scalars and adjoints map to their matrices,
    and to_dense / to_sparse agree with an independent Kronecker build (site 0 leftmost)."""
    rng = np.random.default_rng(seed)
    n = 3
    a, b = random_sum(n, 6, rng), random_sum(n, 5, rng)
    da, db = dense(a, n), dense(b, n)
    assert np.allclose(a.to_dense(n), da) and np.allclose(a.to_sparse(n).toarray(), da)
    assert np.allclose((a + b).to_dense(n), da + db)
    assert np.allclose((a * b).to_dense(n), da @ db)
    assert np.allclose((b * a).to_dense(n), db @ da)
    assert np.allclose(((2 - 3j) * a).to_dense(n), (2 - 3j) * da)
    assert np.allclose(a.adjoint().to_dense(n), da.conj().T)
    assert (a + a.adjoint()).is_hermitian() and np.allclose(((a * b) * a).to_dense(n), (a * (b * a)).to_dense(n))


def test_spin_operators_satisfy_su2():
    """[S_a, S_b] = i eps_abc S_c on one site, S^2 = 3/4, and operators on different sites commute."""
    s = {a: spin_op(0, a) for a in "XYZ"}
    for (a, b), (c, sign) in EPS.items():
        comm = s[a] * s[b] - s[b] * s[a]
        assert comm.approx_equal(1j * sign * s[c])
    assert (s["X"] * s["X"] + s["Y"] * s["Y"] + s["Z"] * s["Z"]).approx_equal(PauliSum.identity(0.75))
    for a, b in itertools.product("XYZ", repeat=2):
        x, y = spin_op(0, a), spin_op(1, b)
        assert (x * y - y * x).simplify().approx_equal(PauliSum())
    assert np.allclose(spin_op(0, "Z").to_dense(2), np.kron(SIG["Z"] / 2, I2))       # site 0 = leftmost factor
    assert np.allclose(total_sz(3).to_dense(3), sum(embed(SIG["Z"] / 2, k, 3) for k in range(3)))


@pytest.mark.parametrize("seed", range(3))
def test_ladder_components_rotate_at_their_charge_frequency(seed):
    """Each component P with per-site charges s_k satisfies [sum_k f_k S_z,k, P] = (sum_k s_k f_k) P, the
    components sum back to the operator, and the component of charge -s is the adjoint of that of +s.
    This is what makes U P U^dag = exp(2 pi i nu t) P with U = exp(2 pi i t sum f S_z)."""
    rng = np.random.default_rng(seed)
    n = 3
    op = random_sum(n, 8, rng)
    op = op + op.adjoint()
    f = rng.normal(size=n)
    fz = sum((f[k] * spin_op(k, "Z") for k in range(n)), PauliSum()).to_dense(n)
    comps = op.ladder_components()
    assert np.allclose(sum(c.to_dense(n) for c in comps.values()), op.to_dense(n))
    for charge, part in comps.items():
        nu = sum(s * f[site] for site, s in charge)
        p = part.to_dense(n)
        assert np.allclose(fz @ p - p @ fz, nu * p, atol=1e-12)
        neg = tuple((site, -s) for site, s in charge)
        assert np.allclose(comps[neg].to_dense(n), p.conj().T)
    sz = total_sz(n).to_dense(n)
    for m, part in op.charge_components().items():
        p = part.to_dense(n)
        assert np.allclose(sz @ p - p @ sz, m * p, atol=1e-12)


# -- exchange and Dzyaloshinskii-Moriya ------------------------------------------------------------

def test_exchange_operator_is_half_swap_minus_one():
    """S_i.S_j - 1/4 = (P_swap - 1)/2: minus the singlet projector."""
    n = 3
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        swap = np.zeros((8, 8))
        for idx in range(8):
            bits = [(idx >> (n - 1 - k)) & 1 for k in range(n)]
            bits[i], bits[j] = bits[j], bits[i]
            swap[int("".join(map(str, bits)), 2), idx] = 1
        assert np.allclose(exchange_operator(i, j).to_dense(n), (swap - np.eye(8)) / 2)
        ex = exchange_operator(i, j).to_dense(n)
        assert np.allclose(ex @ ex, -ex)                                   # -P_singlet is minus a projector
        assert np.trace(ex).real == pytest.approx(-2.0)                    # one singlet per state of the third spin


@pytest.mark.parametrize("seed", range(3))
def test_dm_operator_and_two_spin_spectrum(seed):
    """D.(S_1 x S_2) built from the cross product of the matrices; it is antisymmetric in the pair and
    Hermitian, and J(S.S - 1/4) + D.(S_1 x S_2) has spectrum {0, 0, -J/2 +- sqrt(J^2 + |D|^2)/2}
    for any direction of D (the isotropic part is rotation invariant)."""
    rng = np.random.default_rng(seed)
    d, J = rng.normal(size=3), abs(rng.normal())
    s1 = [embed(SIG[a] / 2, 0, 2) for a in "XYZ"]
    s2 = [embed(SIG[a] / 2, 1, 2) for a in "XYZ"]
    cross = [s1[1] @ s2[2] - s1[2] @ s2[1], s1[2] @ s2[0] - s1[0] @ s2[2], s1[0] @ s2[1] - s1[1] @ s2[0]]
    dm = dm_operator(0, 1, d).to_dense(2)
    assert np.allclose(dm, sum(c * x for c, x in zip(d, cross)))
    assert np.allclose(dm_operator(1, 0, d).to_dense(2), -dm)
    assert np.allclose(dm, dm.conj().T)
    h = J * exchange_operator(0, 1).to_dense(2) + dm
    r = math.hypot(J, np.linalg.norm(d))
    assert np.allclose(np.linalg.eigvalsh(h), sorted([0.0, 0.0, -J / 2 - r / 2, -J / 2 + r / 2]))


# -- states and encodings -------------------------------------------------------------------------

def spin_squared(sites, n):
    s = [sum(embed(SIG[a] / 2, k, n) for k in sites) for a in "XYZ"]
    return sum(x @ x for x in s)


def test_encodings_have_their_defining_quantum_numbers():
    """LD: |0> = |down>. ST: S and T0 (S^2 = 0 and 2, S_z = 0). EO (gauge S_z = -1/2): both states have
    total S = 1/2; |0> has S_12 = 0, |1> has S_12 = 1 - the definition in physics.md."""
    ld = get_encoding("ld").logical()
    assert np.allclose(ld, np.eye(2))
    st = get_encoding("st").logical()
    s2 = spin_squared((0, 1), 2)
    sz2 = sum(embed(SIG["Z"] / 2, k, 2) for k in range(2))
    for col, s in ((0, 0), (1, 1)):
        v = st[:, col]
        assert np.allclose(s2 @ v, s * (s + 1) * v) and np.allclose(sz2 @ v, 0)
    assert st[2, 0] == pytest.approx(1 / math.sqrt(2)) and st[1, 0] == pytest.approx(-1 / math.sqrt(2))  # (|ud>-|du>)/sqrt2
    eo = get_encoding("eo").logical()
    s_tot, s_12 = spin_squared((0, 1, 2), 3), spin_squared((0, 1), 3)
    sz3 = sum(embed(SIG["Z"] / 2, k, 3) for k in range(3))
    assert np.allclose(total_spin_squared(3), s_tot)
    for col, s12 in ((0, 0), (1, 1)):
        v = eo[:, col]
        assert np.allclose(s_tot @ v, 0.75 * v)
        assert np.allclose(sz3 @ v, -0.5 * v)
        assert np.allclose(s_12 @ v, s12 * (s12 + 1) * v)
    for name in ("ld", "st", "eo"):
        e = get_encoding(name).logical()
        assert np.allclose(e.conj().T @ e, np.eye(2))
        p = get_encoding(name).code_projector()
        assert np.allclose(p @ p, p) and np.trace(p).real == pytest.approx(2)
        g = random_u2(RNG)
        u = get_encoding(name).embed(g)
        assert np.allclose(u.conj().T @ u, np.eye(u.shape[0]))           # unitary
        assert np.allclose(e.conj().T @ u @ e, g)                          # acts as g on the code space
        assert np.allclose(u @ (np.eye(u.shape[0]) - p), np.eye(u.shape[0]) - p)   # identity elsewhere


def test_exchange_only_axes_are_120_degrees_apart():
    """On the EO code space, S_i.S_j - 1/4 is minus the projector onto the pair's singlet. For (1,2) that
    is |0>; for (2,3) a state with |<0|s>|^2 = 1/4, i.e. a Bloch axis at 120 degrees."""
    gens = get_encoding("eo").generators()
    for p, m in gens.items():
        assert np.allclose(m @ m, -m) and np.trace(m).real == pytest.approx(-1)   # -(rank-1 projector)
    assert np.allclose(gens[(0, 1)], np.diag([-1, 0]))
    proj = -gens[(1, 2)]
    assert proj[0, 0].real == pytest.approx(0.25)
    n1 = np.real([np.trace(proj @ SIG[a]) for a in "XYZ"])                  # Bloch vectors of the two singlets
    n0 = np.array([0, 0, -1.0])                                             # |0> is the first basis vector
    assert np.degrees(np.arccos(n0 @ n1)) == pytest.approx(120.0)


@pytest.mark.parametrize("name", ["ld", "st"])
def test_virtual_z_is_rz_in_native_coordinates(name):
    enc = get_encoding(name)
    theta = 0.731
    d = enc.virtual_z_diag(theta)
    w = enc.native()
    assert np.allclose(w.conj().T @ np.diag(d) @ w, C.rz(theta))


def test_product_and_singlet_states():
    dev = qd.lattice.chain(3)
    for ch, (a, comp) in {"u": ("Z", 1), "d": ("Z", -1), "+": ("X", 1), "-": ("X", -1), "r": ("Y", 1), "l": ("Y", -1)}.items():
        v = qd.ProductState(ch + "dd").vector(dev)
        assert np.vdot(v, embed(SIG[a], 0, 3) @ v).real == pytest.approx(comp)
    v = qd.SingletPairs([("d0", "d2")], others="u").vector(dev)
    assert np.linalg.norm(v) == pytest.approx(1)
    assert np.vdot(v, spin_squared((0, 2), 3) @ v).real == pytest.approx(0, abs=1e-12)    # S = 0 on the pair
    assert np.vdot(v, embed(SIG["Z"], 1, 3) @ v).real == pytest.approx(1)                 # the other dot is up


# -- gates ----------------------------------------------------------------------------------------

def test_gate_matrices_follow_the_openqasm_definitions():
    """rx, ry, rz = exp(-i theta sigma/2); U(theta, phi, lam) = e^{i(phi+lam)/2} RZ(phi) RY(theta) RZ(lam)
    (OpenQASM 3); p(lam) = diag(1, e^{i lam}); h, s, t, sx and their identities."""
    pauli = {"X": np.array([[0, 1], [1, 0]]), "Y": np.array([[0, -1j], [1j, 0]]), "Z": np.diag([1, -1])}   # logical
    for th in (0.3, -1.2, 2.9):
        assert np.allclose(C.rx(th), expm(-0.5j * th * pauli["X"]))
        assert np.allclose(C.ry(th), expm(-0.5j * th * pauli["Y"]))
        assert np.allclose(C.rz(th), expm(-0.5j * th * pauli["Z"]))
        assert np.allclose(C.phase(th), np.diag([1, np.exp(1j * th)]))
    for th, ph, lam in RNG.uniform(-math.pi, math.pi, size=(5, 3)):
        assert np.allclose(C.u3(th, ph, lam), np.exp(0.5j * (ph + lam)) * C.rz(ph) @ C.ry(th) @ C.rz(lam))
    g = {k: v[1]() for k, v in C.SINGLE_QUBIT.items() if v[0] == 0}
    assert np.allclose(g["sx"] @ g["sx"], g["x"]) and np.allclose(g["sxdg"], g["sx"].conj().T)
    assert np.allclose(g["s"] @ g["s"], g["z"]) and np.allclose(g["t"] @ g["t"], g["s"])
    assert np.allclose(g["s"] @ g["sdg"], I2) and np.allclose(g["tdg"], g["t"].conj().T)
    assert np.allclose(g["h"] @ pauli["X"] @ g["h"], pauli["Z"]) and np.allclose(g["h"] @ g["h"], I2)
    assert np.allclose(g["y"], 1j * g["x"] @ g["z"])
    assert np.allclose(C.SINGLE_QUBIT["u2"][1](0.4, -0.9), C.u3(math.pi / 2, 0.4, -0.9))
    assert unitary_up_to_phase(C.rz(0.8), C.phase(0.8))


def lowered_unitary(qasm_ops, n=2):
    u = np.eye(2 ** n, dtype=complex)
    for op in C.lower(qasm_ops):
        if op.name == "u1q":
            m = kron(*[op.matrix if k == op.qubits[0] else I2 for k in range(n)])
        else:
            c, t = op.qubits
            m = np.eye(2 ** n, dtype=complex)
            for idx in range(2 ** n):
                if (idx >> (n - 1 - c)) & 1 and (idx >> (n - 1 - t)) & 1:
                    m[idx, idx] = np.exp(1j * op.params[0])
        u = m @ u
    return u


def test_two_qubit_gates_lower_to_cphase_correctly():
    """cx = (1 x H) CZ (1 x H), cy, swap and cp(lam) on qubit 0 = leftmost factor, as unitaries."""
    cx = np.eye(4)[[0, 1, 3, 2]]
    cy = np.block([[I2, np.zeros((2, 2))], [np.zeros((2, 2)), np.array([[0, -1j], [1j, 0]])]])
    swap = np.eye(4)[[0, 2, 1, 3]]
    Op = C.Op
    assert np.allclose(lowered_unitary([Op("cx", (0, 1))]), cx)
    assert np.allclose(lowered_unitary([Op("cx", (1, 0))]), swap @ cx @ swap)
    assert np.allclose(lowered_unitary([Op("cy", (0, 1))]), cy)
    assert np.allclose(lowered_unitary([Op("swap", (0, 1))]), swap)
    assert np.allclose(lowered_unitary([Op("cz", (0, 1))]), np.diag([1, 1, 1, -1]))
    assert np.allclose(lowered_unitary([Op("cp", (0, 1), (0.7,))]), C.cphase_matrix(0.7))


@pytest.mark.parametrize("lam", [0.3, math.pi / 2, 2.5, -1.1])
def test_eo_cphase_expansion_multiplies_to_cphase(lam):
    """cp(lam) from two CZs and single-qubit gates (used for EO qubits)."""
    ops = C._expand_eo_cphase([C.Op("cphase", (0, 1), (lam,))])
    u = np.eye(4, dtype=complex)
    for op in ops:
        m = kron(*[op.matrix if k == op.qubits[0] else I2 for k in range(2)]) if op.name == "u1q" \
            else C.cphase_matrix(op.params[0])
        u = m @ u
    assert unitary_up_to_phase(u, C.cphase_matrix(lam))


@pytest.mark.parametrize("seed", range(20))
def test_zyz_reconstructs_any_unitary(seed):
    u = random_u2(np.random.default_rng(seed))
    if seed == 0:
        u = np.diag([np.exp(0.3j), np.exp(-1.1j)])                         # gamma = 0
    if seed == 1:
        u = np.array([[0, np.exp(0.4j)], [np.exp(2.0j), 0]])               # gamma = pi
    beta, gamma, delta = C.zyz(u)
    assert 0 <= gamma <= math.pi + 1e-12
    assert unitary_up_to_phase(C.rz(beta) @ C.ry(gamma) @ C.rz(delta), u)


def test_exchange_pulse_closed_form():
    """exp(-2 pi i A (S.S - 1/4)) = 1 + (e^{2 pi i A} - 1) P_singlet, the form eo_sequence_unitary uses."""
    for a in (0.13, 0.5, 0.87):
        closed = C.eo_sequence_unitary([(0, 2)], [a], n=3)
        assert np.allclose(closed, expm(-2j * math.pi * a * exchange_operator(0, 2).to_dense(3)))


@pytest.mark.parametrize("seed", range(4))
def test_eo_single_qubit_sequences_multiply_to_the_target(seed):
    """Products of exchange pulses on (1,2) and (2,3), built on three spins and projected to the code space,
    equal the target up to phase; the code space is closed under them (no leakage)."""
    u = random_u2(np.random.default_rng(100 + seed))
    seq = C.eo_sequence(u)
    assert len(seq) <= 4
    full = C.eo_sequence_unitary([p for p, _ in seq], [a for _, a in seq], n=3)
    e = get_encoding("eo").logical()
    logical = e.conj().T @ full @ e
    assert np.allclose(logical.conj().T @ logical, I2, atol=1e-9)             # leakage-free
    assert unitary_up_to_phase(logical, u, tol=1e-8)


def makhlin_invariants(u):
    """Local invariants (G1, G2) of a two-qubit gate (Makhlin 2002), in the magic basis."""
    q = np.array([[1, 0, 0, 1j], [0, 1j, 1, 0], [0, 1j, -1, 0], [1, 0, 0, -1j]]) / math.sqrt(2)
    ub = q.conj().T @ u @ q
    m = ub.T @ ub
    det = np.linalg.det(u)
    g1 = np.trace(m) ** 2 / (16 * det)
    g2 = (np.trace(m) ** 2 - np.trace(m @ m)) / (4 * det)
    return g1, g2


def test_stored_exchange_only_cz_is_a_leakage_free_cz():
    """The stored 32-pulse sequence on a1 a2 a3 - b1 b2 b3: closed on the two-qubit code space, with the
    local invariants of CZ (G1 = 0, G2 = 1), and CZ = (A1 x B1)^dag U (A2 x B2)^dag up to phase."""
    pairs, areas, depth, a1, b1, a2, b2 = C.eo_cz_sequence()
    assert len(pairs) == 32 and len(areas) == 32
    e = get_encoding("eo").logical()
    code = np.kron(e, e)
    ul = code.conj().T @ C.eo_sequence_unitary(pairs, areas) @ code
    assert np.allclose(ul.conj().T @ ul, np.eye(4), atol=1e-9)
    g1, g2 = makhlin_invariants(ul)
    g1_cz, g2_cz = makhlin_invariants(np.diag([1, 1, 1, -1]).astype(complex))
    assert (g1_cz, g2_cz) == (pytest.approx(0), pytest.approx(1))
    assert abs(g1 - g1_cz) < 1e-7 and abs(g2 - g2_cz) < 1e-7
    cz = np.kron(a1, b1).conj().T @ ul @ np.kron(a2, b2).conj().T
    assert unitary_up_to_phase(cz, np.diag([1, 1, 1, -1]).astype(complex), tol=1e-7)


# -- figures of merit ---------------------------------------------------------------------------------

def test_fidelity_and_leakage_definitions():
    """F = |<ideal|psi>|^2 for vectors and <ideal|rho|ideal> for density matrices, after the pending
    virtual-Z phases (a diagonal unitary); leakage = 1 - Tr(P_code rho) over the circuit's qubits."""
    dev = qd.lattice.set_field_gradient(qd.lattice.chain(4, magnetic_field=(0, 0, 0.3)), (0, 0, 2e-4))
    sim = qd.Simulation.for_circuit(dev, "qubit[2] q; h q[0]; rz(0.7) q[1];", encoding="st", points=2)
    comp = sim.compiled()
    psi0 = sim.initial_vector(comp)
    ideal = comp.ideal_state(psi0, 4)
    u = comp.correct_state(np.ones(16, complex), dev)                     # the virtual phases as a diagonal
    assert np.allclose(abs(u), 1.0)
    exact = u.conj() * ideal                                               # the state the hardware should end in
    other = np.zeros(16, complex)
    other[0] = 1.0                                                         # |dddd>: both pairs leaked
    assert comp.fidelity(exact, psi0, dev) == pytest.approx(1.0)
    assert comp.fidelity(other, psi0, dev) == pytest.approx(0.0, abs=1e-15)
    for p in (0.25, 0.7):
        rho = p * np.outer(exact, exact.conj()) + (1 - p) * np.outer(other, other.conj())
        assert comp.fidelity(rho, psi0, dev) == pytest.approx(p)
        assert comp.leakage(rho, dev) == pytest.approx(1 - p)
    assert comp.leakage(exact, dev) == pytest.approx(0.0, abs=1e-12)
    assert comp.leakage(other, dev) == pytest.approx(1.0)
    rng = np.random.default_rng(3)
    psi = rng.normal(size=16) + 1j * rng.normal(size=16)
    psi /= np.linalg.norm(psi)
    assert comp.fidelity(psi, psi0, dev) == pytest.approx(abs(np.vdot(ideal, u * psi)) ** 2)


# -- lattice geometry ---------------------------------------------------------------------------------

def edge_lengths(dev):
    return [math.dist(dev.dot(a).position, dev.dot(b).position) for a, b in (c.dots for c in dev.couplings)]


@pytest.mark.parametrize("rows,cols", [(1, 5), (3, 4), (4, 4)])
def test_lattice_generators_have_the_right_graphs(rows, cols):
    sq = qd.lattice.square(rows, cols, spacing=80)
    assert len(sq.couplings) == rows * (cols - 1) + cols * (rows - 1)
    assert np.allclose(edge_lengths(sq), 80)
    tri = qd.lattice.triangular(rows, cols, spacing=80)
    assert len(tri.couplings) == rows * (cols - 1) + (rows - 1) * (2 * cols - 1)
    assert np.allclose(edge_lengths(tri), 80)                              # equilateral
    if rows > 2 and cols > 2:
        per = qd.lattice.square(rows, cols, periodic=True)
        assert len(per.couplings) == 2 * rows * cols
        assert all(sum(d.id in c.dots for c in per.couplings) == 4 for d in per.dots)   # torus: coordination 4
    ch = qd.lattice.chain(cols, spacing=50)
    assert len(ch.couplings) == cols - 1 and np.allclose(edge_lengths(ch), 50)
    if cols > 2:
        assert len(qd.lattice.chain(cols, periodic=True).couplings) == cols
    lad = qd.lattice.ladder(cols, J_leg=1.0, J_rung=2.0)
    assert len(lad.couplings) == 3 * cols - 2
    assert sum(c.J == 2.0 for c in lad.couplings) == cols
