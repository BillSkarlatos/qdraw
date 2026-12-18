"""Lattice-protein folding by quantum annealing (gui/lattice_protein_folding.qdraw.json).

HP model (Lau & Dill 1989) for HPPHPPH on the square lattice. One dot per turn: z = +1 turns
left, z = -1 right, first bond along +x, turns of +-90 degrees only. Then a contact between
beads i and i+3 is a U-turn, (1 + z_{i+1} z_{i+2})/2, and the only possible clash (up to 8
beads) is a closed square, (1 + z_{i+1} z_{i+2})(1 + z_{i+2} z_{i+3})/4: the energy is two-body.

The script checks the encoding against the geometry of all 32 walks, reads the Ising
coefficients off a Walsh transform, and anneals them on five dots with QDraw: drives ramp
down while exchange (acting as J Sz Sz across a large Zeeman gradient) ramps up.
Writes lattice_protein_folding.png.
"""

import itertools
from pathlib import Path

import numpy as np

import qdraw as qd
from qdraw import observables as ob

HERE = Path(__file__).parent
SEQ, EPS, LAM = "HPPHPPH", 1.0, 3.0               # contact energy and clash penalty (units of u)
N, n = len(SEQ), len(SEQ) - 2                      # beads, turns
U, A, DELTA = 2.5e-3, 10e-3, -5e-3                 # GHz: energy unit, drive, bias on the first turn


def walk(z):
    pos, d = [0j, 1 + 0j], 1 + 0j
    for t in z:
        d *= 1j if t > 0 else -1j
        pos.append(pos[-1] + d)
    return pos


def geometry(z):
    pos = walk(z)
    clashes = sum(pos[i] == pos[j] for i, j in itertools.combinations(range(N), 2))
    contacts = sum(abs(pos[i] - pos[j]) == 1 for i, j in itertools.combinations(range(N), 2)
                   if j > i + 1 and SEQ[i] == SEQ[j] == "H")
    return clashes, contacts


def energy(z):
    z = (None, *z)                                 # z[k] = turn at bead k
    contact = lambda i: (1 + z[i + 1] * z[i + 2]) / 2
    clash = lambda i: (1 + z[i + 1] * z[i + 2]) * (1 + z[i + 2] * z[i + 3]) / 4
    pairs = [i for i in range(N - 3) if SEQ[i] == SEQ[i + 3] == "H"]
    return -EPS * sum(map(contact, pairs)) + LAM * sum(map(clash, range(N - 4)))


Z = np.array(list(itertools.product([1, -1], repeat=n)))
E = np.array([energy(z) for z in Z])
for z, e in zip(Z, E):
    clashes, contacts = geometry(z)
    assert clashes or e == -EPS * contacts          # the formula is the HP energy of every valid fold
coef = {S: np.mean(E * Z[:, list(S)].prod(axis=1)) for k in range(1, n + 1) for S in itertools.combinations(range(n), k)}
coef = {S: c for S, c in coef.items() if abs(c) > 1e-12}
assert all(len(S) == 2 for S in coef)              # two-body only
best = Z[np.argsort(E)[:2]]
print("ground states:", ["".join("L" if t > 0 else "R" for t in z) for z in best], "E =", E.min())
print("Ising terms c_ij z_i z_j:", {f"t{i + 1}-t{j + 1}": float(c) for (i, j), c in coef.items()})

ids = [f"t{k + 1}" for k in range(n)]
xy = {d: (100 * k, -73 if k % 2 else 100) for k, d in enumerate(ids)}
DEV = qd.lattice.from_edges(xy, [(ids[i], ids[j]) for i, j in coef], 0.0, magnetic_field=(0, 0, 0.3))
for k, dot in enumerate(DEV.dots):
    dot.local_field = (0, 0, (-10 + 5 * k) * 1e-3)    # 5 mT steps: 140 MHz between neighbours
LARMOR = dict(zip(ids, DEV.larmor_frequencies()))
TARGET = ob.projector({d: "u" if t > 0 else "d" for d, t in zip(ids, best[0] if best[0][0] > 0 else best[1])}, name="fold")


def anneal(T: float) -> float:
    sch = qd.Schedule()
    for d in ids:
        sch.add(qd.Drive({d: 1.0}, LARMOR[d], [qd.Ramp(T, A, 0.0)]))
    for (i, j), c in coef.items():
        sch.add(qd.ExchangePulse((ids[i], ids[j]), [qd.Ramp(T, 0.0, 4 * U * c)]))
    sch.add(qd.Detuning(ids[0], [qd.Ramp(T, 0.0, DELTA)]))
    sim = qd.Simulation(DEV, qd.ProductState("-" * n), [0.0, T], sch, observables=[TARGET],
                        frame=qd.RotatingFrame(float(np.mean(DEV.larmor_frequencies()))))
    return float(qd.simulate(sim)["fold"][-1])


def spectrum(s):                                   # the qubit-frame model: (1-s) A sum Sx + s (sum J Sz Sz + delta Sz)
    sx, sz = np.array([[0, 1], [1, 0]]) / 2, np.diag([-0.5, 0.5])
    one = lambda o, k: np.kron(np.kron(np.eye(2 ** k), o), np.eye(2 ** (n - k - 1)))
    Hp = sum(4 * U * c * one(sz, i) @ one(sz, j) for (i, j), c in coef.items()) + DELTA * one(sz, 0)
    return np.linalg.eigvalsh((1 - s) * A * sum(one(sx, k) for k in range(n)) + s * Hp)


s = np.linspace(0, 1, 201)
levels = np.array([spectrum(x)[:6] for x in s]) * 1e3          # MHz
gap = levels[:, 1] - levels[:, 0]
print(f"minimum gap {gap.min():.2f} MHz at s = {s[gap.argmin()]:.2f}")
ramps = [250, 500, 1000, 1500, 2500]
success = [anneal(T) for T in ramps]
for T, p in zip(ramps, success):
    print(f"T = {T:5d} ns   P(fold) = {p:.3f}")

try:
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed; skipping the figure")
else:
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 3.8), constrained_layout=True)
    pos = walk(best[0] if best[0][0] > 0 else best[1])
    a.plot([p.real for p in pos], [p.imag for p in pos], "-", color="gray", lw=2, zorder=1)
    for k, (p, kind) in enumerate(zip(pos, SEQ)):
        a.scatter(p.real, p.imag, s=380, color="C3" if kind == "H" else "C0", zorder=2)
        a.text(p.real, p.imag, f"{kind}{k}", ha="center", va="center", color="white", fontsize=8, zorder=3)
    for i, j in itertools.combinations(range(N), 2):
        if j > i + 1 and SEQ[i] == SEQ[j] == "H" and abs(pos[i] - pos[j]) == 1:
            a.plot([pos[i].real, pos[j].real], [pos[i].imag, pos[j].imag], ":", color="C3", lw=2, zorder=1)
    a.set(title="ground state LLRLL: 2 H–H contacts", aspect="equal", xlim=(-1.7, 1.7), ylim=(-0.6, 2.6))
    a.set_xticks([]), a.set_yticks([])
    b.plot(s, levels - levels[:, :1], color="C0", lw=1)
    b.annotate(f"min gap {gap.min():.1f} MHz", (s[gap.argmin()], gap.min()), (0.2, 10.5), arrowprops={"arrowstyle": "->"})
    b.set(xlabel="s = t / T", ylabel="E − E$_0$ (MHz)", title="lowest levels during the anneal", ylim=(0, 12))
    c.plot(ramps, success, "o-", color="C3")
    c.set(xlabel="anneal time T (ns)", ylabel="P(fold)", title="success probability", ylim=(0, 1.05))
    fig.savefig(HERE / "lattice_protein_folding.png", dpi=150)
    print("saved lattice_protein_folding.png")
