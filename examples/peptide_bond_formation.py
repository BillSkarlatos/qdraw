"""Peptide bond formation as a valence-bond toy model (gui/peptide_bond_formation.qdraw.json).

R-COOH + H2N-R' -> R-CO-NH-R' + H2O breaks C-OH and N-H and forms C-N and O-H. Four dots
carry the bonding electrons; a covalent bond is a spin singlet (Heitler-London). Exchange ramps
J_b(1 - s) on the old bonds and J_b s on the new ones, s = t/T, hand the singlets over.

Checks the analytic results quoted in the editor file's notes:
  ground energy  E0(s) = -J_b [1 + sqrt(1 - 3 s (1 - s))], a barrier of J_b/2 at s = 1/2;
  final P_S(N-C) = 1/4 for a sudden ramp, -> 1 for T >> 1/J_b.
Writes peptide_bond_formation.png.
"""

from pathlib import Path

import numpy as np

import qdraw as qd
from qdraw import observables as ob
from qdraw.pauli import exchange_operator

HERE = Path(__file__).parent
JB = 0.02                                         # bond exchange, GHz
POS = {"C": (0, 0), "O": (200, 0), "H": (200, 200), "N": (0, 200)}
BREAK, FORM = [("C", "O"), ("H", "N")], [("N", "C"), ("O", "H")]
DEV = qd.lattice.from_edges(POS, BREAK + FORM, 0.0, magnetic_field=(0, 0, 0.3))


def reaction(T: float, points: int = 201) -> qd.Result:
    sch = qd.Schedule()
    for pair in BREAK:
        sch.add(qd.ExchangePulse(pair, [qd.Ramp(T, JB, 0.0)]))
    for pair in FORM:
        sch.add(qd.ExchangePulse(pair, [qd.Ramp(T, 0.0, JB)]))
    obs = [ob.singlet_probability(a, b, name=f"{a}-{b}") for a, b in BREAK + FORM]
    sim = qd.Simulation(DEV, qd.SingletPairs(BREAK), np.linspace(0, T, points), sch,
                        frame=qd.RotatingFrame(float(np.mean(DEV.larmor_frequencies()))), observables=obs)
    return qd.simulate(sim)


def ground_energy(s: float) -> float:
    ex = {p: exchange_operator(DEV.index(p[0]), DEV.index(p[1])).to_dense(4) for p in BREAK + FORM}
    H = JB * (1 - s) * sum(ex[p] for p in BREAK) + JB * s * sum(ex[p] for p in FORM)
    return float(np.linalg.eigvalsh(H)[0])


s = np.linspace(0, 1, 41)
E0 = np.array([ground_energy(x) for x in s]) / JB
E0_formula = -(1 + np.sqrt(1 - 3 * s * (1 - s)))
print(f"E0(s): largest deviation from the formula {np.max(np.abs(E0 - E0_formula)):.1e} J_b; "
      f"barrier {E0[20] - E0[0]:.4f} J_b")

ramps = np.geomspace(0.5, 500, 19)                 # ramp time T, ns
final = np.array([reaction(T, 2)["N-C"][-1] for T in ramps])
print("T (ns)   P_S(N-C) at the end")
for T, p in zip(ramps, final):
    print(f"{T:7.1f}   {p:.4f}")
assert abs(final[0] - 0.25) < 0.01 and final[-1] > 0.999

slow, fast = reaction(200.0), reaction(2.0)

try:
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed; skipping the figure")
else:
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 3.6), constrained_layout=True)
    for res, style in ((slow, "-"), (fast, "--")):
        x = np.asarray(res.times) / res.times[-1]
        a.plot(x, res["C-O"], style, color="C0", label="breaking: C–O, H–N" if res is slow else None)
        a.plot(x, res["N-C"], style, color="C1", label="forming: N–C, O–H" if res is slow else None)
    a.text(0.97, 0.06, "solid: T = 200 ns\ndashed: T = 2 ns", ha="right", fontsize=8)
    a.set(xlabel="s = t / T", ylabel="singlet probability", title="bonds during the ramp", ylim=(0, 1.05))
    a.legend(fontsize=8, loc="center left", bbox_to_anchor=(0.0, 0.66))
    b.semilogx(ramps, final, "o-", color="C1")
    b.axhline(0.25, color="gray", lw=0.8, ls=":")
    b.axvline(1 / JB, color="gray", lw=0.8, ls=":")
    b.text(1 / JB * 1.1, 0.3, r"$1/J_b$", color="gray")
    b.set(xlabel="ramp time T (ns)", ylabel="$P_S$(N–C) at the end", title="sudden 1/4 → adiabatic 1", ylim=(0, 1.05))
    c.plot(s, E0_formula, color="C2", label=r"$-[1+\sqrt{1-3s(1-s)}]$")
    c.plot(s[::4], E0[::4], "o", color="C2", mfc="none", label="exact diagonalization")
    c.axhline(-2, color="gray", lw=0.8, ls=":")
    c.annotate("", (0.5, -1.5), (0.5, -2.0), arrowprops={"arrowstyle": "<->"})
    c.text(0.52, -1.75, "barrier $J_b/2$", va="center")
    c.set(xlabel="s", ylabel=r"$E_0 / J_b$", title="ground energy along the path", ylim=(-2.05, -1.3))
    c.legend(fontsize=8, loc="upper center", ncol=2)
    fig.savefig(HERE / "peptide_bond_formation.png", dpi=150)
    print("saved peptide_bond_formation.png")
