"""Neel-state quench in an 8-dot Heisenberg chain.

Three cases, same pipeline:
  1. uniform field: exchange redistributes the staggered magnetization;
  2. micromagnet gradient (~50 MHz per site): flip-flops are suppressed;
  3. uniform field plus quasi-static frequency noise (T2* = 300 ns).

Writes heisenberg_chain_quench.png and the IR of case 3 as JSON.
"""

from pathlib import Path

import numpy as np

import qdraw as ds
from qdraw import observables as ob

HERE = Path(__file__).parent
N, J, FIELD = 8, 0.01, 0.2          # sites, exchange (GHz), field (T)
times = np.linspace(0, 300, 151)    # ns
NOTES = [   # editor notes (LaTeX between $...$), saved in layout.gui.notes
    {"text": ("Néel quench on 8 dots, $J = 10$ MHz, with quasi-static noise ($T_2^* = 300$ ns). The "
              "script also runs a uniform field and a 50 MHz/site gradient "
              "(heisenberg_chain_quench.png)."),
     "position": [120, -220], "targets": []},
    {"text": ("A gradient $\\Delta E_z \\gg J$ makes the flip-flop $\\tfrac J2(S_i^+S_j^- + "
              "\\mathrm{h.c.})$ off-resonant. What is left is the Ising part $J S^z_iS^z_j$, and the "
              "Néel state freezes."),
     "position": [380, 80], "targets": [["d3", "d4"]]},
    {"text": ("Exchange and the noise (random $S^z$ fields) both conserve $S^z_{\\rm tot}$, so it "
              "stays 0; the script prints the largest deviation."),
     "position": [-140, 80], "targets": ["d0", "d1"]},
]


def chain(gradient: float = 0.0) -> ds.Device:
    dev = ds.lattice.chain(N, J=J, magnetic_field=(0, 0, FIELD))
    return ds.lattice.set_field_gradient(dev, (0, 0, gradient))


def simulation(dev: ds.Device, noise: ds.NoiseModel | None = None) -> ds.Simulation:
    f_ref = float(np.mean(dev.larmor_frequencies()))
    return ds.Simulation(
        device=dev,
        initial_state=ds.ProductState("ud" * (N // 2)),
        times=times,
        noise=noise or ds.NoiseModel(),
        frame=ds.RotatingFrame(f_ref),
        observables=[ob.spin(d) for d in dev.dot_ids] + [ob.total_spin_z(dev)],
    )


cases = {
    "uniform field": simulation(chain()),
    "50 MHz/site gradient": simulation(chain(gradient=1.8e-5)),
    "uniform + quasi-static noise": simulation(
        chain(), ds.NoiseModel([ds.QuasiStaticFrequency.from_t2star(300.0)], realizations=200, seed=1)),
}

results = {}
for name, sim in cases.items():
    res = ds.simulate(sim)
    results[name] = res
    drift = np.max(np.abs(res["sz_total"]))
    print(f"{name:30s} realizations={res.metadata['n_realizations']:4d} "
          f"wall={res.metadata['wall_time_s']:.2f}s  max|Sz_total|={drift:.1e}")

cases["uniform + quasi-static noise"].layout = {"gui": {"notes": NOTES}}
cases["uniform + quasi-static noise"].to_json(HERE / "heisenberg_chain_quench.json")

try:
    import matplotlib.pyplot as plt
except ImportError:
    print("matplotlib not installed; skipping the figure")
else:
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), sharey=True, constrained_layout=True)
    for ax, (name, res) in zip(axes, results.items()):
        sz = np.array([res[f"sz[d{k}]"] for k in range(N)])
        im = ax.imshow(sz, aspect="auto", origin="lower", cmap="RdBu_r", vmin=-0.5, vmax=0.5,
                       extent=(times[0], times[-1], -0.5, N - 0.5))
        ax.set_title(name)
        ax.set_xlabel("time (ns)")
    axes[0].set_ylabel("dot")
    fig.colorbar(im, ax=axes, label=r"$\langle S_z \rangle$")
    fig.savefig(HERE / "heisenberg_chain_quench.png", dpi=150)
    print("saved heisenberg_chain_quench.png")
