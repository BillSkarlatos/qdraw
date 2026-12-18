"""The editor examples load, their notes are valid LaTeX, and the physics their notes quote holds."""

import itertools
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
from scipy.special import jv

import qdraw as qd
from qdraw.gui.server import load, prepare

ROOT = Path(__file__).parents[1]
GUI = sorted((ROOT / "examples" / "gui").glob("*.qdraw.json"))
ALL = GUI + sorted((ROOT / "examples").glob("*.json"))
KATEX = Path(qd.__file__).parent / "gui" / "static" / "katex" / "katex.min.js"
NODE = shutil.which("node")


def run(name: str):
    doc, _ = prepare(json.loads((ROOT / "examples" / "gui" / f"{name}.qdraw.json").read_text()))
    return qd.simulate(qd.Simulation.from_dict(doc))


def test_there_are_examples():
    assert len(GUI) >= 10 and len(ALL) >= 13


@pytest.mark.parametrize("path", ALL, ids=lambda p: p.name)
def test_example_loads_and_its_notes_point_at_real_things(path):
    raw = json.loads(path.read_text())
    doc = load(raw)
    notes = raw["layout"]["gui"]["notes"]
    assert notes
    dots = {d["id"] for d in doc["device"]["dots"]}
    pairs = {frozenset(c["dots"]) for c in doc["device"]["couplings"]}
    for n in notes:
        for t in n["targets"]:
            assert (frozenset(t) in pairs) if isinstance(t, list) else (t in dots), (path.name, t)
    if path in GUI:
        prepare(raw)


@pytest.mark.skipif(NODE is None, reason="node is needed to run KaTeX")
def test_every_note_is_valid_latex():
    formulas = []
    for path in ALL:
        for n in json.loads(path.read_text())["layout"]["gui"]["notes"]:
            text = n["text"]
            assert text.count("$") % 2 == 0, (path.name, text)
            formulas += re.findall(r"\$\$(.+?)\$\$|\$(.+?)\$", text)
    formulas = [a or b for a, b in formulas]
    assert len(formulas) > 50
    code = f"""const katex = require({json.dumps(str(KATEX))});
const bad = [];
for (const f of {json.dumps(formulas)}) {{ try {{ katex.renderToString(f, {{ throwOnError: true }}); }} catch (e) {{ bad.push(f + ": " + e.message); }} }}
process.stdout.write(JSON.stringify(bad));"""
    bad = json.loads(subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=True).stdout)
    assert bad == []


def test_peptide_bonds_move_to_c_n_and_o_h():
    r = run("peptide_bond_formation")
    assert r["PS[C–O]"][0] == pytest.approx(1) and r["PS[N–C]"][0] == pytest.approx(0.25)
    assert r["PS[N–C]"][-1] > 0.999 and r["PS[O–H]"][-1] > 0.999      # 0.9998 at T = 200 ns, as the note says


def test_triangles_frozen_and_resonating():
    r = run("frustrated_triangles")
    t = np.asarray(r.times)
    assert np.allclose(r["PS[a0–a1]"], 1)
    assert np.allclose(r["PS[b1–b2]"], 5 / 8 + 3 / 8 * np.cos(2 * np.pi * 0.004 * t), atol=1e-9)


def test_ring_magnon_follows_bessel_functions():
    r = run("ring_12_magnon")
    t = np.asarray(r.times)
    early = t <= 60
    for n in (0, 1, 2, 3):
        assert np.allclose(r[f"sz[d{n}]"][early], -0.5 + jv(n, 2 * np.pi * 0.01 * t[early]) ** 2, atol=1e-3)


def test_neel_quench_conserves_the_bond_sum_and_melts_bulk_first():
    r = run("square_4x4_neel_quench")
    total = sum(np.asarray(v) for k, v in r.expectations.items() if k.startswith("PS["))
    assert np.allclose(total, 12)
    t, J = np.asarray(r.times), 0.01
    i = int(np.argmin(abs(t - 2)))
    for dot, z in (("d0_0", 2), ("d0_1", 3), ("d1_1", 4)):
        assert abs(r[f"sz[{dot}]"][i]) == pytest.approx(0.5 * (1 - 2 * z * (np.pi * J * 2) ** 2), abs=1e-3)


def test_ladder_rungs_stay_mostly_singlets():
    r = run("ladder_2x6_rung_singlets")
    x = 5 / 20
    for rung, n in (("t0–b0", 1), ("t2–b2", 2)):
        assert np.mean(r[f"PS[{rung}]"]) == pytest.approx(1 - n * 3 / 8 * x ** 2, abs=0.02)


def test_folding_couplings_encode_the_hp_energy():
    """The file's exchange values, as an Ising energy, equal the HP energy of every self-avoiding fold."""
    doc = json.loads((ROOT / "examples" / "gui" / "lattice_protein_folding.qdraw.json").read_text())
    J = {tuple(i["dots"]): i["waveform"][0]["stop"] for i in doc["schedule"]["instructions"] if i["type"] == "exchange"}
    seq, u = "HPPHPPH", 2.5e-3
    energies = {}
    for z in itertools.product([1, -1], repeat=5):
        pos, d = [0j, 1 + 0j], 1 + 0j
        for t in z:                                        # +1 turns left
            d *= 1j if t > 0 else -1j
            pos.append(pos[-1] + d)
        ising = sum(Jij / (4 * u) * z[int(a[1]) - 1] * z[int(b[1]) - 1] for (a, b), Jij in J.items())
        if len(set(pos)) == len(pos):
            contacts = sum(abs(pos[i] - pos[j]) == 1 for i, j in itertools.combinations(range(7), 2)
                           if j > i + 1 and seq[i] == seq[j] == "H")
            energies[z] = (ising, -contacts)
    offsets = {round(e - c, 9) for e, c in energies.values()}
    assert len(offsets) == 1                               # Ising = HP energy + one constant
    assert min(energies, key=lambda z: energies[z][0]) in {(1, 1, -1, 1, 1), (-1, -1, 1, -1, -1)}


def test_lattice_protein_folds_by_annealing():
    r = run("lattice_protein_folding")
    final = [r[f"sz[t{k}]"][-1] for k in range(1, 6)]
    assert [int(np.sign(x)) for x in final] == [1, 1, -1, 1, 1]       # LLRLL
    assert min(abs(x) for x in final) > 0.44
