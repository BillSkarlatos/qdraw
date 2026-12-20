import json
import re
import select
import shutil
import socket
import subprocess
import threading
import time
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import numpy as np
import pytest

import qdraw as qd
from qdraw.cli import main as cli_main
from qdraw.gui.server import App, load, make_handler, prepare

STATIC = Path(qd.__file__).parent / "gui" / "static"
NODE = shutil.which("node")


def editor_doc(script: str) -> dict:
    """Build an editor document with the real model.js (the browser's code) in Node."""
    code = f"""
const M = require({json.dumps(str(STATIC / "model.js"))});
const st = M.blankState();
{script}
process.stdout.write(JSON.stringify(M.toIR(st)));
"""
    out = subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=True)
    return json.loads(out.stdout)


needs_node = pytest.mark.skipif(NODE is None, reason="node is needed to run the editor model")

CHAIN = """
const s = M.stamp(st, "chain", {n: 3, spacing: 100, J: 0}, 0, 0);
st.dots.push(...s.dots); st.couplings.push(...s.couplings);
st.dots.forEach((d, k) => { d.spin = k % 2 ? "u" : "d"; });
"""


@needs_node
def test_pulses_mode_document_from_the_editor():
    doc = editor_doc(CHAIN + """
st.pulses.push(M.newPulse(st, "exchange", ["d0", "d1"]), M.newPulse(st, "drive", "d2"));
st.duration = 150; st.points = 31;
st.noise.t1 = 5000;
""")
    full, info = prepare(doc)
    qd.validate_document(full)
    assert len(full["times"]) == 31 and full["times"][-1] == pytest.approx(150)
    assert full["frame"]["type"] == "rotating"
    drive = full["schedule"]["instructions"][1]
    assert drive["frequency"] == pytest.approx(info["larmor"]["d2"])          # resonant by default
    assert full["initial_state"] == {"type": "product", "spins": "dud"}
    assert {o["name"] for o in full["observables"]} == {"sz[d0]", "sz[d1]", "sz[d2]", "PS[d0–d1]", "PS[d1–d2]"}
    assert full["layout"]["gui"]["mode"] == "pulses"
    res = qd.simulate(qd.Simulation.from_dict(full))
    # the SWAP moves d1's up-spin to d0; T1 = 5 us shrinks the total up-population by exp(-t/T1)
    i = min(range(31), key=lambda k: abs(res.times[k] - 50))
    assert res["sz[d0]"][i] == pytest.approx(np.exp(-50 / 5000) - 0.5, abs=1e-6)
    assert res["sz[d1]"][i] == pytest.approx(-0.5, abs=1e-6)


@needs_node
def test_singlet_start_and_ramp_from_the_editor():
    # a 4-ring: singlets on d0-d1 and d2-d3, ramps hand them over to d1-d2 and d3-d0 adiabatically
    doc = editor_doc('''
const s = M.stamp(st, "ring", {n: 4, spacing: 100, J: 0}, 0, 0);
st.dots.push(...s.dots); st.couplings.push(...s.couplings);
st.field = 0.1;
st.couplings.forEach((c, k) => { c.singlet = k % 2 === 0; });
st.couplings.forEach((c, k) => {
  const p = M.newPulse(st, "exchange", [c.a, c.b]);
  Object.assign(p, {t0: 0, shape: "ramp", duration: 300, start: k % 2 ? 0 : 20, amplitude: k % 2 ? 20 : 0});
  st.pulses.push(p);
});
st.duration = 300; st.points = 7;
''')
    assert doc["initial_state"] == {"type": "singlets", "pairs": [["d0", "d1"], ["d2", "d3"]], "others": "d", "spins": "dddd"}
    assert doc["schedule"]["instructions"][1]["waveform"] == [{"type": "ramp", "duration": 300, "start": 0, "stop": 0.02}]
    full, _ = prepare(doc)
    qd.validate_document(full)
    res = qd.simulate(qd.Simulation.from_dict(full))
    assert res["PS[d0–d1]"][0] == pytest.approx(1) and res["PS[d1–d2]"][0] == pytest.approx(0.25)
    assert res["PS[d1–d2]"][-1] > 0.99 and res["PS[d3–d0]"][-1] > 0.99      # bonds moved
    assert res["PS[d0–d1]"][-1] < 0.26


@needs_node
def test_editor_reads_singlets_and_ramps_back():
    doc = editor_doc(CHAIN + '''
st.couplings[1].singlet = true;
const p = M.newPulse(st, "exchange", ["d0", "d1"]); p.shape = "ramp"; p.start = 5; p.amplitude = 15; st.pulses.push(p);
''')
    doc["initial_state"]["pairs"].append(["d0", "d2"])     # not coupled, and overlaps d2: the editor still loads it
    code = f'''
const M = require({json.dumps(str(STATIC / "model.js"))});
const st = M.fromIR({json.dumps(doc)});
process.stdout.write(JSON.stringify({{c: st.couplings, p: st.pulses, again: M.toIR(st).initial_state}}));
'''
    out = json.loads(subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=True).stdout)
    assert [(c["a"], c["b"], c.get("singlet", False), c["J"]) for c in out["c"]] == \
        [("d0", "d1", False, 0), ("d1", "d2", True, 0), ("d0", "d2", True, 0)]
    assert out["p"][0]["shape"] == "ramp" and out["p"][0]["start"] == pytest.approx(5) and out["p"][0]["amplitude"] == pytest.approx(15)
    assert out["again"]["spins"] == "dud"


@needs_node
@pytest.mark.parametrize("encoding,n,frame_per_dot", [("ld", 2, True), ("st", 4, True), ("eo", 6, False)])
def test_circuit_mode_documents_from_the_editor(encoding, n, frame_per_dot):
    gradient = 0 if encoding == "eo" else 5      # mT per 100 nm: ~140 MHz between neighbours
    doc = editor_doc(f"""
const s = M.stamp(st, "chain", {{n: {n}, spacing: 100}}, 0, 0);
st.dots.push(...s.dots); st.couplings.push(...s.couplings);
M.applyGradient(st, {gradient});
st.mode = "circuit"; st.circuit.encoding = "{encoding}"; st.points = 3;
""")
    full, info = prepare(doc)
    qd.validate_document(full)
    assert (isinstance(full["frame"]["frequency"], dict)) == frame_per_dot
    assert full["initial_state"] == {"type": "logical", "bits": "00"}
    assert len(info["groups"]) == 2 and info["end"] > 0 and info["compiled"]
    res = qd.simulate(qd.Simulation.from_dict(full))
    assert res.circuit_fidelity > 1 - 1e-3
    assert {"P0[q0]", "P0[q1]"} <= set(res.expectations)


@needs_node
def test_editor_round_trip_keeps_unmodelled_content():
    """A script-made file with a g-tensor, DM vector, chirped pulse and extra noise survives the editor."""
    dev = qd.lattice.chain(2, J=0.002, magnetic_field=(0, 0, 0.3))
    dev.dots[1] = qd.Dot("d1", (100, 0), g=((2, 0, 0), (0, 2, 0), (0.1, 0, 2)))
    dev.couplings[0].dm_vector = (1e-4, 0, 0)
    sim = qd.Simulation(dev, qd.ProductState("ud"), [0, 10],
                        qd.Schedule().add(qd.ExchangePulse(("d0", "d1"), qd.Hann(20, 0.01), frequency=0.1, chirp=0.5)),
                        noise=qd.NoiseModel([qd.QuasiStaticExchange(0.01), qd.OneOverF(1e-8)]))
    original = sim.to_dict()
    code = f"""
const M = require({json.dumps(str(STATIC / "model.js"))});
process.stdout.write(JSON.stringify(M.toIR(M.fromIR({json.dumps(original)}))));
"""
    back = json.loads(subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=True).stdout)
    assert back["device"]["dots"][1]["g"] == original["device"]["dots"][1]["g"]
    assert back["device"]["couplings"][0]["dm_vector"] == original["device"]["couplings"][0]["dm_vector"]
    assert back["schedule"] == original["schedule"]
    assert sorted(s["type"] for s in back["noise"]["sources"]) == sorted(s["type"] for s in original["noise"]["sources"])


def test_prepare_reports_readable_errors():
    doc = qd.Simulation(qd.lattice.chain(2), qd.ProductState("ud"), [0, 1]).to_dict()
    doc["layout"] = {"gui": {"mode": "circuit"}}
    doc["circuit"] = {"qasm": "qubit[2] q; cz q[0], q[1];", "encoding": "ld", "qubits": None, "t0": 0}
    with pytest.raises(ValueError, match="adiabatic CPHASE"):
        prepare(doc)
    doc["layout"]["gui"] = {"mode": "pulses", "duration": -5}
    with pytest.raises(ValueError, match="duration must be positive"):
        prepare(doc)


# -- HTTP ----------------------------------------------------------------------------------------

@pytest.fixture()
def server():
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(App()))
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    yield f"http://127.0.0.1:{httpd.server_address[1]}"
    httpd.shutdown()
    httpd.server_close()


def call(base, path, body=None):
    data = None if body is None else json.dumps(body).encode()
    req = urllib.request.Request(base + path, data=data, headers={"Content-Type": "application/json"})
    try:
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.status, r.headers.get("Content-Type"), r.read()
    except urllib.error.HTTPError as e:
        return e.code, e.headers.get("Content-Type"), e.read()


def wait(base, job, timeout=60):
    t0 = time.time()
    while time.time() - t0 < timeout:
        status = json.loads(call(base, f"/api/jobs/{job}")[2])
        if status["state"] != "running":
            return status
        time.sleep(0.05)
    raise TimeoutError(job)


def test_static_files_and_info(server):
    code, ctype, body = call(server, "/")
    assert code == 200 and ctype.startswith("text/html") and b"QDraw" in body
    for name, kind in (("app.js", "text/javascript"), ("model.js", "text/javascript"), ("style.css", "text/css")):
        code, ctype, _ = call(server, f"/static/{name}")
        assert code == 200 and ctype.startswith(kind)
    assert call(server, "/static/../server.py")[0] == 404
    info = json.loads(call(server, "/api/info")[2])
    assert info["version"] == qd.__version__ and info["encodings"] == ["eo", "ld", "st"]


def test_run_and_poll(server):
    doc = qd.Simulation(qd.lattice.chain(2, J=0.01), qd.ProductState("ud"), [0, 1]).to_dict()
    doc["layout"] = {"gui": {"mode": "pulses", "duration": 100, "points": 11}}
    code, _, body = call(server, "/api/run", {"doc": doc})
    assert code == 200
    status = wait(server, json.loads(body)["job"])
    assert status["state"] == "done"
    r = status["result"]
    assert len(r["times"]) == 11 and r["expectations"]["sz[d0]"][0] == pytest.approx(0.5)      # d0 starts up


def test_cancel_a_long_run(server):
    doc = qd.Simulation(qd.lattice.chain(4, J=0.01), qd.ProductState("udud"), [0, 1]).to_dict()
    doc["noise"] = {"sources": [{"type": "quasistatic_frequency", "sigma": 1e-3}], "realizations": 100000, "seed": 0}
    doc["layout"] = {"gui": {"mode": "pulses", "duration": 100, "points": 11}}
    job = json.loads(call(server, "/api/run", {"doc": doc})[2])["job"]
    time.sleep(0.3)
    assert call(server, f"/api/jobs/{job}/cancel", {})[0] == 200
    status = wait(server, job)
    assert status["state"] == "cancelled" and status["done"] < 100000


def chain_doc(n, noise_sources, duration=100.0):
    doc = qd.Simulation(qd.lattice.chain(n, J=0.01, magnetic_field=(0, 0, 0.1)), qd.ProductState("ud" * (n // 2) + "u" * (n % 2)),
                        [0, 1]).to_dict()
    doc["noise"] = {"sources": noise_sources, "realizations": 1, "seed": 0}
    doc["layout"] = {"gui": {"mode": "pulses", "duration": duration, "points": 3}}
    return doc


def test_cancel_stops_a_single_realization_run(server):
    """T1 runs have one realization; in 0.7 Cancel only acted between realizations."""
    doc = chain_doc(9, [{"type": "relaxation", "T1": 1000.0}], duration=5000.0)
    job = json.loads(call(server, "/api/run", {"doc": doc})[2])["job"]
    time.sleep(0.5)
    assert call(server, f"/api/jobs/{job}/cancel", {})[0] == 200
    assert wait(server, job, timeout=20)["state"] == "cancelled"


def test_run_size_limits(server):
    t1 = [{"type": "relaxation", "T1": 1000.0}]
    code, _, body = call(server, "/api/run", {"doc": chain_doc(11, t1)})
    assert code == 400 and "at most 10 dots" in json.loads(body)["error"]
    code, _, body = call(server, "/api/run", {"doc": chain_doc(21, [])})
    assert code == 400 and "at most 20 dots" in json.loads(body)["error"]
    assert call(server, "/api/prepare", {"doc": chain_doc(11, t1)})[0] == 200     # previews are not limited


def test_requests_from_other_sites_are_refused(server):
    port = server.rsplit(":", 1)[1]
    body = json.dumps({"doc": chain_doc(2, [])}).encode()

    def raw(path, headers, data=None):
        req = urllib.request.Request(server + path, data=data, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                return r.status
        except urllib.error.HTTPError as e:
            return e.code
    json_ct = {"Content-Type": "application/json"}
    assert raw("/api/prepare", {"Content-Type": "text/plain"}, body) == 415     # no CORS preflight for text/plain
    assert raw("/api/prepare", {**json_ct, "Origin": "http://evil.example"}, body) == 403
    assert raw("/api/info", {"Host": f"evil.example:{port}"}) == 403          # DNS rebinding
    assert raw("/api/prepare", {**json_ct, "Origin": f"http://localhost:{port}"}, body) == 200
    assert raw("/api/info", {"Host": f"localhost:{port}"}) == 200


@pytest.mark.parametrize("path,ctype,host", [("/api/jobs/none/cancel", "application/json", None),
                                               ("/api/prepare", "text/plain", None),
                                               ("/api/prepare", "application/json", "evil.example")])
def test_replies_wait_for_the_whole_request(server, path, ctype, host):
    """Clients send the body after the headers; a reply sent before it arrives ends in a connection
    reset, and Windows then drops the reply (WinError 10053, seen on the Stop button's request)."""
    port = int(server.rsplit(":", 1)[1])
    with socket.create_connection(("127.0.0.1", port), timeout=10) as s:
        s.sendall(f"POST {path} HTTP/1.1\r\nHost: {host or f'127.0.0.1:{port}'}\r\nContent-Type: {ctype}\r\n"
                  "Content-Length: 2\r\n\r\n".encode())
        assert not select.select([s], [], [], 0.3)[0]
        s.sendall(b"{}")
        assert s.recv(65536).startswith(b"HTTP/1.")


def test_katex_is_bundled_and_paths_stay_inside(server):
    """Notes render LaTeX with a bundled KaTeX (MIT licence), so the editor works offline."""
    for path, kind in (("/static/katex/katex.min.js", "text/javascript"), ("/static/katex/auto-render.min.js", "text/javascript"),
                       ("/static/katex/katex.min.css", "text/css"), ("/static/katex/fonts/KaTeX_Main-Regular.woff2", "font/woff2")):
        code, ctype, _ = call(server, path)
        assert code == 200 and ctype.startswith(kind), path
    css = call(server, "/static/katex/katex.min.css")[2].decode()
    fonts = set(re.findall(r"fonts/(KaTeX_[\w-]+\.woff2)", css))
    assert len(fonts) == 20 and all(call(server, f"/static/katex/fonts/{f}")[0] == 200 for f in fonts)
    for bad in ("/static/katex/../../server.py", "/static/katex/../app.js", "/static//app.js", "/static/.hidden",
                "/static/katex/fonts/", "/static/katex\\..\\app.js"):
        assert call(server, bad)[0] == 404, bad


def test_notes_survive_the_server(server):
    doc = chain_doc(2, [])
    notes = [{"text": "$J = 5\\,$MHz", "position": [50, -80], "targets": ["d0", ["d0", "d1"]]}]
    doc["layout"]["gui"]["notes"] = notes
    code, _, body = call(server, "/api/prepare", {"doc": doc})
    assert code == 200 and json.loads(body)["doc"]["layout"]["gui"]["notes"] == notes
    sim = qd.Simulation.from_dict(json.loads(body)["doc"])
    assert sim.to_dict()["layout"]["gui"]["notes"] == notes                      # and Python keeps them on save


def test_bad_requests_get_messages(server):
    code, _, body = call(server, "/api/prepare", {"doc": {"schema_version": "9.9"}})
    assert code == 400 and "schema_version" in json.loads(body)["error"]
    code, _, body = call(server, "/api/load", {"doc": {}})
    assert code == 400 and json.loads(body)["error"]
    assert call(server, "/api/jobs/nope")[0] == 404


@needs_node
def test_editor_material_round_trip():
    doc = editor_doc(CHAIN + """
M.setMaterial(st, "GaAs", -0.44);
st.dots.push(M.newDot(st, 400, 0));
""")
    assert doc["device"]["material"] == "GaAs"
    assert [d["g"] for d in doc["device"]["dots"]] == [-0.44] * 4
    full, info = prepare(doc)
    assert full["device"]["material"] == "GaAs"
    assert full["frame"]["frequency"] < 0                                   # frame follows the sign of g
    code = f"""
const M = require({json.dumps(str(STATIC / "model.js"))});
const st = M.fromIR({json.dumps(full)});
process.stdout.write(JSON.stringify({{material: st.material, g: st.materialG}}));
"""
    back = json.loads(subprocess.run([NODE, "-e", code], capture_output=True, text=True, check=True).stdout)
    assert back == {"material": "GaAs", "g": -0.44}


def test_materials_endpoint(server):
    code, _, body = call(server, "/api/materials")
    data = json.loads(body)
    assert code == 200 and data["generic_g"] == 2.0
    gaas, inas, ingaas = data["materials"]
    assert gaas["id"] == "GaAs" and gaas["g_factor"] == -0.44 and gaas["sources"]
    assert inas["id"] == "InAs" and inas["g_factor"] == -14.7 and inas["sources"]
    assert ingaas["id"] == "InGaAs(x=0.53)" and ingaas["g_factor"] == -4.07 and "InP" in ingaas["name"]
    assert json.loads(call(server, "/api/info")[2])["materials"] == ["GaAs", "InAs", "InGaAs"]


def test_load_upgrades_old_files():
    doc = qd.Simulation(qd.lattice.chain(2), qd.ProductState("ud"), [0, 1]).to_dict()
    doc["schema_version"] = "0.2"
    for key in ("charge_sensitivity",):
        for d in doc["device"]["dots"]:
            d.pop(key)
        for c in doc["device"]["couplings"]:
            c.pop(key)
    doc["initial_state"] = {"type": "product", "spins": "01"}
    assert load(doc)["initial_state"]["spins"] == "ud"


def test_cli_validate_and_run(tmp_path, capsys):
    sim = qd.Simulation(qd.lattice.chain(2, J=0.01), qd.ProductState("ud"), [0, 25, 50],
                        observables=[qd.observables.spin("d0")])
    f = tmp_path / "two.qdraw.json"
    sim.to_json(f)
    assert cli_main(["validate", str(f)]) == 0
    assert cli_main(["run", str(f)]) == 0
    out = json.loads((tmp_path / "two.qdraw.results.json").read_text())
    assert out["expectations"]["sz[d0]"][2] == pytest.approx(-0.5, abs=1e-9)       # d0 starts up; SWAP at 50 ns
    bad = tmp_path / "bad.json"
    bad.write_text("{}")
    assert cli_main(["validate", str(bad)]) == 1


def test_cli_runs_editor_files_like_the_editor(tmp_path):
    src = Path(__file__).parents[1] / "examples" / "gui" / "frustrated_triangles.qdraw.json"
    out = tmp_path / "tri.results.json"
    assert cli_main(["run", str(src), "-o", str(out)]) == 0
    res = json.loads(out.read_text())
    assert len(res["times"]) == 251 and res["times"][-1] == pytest.approx(500)      # gui duration and points
    assert res["expectations"]["PS[a0–a1]"][-1] == pytest.approx(1)                  # the editor's bond traces
    saved, _ = prepare(json.loads(src.read_text()))                                  # a saved editor file is
    assert prepare(saved)[0] == saved                                                # prepared the same again
