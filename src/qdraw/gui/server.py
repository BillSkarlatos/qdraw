"""Local GUI server for QDraw (standard library only).

Serves the schematic editor and runs simulations in background threads.
Bound to 127.0.0.1; nothing is sent anywhere else. Only the editor's own pages may call
the API: requests with a foreign Host or Origin header get 403 (this blocks other websites
and DNS rebinding), and POST bodies must be application/json.

API (JSON):
    GET  /api/info                 version, schema version, encodings, materials
    GET  /api/materials            material summaries (g, Larmor per tesla, key values, sources)
    POST /api/prepare   {doc}      complete an editor document -> {doc, info}
    POST /api/load      {doc}      upgrade and validate a saved file -> {doc}
    POST /api/run       {doc}      prepare and start a run -> {job, doc, info}
    GET  /api/jobs/<id>            {state, done, total, result | error}
    POST /api/jobs/<id>/cancel
"""

from __future__ import annotations

import json
import threading
import traceback
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources

import numpy as np

from .. import __version__, materials
from ..backends import Cancelled, get_backend
from ..circuits import Circuit, CompilerSpec, compile_circuit
from ..device import Device
from ..encodings import ENCODINGS, get_encoding
from ..observables import Observable, projector, singlet_probability, spin
from ..schedule import RotatingFrame
from ..simulation import SCHEMA_VERSION, Simulation, upgrade

MAX_BODY = 20 * 1024 * 1024
MAX_DOTS = 20             # state-vector runs: 2^20 amplitudes take ~3 GB and minutes
MAX_DOTS_LINDBLAD = 10    # T1/Tphi runs evolve a density matrix: 4^10 entries
CONTENT_TYPES = {".html": "text/html; charset=utf-8", ".js": "text/javascript; charset=utf-8",
                 ".css": "text/css; charset=utf-8", ".svg": "image/svg+xml", ".json": "application/json",
                 ".woff2": "font/woff2"}


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return _jsonable(x.tolist())
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        v = float(x)
        return v if np.isfinite(v) else None
    if isinstance(x, complex):
        return [x.real, x.imag]
    return x


def _qubit_observables(encoding: str, groups) -> list[Observable]:
    """P(|0>_L) per circuit qubit: spin down (ld) or singlet on the first pair (st, eo)."""
    out = []
    for k, g in enumerate(groups):
        name = f"P0[q{k}]"
        out.append(projector({g[0]: "d"}, name=name) if encoding == "ld" else singlet_probability(g[0], g[1], name=name))
    return out


def prepare(doc: dict) -> tuple[dict, dict]:
    """Complete an editor document into a valid IR document.

    Editor-only settings live in ``layout.gui``: mode ("pulses" or "circuit"),
    duration, points, tail and logical bits. Derived here, not in the browser:
    output times, the frame, resonant drive frequencies (frequency null) and
    the default observables (<S_z> per dot, singlet probability per coupling, P(|0>) per
    circuit qubit). Raises ValueError/KeyError with a readable message.
    """
    doc = upgrade(json.loads(json.dumps(doc)))
    layout = doc.setdefault("layout", {})
    gui = layout.setdefault("gui", {})
    device = Device.from_dict(doc["device"])
    larmor = device.larmor_frequencies()
    zeeman = device.zeeman_frequencies()                 # signed: frames follow the sign of g
    ids = device.dot_ids
    info = {"larmor": dict(zip(ids, (float(f) for f in larmor))), "end": None, "compiled": [],
            "groups": None, "encoding": None}
    points = max(2, int(gui.get("points", 201)))

    for ins in doc.get("schedule", {}).get("instructions", []):
        if ins.get("type") == "drive" and ins.get("frequency") is None:
            first = next(iter(ins["targets"]))
            ins["frequency"] = info["larmor"][device.dot(first).id]

    observables = [spin(d) for d in ids]
    observables += [singlet_probability(*c.dots, name=f"PS[{c.dots[0]}–{c.dots[1]}]") for c in device.couplings]
    if gui.get("mode") == "circuit" and doc.get("circuit"):
        circuit = Circuit.from_dict(doc["circuit"])
        spec = CompilerSpec.from_dict(doc.get("compiler") or {})
        comp = compile_circuit(circuit, device, spec)
        enc = get_encoding(circuit.encoding)
        if enc.frame == "per_dot":
            doc["frame"] = RotatingFrame(spec.frequencies(device)).to_dict()
        else:
            doc["frame"] = RotatingFrame(float(np.mean(zeeman))).to_dict()
        end = comp.end + max(0.0, float(gui.get("tail", 0.0)))
        doc["times"] = [float(t) for t in np.linspace(0.0, end, points)] if end > 0 else [0.0]
        bits = str(gui.get("bits") or "0" * len(comp.groups))
        doc["initial_state"] = {"type": "logical", "bits": bits}
        observables += _qubit_observables(enc.name, comp.groups)
        info.update(end=comp.end, compiled=[i.to_dict() for i in comp.schedule.instructions],
                    groups=[list(g) for g in comp.groups], encoding=enc.name,
                    virtual_phases=comp.virtual_phases)
    else:
        doc["circuit"] = None
        mean = float(np.mean(zeeman))
        doc["frame"] = RotatingFrame(mean).to_dict() if mean != 0 else {"type": "lab"}
        duration = float(gui.get("duration", 200.0))
        if not duration > 0:
            raise ValueError("run duration must be positive")
        doc["times"] = [float(t) for t in np.linspace(0.0, duration, points)]
    doc["observables"] = [o.to_dict() for o in observables]

    sim = Simulation.from_dict(doc)
    sim.validate()
    full = sim.to_dict()
    full["layout"] = layout
    return _jsonable(full), _jsonable(info)


def check_run_size(doc: dict) -> None:
    """Refuse runs the editor cannot finish in reasonable time and memory."""
    n = len(doc["device"]["dots"])
    lindblad = any(s.get("type") in ("relaxation", "dephasing") for s in doc["noise"]["sources"])
    if lindblad and n > MAX_DOTS_LINDBLAD:
        raise ValueError(f"T1 and T\u03c6 runs evolve a density matrix (4^n entries); the editor runs at most "
                         f"{MAX_DOTS_LINDBLAD} dots with them, this device has {n}. Remove T1/T\u03c6 or run it "
                         "from Python.")
    if n > MAX_DOTS:
        raise ValueError(f"the editor runs at most {MAX_DOTS} dots (state vector of 2^n amplitudes), this device "
                         f"has {n}; run larger systems from Python")


def load(doc: dict) -> dict:
    """Upgrade and validate a document from disk (any supported schema version)."""
    sim = Simulation.from_dict(doc)
    return _jsonable(sim.to_dict())


class Job:
    def __init__(self, doc: dict):
        self.id = uuid.uuid4().hex[:12]
        self.doc = doc
        self.state = "running"
        self.done, self.total = 0, 0
        self.result = None
        self.error = None
        self.cancel_event = threading.Event()    # polled inside the integrators, so any run stops
        self.thread = threading.Thread(target=self._run, daemon=True)

    def _progress(self, done: int, total: int) -> None:
        self.done, self.total = done, total

    def _run(self) -> None:
        try:
            sim = Simulation.from_dict(self.doc)
            res = get_backend("scipy").run(sim, progress=self._progress, cancel=self.cancel_event.is_set)
            self.result = _jsonable({
                "times": res.times, "expectations": res.expectations, "std_errors": res.std_errors,
                "circuit_fidelity": res.circuit_fidelity, "circuit_leakage": res.circuit_leakage,
                "metadata": res.metadata})
            self.state = "done"
        except Cancelled:
            self.state = "cancelled"
        except Exception as exc:  # reported to the editor
            self.error = f"{type(exc).__name__}: {exc}"
            self.state = "error"
            traceback.print_exc()

    def status(self) -> dict:
        out = {"job": self.id, "state": self.state, "done": self.done, "total": self.total}
        if self.state == "done":
            out["result"] = self.result
        if self.state == "error":
            out["error"] = self.error
        return out


class App:
    def __init__(self):
        self.jobs: dict[str, Job] = {}
        self.lock = threading.Lock()

    def start(self, doc: dict) -> Job:
        job = Job(doc)
        with self.lock:
            self.jobs[job.id] = job
        job.thread.start()
        return job


def _static(name: str) -> bytes | None:
    parts = name.split("/")                    # subfolders allowed (katex/fonts), but no "..", hidden or empty parts
    if "\\" in name or any(not p or p.startswith(".") for p in parts):
        return None
    f = resources.files("qdraw").joinpath("gui/static").joinpath(*parts)
    return f.read_bytes() if f.is_file() else None


def make_handler(app: App):
    class Handler(BaseHTTPRequestHandler):
        server_version = f"QDraw/{__version__}"

        def log_message(self, fmt, *args):  # keep the terminal quiet
            pass

        def _send(self, code: int, body: bytes, ctype: str = "application/json") -> None:
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def _json(self, code: int, obj) -> None:
            self._send(code, json.dumps(obj).encode("utf-8"))

        def _same_origin(self) -> bool:
            """Host and (if sent) Origin must name this server: blocks DNS rebinding and other sites."""
            port = self.server.server_address[1]
            local = {f"127.0.0.1:{port}", f"localhost:{port}"}
            origin = self.headers.get("Origin")
            return self.headers.get("Host", "") in local and (origin is None or origin.removeprefix("http://") in local)

        def _read_body(self) -> bytes:
            """Read the whole body before answering. Clients send it after the headers; arriving
            once the reply is out, it makes the closed connection reset, and Windows then drops
            the reply unread (WinError 10053)."""
            try:
                n = int(self.headers.get("Content-Length") or 0)
            except ValueError:
                n = -1
            if not 0 <= n <= MAX_BODY:
                self.close_connection = True
                raise ValueError("request too large" if n > MAX_BODY else "invalid Content-Length")
            return self.rfile.read(n)

        def do_GET(self):
            if not self._same_origin():
                return self._json(403, {"error": "QDraw only answers its own editor page"})
            path = self.path.split("?")[0]
            if path in ("/", "/index.html"):
                path = "/static/index.html"
            if path.startswith("/static/"):
                name = path[len("/static/"):]
                data = _static(name)
                if data is None:
                    return self._json(404, {"error": f"no file {name}"})
                ext = name[name.rfind("."):]
                return self._send(200, data, CONTENT_TYPES.get(ext, "application/octet-stream"))
            if path == "/api/info":
                return self._json(200, {"version": __version__, "schema_version": SCHEMA_VERSION,
                                        "encodings": sorted(ENCODINGS), "materials": materials.available()})
            if path == "/api/materials":
                return self._json(200, {"generic_g": materials.GENERIC_G,
                                        "materials": [_jsonable(materials.get(m).summary()) for m in materials.available()]})
            if path.startswith("/api/jobs/"):
                job = app.jobs.get(path.split("/")[3])
                if job is None:
                    return self._json(404, {"error": "unknown job"})
                return self._json(200, job.status())
            return self._json(404, {"error": f"no route {path}"})

        def do_POST(self):
            try:
                raw = self._read_body()
            except ValueError as exc:
                return self._json(400, {"error": str(exc)})
            if not self._same_origin():
                return self._json(403, {"error": "QDraw only answers its own editor page"})
            if self.headers.get("Content-Type", "").split(";")[0].strip().lower() != "application/json":
                return self._json(415, {"error": "POST bodies must be application/json"})
            path = self.path.split("?")[0]
            try:
                if path.startswith("/api/jobs/") and path.endswith("/cancel"):
                    job = app.jobs.get(path.split("/")[3])
                    if job is None:
                        return self._json(404, {"error": "unknown job"})
                    job.cancel_event.set()
                    return self._json(200, {"job": job.id, "state": job.state})
                body = json.loads(raw or b"{}")
                if path == "/api/prepare":
                    doc, info = prepare(body["doc"])
                    return self._json(200, {"doc": doc, "info": info})
                if path == "/api/load":
                    return self._json(200, {"doc": load(body["doc"])})
                if path == "/api/run":
                    doc, info = prepare(body["doc"])
                    check_run_size(doc)
                    job = app.start(doc)
                    return self._json(200, {"job": job.id, "doc": doc, "info": info})
                return self._json(404, {"error": f"no route {path}"})
            except KeyError as exc:
                return self._json(400, {"error": f"missing or unknown entry: {exc}"})
            except Exception as exc:
                return self._json(400, {"error": str(exc) or type(exc).__name__})

    return Handler


def serve(port: int = 8765, open_browser: bool = True) -> None:
    app = App()
    try:
        httpd = ThreadingHTTPServer(("127.0.0.1", port), make_handler(app))
    except OSError as exc:
        raise SystemExit(f"cannot listen on 127.0.0.1:{port} ({exc.strerror or exc}); QDraw may already be "
                         f"running there. Open it, or start another with `qdraw gui --port {port + 1}`.") from None
    url = f"http://127.0.0.1:{httpd.server_address[1]}/"
    print(f"QDraw {__version__} editor running at {url}  (Ctrl+C to stop)")
    if open_browser:
        import webbrowser
        webbrowser.open(url)
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
