"""Command line: ``qdraw gui``, ``qdraw run FILE``, ``qdraw validate FILE``."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="qdraw", description="QDraw spin-qubit simulator")
    sub = parser.add_subparsers(dest="command", required=True)
    g = sub.add_parser("gui", help="open the schematic editor in your browser")
    g.add_argument("--port", type=int, default=8765)
    g.add_argument("--no-browser", action="store_true", help="only print the address")
    r = sub.add_parser("run", help="run a simulation file and write its results")
    r.add_argument("file")
    r.add_argument("-o", "--output", help="results JSON (default: FILE with .results.json)")
    r.add_argument("--backend", default="scipy", choices=["scipy", "qutip", "mps"])
    v = sub.add_parser("validate", help="check a simulation file against the schema and the physics")
    v.add_argument("file")
    args = parser.parse_args(argv)

    if args.command == "gui":
        from .gui.server import serve
        serve(args.port, open_browser=not args.no_browser)
        return 0

    from . import Simulation, simulate
    from .gui.server import _jsonable
    try:
        doc = json.loads(Path(args.file).read_text(encoding="utf-8-sig"))
        if "mode" in (doc.get("layout") or {}).get("gui", {}):    # an editor file: derive frame, times and
            from .gui.server import prepare                      # observables as the editor does
            doc, _ = prepare(doc)
        sim = Simulation.from_dict(doc)
        sim.validate()
    except Exception as exc:
        print(f"{args.file}: invalid: {exc}", file=sys.stderr)
        return 1
    if args.command == "validate":
        print(f"{args.file}: valid ({sim.device.n_sites} dots, {len(sim.times)} output times)")
        return 0
    res = simulate(sim, args.backend, progress=lambda d, t: print(f"\rrealization {d}/{t}", end="", file=sys.stderr))
    print(file=sys.stderr)
    out = Path(args.output) if args.output else Path(args.file).with_suffix(".results.json")
    out.write_text(json.dumps(_jsonable({
        "times": res.times, "expectations": res.expectations, "std_errors": res.std_errors,
        "circuit_fidelity": res.circuit_fidelity, "circuit_leakage": res.circuit_leakage,
        "metadata": res.metadata}), indent=1))
    if res.circuit_fidelity is not None:
        print(f"circuit fidelity {res.circuit_fidelity:.6f}, leakage {res.circuit_leakage:.2e}")
    print(f"results written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
