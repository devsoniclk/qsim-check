from __future__ import annotations
import argparse, json, sys
from . import __version__
from .analyze import analyze


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="qsim-check", description="Can this quantum circuit be simulated classically?")
    ap.add_argument("file")
    ap.add_argument("--memory-gb", type=float, default=64.0, help="RAM available for statevector simulation")
    ap.add_argument("--format", choices=["text", "json"], default="text")
    ap.add_argument("--require-quantum", action="store_true", help="exit 1 if the circuit is classically easy (CI gate for advantage claims)")
    ap.add_argument("--version", action="version", version=__version__)
    a = ap.parse_args(argv)
    r = analyze(open(a.file).read(), a.memory_gb)
    if a.format == "json":
        print(json.dumps(r.__dict__, indent=2))
    else:
        print(f"qubits={r.qubits} gates={r.gates} two-qubit={r.two_qubit} clifford={r.clifford} T-count={r.t_count} rotations={r.rotations}")
        for k, v in r.routes.items():
            print(f"  {k:12} {v}")
        print("\n" + r.verdict)
    easy = r.verdict.startswith("CLASSICALLY")
    return 1 if (a.require_quantum and easy) else 0


if __name__ == "__main__":
    sys.exit(main())
