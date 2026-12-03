"""Cheap, conservative classical-simulability signals for flat OpenQASM 2/3 circuits.

Three independent routes, each with a published basis:
1. Stabilizer (Gottesman-Knill): circuits of Clifford gates only are simulable in
   polynomial time. With t non-Clifford T-type gates, stabilizer-rank simulators
   scale roughly as 2^(0.396 t) (Bravyi & Gosset 2016 bound, used here as a rough cost
   indicator, not a promise).
2. Statevector: memory = 2^n complex amplitudes x 16 bytes (complex128).
3. Matrix product states: the bond dimension across any cut is at most
   2^(number of two-qubit gates crossing that cut), capped at 2^min(left, right).
   Few crossings means a small MPS, whatever the qubit count.
The verdict is a recommendation; exotic structure (matchgates, low treewidth beyond
a line) can make more circuits easy than these checks detect.
"""
from __future__ import annotations
import ast, math, operator, re
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

CLIFFORD = {"id", "x", "y", "z", "h", "s", "sdg", "sx", "sxdg", "cx", "CX", "cy", "cz", "swap", "iswap", "ecr"}
T_LIKE = {"t", "tdg"}
ROT = {"rx", "ry", "rz", "p", "u1", "u", "u2", "u3", "U", "crx", "cry", "crz", "cp", "cu1", "cu3", "rzz", "rxx"}
THREEQ = {"ccx": 7, "cswap": 7}  # T-count of standard decompositions
SKIP = re.compile(r"^(OPENQASM|include|bit|creg|measure|reset|barrier|gate|def|if|for|while)\b")


@dataclass
class Report:
    qubits: int = 0
    gates: int = 0
    two_qubit: int = 0
    clifford: int = 0
    t_count: int = 0
    rotations: int = 0
    max_cut_crossings: int = 0
    statevector_bytes: float = 0.0
    routes: Dict[str, str] = field(default_factory=dict)
    verdict: str = ""


_OPS = {ast.Add: operator.add, ast.Sub: operator.sub, ast.Mult: operator.mul, ast.Div: operator.truediv,
        ast.USub: operator.neg, ast.UAdd: operator.pos}


def _num(node):
    """Evaluate a tiny arithmetic AST: numbers, pi, + - * /. Anything else raises."""
    if isinstance(node, ast.Expression):
        return _num(node.body)
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return float(node.value)
    if isinstance(node, ast.Name) and node.id in ("pi", "π"):
        return math.pi
    if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
        return _OPS[type(node.op)](_num(node.left), _num(node.right))
    if isinstance(node, ast.UnaryOp) and type(node.op) in _OPS:
        return _OPS[type(node.op)](_num(node.operand))
    raise ValueError("unsupported expression")


def _clifford_angle(expr: str) -> bool:
    """True if an rz/p angle is a multiple of pi/2 (still Clifford)."""
    if len(expr) > 200:
        return False
    try:
        v = _num(ast.parse(expr.replace("π", "pi"), mode="eval"))
    except Exception:
        return False
    k = v / (math.pi / 2)
    return abs(k - round(k)) < 1e-9


def parse(src: str) -> Tuple[int, List[Tuple[str, str, List[int]]]]:
    src = re.sub(r"//[^\n]*", "", re.sub(r"/\*.*?\*/", "", src, flags=re.S))
    regs: Dict[str, Tuple[int, int]] = {}
    n = 0
    ops = []
    for raw in src.split(";"):
        s = " ".join(raw.split())
        if not s:
            continue
        m = re.fullmatch(r"(?:qubit\s*\[(\d+)\]\s*(\w+)|qubit\s+(\w+)|qreg\s+(\w+)\s*\[(\d+)\])", s)
        if m:
            size, name = (int(m.group(1)), m.group(2)) if m.group(1) else ((1, m.group(3)) if m.group(3) else (int(m.group(5)), m.group(4)))
            regs[name] = (n, size); n += size; continue
        if SKIP.match(s) or "=" in s and "measure" in s:
            continue
        m = re.fullmatch(r"(\w+)\s*(?:\(([^)]*)\))?\s+(.+)", s)
        if not m:
            continue
        qs = []
        for tok in m.group(3).split(","):
            t = re.fullmatch(r"\s*(\w+)\s*(?:\[\s*(\d+)\s*\])?\s*", tok)
            if not t or t.group(1) not in regs:
                qs = []; break
            base, size = regs[t.group(1)]
            qs.append(base + int(t.group(2)) if t.group(2) else base)
        if qs:
            ops.append((m.group(1), m.group(2) or "", qs))
    return n, ops


def analyze(src: str, memory_gb: float = 64.0) -> Report:
    n, ops = parse(src)
    r = Report(qubits=n, gates=len(ops))
    cross = [0] * max(n - 1, 0)
    for g, arg, qs in ops:
        if len(qs) >= 2:
            r.two_qubit += 1
            lo, hi = min(qs), max(qs)
            for c in range(lo, hi):
                cross[c] += 1
        if g in CLIFFORD or (g in {"rz", "p", "u1"} and _clifford_angle(arg)):
            r.clifford += 1
        elif g in T_LIKE:
            r.t_count += 1
        elif g in THREEQ:
            r.t_count += THREEQ[g]
        else:
            r.rotations += 1
    r.max_cut_crossings = max(cross) if cross else 0
    r.statevector_bytes = 16.0 * 2 ** n if n else 0
    sv_ok = r.statevector_bytes <= memory_gb * 1e9
    r.routes["statevector"] = f"{'EASY' if sv_ok else 'TOO BIG'}: needs {human_bytes(r.statevector_bytes)} (limit {memory_gb:g} GB)"
    if r.rotations == 0:
        cost = 0.396 * r.t_count
        r.routes["stabilizer"] = ("EASY: Clifford-only, polynomial time (Gottesman-Knill)" if r.t_count == 0
                                  else f"{'EASY' if cost <= 40 else 'HARD'}: T-count {r.t_count}, about 2^{cost:.0f} stabilizer terms")
    else:
        r.routes["stabilizer"] = f"N/A: {r.rotations} arbitrary-angle rotation(s)"
    chi_exp = max((min(c, i + 1, n - i - 1) for i, c in enumerate(cross)), default=0)
    r.routes["mps"] = f"{'EASY' if chi_exp <= 20 else 'HARD'}: bond dimension at most 2^{chi_exp}"
    easy = [k for k, v in r.routes.items() if v.startswith("EASY")]
    r.verdict = (f"CLASSICALLY SIMULABLE via {', '.join(easy)}. You probably don't need a QPU for this circuit." if easy
                 else "LIKELY NEEDS QUANTUM HARDWARE: no cheap classical route found by these checks.")
    return r


def human_bytes(b: float) -> str:
    for u, d in (("PB", 1e15), ("TB", 1e12), ("GB", 1e9), ("MB", 1e6), ("KB", 1e3)):
        if b >= d:
            return f"{b / d:.3g} {u}"
    return f"{b:.0f} B"
