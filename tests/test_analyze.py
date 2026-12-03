import subprocess, sys, unittest
from pathlib import Path
from qsim_check.analyze import analyze

EX = Path(__file__).resolve().parents[1] / "examples" / "ghz50.qasm"


def random_dense(n, layers):
    s = f"OPENQASM 3; qubit[{n}] q;"
    for L in range(layers):
        for i in range(n):
            s += f"rx(0.{(i * 7 + L) % 9 + 1}) q[{i}];"
        for i in range(L % 2, n - 1, 2):
            s += f"cx q[{i}], q[{(i + n // 2) % n}];"
    return s


class T(unittest.TestCase):
    def test_ghz50_is_easy(self):
        r = analyze(EX.read_text())
        self.assertEqual(r.qubits, 50); self.assertEqual(r.t_count, 0)
        self.assertTrue(r.routes["stabilizer"].startswith("EASY"))
        self.assertTrue(r.routes["statevector"].startswith("TOO BIG"))  # 2^50*16 B = 18 PB
        self.assertTrue(r.routes["mps"].startswith("EASY"))
        self.assertTrue(r.verdict.startswith("CLASSICALLY"))

    def test_small_circuit_statevector(self):
        r = analyze("OPENQASM 3; qubit[10] q; rx(0.3) q[0]; cx q[0], q[1];")
        self.assertTrue(r.routes["statevector"].startswith("EASY"))
        self.assertTrue(r.routes["stabilizer"].startswith("N/A"))

    def test_clifford_angles(self):
        r = analyze("OPENQASM 3; qubit[2] q; rz(pi/2) q[0]; rz(pi) q[1]; rz(0.1) q[0];")
        self.assertEqual(r.clifford, 2); self.assertEqual(r.rotations, 1)

    def test_t_count_and_toffoli(self):
        r = analyze("OPENQASM 3; qubit[3] q; t q[0]; tdg q[1]; ccx q[0], q[1], q[2];")
        self.assertEqual(r.t_count, 9)

    def test_dense_large_is_hard(self):
        r = analyze(random_dense(60, 60))
        self.assertTrue(r.verdict.startswith("LIKELY NEEDS"), r.routes)

    def test_qasm2_registers(self):
        r = analyze('OPENQASM 2.0; include "qelib1.inc"; qreg a[2]; qreg b[3]; cx a[1], b[2];')
        self.assertEqual(r.qubits, 5); self.assertEqual(r.max_cut_crossings, 1)

    def test_cli_gate(self):
        p = subprocess.run([sys.executable, "-m", "qsim_check.cli", str(EX), "--require-quantum"], capture_output=True, text=True)
        self.assertEqual(p.returncode, 1); self.assertIn("CLASSICALLY SIMULABLE", p.stdout)


if __name__ == "__main__":
    unittest.main()
