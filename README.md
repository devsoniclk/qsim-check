# qsim-check

**Does this circuit actually need a quantum computer?**

Before you spend QPU time, `qsim-check` reads an OpenQASM 2 or 3 circuit and checks three classical routes:

| Route | When it wins |
|---|---|
| Statevector | memory for 2^n amplitudes fits your machine |
| Stabilizer (Gottesman-Knill, plus Bravyi-Gosset T-count cost) | Clifford circuits, or few T gates |
| Matrix product state | low entanglement across every cut |

```bash
pip install git+https://github.com/devsoniclk/qsim-check
qsim-check examples/ghz50.qasm
qsim-check circuit.qasm --memory-gb 512 --require-quantum   # exit 1 if a laptop could do it
```

A 50 qubit GHZ circuit is famous-sounding and classically trivial: it is all Clifford. `qsim-check` says so in milliseconds.

Estimates are conservative upper bounds on classical cost, not proofs of quantum advantage. MIT licensed, no dependencies.
