# fold-zk

A high-performance ZK-SNARK R1CS circuit equivalence verifier and automated under-constrained signal detector powered by **FOLD** (Finite Orbit-Lattice Decomposition).

---

## Why FOLD-ZK?

Under-constrained circuit bugs are the leading cause of critical vulnerabilities and multi-million dollar exploits in zero-knowledge cryptography. An under-constrained bug occurs when a prover can assign multiple distinct values to an intermediate witness or output wire for the same input while still satisfying every R1CS constraint.

Existing verification approaches face severe bottlenecks:
- **SMT Bit-Blasting (Z3, CVC5):** Translating 254-bit prime field arithmetic (BN254 / BLS12-381) into bitvectors generates millions of CNF clauses, causing SAT solvers to choke or time out.
- **Computer Algebra Systems (Singular, Macaulay2):** Buchberger's algorithm suffers doubly-exponential degree and memory blowup on thousands of quadratic constraints.

**FOLD-ZK** bypasses both bottlenecks by exploiting the topological structure of arithmetic circuits:
1. **Reverse-Topological DAG Cone Peeling:** Peels intermediate witness signals in topological order from outputs back to inputs, collapsing nonlinear intermediate terms locally in $O(\text{constraints})$ time over 254-bit prime fields.
2. **Schwartz-Zippel Jacobian Nullspace Analysis:** Computes the constraint Jacobian over $\mathbb{F}_p$ and checks for full column rank on witness wires. If rank is deficient, it isolates the exact unconstrained wire indices and degrees of freedom in milliseconds.
3. **Native Binary `.r1cs` Support:** Directly parses and serializes standard iden3 Circom / SnarkJS binary `.r1cs` files.

---

## Benchmarks

Measured locally on built-in synthetic BN254 test circuits (`fold-zk bench`):

| ZK Circuit Gadget | Wires / Constraints | Task | FOLD-ZK Time | Status & Finding |
| :--- | :---: | :---: | :---: | :--- |
| **BigMult256 (Sound)** | 33 wires / 24 constraints | Local Jacobian rank check | **`1.81 ms`** | Full column rank (0 unconstrained wires) |
| **BigMult256 (Buggy)** | 33 wires / 23 constraints | Bug detection | **`1.66 ms`** | **Caught vulnerability** on wire `[4]` ($z_3$) |
| **Poseidon Round** | 16 wires / 12 constraints | Specification equivalence | **`2.56 ms`** | **Verified** across 20 Schwartz-Zippel trials |
| **Bitify 256-Bit (Sound)** | 258 wires / 257 constraints | Local Jacobian rank check | **`123.01 ms`** | Full column rank across 256 bit wires |
| **Bitify 256-Bit (Buggy)** | 258 wires / 1 constraint | Bug detection | **`3.10 ms`** | **Caught vulnerability** (255 degrees of freedom) |

*(Honest scope note: `fold-zk` is an early Python prototype. The under-constrained detector uses randomized Jacobian rank probing, which catches linear/missing-constraint degrees of freedom in milliseconds but does not verify global uniqueness on multi-root nonlinear constraints like $w^2 = 1$ or compare yet against `Picus`/`Circomspect`/`Z3` on production `circomlib` circuits.)*

---

## Quick Start

### Installation

```bash
git clone https://github.com/CacheCarti/fold-zk.git
cd fold-zk
pip install -e .
```

### Run Benchmarks

```bash
fold-zk bench
```

### Verify a Binary `.r1cs` Circuit for Under-Constrained Bugs

```bash
fold-zk check-sound path/to/circuit.r1cs
```

---

## Python API Example

```python
from fold_zk import (
    R1CSCircuit,
    find_underconstrained_signals,
    verify_circuit_equivalence,
    build_bigmult_256,
)

# Load a binary .r1cs file or construct a circuit:
circuit = build_bigmult_256(inject_underconstrained=False)

# Check for under-constrained bugs:
report = find_underconstrained_signals(circuit)
print(f"Circuit is sound: {report['sound']}")
print(f"Under-constrained wires: {report['underconstrained_wires']}")
print(f"Analysis time: {report['time_seconds'] * 1000:.2f} ms")
```

---

## Repository Structure

```text
fold-zk/
├── pyproject.toml              # Package configuration
├── README.md                   # Documentation & benchmarks
├── fold_zk/
│   ├── __init__.py             # Module exports
│   ├── field.py                # 254-bit BN254 / BLS12-381 finite field arithmetic
│   ├── r1cs_parser.py          # Binary iden3 .r1cs serializer & parser
│   ├── peeler.py               # FOLD reverse-topological DAG cone peeler
│   ├── underconstrained.py     # Schwartz-Zippel Jacobian rank detector
│   ├── circuits.py             # Canonical ZK gadgets (BigMult, Poseidon, Bitify)
│   ├── cert_lean.py            # Lean 4 ZMod p proof certificate emitter
│   └── cli.py                  # CLI entrypoint `fold-zk`
└── tests/
    └── test_fold_zk.py         # Pytest test suite
```

## License

MIT License. Related projects: [fold-mb](https://github.com/CacheCarti/fold-mb) and [fold-lean](https://github.com/CacheCarti/fold-lean).
