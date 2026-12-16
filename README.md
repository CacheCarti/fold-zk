# fold-zk

A high-performance ZK-SNARK R1CS circuit equivalence verifier and automated under-constrained signal detector powered by **FOLD** (Finite Orbit-Lattice Decomposition).

---

## Why FOLD-ZK?

Under-constrained circuit bugs are the leading cause of critical vulnerabilities and multi-million dollar exploits in zero-knowledge cryptography. An under-constrained bug occurs when a prover can assign multiple distinct values to an intermediate witness or output wire for the same input while still satisfying every R1CS constraint.

Existing verification approaches face severe bottlenecks:
- **SMT Bit-Blasting (Z3, CVC5):** Translating 254-bit prime field arithmetic (BN254 / BLS12-381) into bitvectors generates millions of CNF clauses, causing SAT solvers to choke or time out.
- **Computer Algebra Systems (Singular, Macaulay2):** Buchberger's algorithm suffers doubly-exponential degree and memory blowup on thousands of quadratic constraints.

**FOLD-ZK** bypasses both bottlenecks by combining algebraic circuit topology with C-level FLINT finite-field algebra:
1. **On-Variety Witness Solver & Multi-Root Probing:** Solves R1CS constraints topologically over $\mathbb{F}_p$ (linear + quadratic Tonelli-Shanks + underdetermined FLINT RREF) to evaluate the Jacobian strictly **on the circuit variety** $w^*$, splits multi-root quadratic branches ($w^2 = 1$), and probes boundary inputs (`in = 0` for `IsZero`).
2. **FLINT C-Level `fmpz_mod_mat` Jacobian RREF & Exploit PoCs:** Computes exact 254-bit prime nullspaces in C (`python-flint`) and constructs verified concrete counterexample witness pairs $(w_1 \ne w_2)$ with identical public inputs.
3. **Topological DAG Cone Peeling & Exact FLINT `fmpz_mod_mpoly` Equivalence:** Peels witness DAGs in true dependency order and proves exact polynomial specification equality symbolically inside FLINT C without sampling (`verify_circuit_symbolic_flint`), alongside `O(constraints)` DAG verification for deep circuits (65-round Poseidon).
4. **Native Binary `.r1cs` Support & Lean 4 Certs:** Parses/serializes standard iden3 Circom / SnarkJS `.r1cs` files and emits Lean 4 `Int mod p` proof certificates.

---

## Head-to-Head SOTA Benchmark (`fold-zk` vs `Z3 5.5.0.0`)

Measured live on GCP `c2-standard-8` (Intel Xeon @ 3.10 GHz, `python-flint 0.9.0`, `z3-solver 5.5.0.0`, BN254 254-bit prime, `benchmarks/bench_sota_vs_z3.py`):

| Circuit (BN254) | Constraints | Wires | `fold-zk` (FLINT + On-Variety) | `Z3 5.5.0.0` (3 s cap) | Speedup |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`IsZero` (buggy)** | 1 | 4 | **`BUG (CE) 0.8 ms`** | `sat 135.2 ms` | **169×** |
| **`MultiRoot` ($w^2=1$)** | 3 | 4 | **`BUG (CE) 1.5 ms`** | `sat 122.2 ms` | **81×** |
| **`Num2Bits(64)` (buggy)** | 1 | 66 | **`BUG (CE) 1.4 ms`** | `sat 145.7 ms` | **104×** |
| **`Num2Bits(256)` (sound)** | 257 | 258 | **`SOUND 129.0 ms`** | `TIMEOUT (>3,000 ms)` | **>23×** |
| **`BigMult256` Carried (buggy)** | 448 | 452 | **`BUG (CE) 385.5 ms`** | `TIMEOUT (>3,000 ms)` | **>7.8×** |
| **`BigMult256` Carried (sound)** | 514 | 516 | **`SOUND 540.1 ms`** | `TIMEOUT (>3,000 ms)` | **>5.6×** |
| **`Poseidon-65` Full (8F+57P, sound)** | 438 | 442 | **`SOUND 772.1 ms`** | `TIMEOUT (>3,000 ms)` | **>3.9×** |

*(Legend: `CE` = concrete exploit counterexample witness pair $(w_1 \ne w_2)$ generated & verified against 100% of R1CS constraints.)*

*(Honest scope note: `fold-zk` uses on-variety witness solving, quadratic multi-root splitting, boundary probing, and FLINT `fmpz_mod_mat` Jacobian RREF. While it proves local uniqueness on the variety and catches classic nonlinear/conditional bugs with concrete PoCs, arbitrary deep multi-variable algebraic non-uniqueness without rank drop remains outside local Jacobian + single-branch splitting guarantees.)*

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
