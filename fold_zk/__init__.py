"""FOLD-ZK: High-Performance ZK-SNARK R1CS Circuit Equivalence & Under-Constrained Detector.

Powered by FOLD (Finite Orbit-Lattice Decomposition).
"""

from .circuits import (
    build_bigmult_256,
    build_bigmult_carried,
    build_bitify,
    build_is_zero,
    build_multi_root_bug,
    build_poseidon_full,
    build_poseidon_round,
)
from .field import BLS12_381_PRIME, BN254_PRIME
from .peeler import FpSparsePoly, verify_circuit_equivalence, verify_circuit_symbolic_flint
from .r1cs_parser import R1CSCircuit
from .underconstrained import find_underconstrained_signals, verify_witness

__version__ = "0.2.0"
__all__ = [
    "BN254_PRIME",
    "BLS12_381_PRIME",
    "R1CSCircuit",
    "FpSparsePoly",
    "verify_circuit_equivalence",
    "verify_circuit_symbolic_flint",
    "find_underconstrained_signals",
    "verify_witness",
    "build_bigmult_256",
    "build_bigmult_carried",
    "build_poseidon_round",
    "build_poseidon_full",
    "build_bitify",
    "build_is_zero",
    "build_multi_root_bug",
]
