"""FOLD-ZK: High-Performance ZK-SNARK R1CS Circuit Equivalence & Under-Constrained Detector.

Powered by FOLD (Finite Orbit-Lattice Decomposition).
"""

from .circuits import build_bigmult_256, build_bitify, build_poseidon_round
from .field import BLS12_381_PRIME, BN254_PRIME
from .peeler import FpSparsePoly, verify_circuit_equivalence
from .r1cs_parser import R1CSCircuit
from .underconstrained import find_underconstrained_signals

__version__ = "0.1.0"
__all__ = [
    "BN254_PRIME",
    "BLS12_381_PRIME",
    "R1CSCircuit",
    "FpSparsePoly",
    "verify_circuit_equivalence",
    "find_underconstrained_signals",
    "build_bigmult_256",
    "build_poseidon_round",
    "build_bitify",
]
