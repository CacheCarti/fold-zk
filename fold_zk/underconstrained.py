"""Automated Under-Constrained Signal Detector for ZK-SNARK R1CS Circuits.

Detects under-constrained intermediate witness and output signals (the #1 cause
of ZK exploits) via Schwartz-Zippel Jacobian nullspace analysis over F_p.
"""

import random
import time
from typing import Any, Dict, List, Optional, Set, Tuple

from .field import BN254_PRIME, f_add, f_inv, f_mul, f_neg, f_sub, rref_nullspace_modp
from .r1cs_parser import Constraint, R1CSCircuit


def eval_lc(lc: Dict[int, int], witness: List[int], p: int = BN254_PRIME) -> int:
  """Evaluate linear combination sum(coeff * w[wire_id]) mod p."""
  acc = 0
  for wid, coeff in lc.items():
    acc = (acc + coeff * witness[wid]) % p
  return acc


def find_underconstrained_signals(
    circuit: R1CSCircuit,
    seed: int = 2026,
) -> Dict[str, Any]:
  """Analyze R1CS circuit for under-constrained signals.

  Returns:
      {
          "sound": bool,
          "n_underconstrained": int,
          "underconstrained_wires": List[int],
          "degrees_of_freedom": int,
          "nullspace_dimension": int,
          "witness_wires_tested": int,
          "time_seconds": float,
      }
  """
  t0 = time.perf_counter()
  p = circuit.prime
  rng = random.Random(seed)

  all_in = circuit.all_input_wires()
  non_input_wires = sorted(circuit.output_wires() + circuit.internal_witness_wires())
  n_non_in = len(non_input_wires)
  wire_to_col = {w: col for col, w in enumerate(non_input_wires)}

  if n_non_in == 0 or circuit.m_constraints == 0:
    return {
        "sound": True,
        "n_underconstrained": 0,
        "underconstrained_wires": [],
        "degrees_of_freedom": 0,
        "nullspace_dimension": 0,
        "witness_wires_tested": 0,
        "time_seconds": time.perf_counter() - t0,
    }

  # Generate randomized Schwartz-Zippel witness assignment
  w_rand = [0] * circuit.n_wires
  w_rand[0] = 1  # Wire 0 = 1
  for wid in range(1, circuit.n_wires):
    w_rand[wid] = rng.randint(1, p - 1)

  # Build Jacobian matrix J over F_p where J[k, col] = d(A_k*w * B_k*w - C_k*w) / d(w_j)
  # d(A*B - C)/dw_j = A(w) * B[j] + B(w) * A[j] - C[j] mod p
  m = circuit.m_constraints
  J: List[List[int]] = [[0] * n_non_in for _ in range(m)]

  for k, (A, B, C) in enumerate(circuit.constraints):
    val_A = eval_lc(A, w_rand, p)
    val_B = eval_lc(B, w_rand, p)
    active_wires = (set(A.keys()) | set(B.keys()) | set(C.keys())) & set(non_input_wires)
    for wid in active_wires:
      col = wire_to_col[wid]
      a_j = A.get(wid, 0)
      b_j = B.get(wid, 0)
      c_j = C.get(wid, 0)
      deriv = (val_A * b_j + val_B * a_j - c_j) % p
      J[k][col] = deriv

  piv_cols, free_cols, nullspace = rref_nullspace_modp(J, m, n_non_in, p)

  underconstrained_cols: Set[int] = set(free_cols)
  for vec in nullspace:
    for col, val in enumerate(vec):
      if val != 0:
        underconstrained_cols.add(col)

  underconstrained_wires = sorted([non_input_wires[col] for col in underconstrained_cols])
  is_sound = len(underconstrained_wires) == 0
  dt = time.perf_counter() - t0

  return {
      "sound": is_sound,
      "n_underconstrained": len(underconstrained_wires),
      "underconstrained_wires": underconstrained_wires,
      "degrees_of_freedom": len(free_cols),
      "nullspace_dimension": len(nullspace),
      "witness_wires_tested": n_non_in,
      "time_seconds": dt,
  }
