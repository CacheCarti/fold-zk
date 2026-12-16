"""Automated On-Variety Under-Constrained Signal Detector for ZK-SNARK R1CS Circuits.

Combines:
1. Topological & quadratic constraint solver to construct true on-variety witnesses w*.
2. Multi-root branch testing (Tonelli-Shanks) to catch nonlinear ambiguities (e.g. w^2 = 1).
3. Boundary (zero-input) probing to catch conditional bugs (e.g. IsZero inverse leaks).
4. C-level FLINT fmpz_mod_mat Jacobian nullspace analysis ON the variety + PoC counterexample
   witness generation (w1 != w2 with identical inputs satisfying 100% of constraints).
"""

import random
import time
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .field import (
    BN254_PRIME,
    f_add,
    f_inv,
    f_mul,
    f_neg,
    f_sqrt_modp,
    f_sub,
    rref_nullspace_modp,
)
from .r1cs_parser import Constraint, R1CSCircuit


def eval_lc(lc: Dict[int, int], witness: Sequence[int], p: int = BN254_PRIME) -> int:
  """Evaluate linear combination sum(coeff * w[wire_id]) mod p."""
  acc = 0
  for wid, coeff in lc.items():
    acc = (acc + coeff * witness[wid]) % p
  return acc


def verify_witness(circuit: R1CSCircuit, witness: Sequence[int]) -> bool:
  """Verify that a concrete witness vector satisfies 100% of R1CS constraints mod p."""
  p = circuit.prime
  if len(witness) != circuit.n_wires or witness[0] % p != 1:
    return False
  for A, B, C in circuit.constraints:
    if (eval_lc(A, witness, p) * eval_lc(B, witness, p) - eval_lc(C, witness, p)) % p != 0:
      return False
  return True


def f_sqrt_modp_fast(n: int, p: int) -> Optional[int]:
  n %= p
  if n == 0:
    return 0
  if n == 1:
    return 1
  return f_sqrt_modp(n, p)


def _solve_1var_constraint(
    c: Constraint,
    unknown_w: int,
    known: Dict[int, int],
    p: int,
    root_cache: Optional[Dict[Tuple[int, int, int], List[int]]] = None,
) -> Optional[List[int]]:
  """Solve A(w)*B(w) - C(w) = 0 mod p for a single unknown wire."""
  A, B, C = c
  a_u = A.get(unknown_w, 0) % p
  a_const = sum(coeff * known[w] for w, coeff in A.items() if w != unknown_w) % p
  b_u = B.get(unknown_w, 0) % p
  b_const = sum(coeff * known[w] for w, coeff in B.items() if w != unknown_w) % p
  c_u = C.get(unknown_w, 0) % p
  c_const = sum(coeff * known[w] for w, coeff in C.items() if w != unknown_w) % p

  q2 = (a_u * b_u) % p
  q1 = (a_u * b_const + b_u * a_const - c_u) % p
  q0 = (a_const * b_const - c_const) % p

  if q2 == 0:
    if q1 == 0:
      return None if q0 == 0 else []
    return [(-q0 * f_inv(q1, p)) % p]

  key = (q2, q1, q0)
  if root_cache is not None and key in root_cache:
    return root_cache[key]

  disc = (q1 * q1 - 4 * q2 * q0) % p
  sqrt_d = f_sqrt_modp_fast(disc, p)
  if sqrt_d is None:
    res: List[int] = []
  else:
    inv_2q2 = f_inv((2 * q2) % p, p)
    r1 = ((-q1 + sqrt_d) * inv_2q2) % p
    r2 = ((-q1 - sqrt_d) * inv_2q2) % p
    res = [r1] if r1 == r2 else sorted([r1, r2])

  if root_cache is not None:
    root_cache[key] = res
  return res


def _propagate_known(
    circuit: R1CSCircuit,
    known: Dict[int, int],
    branch_choices: Optional[List[Tuple[int, List[int]]]] = None,
    root_cache: Optional[Dict[Tuple[int, int, int], List[int]]] = None,
) -> Optional[Dict[int, int]]:
  """Propagate known wire values across R1CS constraints to solve an on-variety witness."""
  p = circuit.prime
  if root_cache is None:
    root_cache = {}
  cur = dict(known)
  changed = True
  while changed:
    changed = False
    for A, B, C in circuit.constraints:
      wires = set(A.keys()) | set(B.keys()) | set(C.keys())
      unknowns = [w for w in wires if w not in cur]
      if len(unknowns) == 0:
        va = sum(coeff * cur[w] for w, coeff in A.items()) % p
        vb = sum(coeff * cur[w] for w, coeff in B.items()) % p
        vc = sum(coeff * cur[w] for w, coeff in C.items()) % p
        if (va * vb - vc) % p != 0:
          return None
      elif len(unknowns) == 1:
        u = unknowns[0]
        roots = _solve_1var_constraint((A, B, C), u, cur, p, root_cache)
        if roots is not None:
          if len(roots) == 0:
            return None
          cur[u] = roots[0]
          changed = True
          if len(roots) > 1 and branch_choices is not None:
            branch_choices.append((u, roots))
  return cur


def _solve_on_variety(
    circuit: R1CSCircuit,
    input_vals: Dict[int, int],
    rng: random.Random,
) -> Tuple[Optional[List[int]], Optional[Tuple[List[int], List[int], List[int]]]]:
  """Construct an on-variety witness w* for input_vals, checking multi-root branches."""
  p = circuit.prime
  known: Dict[int, int] = {0: 1}
  for w, v in input_vals.items():
    known[w] = v % p

  branches: List[Tuple[int, List[int]]] = []
  solved = _propagate_known(circuit, known, branches)
  if solved is None:
    return None, None

  if len(solved) < circuit.n_wires:
    rem_wires = sorted(w for w in range(circuit.n_wires) if w not in solved)
    lin_rows = []
    w2idx = {w: idx for idx, w in enumerate(rem_wires)}
    for A, B, C in circuit.constraints:
      uA = [w for w in A if w not in solved]
      uB = [w for w in B if w not in solved]
      if not uA or not uB:
        if not uA and not uB:
          continue
        row = [0] * (len(rem_wires) + 1)
        if not uA:
          va = sum(c * solved[w] for w, c in A.items()) % p
          rhs = (
              sum(c * solved[w] for w, c in C.items() if w in solved)
              - va * sum(c * solved[w] for w, c in B.items() if w in solved)
          ) % p
          for w, c in B.items():
            if w in w2idx:
              row[w2idx[w]] = (row[w2idx[w]] + va * c) % p
          for w, c in C.items():
            if w in w2idx:
              row[w2idx[w]] = (row[w2idx[w]] - c) % p
        else:
          vb = sum(c * solved[w] for w, c in B.items()) % p
          rhs = (
              sum(c * solved[w] for w, c in C.items() if w in solved)
              - vb * sum(c * solved[w] for w, c in A.items() if w in solved)
          ) % p
          for w, c in A.items():
            if w in w2idx:
              row[w2idx[w]] = (row[w2idx[w]] + vb * c) % p
          for w, c in C.items():
            if w in w2idx:
              row[w2idx[w]] = (row[w2idx[w]] - c) % p
        row[-1] = rhs
        lin_rows.append(row)

    if lin_rows:
      aug_pivs, aug_frees, aug_ns = rref_nullspace_modp(lin_rows, len(lin_rows), len(rem_wires) + 1, p)
      sol_vec = None
      for vec in aug_ns:
        if vec[-1] != 0:
          inv_l = f_inv((-vec[-1]) % p, p)
          sol_vec = [(vec[idx] * inv_l) % p for idx in range(len(rem_wires))]
          break
      if sol_vec is not None:
        for vec in aug_ns:
          if vec[-1] == 0:
            t_r = rng.randint(1, min(p - 1, 10**9))
            for idx in range(len(rem_wires)):
              sol_vec[idx] = (sol_vec[idx] + t_r * vec[idx]) % p
        for idx, w in enumerate(rem_wires):
          solved[w] = sol_vec[idx]

  for w in range(circuit.n_wires):
    if w not in solved:
      solved[w] = rng.randint(1, p - 1)

  w1 = [solved[i] for i in range(circuit.n_wires)]
  if not verify_witness(circuit, w1):
    return None, None

  # Check multi-root branches for global non-uniqueness (e.g. w^2 = 1)
  for b_wire, roots in branches[:8]:
    for alt_r in roots[1:]:
      alt_known = dict(known)
      alt_known[b_wire] = alt_r
      alt_solved = _propagate_known(circuit, alt_known, None)
      if alt_solved is not None:
        for w in range(circuit.n_wires):
          if w not in alt_solved:
            alt_solved[w] = w1[w]
        w2 = [alt_solved[i] for i in range(circuit.n_wires)]
        if w2 != w1 and verify_witness(circuit, w2):
          diff_wires = [w for w in range(circuit.n_wires) if w1[w] != w2[w]]
          return w1, (w1, w2, diff_wires)

  return w1, None


def _build_counterexample(
    circuit: R1CSCircuit,
    w1: List[int],
    non_input_wires: List[int],
    nullspace: List[List[int]],
) -> Optional[Tuple[List[int], List[int]]]:
  """Construct a concrete second valid witness w2 != w1 along nullspace directions."""
  p = circuit.prime
  for vec in nullspace[:8]:
    for t in (1, 2, 7, 13):
      w2 = list(w1)
      changed = False
      for col, delta in enumerate(vec):
        if delta != 0:
          wid = non_input_wires[col]
          w2[wid] = (w1[wid] + t * delta) % p
          changed = True
      if changed and w2 != w1 and verify_witness(circuit, w2):
        return (w1, w2)
  return None


def find_underconstrained_signals(
    circuit: R1CSCircuit,
    seed: int = 2026,
) -> Dict[str, Any]:
  """Analyze R1CS circuit for under-constrained signals using on-variety witness solving,
  multi-root quadratic branch checks, and C-level FLINT Jacobian RREF.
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
        "on_variety": True,
        "n_underconstrained": 0,
        "underconstrained_wires": [],
        "degrees_of_freedom": 0,
        "nullspace_dimension": 0,
        "witness_wires_tested": 0,
        "multi_root_bug": False,
        "counterexample": None,
        "time_seconds": time.perf_counter() - t0,
    }

  # Try solving on-variety with generic random inputs first, then boundary (0)
  candidate_inputs: List[Dict[int, int]] = [
      {w: rng.randint(2, min(p - 1, 10**18)) for w in all_in},
      {w: 0 for w in all_in},
  ]

  multi_ce = None
  all_unconstrained: Set[int] = set()
  max_dof = 0
  counterexample: Optional[Tuple[List[int], List[int]]] = None
  any_on_variety = False

  for inp in candidate_inputs:
    w_cand, m_ce = _solve_on_variety(circuit, inp, rng)
    if w_cand is None:
      continue
    any_on_variety = True
    if m_ce is not None and multi_ce is None:
      multi_ce = m_ce
      counterexample = (m_ce[0], m_ce[1])
      all_unconstrained.update(m_ce[2])

    m = circuit.m_constraints
    J: List[List[int]] = [[0] * n_non_in for _ in range(m)]
    for k, (A, B, C) in enumerate(circuit.constraints):
      val_A = eval_lc(A, w_cand, p)
      val_B = eval_lc(B, w_cand, p)
      active_wires = (set(A.keys()) | set(B.keys()) | set(C.keys())) & set(non_input_wires)
      for wid in active_wires:
        col = wire_to_col[wid]
        a_j = A.get(wid, 0)
        b_j = B.get(wid, 0)
        c_j = C.get(wid, 0)
        J[k][col] = (val_A * b_j + val_B * a_j - c_j) % p

    _, free_cols, nullspace = rref_nullspace_modp(J, m, n_non_in, p)
    if len(free_cols) > max_dof:
      max_dof = len(free_cols)
    for col in free_cols:
      all_unconstrained.add(non_input_wires[col])
    for vec in nullspace:
      for col, val in enumerate(vec):
        if val != 0:
          all_unconstrained.add(non_input_wires[col])
    if nullspace and counterexample is None:
      counterexample = _build_counterexample(circuit, w_cand, non_input_wires, nullspace)

    if counterexample is not None and len(all_unconstrained) > 0:
      break

  if not any_on_variety:
    w_fb = [1] + [rng.randint(2, p - 1) for _ in range(circuit.n_wires - 1)]
    m = circuit.m_constraints
    J = [[0] * n_non_in for _ in range(m)]
    for k, (A, B, C) in enumerate(circuit.constraints):
      val_A = eval_lc(A, w_fb, p)
      val_B = eval_lc(B, w_fb, p)
      for wid in (set(A.keys()) | set(B.keys()) | set(C.keys())) & set(non_input_wires):
        col = wire_to_col[wid]
        J[k][col] = (val_A * B.get(wid, 0) + val_B * A.get(wid, 0) - C.get(wid, 0)) % p
    _, free_cols, nullspace = rref_nullspace_modp(J, m, n_non_in, p)
    max_dof = len(free_cols)
    for col in free_cols:
      all_unconstrained.add(non_input_wires[col])
    for vec in nullspace:
      for col, val in enumerate(vec):
        if val != 0:
          all_unconstrained.add(non_input_wires[col])

  underconstrained_wires = sorted(all_unconstrained)
  is_sound = len(underconstrained_wires) == 0
  dt = time.perf_counter() - t0

  return {
      "sound": is_sound,
      "on_variety": any_on_variety,
      "n_underconstrained": len(underconstrained_wires),
      "underconstrained_wires": underconstrained_wires,
      "degrees_of_freedom": max(max_dof, 1 if multi_ce is not None else 0),
      "nullspace_dimension": max_dof,
      "witness_wires_tested": n_non_in,
      "multi_root_bug": multi_ce is not None,
      "counterexample": counterexample,
      "time_seconds": dt,
  }
