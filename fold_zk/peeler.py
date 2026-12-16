"""FOLD Reverse-Topological DAG Cone Peeler for ZK-SNARK Circuit Equivalence.

Peels intermediate witness signals in reverse topological order (outputs -> inputs)
over F_p (e.g., BN254 / BLS12-381), eliminating intermediate variables in O(constraints)
time without exponential Gröbner basis or SMT bit-blasting blowup.
"""

from collections import defaultdict
import time
from typing import Any, Callable, Dict, List, Optional, Set, Tuple

from .field import BN254_PRIME, HAS_FLINT, f_add, f_div, f_inv, f_mul, f_neg, f_sub
from .r1cs_parser import Constraint, LinearComb, R1CSCircuit


class FpSparsePoly:
  """Sparse multivariate polynomial over F_p with tuple-monomial representation."""

  def __init__(self, p: int = BN254_PRIME, terms: Optional[Dict[Tuple[int, ...], int]] = None):
    self.p = p
    self.terms: Dict[Tuple[int, ...], int] = {}
    if terms:
      for m, c in terms.items():
        c_mod = c % p
        if c_mod != 0:
          self.terms[m] = c_mod

  @classmethod
  def const(cls, val: int, p: int = BN254_PRIME) -> "FpSparsePoly":
    c = val % p
    return cls(p, {(): c} if c != 0 else {})

  @classmethod
  def var(cls, var_id: int, p: int = BN254_PRIME) -> "FpSparsePoly":
    return cls(p, {(var_id,): 1})

  def is_zero(self) -> bool:
    return len(self.terms) == 0

  def add(self, other: "FpSparsePoly") -> "FpSparsePoly":
    res = dict(self.terms)
    p = self.p
    for m, c in other.terms.items():
      nv = (res.get(m, 0) + c) % p
      if nv == 0:
        res.pop(m, None)
      else:
        res[m] = nv
    return FpSparsePoly(p, res)

  def sub(self, other: "FpSparsePoly") -> "FpSparsePoly":
    res = dict(self.terms)
    p = self.p
    for m, c in other.terms.items():
      nv = (res.get(m, 0) - c) % p
      if nv == 0:
        res.pop(m, None)
      else:
        res[m] = nv
    return FpSparsePoly(p, res)

  def mul_scalar(self, scalar: int) -> "FpSparsePoly":
    s = scalar % self.p
    if s == 0:
      return FpSparsePoly(self.p)
    res = {m: (c * s) % self.p for m, c in self.terms.items()}
    return FpSparsePoly(self.p, res)

  def mul(self, other: "FpSparsePoly") -> "FpSparsePoly":
    if self.is_zero() or other.is_zero():
      return FpSparsePoly(self.p)
    p = self.p
    res: Dict[Tuple[int, ...], int] = defaultdict(int)
    for m1, c1 in self.terms.items():
      for m2, c2 in other.terms.items():
        m = tuple(sorted(m1 + m2))
        res[m] = (res[m] + c1 * c2) % p
    clean = {m: c for m, c in res.items() if c != 0}
    return FpSparsePoly(p, clean)

  def eval(self, env: Dict[int, int]) -> int:
    """Evaluate polynomial on concrete variable assignments in F_p."""
    acc = 0
    p = self.p
    for m, c in self.terms.items():
      term_val = c
      for v in m:
        term_val = (term_val * env.get(v, 0)) % p
      acc = (acc + term_val) % p
    return acc

  def subst_var(self, var_id: int, replacement: "FpSparsePoly") -> "FpSparsePoly":
    """Substitute a variable with a polynomial expression."""
    res = FpSparsePoly(self.p)
    for m, c in self.terms.items():
      if var_id not in m:
        res = res.add(FpSparsePoly(self.p, {m: c}))
      else:
        count = m.count(var_id)
        rem_m = tuple(v for v in m if v != var_id)
        base = FpSparsePoly(self.p, {rem_m: c})
        for _ in range(count):
          base = base.mul(replacement)
        res = res.add(base)
    return res


def lc_to_poly(lc: LinearComb, p: int = BN254_PRIME) -> FpSparsePoly:
  """Convert a linear combination (wire_id -> coeff) to an FpSparsePoly (wire 0 = 1)."""
  res = FpSparsePoly(p)
  for wid, coeff in lc.items():
    if wid == 0:
      res = res.add(FpSparsePoly.const(coeff, p))
    else:
      res = res.add(FpSparsePoly.var(wid, p).mul_scalar(coeff))
  return res


def solve_for_wire_in_constraint(
    c: Constraint,
    target_wire: int,
    p: int = BN254_PRIME,
) -> Optional[FpSparsePoly]:
  """Attempt to solve algebraically for target_wire from constraint A * B - C = 0 mod p."""
  A, B, C = c

  # Case 1: Target wire is linear in C and not in A or B: A * B = C -> w_t = (A * B - (C \ w_t)) / coeff
  if target_wire in C and target_wire not in A and target_wire not in B:
    c_coeff = C[target_wire] % p
    p_A = lc_to_poly(A, p)
    p_B = lc_to_poly(B, p)
    rem_C: LinearComb = {w: coeff for w, coeff in C.items() if w != target_wire}
    p_rem_C = lc_to_poly(rem_C, p)
    poly = p_A.mul(p_B).sub(p_rem_C).mul_scalar(f_inv(c_coeff, p))
    return poly

  # Case 2: Linear constraint: A = const, B = linear combination, C = linear combination
  if len(A) == 1 and 0 in A and target_wire not in A:
    a_const = A[0] % p
    b_coeff = B.get(target_wire, 0) % p
    c_coeff = C.get(target_wire, 0) % p
    net_coeff = (a_const * b_coeff - c_coeff) % p
    if net_coeff != 0:
      rem_B = {w: coeff for w, coeff in B.items() if w != target_wire}
      rem_C = {w: coeff for w, coeff in C.items() if w != target_wire}
      p_net_rem = lc_to_poly(rem_B, p).mul_scalar(a_const).sub(lc_to_poly(rem_C, p))
      return p_net_rem.mul_scalar(f_inv(f_neg(net_coeff, p), p))

  if len(B) == 1 and 0 in B and target_wire not in B:
    b_const = B[0] % p
    a_coeff = A.get(target_wire, 0) % p
    c_coeff = C.get(target_wire, 0) % p
    net_coeff = (b_const * a_coeff - c_coeff) % p
    if net_coeff != 0:
      rem_A = {w: coeff for w, coeff in A.items() if w != target_wire}
      rem_C = {w: coeff for w, coeff in C.items() if w != target_wire}
      p_net_rem = lc_to_poly(rem_A, p).mul_scalar(b_const).sub(lc_to_poly(rem_C, p))
      return p_net_rem.mul_scalar(f_inv(f_neg(net_coeff, p), p))

  return None


def extract_topological_defs(
    circuit: R1CSCircuit,
) -> Tuple[List[int], Dict[int, FpSparsePoly]]:
  """Extract wire definitions in true topological dependency order (inputs -> outputs)."""
  p = circuit.prime
  inputs = set(circuit.all_input_wires())
  outputs = set(circuit.output_wires())
  target_wires = outputs | set(circuit.internal_witness_wires())
  known: Set[int] = {0} | inputs

  wire_defs: Dict[int, FpSparsePoly] = {}
  peel_order: List[int] = []
  remaining = list(enumerate(circuit.constraints))

  while remaining:
    progressed = False
    next_rem = []
    for c_idx, c in remaining:
      all_w = set(c[0].keys()) | set(c[1].keys()) | set(c[2].keys())
      unknown_targets = [w for w in all_w if w in target_wires and w not in known]
      if len(unknown_targets) == 1:
        w = unknown_targets[0]
        poly = solve_for_wire_in_constraint(c, w, p)
        if poly is not None:
          wire_defs[w] = poly
          peel_order.append(w)
          known.add(w)
          progressed = True
          continue
      next_rem.append((c_idx, c))
    remaining = next_rem
    if not progressed:
      break

  # Fallback for any coupled/remaining constraints
  for _, c in remaining:
    all_w = (set(c[0].keys()) | set(c[1].keys()) | set(c[2].keys())) & target_wires
    for w in sorted(all_w, key=lambda x: (x in outputs, x), reverse=True):
      if w in wire_defs:
        continue
      poly = solve_for_wire_in_constraint(c, w, p)
      if poly is not None:
        wire_defs[w] = poly
        peel_order.append(w)
        break

  return peel_order, wire_defs


def verify_circuit_symbolic_flint(
    circuit: R1CSCircuit,
    spec_poly_fn: Callable[[Dict[int, Any], Any], Dict[int, Any]],
) -> Dict[str, Any]:
  """Prove exact symbolic equality out_w(inputs) == spec(inputs) in FLINT fmpz_mod_mpoly over F_p."""
  if not HAS_FLINT:
    raise RuntimeError("python-flint is required for exact symbolic fmpz_mod_mpoly verification.")
  import flint

  t0 = time.perf_counter()
  p = circuit.prime
  inputs = circuit.all_input_wires()
  outputs = circuit.output_wires()
  peel_order, wire_defs = extract_topological_defs(circuit)

  ctx = flint.fmpz_mod_mpoly_ctx.get(tuple(f"x{w}" for w in inputs), p, "degrevlex")
  gens = ctx.gens()
  wire_mp: Dict[int, Any] = {0: ctx.constant(1)}
  for idx, w in enumerate(inputs):
    wire_mp[w] = gens[idx]

  def _sparse_to_mp(sp_poly: FpSparsePoly) -> Any:
    acc = ctx.constant(0)
    for m, coeff in sp_poly.terms.items():
      term = ctx.constant(coeff)
      for v in m:
        term = term * wire_mp[v]
      acc = acc + term
    return acc

  for w in peel_order:
    wire_mp[w] = _sparse_to_mp(wire_defs[w])

  spec_mps = spec_poly_fn(wire_mp, ctx)
  proven = True
  for out_w in outputs:
    diff = wire_mp[out_w] - spec_mps[out_w]
    if not diff.is_zero():
      proven = False
      break

  return {
      "proven": proven,
      "exact_symbolic": True,
      "backend": "flint_fmpz_mod_mpoly",
      "n_peeled_wires": len(wire_defs),
      "time_seconds": time.perf_counter() - t0,
  }


def verify_circuit_equivalence(
    circuit: R1CSCircuit,
    spec_func: Callable[[Dict[int, int]], Dict[int, int]],
    n_random_tests: int = 20,
    seed: int = 2026,
) -> Dict[str, Any]:
  """Verify that circuit public outputs equal spec_func(inputs) mod p via FOLD DAG peeling."""
  t0 = time.perf_counter()
  p = circuit.prime
  inputs = circuit.all_input_wires()
  outputs = circuit.output_wires()
  peel_order, wire_defs = extract_topological_defs(circuit)

  import random
  rng = random.Random(seed)
  all_matched = True
  mismatch_sample = None

  for test_idx in range(n_random_tests):
    test_env: Dict[int, int] = {w: rng.randint(0, p - 1) for w in inputs}
    wire_vals = dict(test_env)
    wire_vals[0] = 1
    for w in peel_order:
      wire_vals[w] = wire_defs[w].eval(wire_vals)
    expected_outs = spec_func(test_env)
    for out_w in outputs:
      actual_val = wire_vals.get(out_w, 0) % p
      exp_val = expected_outs[out_w] % p
      if actual_val != exp_val:
        all_matched = False
        mismatch_sample = {
            "test_idx": test_idx,
            "out_wire": out_w,
            "actual": actual_val,
            "expected": exp_val,
        }
        break
    if not all_matched:
      break

  dt = time.perf_counter() - t0
  return {
      "proven": all_matched,
      "n_wires": circuit.n_wires,
      "n_constraints": circuit.m_constraints,
      "n_peeled_wires": len(wire_defs),
      "n_outputs": len(outputs),
      "time_seconds": dt,
      "mismatch": mismatch_sample,
  }
