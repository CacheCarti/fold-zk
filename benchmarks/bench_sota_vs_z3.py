"""Head-to-head SOTA Benchmark: fold-zk (FLINT + On-Variety FOLD) vs Z3 SMT Solver."""

import os
import sys
import time
from typing import Any, Dict, List

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fold_zk import (
    BN254_PRIME,
    R1CSCircuit,
    build_bigmult_carried,
    build_bitify,
    build_is_zero,
    build_multi_root_bug,
    build_poseidon_full,
    find_underconstrained_signals,
)


def z3_check_uniqueness(circuit: R1CSCircuit, timeout_ms: int = 10000) -> Dict[str, Any]:
  """Standard SMT uniqueness encoding: does there exist W1 != W2 with same inputs?"""
  try:
    import z3
  except ImportError:
    return {"status": "no_z3", "time_seconds": 0.0}

  t0 = time.perf_counter()
  p = circuit.prime
  s = z3.Solver()
  s.set("timeout", timeout_ms)

  inputs = set(circuit.all_input_wires())
  w1 = [z3.Int("1") if i == 0 else z3.Int(f"w1_{i}") for i in range(circuit.n_wires)]
  w2 = [z3.Int("1") if i == 0 else (w1[i] if i in inputs else z3.Int(f"w2_{i}")) for i in range(circuit.n_wires)]

  s.add(w1[0] == 1)
  for i in range(1, circuit.n_wires):
    s.add(w1[i] >= 0, w1[i] < p)
    if i not in inputs:
      s.add(w2[i] >= 0, w2[i] < p)

  def _lc_z3(lc: Dict[int, int], vec: List[Any]) -> Any:
    terms = [coeff * vec[wid] for wid, coeff in lc.items() if coeff != 0]
    return z3.Sum(terms) if terms else z3.IntVal(0)

  for A, B, C in circuit.constraints:
    s.add((_lc_z3(A, w1) * _lc_z3(B, w1) - _lc_z3(C, w1)) % p == 0)
    s.add((_lc_z3(A, w2) * _lc_z3(B, w2) - _lc_z3(C, w2)) % p == 0)

  non_in = [i for i in range(1, circuit.n_wires) if i not in inputs]
  s.add(z3.Or([w1[i] != w2[i] for i in non_in]))

  res = s.check()
  dt = time.perf_counter() - t0
  return {"status": str(res), "time_seconds": dt}


def run_benchmarks() -> None:
  cases = [
      ("IsZero (buggy)", build_is_zero(buggy=True), False),
      ("MultiRoot (w^2=1)", build_multi_root_bug(), False),
      ("Num2Bits(64) (buggy)", build_bitify(64, omit_boolean_check=True), False),
      ("Num2Bits(256) (sound)", build_bitify(256, omit_boolean_check=False), True),
      ("BigMult256 Carried (buggy)", build_bigmult_carried(4, 64, inject_bug=True), False),
      ("BigMult256 Carried (sound)", build_bigmult_carried(4, 64, inject_bug=False), True),
      ("Poseidon-65 Full (sound)", build_poseidon_full(3, 8, 57), True),
  ]

  print("=" * 92)
  print(f"{'Circuit':<28} | {'Cons':>5} | {'Wires':>5} | {'fold-zk':<18} | {'Z3 SMT (10s cap)':<20}")
  print("-" * 92)

  for name, circ, expected_sound in cases:
    f_res = find_underconstrained_signals(circ)
    f_ok = (f_res["sound"] == expected_sound)
    f_tag = f"{'SOUND' if f_res['sound'] else 'BUG'}{' (CE)' if f_res['counterexample'] else ''} {f_res['time_seconds']*1000:.1f}ms"
    if not f_ok:
      f_tag += " [ERR]"

    z_res = z3_check_uniqueness(circ, timeout_ms=10000)
    z_tag = f"{z_res['status']} {z_res['time_seconds']*1000:.1f}ms"
    print(f"{name:<28} | {circ.m_constraints:>5} | {circ.n_wires:>5} | {f_tag:<18} | {z_tag:<20}")

  print("=" * 92)


if __name__ == "__main__":
  run_benchmarks()
