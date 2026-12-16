"""Unit and benchmark test suite for fold-zk."""

import os
import sys
from typing import Dict

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fold_zk.circuits import build_bigmult_256, build_bitify, build_poseidon_round
from fold_zk.field import BN254_PRIME, f_add, f_div, f_inv, f_mul, f_sub, rref_nullspace_modp
from fold_zk.peeler import FpSparsePoly, verify_circuit_equivalence
from fold_zk.r1cs_parser import R1CSCircuit
from fold_zk.underconstrained import find_underconstrained_signals


def test_finite_field_basic():
  p = BN254_PRIME
  a = 12345678901234567890
  b = 98765432109876543210
  assert f_add(a, b, p) == (a + b) % p
  assert f_sub(a, b, p) == (a - b) % p
  assert f_mul(a, b, p) == (a * b) % p
  inv_a = f_inv(a, p)
  assert f_mul(a, inv_a, p) == 1
  assert f_div(b, a, p) == (b * inv_a) % p


def test_r1cs_binary_roundtrip(tmp_path):
  c = R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=5,
      n_pub_out=1,
      n_pub_in=2,
      n_prv_in=0,
      constraints=[
          ({2: 1}, {3: 1}, {4: 1}),
          ({4: 1}, {0: 2}, {1: 1}),
      ],
  )
  fpath = str(tmp_path / "test.r1cs")
  c.save(fpath)
  c2 = R1CSCircuit.load(fpath)

  assert c2.prime == c.prime
  assert c2.field_size == c.field_size
  assert c2.n_wires == c.n_wires
  assert c2.n_pub_out == c.n_pub_out
  assert c2.n_pub_in == c.n_pub_in
  assert c2.m_constraints == c.m_constraints
  assert c2.constraints == c.constraints


def test_underconstrained_bigmult():
  # Sound BigMult 256
  c_sound = build_bigmult_256(inject_underconstrained=False)
  res_sound = find_underconstrained_signals(c_sound)
  assert res_sound["sound"] is True
  assert res_sound["n_underconstrained"] == 0

  # Buggy BigMult 256 with missing carry definition constraint on limb 3 (wire 4)
  c_bug = build_bigmult_256(inject_underconstrained=True)
  res_bug = find_underconstrained_signals(c_bug)
  assert res_bug["sound"] is False
  assert res_bug["n_underconstrained"] > 0
  assert 4 in res_bug["underconstrained_wires"]


def test_poseidon_round_equivalence():
  c_pos = build_poseidon_round(n_inputs=3, inject_underconstrained=False)

  def pos_spec(inputs: Dict[int, int]) -> Dict[int, int]:
    p = c_pos.prime
    sbox = [pow(inputs[4 + i], 5, p) for i in range(3)]
    outs = {}
    for i in range(3):
      val = 101 + i
      for j in range(3):
        val = (val + (i + 1) * (j + 2) * sbox[j]) % p
      outs[1 + i] = val
    return outs

  res = verify_circuit_equivalence(c_pos, pos_spec, n_random_tests=10)
  assert res["proven"] is True
  assert res["n_outputs"] == 3
  assert res["time_seconds"] < 1.0


def test_poseidon_underconstrained_detection():
  c_pos_bug = build_poseidon_round(n_inputs=3, inject_underconstrained=True)
  res = find_underconstrained_signals(c_pos_bug)
  assert res["sound"] is False
  assert res["n_underconstrained"] > 0


def test_bitify_underconstrained_detection():
  c_bit_bug = build_bitify(n_bits=32, omit_boolean_check=True)
  res = find_underconstrained_signals(c_bit_bug)
  assert res["sound"] is False
  assert res["degrees_of_freedom"] > 0
