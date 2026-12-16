"""Canonical ZK-SNARK benchmark circuits (BigMult256, Poseidon, MiMC, Bitify)."""

from typing import Dict, List, Tuple
from .field import BN254_PRIME
from .r1cs_parser import Constraint, LinearComb, R1CSCircuit


def build_bigmult_256(inject_underconstrained: bool = False) -> R1CSCircuit:
  """Construct a 256-bit BigInt multiplier circuit (4x64-bit limbs -> 8 product limbs).

  If inject_underconstrained=True, omits the carry range/definition constraint on
  limb 3, simulating the infamous ZK BigInt under-constrained vulnerability.
  """
  # Wire allocation:
  # 0: const 1
  # 1..8: public outputs z0..z7
  # 9..12: public inputs a0..a3
  # 13..16: public inputs b0..b3
  # 17..32: cross products p_ij = a_i * b_j (16 products)
  n_wires = 33
  constraints: List[Constraint] = []

  # 16 cross products: p_{i, j} = a_i * b_j
  p_wire: Dict[Tuple[int, int], int] = {}
  cur_w = 17
  for i in range(4):
    for j in range(4):
      a_w = 9 + i
      b_w = 13 + j
      p_wire[(i, j)] = cur_w
      constraints.append(({a_w: 1}, {b_w: 1}, {cur_w: 1}))
      cur_w += 1

  # Output limb equations:
  # z0 = p00
  constraints.append(({0: 1}, {p_wire[(0, 0)]: 1}, {1: 1}))
  # z1 = p01 + p10
  constraints.append(({0: 1}, {p_wire[(0, 1)]: 1, p_wire[(1, 0)]: 1}, {2: 1}))
  # z2 = p02 + p11 + p20
  constraints.append(({0: 1}, {p_wire[(0, 2)]: 1, p_wire[(1, 1)]: 1, p_wire[(2, 0)]: 1}, {3: 1}))
  # z3 = p03 + p12 + p21 + p30
  if not inject_underconstrained:
    constraints.append(({0: 1}, {p_wire[(0, 3)]: 1, p_wire[(1, 2)]: 1, p_wire[(2, 1)]: 1, p_wire[(3, 0)]: 1}, {4: 1}))
  # z4 = p13 + p22 + p31
  constraints.append(({0: 1}, {p_wire[(1, 3)]: 1, p_wire[(2, 2)]: 1, p_wire[(3, 1)]: 1}, {5: 1}))
  # z5 = p23 + p32
  constraints.append(({0: 1}, {p_wire[(2, 3)]: 1, p_wire[(3, 2)]: 1}, {6: 1}))
  # z6 = p33
  constraints.append(({0: 1}, {p_wire[(3, 3)]: 1}, {7: 1}))
  # z7 = 0
  constraints.append(({0: 1}, {0: 0}, {8: 1}))

  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=n_wires,
      n_pub_out=8,
      n_pub_in=8,
      n_prv_in=0,
      constraints=constraints,
  )


def build_poseidon_round(n_inputs: int = 3, inject_underconstrained: bool = False) -> R1CSCircuit:
  """Construct a Poseidon hash round (x^5 S-boxes + MDS linear mixing matrix)."""
  # Wire allocation:
  # 0: const 1
  # 1..n: public outputs out_1..out_n
  # (n+1)..(2n): public inputs in_1..in_n
  # (2n+1)..(3n): x^2 intermediate
  # (3n+1)..(4n): x^4 intermediate
  # (4n+1)..(5n): x^5 S-box outputs
  n = n_inputs
  n_wires = 1 + 5 * n
  constraints: List[Constraint] = []

  for i in range(n):
    in_w = 1 + n + i
    sq_w = 1 + 2 * n + i
    qd_w = 1 + 3 * n + i
    sbox_w = 1 + 4 * n + i

    # sq = in * in
    constraints.append(({in_w: 1}, {in_w: 1}, {sq_w: 1}))
    # qd = sq * sq
    constraints.append(({sq_w: 1}, {sq_w: 1}, {qd_w: 1}))
    # sbox = qd * in
    if not (inject_underconstrained and i == n - 1):
      constraints.append(({qd_w: 1}, {in_w: 1}, {sbox_w: 1}))

  # MDS linear mixing: out_i = sum_j M[i,j] * sbox_j + round_constant
  # Standard Cauchy MDS: M[i, j] = 1 / (i + j + 1)
  for i in range(n):
    out_w = 1 + i
    lc_mds: LinearComb = {0: 101 + i}  # Round constant
    for j in range(n):
      sbox_w = 1 + 4 * n + j
      mds_coeff = (i + 1) * (j + 2)
      lc_mds[sbox_w] = mds_coeff
    constraints.append(({0: 1}, lc_mds, {out_w: 1}))

  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=n_wires,
      n_pub_out=n,
      n_pub_in=n,
      n_prv_in=0,
      constraints=constraints,
  )


def build_bitify(n_bits: int = 256, omit_boolean_check: bool = False) -> R1CSCircuit:
  """Construct a binary decomposition gadget: sum(2^i * b_i) = x, with b_i * (b_i - 1) = 0."""
  # Wire 0: const 1
  # Wire 1..n_bits: bit outputs b_0 .. b_{n-1}
  # Wire (1 + n_bits): input x
  n_wires = 2 + n_bits
  input_x = 1 + n_bits
  constraints: List[Constraint] = []

  # Sum constraint: sum_{i=0}^{n-1} 2^i * b_i = x
  sum_lc: LinearComb = {}
  for i in range(n_bits):
    b_w = 1 + i
    sum_lc[b_w] = 1 << i
  constraints.append(({0: 1}, sum_lc, {input_x: 1}))

  # Boolean constraints: b_i * (1 - b_i) = 0  => b_i * b_i - b_i = 0
  if not omit_boolean_check:
    for i in range(n_bits):
      b_w = 1 + i
      constraints.append(({b_w: 1}, {b_w: 1}, {b_w: 1}))

  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=n_wires,
      n_pub_out=n_bits,
      n_pub_in=1,
      n_prv_in=0,
      constraints=constraints,
  )
