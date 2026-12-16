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


def build_poseidon_full(
    n_inputs: int = 3,
    n_full: int = 8,
    n_partial: int = 57,
) -> R1CSCircuit:
  """Construct a full circomlib-scale Poseidon hash permutation (8 full + 57 partial rounds)."""
  n = n_inputs
  # Wire 0 = 1, 1..n = outputs, (n+1)..(2n) = inputs
  next_w = 1 + 2 * n
  state = [1 + n + i for i in range(n)]
  constraints: List[Constraint] = []
  total_rounds = n_full + n_partial
  half_f = n_full // 2

  for r in range(total_rounds):
    is_full = (r < half_f) or (r >= half_f + n_partial)
    next_sbox: List[int] = []
    for i in range(n):
      if is_full or i == 0:
        # (state[i] + rc)^5
        rc = 1000 + r * 17 + i
        sq_w = next_w; qd_w = next_w + 1; sbox_w = next_w + 2
        next_w += 3
        constraints.append(({state[i]: 1, 0: rc}, {state[i]: 1, 0: rc}, {sq_w: 1}))
        constraints.append(({sq_w: 1}, {sq_w: 1}, {qd_w: 1}))
        constraints.append(({qd_w: 1}, {state[i]: 1, 0: rc}, {sbox_w: 1}))
        next_sbox.append(sbox_w)
      else:
        next_sbox.append(state[i])

    # MDS linear mixing into next state (on final round write directly to output wires 1..n)
    new_state: List[int] = []
    for i in range(n):
      if r == total_rounds - 1:
        out_w = 1 + i
      else:
        out_w = next_w
        next_w += 1
      lc_mds: LinearComb = {}
      for j in range(n):
        coeff = (i + 1) * (j + 2) + 1
        w_j = next_sbox[j]
        lc_mds[w_j] = (lc_mds.get(w_j, 0) + coeff) % BN254_PRIME
      constraints.append(({0: 1}, lc_mds, {out_w: 1}))
      new_state.append(out_w)
    state = new_state

  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=next_w,
      n_pub_out=n,
      n_pub_in=n,
      n_prv_in=0,
      constraints=constraints,
  )


def build_is_zero(buggy: bool = False) -> R1CSCircuit:
  """Construct circomlib IsZero gadget: out = (in == 0 ? 1 : 0)."""
  # Wire 0 = 1, Wire 1 = out, Wire 2 = in, Wire 3 = inv
  constraints: List[Constraint] = [
      ({2: 1}, {3: 1}, {0: 1, 1: BN254_PRIME - 1}),  # in * inv = 1 - out
  ]
  if not buggy:
    constraints.append(({2: 1}, {1: 1}, {}))  # in * out = 0
  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=4,
      n_pub_out=1,
      n_pub_in=1,
      n_prv_in=0,
      constraints=constraints,
  )


def build_multi_root_bug() -> R1CSCircuit:
  """Classic nonlinear multi-root bug: (w - 1)(w + 1) = 0 -> w^2 = 1 (full-rank Jacobian at w=1, yet w=±1!)."""
  # Wire 0 = 1, Wire 1 = out, Wire 2 = in (unused dummy), Wire 3 = w
  constraints: List[Constraint] = [
      ({3: 1}, {3: 1}, {0: 1}),       # w^2 = 1
      ({0: 1}, {3: 1}, {1: 1}),       # out = w
      ({2: 1}, {0: 0}, {}),           # touch input wire 2 cleanly
  ]
  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=4,
      n_pub_out=1,
      n_pub_in=1,
      n_prv_in=0,
      constraints=constraints,
  )


def build_bigmult_carried(
    n_limbs: int = 4,
    limb_bits: int = 64,
    inject_bug: bool = False,
) -> R1CSCircuit:
  """Construct a carried 256-bit BigMult circuit with limb carry decomposition & boolean range checks."""
  # Wire 0 = 1
  # 1..(2*n_limbs) = output limbs z_0..z_{2n-1}
  # (2n+1)..(3n) = inputs a_0..a_{n-1}
  # (3n+1)..(4n) = inputs b_0..b_{n-1}
  n_out = 2 * n_limbs
  a_start = 1 + n_out
  b_start = a_start + n_limbs
  next_w = b_start + n_limbs
  constraints: List[Constraint] = []

  # Partial products p[i,j] = a[i] * b[j]
  p_w: Dict[Tuple[int, int], int] = {}
  for i in range(n_limbs):
    for j in range(n_limbs):
      w = next_w
      next_w += 1
      p_w[(i, j)] = w
      constraints.append(({a_start + i: 1}, {b_start + j: 1}, {w: 1}))

  # Column sums + carry propagation with boolean range checks on carries
  prev_carry: Optional[int] = None
  base = 1 << limb_bits
  for k in range(n_out):
    col_lc: LinearComb = {}
    for i in range(n_limbs):
      j = k - i
      if 0 <= j < n_limbs:
        col_lc[p_w[(i, j)]] = 1
    if prev_carry is not None:
      col_lc[prev_carry] = 1

    z_k = 1 + k
    if k == n_out - 1:
      # Final limb takes carry directly
      constraints.append(({0: 1}, col_lc, {z_k: 1}))
    else:
      carry_k = next_w
      next_w += 1
      # col_sum = z_k + base * carry_k
      if not (inject_bug and k == 1):
        constraints.append(({0: 1}, col_lc, {z_k: 1, carry_k: base}))
      # Range check z_k in [0, 2^limb_bits) via limb_bits boolean bits
      if not (inject_bug and k == 1):
        z_sum_lc: LinearComb = {}
        for bit in range(limb_bits):
          zw = next_w
          next_w += 1
          z_sum_lc[zw] = 1 << bit
          constraints.append(({zw: 1}, {zw: 1}, {zw: 1}))
        constraints.append(({0: 1}, z_sum_lc, {z_k: 1}))
      # Range check carry_k in [0, 2^4) via 4 boolean bits
      c_sum_lc: LinearComb = {}
      for bit in range(4):
        bw = next_w
        next_w += 1
        c_sum_lc[bw] = 1 << bit
        constraints.append(({bw: 1}, {bw: 1}, {bw: 1}))
      constraints.append(({0: 1}, c_sum_lc, {carry_k: 1}))
      prev_carry = carry_k

  return R1CSCircuit(
      prime=BN254_PRIME,
      field_size=32,
      n_wires=next_w,
      n_pub_out=n_out,
      n_pub_in=2 * n_limbs,
      n_prv_in=0,
      constraints=constraints,
  )

