"""Finite field arithmetic for ZK-SNARK circuit verification.

Supports BN254 / alt_bn128 (Ethereum default) and BLS12-381 scalar field primes.
"""

from typing import List, Optional, Sequence, Tuple

BN254_PRIME: int = (
    21888242871839275222246405745257275088548364400416034343698204186575808495617
)
BLS12_381_PRIME: int = (
    52435875175126190421327110426631713559382689611838506456624405581481126847283
)


def f_add(a: int, b: int, p: int = BN254_PRIME) -> int:
  return (a + b) % p


def f_sub(a: int, b: int, p: int = BN254_PRIME) -> int:
  return (a - b) % p


def f_mul(a: int, b: int, p: int = BN254_PRIME) -> int:
  return (a * b) % p


def f_neg(a: int, p: int = BN254_PRIME) -> int:
  return (-a) % p


def f_inv(a: int, p: int = BN254_PRIME) -> int:
  """Modular multiplicative inverse via Fermat's Little Theorem (a^(p-2) mod p)."""
  a_mod = a % p
  if a_mod == 0:
    raise ZeroDivisionError("Cannot invert zero in finite field.")
  return pow(a_mod, p - 2, p)


def f_div(a: int, b: int, p: int = BN254_PRIME) -> int:
  return (a * f_inv(b, p)) % p


def rref_nullspace_modp(
    mat: Sequence[Sequence[int]],
    n_rows: int,
    n_cols: int,
    p: int = BN254_PRIME,
) -> Tuple[List[int], List[int], List[List[int]]]:
  """Gaussian elimination (RREF) and nullspace basis computation over F_p.

  Returns:
      (piv_cols, free_cols, nullspace_basis)
  """
  a = [[int(mat[i][j]) % p for j in range(n_cols)] for i in range(n_rows)]
  piv_cols: List[int] = []
  r = 0

  for c in range(n_cols):
    piv_row = None
    for i in range(r, n_rows):
      if a[i][c] != 0:
        piv_row = i
        break
    if piv_row is None:
      continue

    if piv_row != r:
      a[r], a[piv_row] = a[piv_row], a[r]

    inv_piv = f_inv(a[r][c], p)
    for j in range(c, n_cols):
      a[r][j] = (a[r][j] * inv_piv) % p

    for i in range(n_rows):
      if i != r and a[i][c] != 0:
        factor = a[i][c]
        for j in range(c, n_cols):
          a[i][j] = (a[i][j] - factor * a[r][j]) % p

    piv_cols.append(c)
    r += 1

  free_cols = [c for c in range(n_cols) if c not in piv_cols]
  nullspace: List[List[int]] = []

  for fc in free_cols:
    vec = [0] * n_cols
    vec[fc] = 1
    for row_idx, pc in enumerate(piv_cols):
      val = a[row_idx][fc]
      if val != 0:
        vec[pc] = (-val) % p
    nullspace.append(vec)

  return piv_cols, free_cols, nullspace
