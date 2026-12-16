"""Finite field arithmetic for ZK-SNARK circuit verification.

Supports BN254 / alt_bn128 and BLS12-381 scalar field primes, with C-level
python-flint acceleration (`fmpz_mod_mat` RREF) when available.
"""

from typing import List, Optional, Sequence, Tuple

try:
  import flint
  HAS_FLINT = True
except ImportError:
  HAS_FLINT = False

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


def f_sqrt_modp(n: int, p: int = BN254_PRIME) -> Optional[int]:
  """Tonelli-Shanks square root modulo prime p. Returns None if non-residue."""
  n %= p
  if n == 0:
    return 0
  if p == 2:
    return n
  if pow(n, (p - 1) // 2, p) != 1:
    return None
  if p % 4 == 3:
    return pow(n, (p + 1) // 4, p)

  q = p - 1
  s = 0
  while q % 2 == 0:
    q //= 2
    s += 1
  z = 2
  while pow(z, (p - 1) // 2, p) != p - 1:
    z += 1

  m = s
  c = pow(z, q, p)
  t = pow(n, q, p)
  r = pow(n, (q + 1) // 2, p)

  while t != 1:
    i = 1
    t2i = (t * t) % p
    while t2i != 1:
      t2i = (t2i * t2i) % p
      i += 1
    b = pow(c, 1 << (m - i - 1), p)
    m = i
    c = (b * b) % p
    t = (t * c) % p
    r = (r * b) % p
  return r


def rref_nullspace_modp(
    mat: Sequence[Sequence[int]],
    n_rows: int,
    n_cols: int,
    p: int = BN254_PRIME,
) -> Tuple[List[int], List[int], List[List[int]]]:
  """Gaussian elimination (RREF) and nullspace basis computation over F_p.

  Uses C-level FLINT `fmpz_mod_mat` when available for 254-bit prime speed.
  Returns (piv_cols, free_cols, nullspace_basis).
  """
  if n_rows == 0 or n_cols == 0:
    free_cols = list(range(n_cols))
    ns = []
    for fc in free_cols:
      v = [0] * n_cols
      v[fc] = 1
      ns.append(v)
    return [], free_cols, ns

  if HAS_FLINT:
    ctx = flint.fmpz_mod_ctx(p)
    fmat = flint.fmpz_mod_mat([[int(mat[i][j]) % p for j in range(n_cols)] for i in range(n_rows)], ctx)
    rref_f, rk = fmat.rref()
    rows = [[int(x) for x in row] for row in rref_f.tolist()[:rk]]
    piv_cols: List[int] = []
    for row in rows:
      for j, val in enumerate(row):
        if val != 0:
          piv_cols.append(j)
          break
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n_cols) if c not in piv_set]
    nullspace: List[List[int]] = []
    for fc in free_cols:
      vec = [0] * n_cols
      vec[fc] = 1
      for row_idx, pc in enumerate(piv_cols):
        val = rows[row_idx][fc]
        if val != 0:
          vec[pc] = (p - val) % p
      nullspace.append(vec)
    return piv_cols, free_cols, nullspace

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
