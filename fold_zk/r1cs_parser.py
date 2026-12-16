"""Binary .r1cs (iden3) file parser and serializer for Circom/SnarkJS constraint systems."""

import io
import struct
from typing import Dict, List, Optional, Tuple

from .field import BN254_PRIME

LinearComb = Dict[int, int]
Constraint = Tuple[LinearComb, LinearComb, LinearComb]  # (A, B, C) where A * B - C = 0


class R1CSCircuit:
  """Rank-1 Constraint System (R1CS) representation of an arithmetic circuit."""

  def __init__(
      self,
      prime: int = BN254_PRIME,
      field_size: int = 32,
      n_wires: int = 0,
      n_pub_out: int = 0,
      n_pub_in: int = 0,
      n_prv_in: int = 0,
      n_labels: int = 0,
      constraints: Optional[List[Constraint]] = None,
      wire_to_label: Optional[List[int]] = None,
  ):
    self.prime = prime
    self.field_size = field_size
    self.n_wires = n_wires
    self.n_pub_out = n_pub_out
    self.n_pub_in = n_pub_in
    self.n_prv_in = n_prv_in
    self.n_labels = n_labels if n_labels > 0 else n_wires
    self.constraints = constraints or []
    self.wire_to_label = wire_to_label

  @property
  def m_constraints(self) -> int:
    return len(self.constraints)

  def output_wires(self) -> List[int]:
    """Public output wire indices: 1 .. n_pub_out."""
    return list(range(1, 1 + self.n_pub_out))

  def public_input_wires(self) -> List[int]:
    """Public input wire indices: (1 + n_pub_out) .. (n_pub_out + n_pub_in)."""
    start = 1 + self.n_pub_out
    return list(range(start, start + self.n_pub_in))

  def private_input_wires(self) -> List[int]:
    """Private input wire indices: (1 + n_pub_out + n_pub_in) .. total_inputs."""
    start = 1 + self.n_pub_out + self.n_pub_in
    return list(range(start, start + self.n_prv_in))

  def all_input_wires(self) -> List[int]:
    """All input wire indices (public + private)."""
    start = 1 + self.n_pub_out
    return list(range(start, start + self.n_pub_in + self.n_prv_in))

  def internal_witness_wires(self) -> List[int]:
    """Internal intermediate witness wire indices: after all inputs through n_wires - 1."""
    start = 1 + self.n_pub_out + self.n_pub_in + self.n_prv_in
    return list(range(start, self.n_wires))

  def to_bytes(self) -> bytes:
    """Serialize circuit to binary iden3 .r1cs format."""
    buf = io.BytesIO()
    buf.write(b"r1cs")
    buf.write(struct.pack("<I", 1))
    buf.write(struct.pack("<I", 2))

    # Section 1: Header
    h_buf = io.BytesIO()
    fs = self.field_size
    h_buf.write(struct.pack("<I", fs))
    p_bytes = self.prime.to_bytes(fs, byteorder="little")
    h_buf.write(p_bytes)
    h_buf.write(struct.pack("<I", self.n_wires))
    h_buf.write(struct.pack("<I", self.n_pub_out))
    h_buf.write(struct.pack("<I", self.n_pub_in))
    h_buf.write(struct.pack("<I", self.n_prv_in))
    h_buf.write(struct.pack("<Q", self.n_labels))
    h_buf.write(struct.pack("<I", self.m_constraints))
    h_bytes = h_buf.getvalue()

    buf.write(struct.pack("<I", 1))  # SectionType Header
    buf.write(struct.pack("<Q", len(h_bytes)))
    buf.write(h_bytes)

    # Section 2: Constraints
    c_buf = io.BytesIO()
    for A, B, C in self.constraints:
      for lc in (A, B, C):
        c_buf.write(struct.pack("<I", len(lc)))
        for wid, coeff in sorted(lc.items()):
          c_buf.write(struct.pack("<I", wid))
          c_buf.write(int(coeff % self.prime).to_bytes(fs, byteorder="little"))
    c_bytes = c_buf.getvalue()

    buf.write(struct.pack("<I", 2))  # SectionType Constraints
    buf.write(struct.pack("<Q", len(c_bytes)))
    buf.write(c_bytes)

    return buf.getvalue()

  def save(self, filepath: str) -> None:
    """Save circuit as a binary .r1cs file."""
    with open(filepath, "wb") as f:
      f.write(self.to_bytes())

  @classmethod
  def from_bytes(cls, data: bytes) -> "R1CSCircuit":
    """Parse binary iden3 .r1cs data into an R1CSCircuit."""
    f = io.BytesIO(data)
    magic = f.read(4)
    if magic != b"r1cs":
      raise ValueError(f"Invalid R1CS magic: {magic!r}, expected b'r1cs'")

    version = struct.unpack("<I", f.read(4))[0]
    if version != 1:
      raise ValueError(f"Unsupported R1CS version: {version}")

    n_sections = struct.unpack("<I", f.read(4))[0]
    header_data: Optional[bytes] = None
    constraints_data: Optional[bytes] = None
    wire_map_data: Optional[bytes] = None

    for _ in range(n_sections):
      s_type = struct.unpack("<I", f.read(4))[0]
      s_size = struct.unpack("<Q", f.read(8))[0]
      s_content = f.read(s_size)
      if s_type == 1:
        header_data = s_content
      elif s_type == 2:
        constraints_data = s_content
      elif s_type == 3:
        wire_map_data = s_content

    if not header_data or not constraints_data:
      raise ValueError("Missing required Header or Constraints section in R1CS file.")

    hf = io.BytesIO(header_data)
    fs = struct.unpack("<I", hf.read(4))[0]
    prime = int.from_bytes(hf.read(fs), byteorder="little")
    n_wires = struct.unpack("<I", hf.read(4))[0]
    n_pub_out = struct.unpack("<I", hf.read(4))[0]
    n_pub_in = struct.unpack("<I", hf.read(4))[0]
    n_prv_in = struct.unpack("<I", hf.read(4))[0]
    n_labels = struct.unpack("<Q", hf.read(8))[0]
    m_constraints = struct.unpack("<I", hf.read(4))[0]

    cf = io.BytesIO(constraints_data)
    constraints: List[Constraint] = []

    for _ in range(m_constraints):
      lcs: List[LinearComb] = []
      for _ in range(3):
        n_terms = struct.unpack("<I", cf.read(4))[0]
        lc: LinearComb = {}
        for _ in range(n_terms):
          wid = struct.unpack("<I", cf.read(4))[0]
          c_val = int.from_bytes(cf.read(fs), byteorder="little")
          lc[wid] = c_val
        lcs.append(lc)
      constraints.append((lcs[0], lcs[1], lcs[2]))

    wire_to_label: Optional[List[int]] = None
    if wire_map_data:
      wf = io.BytesIO(wire_map_data)
      wire_to_label = [struct.unpack("<Q", wf.read(8))[0] for _ in range(n_wires)]

    return cls(
        prime=prime,
        field_size=fs,
        n_wires=n_wires,
        n_pub_out=n_pub_out,
        n_pub_in=n_pub_in,
        n_prv_in=n_prv_in,
        n_labels=n_labels,
        constraints=constraints,
        wire_to_label=wire_to_label,
    )

  @classmethod
  def load(cls, filepath: str) -> "R1CSCircuit":
    """Load circuit from a binary .r1cs file."""
    with open(filepath, "rb") as f:
      return cls.from_bytes(f.read())

    start = 1 + self.n_pub_out
    return list(range(start, start + self.n_pub_in + self.n_prv_in))

  def internal_witness_wires(self) -> List[int]:
    """Internal intermediate witness wire indices: after all inputs through n_wires - 1."""
    start = 1 + self.n_pub_out + self.n_pub_in + self.n_prv_in
    return list(range(start, self.n_wires))
