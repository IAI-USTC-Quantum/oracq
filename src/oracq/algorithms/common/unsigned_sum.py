"""Unsigned XOR-output addition with an explicit carry and clean workspace."""

from __future__ import annotations

from dataclasses import dataclass

from oracq.infrastructure.builder import Operation
from oracq.infrastructure.circuit import QReg, adjoint, circuit, local
from oracq.infrastructure.ir import Bits, UInt, ValidationError


@dataclass(frozen=True)
class UnsignedSumCost:
    """Width-only budget for one standalone unsigned_sum, in either representation.

    Counts are for one invocation, including the inverse of the carry computation.
    The strict backend reserves its shared control pool even for two controls.
    No routing, synthesis below Toffoli or error correction is included.
    """

    width: int

    def __post_init__(self) -> None:
        if type(self.width) is not int or self.width < 1:
            raise ValidationError("unsigned sum width must be a positive integer")

    @property
    def public(self) -> int:
        """Two inputs, one sum target and one carry target."""
        return 3 * self.width + 1

    @property
    def workspace(self) -> int:
        """Private carry chain including the initial zero."""
        return self.width + 1

    @property
    def strict_qubits(self) -> int:
        """QINIT allocation including the strict backend's single reserved bit."""
        return self.public + self.workspace + 1

    @property
    def cnot(self) -> int:
        """Copies of the two inputs, low carries and high carry."""
        return 3 * self.width + 1

    @property
    def toffoli(self) -> int:
        """Three pairwise products per carry in each direction."""
        return 6 * self.width

    @property
    def strict_depth(self) -> int:
        """Exact dependency depth before routing, with each emitted atom taking one layer.

        A gate starts after every earlier gate sharing a wire. No adjacent
        Hadamards are cancelled. The last gate on a[0] attains this depth.
        """
        return 4 * self.width + 8

    @property
    def strict_depth_bound(self) -> int:
        """Serial upper bound in unit-duration H, CZ and Toffoli layers."""
        return 3 * self.cnot + self.toffoli


def _carries(a: QReg, b: QReg, work: QReg, *, reverse: bool = False) -> None:
    """XOR the three majority terms into each successive carry."""
    for i in reversed(range(a.width)) if reverse else range(a.width):
        pairs = ((a[i], b[i]), (a[i], work[i]), (b[i], work[i]))
        for left, right in reversed(pairs) if reverse else pairs:
            with left.join(right).control():
                work[i + 1].x()


def unsigned_sum(width: int, *, expanded: bool = False) -> Operation:
    """XOR the sum of two unsigned words into separate low and high targets.

    Ports in order are a, b, out (each UInt(width)) and carry (Bits(1)).
    Both inputs are preserved. The initial targets may be nonzero. The private
    width + 1 bits start and end at zero. Bit zero is least significant.

    The default keeps one shared carry module, broadcast XORs and an adjoint
    call. With expanded=True, emit the same ordered controlled-X and bit XOR
    operations directly, for comparison with the structured representation.
    """
    cost = UnsignedSumCost(width)
    if type(expanded) is not bool:
        raise ValidationError("expanded must be a boolean")
    word = UInt(width)
    scratch = Bits(cost.workspace)
    name = "unsigned_sum_flat" if expanded else "unsigned_sum"

    @circuit(f"{name}_{width}", a=word, b=word, out=word, carry=Bits(1))
    def add(a: QReg, b: QReg, out: QReg, carry: QReg) -> None:
        work = local("work", scratch)
        if expanded:
            _carries(a, b, work)
        else:

            @circuit(f"sum_carries_{width}", a=word, b=word, work=scratch)
            def setup(a: QReg, b: QReg, work: QReg) -> None:
                _carries(a, b, work)

            setup(a, b, work)

        for source in (a, b, work[:width]):
            if expanded:
                for i in range(width):
                    source[i].xor_into(out[i])
            else:
                source.xor_into(out)
        work[width].xor_into(carry)

        if expanded:
            _carries(a, b, work, reverse=True)
        else:
            with adjoint():
                setup(a, b, work)

    return add.operation
