"""Sparse real mesh operators with independent row and column neighborhoods."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from oracq.algorithms.common.arithmetic import FixedFormat
from oracq.algorithms.input_model.block_encoding import projector
from oracq.algorithms.input_model.operators import BlockEncoding, _name
from oracq.algorithms.input_model.oracles import SparseAccess, annotate, invoke
from oracq.algorithms.input_model.pde import Derivative
from oracq.algorithms.input_model.sparse import prefix_state
from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.ir import Bits, ValidationError, fuse
from oracq.infrastructure.qram_schema import RegisteredQRAM, register_qram


@dataclass(frozen=True)
class CSR:
    """Compressed sparse rows with strictly increasing column indices."""

    indptr: tuple[int, ...]
    indices: tuple[int, ...]
    values: tuple[float, ...]

    def __post_init__(self) -> None:
        if (
            not self.indptr
            or self.indptr[0] != 0
            or self.indptr[-1] != len(self.indices)
            or len(self.values) != len(self.indices)
            or any(type(i) is not int for i in (*self.indptr, *self.indices))
            or any(not math.isfinite(x) for x in self.values)
        ):
            raise ValidationError("invalid CSR data")
        for start, stop in zip(self.indptr, self.indptr[1:], strict=False):
            cols = self.indices[start:stop]
            if (
                start > stop
                or any(not 0 <= j < len(self.indptr) - 1 for j in cols)
                or tuple(sorted(set(cols))) != cols
            ):
                raise ValidationError("invalid CSR row or duplicate column")

    def row(self, index: int) -> tuple[tuple[int, float], ...]:
        """Read one row in time proportional to its stored entries."""
        if not 0 <= index < len(self.indptr) - 1:
            return ()
        return tuple(
            (self.indices[k], self.values[k])
            for k in range(self.indptr[index], self.indptr[index + 1])
            if self.values[k]
        )


def _location(
    neighbors: Sequence[Sequence[int]], n: int, degree: int
) -> tuple[Operation, tuple[RegisteredQRAM, ...]]:
    # Extend each slot map by transpositions. Store only changes from identity.
    forward: dict[int, int] = {}
    inverse: dict[int, int] = {}
    for col, adjacent in enumerate(neighbors):
        perm: dict[int, int] = {}
        inv: dict[int, int] = {}
        for slot, row in enumerate(adjacent):
            old = perm.get(slot, slot)
            other = inv.get(row, row)
            perm[slot], perm[other] = row, old
            inv[row], inv[old] = slot, other
        for x, y in perm.items():
            if x != y:
                forward[col + (x << n)] = x ^ y
                inverse[col + (y << n)] = x ^ y
    banks = tuple(register_qram(data, 2 * n, n) for data in (forward, inverse))
    b = Builder(
        _name("mesh_location", n, degree, tuple(r.name for r in banks)),
        {"column": Bits(n), "index": Bits(n), "work": Bits(n)},
        {r.name: r.type for r in banks},
    )
    for j, bank in enumerate(banks):
        if j:
            b.swap(b["work"], b["index"])
        b.xor(b["index"], b["work"])
        b.qram(bank.name, fuse(b["column"], b["index"]), b["work"])
    return annotate(
        b.finish(), "sparse_location_inplace", sparsity=degree, full_permutation_extension=True
    ), banks


class SparseGraphMesh:
    """Mesh samples and measures with one assembled CSR matrix per derivative.

    Use the supplied fixed-point format for the entry oracle. The block
    encoding uses an independent signed sine word with a zero-safe origin.
    """

    def __init__(
        self,
        vertices: Sequence[Sequence[float]],
        measures: Sequence[float],
        operators: Mapping[Derivative, CSR],
        *,
        axes: tuple[str, ...] = ("x",),
        fmt: FixedFormat | None = None,
        angle_width: int = 16,
        cells: Sequence[Sequence[int]] = (),
    ) -> None:
        fmt = fmt or FixedFormat(16, 8)
        self.vertices = tuple(tuple(v) for v in vertices)
        self.cells = tuple(tuple(c) for c in cells)
        self.axes = axes
        self.measures = tuple(measures)
        self.size = len(self.vertices)
        self.spatial_width = max(1, (self.size - 1).bit_length())
        if (
            not axes
            or len(set(axes)) != len(axes)
            or not self.size
            or len(measures) != self.size
            or any(len(v) != len(axes) or not all(map(math.isfinite, v)) for v in self.vertices)
            or any(not math.isfinite(w) or w <= 0 for w in measures)
            or any(
                not c or any(type(i) is not int or not 0 <= i < self.size for i in c)
                for c in self.cells
            )
            or type(angle_width) is not int
            or angle_width < 3
        ):
            raise ValidationError("invalid mesh geometry, measure or angle precision")
        self._operators = dict(operators)
        self._access: dict[Derivative, SparseAccess] = {}
        self._blocks: dict[Derivative, BlockEncoding] = {}
        self._banks: dict[str, RegisteredQRAM] = {}
        for key, matrix in operators.items():
            if (
                len(matrix.indptr) != self.size + 1
                or not key
                or any(axis not in axes or order < 1 for axis, order in key)
            ):
                raise ValidationError("invalid mesh operator")
            self._compile(key, matrix, fmt, angle_width)

    @property
    def qrams(self) -> tuple[RegisteredQRAM, ...]:
        """Immutable sparse snapshots for both access and block encoding."""
        return tuple(self._banks.values())

    def derivative_row(self, derivative: Derivative, row: int) -> tuple[tuple[int, float], ...]:
        """Return an unquantized physical row, with zero padding."""
        if not derivative:
            return ((row, 1.0),) if 0 <= row < self.size else ()
        return self._operators[derivative].row(row)

    def derivative_encoding(self, derivative: Derivative) -> BlockEncoding:
        """Return the two-sided sparse block for this matrix."""
        if not derivative:
            return projector(self.spatial_width, range(self.size))
        return self._blocks[derivative]

    @classmethod
    def from_ellpack(
        cls,
        vertices: Sequence[Sequence[float]],
        measures: Sequence[float],
        derivative: Derivative,
        neighbors: Sequence[Sequence[int]],
        weights: Sequence[Sequence[float]],
        *,
        axes: tuple[str, ...] = ("x",),
        fmt: FixedFormat | None = None,
        angle_width: int = 16,
    ) -> SparseGraphMesh:
        """Convert equal-width ELLPACK rows, ignoring only zero-weight padding."""
        if len(neighbors) != len(vertices) or len(weights) != len(vertices) or not vertices:
            raise ValidationError("ELLPACK must contain one row per vertex")
        degree = len(neighbors[0])
        offsets = [0]
        columns = []
        values = []
        for row, coefficients in zip(neighbors, weights, strict=True):
            if len(row) != degree or len(coefficients) != degree:
                raise ValidationError("ELLPACK rows must have constant width")
            for j, value in sorted(zip(row, coefficients, strict=True)):
                if value:
                    columns.append(j)
                    values.append(value)
            offsets.append(len(columns))
        matrix = CSR(tuple(offsets), tuple(columns), tuple(values))
        return cls(
            vertices, measures, {derivative: matrix}, axes=axes, fmt=fmt, angle_width=angle_width
        )

    def sparse_access(self, derivative: Derivative) -> SparseAccess:
        """Return the in-place column location and signed entry oracles."""
        return self._access[derivative]

    def _compile(self, key: Derivative, matrix: CSR, fmt: FixedFormat, bits: int) -> None:
        n = self.spatial_width
        cols: list[list[int]] = [[] for _ in range(self.size)]
        rows: list[list[int]] = [[] for _ in range(self.size)]
        entries = {}
        for i in range(self.size):
            for j, v in matrix.row(i):
                cols[j].append(i)
                rows[i].append(j)
                entries[i + (j << n)] = v
        degree = max(1, max(map(len, cols)), max(map(len, rows)))
        bound = max(map(abs, entries.values()), default=1.0)
        loc, forward = _location(cols, n, degree)
        rev, backward = _location(rows, n, degree)
        limit = 1 << (fmt.width - fmt.fraction - int(fmt.signed))
        if any(not (-limit if fmt.signed else 0) <= v < limit for v in entries.values()):
            raise ValidationError("mesh entry exceeds the fixed-point range")
        words = register_qram({i: fmt.encode(v) for i, v in entries.items()}, 2 * n, fmt.width)
        angles = register_qram(
            {
                i: round(math.asin(v / bound) * (1 << bits) / math.tau) % (1 << bits)
                for i, v in entries.items()
            },
            2 * n,
            bits,
        )
        for bank in (*forward, *backward, words, angles):
            self._banks[bank.name] = bank
        b = Builder(
            _name("mesh_entries", words.name, fmt),
            {"row": Bits(n), "column": Bits(n), "data": Bits(fmt.width)},
            {words.name: words.type},
        )
        b.qram(words.name, fuse(b["row"], b["column"]), b["data"])
        entry = annotate(
            b.finish(),
            "sparse_entry_xor",
            fixed_width=fmt.width,
            fixed_fraction=fmt.fraction,
            fixed_signed=fmt.signed,
            address_order="row_low",
            rounding="toward_zero",
            **{words.name + "_encoding": "fixed"},
            **{words.name + "_zero_safe": True},
        )
        self._access[key] = SparseAccess(loc, entry, n, fmt.width, degree)

        # Prepare one neighborhood on each side. Only the common pair (row,column)
        # overlaps after swapping, regardless of how the permutations were extended.
        banks = {r.name: r.type for r in (*forward, *backward, angles)}
        b = Builder(
            _name("mesh_block", tuple(banks), degree, bound, self.size),
            {"target": Bits(n), "signal": Bits(n + 1)},
            banks,
        )
        x, y, flag = b["target"], b["signal"][:n], b["signal"][n]
        work = b.local("work", Bits(n))
        angle = b.local("angle", Bits(bits))
        uniform = prefix_state(n, degree)
        b.call(uniform, target=y)
        invoke(b, loc, column=x, index=y, work=work)
        b.qram(angles.name, fuse(y, x), angle)
        b.x(flag)
        for bit in range(bits):
            with b.control(angle[bit]):
                b.ry(flag, -2 * math.tau * (1 << bit) / (1 << bits))
        b.qram(angles.name, fuse(y, x), angle)
        b.swap(x, y)
        with b.adjoint():
            b.call(uniform, target=y)
            invoke(b, rev, column=x, index=y, work=work)
        self._blocks[key] = BlockEncoding(
            annotate(
                b.finish(),
                "block_encoding",
                be_alpha=degree * bound,
                physical_dim=self.size,
                sparsity=degree,
                **{angles.name + "_encoding": "dyadic_angle"},
                **{angles.name + "_zero_safe": True},
                entry_bound=bound,
                block_error=degree * bound * math.pi / (1 << bits),
            )
        )
