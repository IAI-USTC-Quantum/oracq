"""Linear ODE input model for Fokker–Planck/SDE and a pure-Python classical witness.

The probability density of the one-dimensional Ito SDE ``dx = a(x) dt + sqrt(2 D(x)) dW``
satisfies the Fokker–Planck equation ``p' = -∂x(a p) + ∂xx(D p)``. This module performs a
zero-flux finite-volume discretization on a uniform grid, yielding a discrete generator G
with zero column sums; once G becomes a BlockEncoding via an explicit Pauli expansion, a
QODEProblem/LinearODE can be assembled and handed to the existing linear ODE solvers
(LCHS etc.). The dissipativity of the generator is an input-model declaration, not proved
by the language.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, cast

if TYPE_CHECKING:
    from oracq.algorithms.input_model.ode import EvolutionProblem

from oracq.algorithms.input_model.block_encoding import matrix_pauli_encoding
from oracq.algorithms.input_model.contracts import finite_real, positive_integer
from oracq.algorithms.input_model.geometry import CartesianGridND
from oracq.algorithms.input_model.operators import BlockEncoding, scale
from oracq.algorithms.input_model.oracles import (
    StatePreparation,
    annotate,
    gate_state_prep,
    qram_state_angles,
    qram_state_prep,
    uniform_state,
)
from oracq.algorithms.qode.ode import QODEProblem
from oracq.algorithms.qode.ode_models import HermitianParts, LinearODE
from oracq.infrastructure.ir import ValidationError


def _coefficients(
    values: int | float | Iterable[float],
    size: int,
    path: str,
    *,
    nonnegative: bool = False,
) -> tuple[float, ...]:
    """Unify a constant or a pointwise vector into a tuple of finite reals."""
    if type(values) in (int, float):
        values = cast("Iterable[float]", (values,) * size)
    result = tuple(cast("Iterable[float]", values))
    if len(result) != size:
        raise ValidationError(path + " length must equal the number of grid points")
    for value in result:
        finite_real(value, path, minimum=0 if nonnegative else None)
    return tuple(float(v) for v in result)


def _uniform_points(grid: Iterable[float]) -> tuple[tuple[float, ...], float]:
    """Validate strictly increasing uniform grid coordinates and return (points, spacing)."""
    points = tuple(grid)
    if len(points) < 2:
        raise ValidationError("FokkerPlanckProblem.grid requires at least two grid points")
    for value in points:
        finite_real(value, "FokkerPlanckProblem.grid")
    spacing = (points[-1] - points[0]) / (len(points) - 1)
    if spacing <= 0:
        raise ValidationError("FokkerPlanckProblem.grid must be strictly increasing")
    tolerance = 1e-9 * max(1.0, abs(spacing))
    for left, right in zip(points, points[1:], strict=False):
        if abs((right - left) - spacing) > tolerance:
            raise ValidationError(
                "Only uniform grids are currently supported; non-uniform grids are out of scope"
            )
    return tuple(float(p) for p in points), float(spacing)


def _power_of_two_width(size: int, path: str) -> int:
    """Validate that the number of grid points is a power of two of at least 2 and return the corresponding register bit count."""
    if size < 2 or size & (size - 1):
        raise ValidationError(
            path
            + " requires a power-of-two number of grid points to match the quantum register width"
        )
    return (size - 1).bit_length()


@dataclass(frozen=True)
class FokkerPlanckProblem:
    """Zero-flux finite-volume discretization input model of the conservative-form Fokker–Planck operator.

    Args:
        drift: Drift coefficient a(x); a constant or a pointwise vector.
        diffusion: Diffusion coefficient D(x) >= 0; a constant or a pointwise vector.
        grid: Uniformly increasing grid coordinate sequence.
    """

    drift: int | float | Iterable[float]
    diffusion: int | float | Iterable[float]
    grid: Iterable[float]
    points: tuple[float, ...] = field(init=False)
    spacing: float = field(init=False)

    def __post_init__(self) -> None:
        """Validate the uniform grid and normalize the drift and diffusion coefficients into pointwise tuples."""
        points, spacing = _uniform_points(self.grid)
        object.__setattr__(self, "grid", points)
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "spacing", spacing)
        size = len(points)
        object.__setattr__(
            self, "drift", _coefficients(self.drift, size, "FokkerPlanckProblem.drift")
        )
        object.__setattr__(
            self,
            "diffusion",
            _coefficients(self.diffusion, size, "FokkerPlanckProblem.diffusion", nonnegative=True),
        )

    @classmethod
    def from_mesh(
        cls,
        grid: CartesianGridND,
        drift: int | float | Iterable[float],
        diffusion: int | float | Iterable[float],
        *,
        first_center: float = 0.0,
    ) -> FokkerPlanckProblem:
        """Take cell centers from a Cartesian axis and apply the SDE zero-flux law.

        Only the geometry is shared. The Fokker–Planck flux is imposed
        directly and is independent of the mesh's derivative stencil.
        """
        if not isinstance(grid, CartesianGridND) or len(grid.shape) != 1:
            raise ValidationError("the Fokker-Planck stencil requires a one-dimensional mesh")
        finite_real(first_center, "first_center")
        return cls(
            drift, diffusion, tuple(first_center + j * grid.spacing[0] for j in range(grid.size))
        )

    @property
    def size(self) -> int:
        """Number of grid points; also the dimension of the discrete generator matrix."""
        return len(self.points)

    @property
    def width(self) -> int:
        """Quantum register bit count for the grid, equal to ``log2(size)``.

        Raises ``ValidationError`` when the number of grid points is not a power of two."""
        return _power_of_two_width(self.size, "FokkerPlanckProblem")

    def generator_matrix(self) -> tuple[tuple[float, ...], ...]:
        """Return the discrete generator G (column-vector convention ``p' = G p``, zero column sums).

        Returns:
            tuple[tuple[float, ...], ...]: A square matrix of grid dimension, as row-nested tuples.
        """
        return tuple(tuple(row.get(col, 0.0) for col in range(self.size)) for row in self._rows())

    def _rows(self) -> list[dict[int, float]]:
        """Assemble the conservative three-point stencil in linear space."""
        h = self.spacing
        rows = [{j: 0.0} for j in range(self.size)]
        drift = cast(tuple[float, ...], self.drift)
        diffusion = cast(tuple[float, ...], self.diffusion)
        for j in range(self.size - 1):
            a = (drift[j] + drift[j + 1]) / 2
            forward = (a / 2 + diffusion[j] / h) / h
            backward = (a / 2 - diffusion[j + 1] / h) / h
            rows[j][j] -= forward
            rows[j + 1][j] = forward
            rows[j][j + 1] = -backward
            rows[j + 1][j + 1] += backward
        return rows

    def evolution(
        self,
        probabilities: Iterable[float],
        time: float,
        *,
        angle_width: int = 16,
        shift: float = 0.0,
    ) -> EvolutionProblem:
        """Use sparse sine-word access and linear density amplitudes, including padding.

        The declared shift is undone at readout. The encoded generator may
        perturb column sums, so the dissipativity test includes its block
        error. Use generator_matrix only for independent small references.
        """
        from oracq.algorithms.common.arithmetic import FixedFormat
        from oracq.algorithms.input_model.graph_mesh import CSR, SparseGraphMesh
        from oracq.algorithms.input_model.initial import ArrayInput
        from oracq.algorithms.input_model.ode import EvolutionProblem, OracleGeneratorInput

        finite_real(shift, "shift", minimum=0)
        values = tuple(probabilities)
        for v in values:
            finite_real(v, "probability", minimum=0)
        total = math.fsum(values)
        if len(values) != self.size or not 0 < total < math.inf:
            raise ValidationError("a finite positive distribution over all cells is required")
        rows = self._rows()
        indptr = [0]
        indices = []
        data = []
        upper = -math.inf
        for i, row in enumerate(rows):
            row[i] -= shift
            upper = max(
                upper, row[i] + sum(abs((v + rows[j][i]) / 2) for j, v in row.items() if i != j)
            )
            for j, v in sorted(row.items()):
                if v:
                    indices.append(j)
                    data.append(v)
            indptr.append(len(data))
        csr = CSR(tuple(indptr), tuple(indices), tuple(data))
        key = (("x", 1),)
        integer = max(1, int(max(map(abs, data), default=0.0)).bit_length())
        mesh = SparseGraphMesh(
            [(x,) for x in self.points],
            [self.spacing] * self.size,
            {key: csr},
            fmt=FixedFormat(integer + angle_width + 1, angle_width),
            angle_width=angle_width,
        )
        encoding = mesh.derivative_encoding(key)
        error = float(dict(encoding.operation.module.attributes)["block_error"])
        generator = OracleGeneratorInput(encoding, self.size, mesh.qrams)
        initial = ArrayInput(
            tuple(v / total for v in values), encoding="qram", angle_width=angle_width
        )
        return EvolutionProblem(
            generator,
            initial,
            time,
            dissipative=upper + error <= 0,
            growth_shift=shift,
            evidence="zero-flux finite volume with a symmetric row and quantization bound",
        )

    def generator_encoding(self) -> BlockEncoding:
        """BlockEncoding via a small-scale explicit Pauli expansion; no quantum speedup is claimed.

        Returns:
            BlockEncoding: The explicit Pauli-expansion block encoding of the discrete generator G.
        """
        if self.width > 5:
            raise ValidationError(
                "The explicit Pauli expansion is only for small grids of at most 32 points; larger instances require an access oracle"
            )
        return matrix_pauli_encoding(self.generator_matrix())

    def qode_problem(
        self, initial: StatePreparation | None = None, *, shift: float = 0.0
    ) -> QODEProblem:
        """Assemble the QODEProblem for ``p' = G p``; shift by a nonnegative scalar to make the symmetric part nonpositive. Multiply the evolved values by exp(shift*t) for recovery.

        Args:
            initial: Initial state preparation handle; defaults to the uniform distribution state over the grid width, and its width must match the grid.

        Returns:
            QODEProblem: The quantum ODE problem driven by the generator G, tagged with zero-flux finite-volume evidence.
        """
        default_initial = initial is None
        initial = initial if initial is not None else uniform_state(self.width)
        if not isinstance(initial, StatePreparation):
            raise ValidationError(
                "FokkerPlanckProblem.qode_problem requires a StatePreparation initial state"
            )
        if initial.width != self.width:
            raise ValidationError("Initial state width does not match the Fokker–Planck grid width")
        attrs = dict(initial.operation.module.attributes)
        if attrs.get("sde_encoding") == "sampling":
            raise ValidationError("p'=Gp needs density amplitudes, use encoding='density'")
        finite_real(shift, "shift", minimum=0)
        g = self.generator_matrix()
        # With equal two-way rates, G is a negative weighted path Laplacian.
        dissipative = all(g[j][j + 1] == g[j + 1][j] for j in range(len(g) - 1))
        if shift:
            dissipative = all(
                row[j] + sum(abs((v + g[k][j]) / 2) for k, v in enumerate(row) if k != j) <= shift
                for j, row in enumerate(g)
            )
            g = tuple(
                tuple(v - shift if k == j else v for k, v in enumerate(row))
                for j, row in enumerate(g)
            )
        return QODEProblem(
            matrix_pauli_encoding(g),
            initial,
            dissipative=dissipative,
            initial_norm=1 / math.sqrt(self.size)
            if default_initial
            else cast(float | None, attrs.get("density_norm")),
            growth_shift=shift,
            evidence=f"zero flux, symmetric-part row bound, shift={shift}",
        )

    def linear_ode(self, initial: StatePreparation | None = None) -> LinearODE:
        """A ``u' = -A u`` LinearODE view of the same problem (A = -G).

        Args:
            initial: Initial state preparation handle; defaults to the uniform distribution state over the grid width.

        Returns:
            LinearODE: The linear ODE view with A = -G, labeled ``fokker_planck_minus_A``.
        """
        initial = initial if initial is not None else uniform_state(self.width)
        problem = self.qode_problem(initial)
        return LinearODE(
            HermitianParts.from_operator(scale(-1, problem.generator)),
            initial,
            label="fokker_planck_minus_A",
        )


def _probabilities(probabilities: Iterable[float], path: str) -> tuple[float, ...]:
    """Validate a non-negative probability sequence of power-of-two length and normalize it."""
    values = tuple(probabilities)
    if len(values) < 2 or len(values) & (len(values) - 1):
        raise ValidationError(path + " requires a power-of-two length with at least two points")
    for value in values:
        finite_real(value, path, minimum=0)
    total = math.fsum(values)
    if total <= 0:
        raise ValidationError(path + " must have a positive sum")
    return tuple(float(v) / total for v in values)


def sde_state_preparation(
    probabilities: Iterable[float],
    *,
    implementation: str = "gate",
    encoding: str = "sampling",
    angle_width: int = 8,
    work_width: int = 0,
) -> StatePreparation:
    """Prepare sampling amplitudes ``sqrt(p_i)`` or normalized density amplitudes ``p_i``.

    Args:
        probabilities: Non-negative discrete probabilities of power-of-two length.
        encoding: ``"density"`` for evolution, ``"sampling"`` for probability sampling.
        implementation: ``"gate"`` for the ordinary reused-rotation implementation, ``"qram"`` for the QRAM angle-table implementation.
        angle_width: Angle-table word width of the QRAM implementation.
        work_width: Extra work bit width of the gate implementation.

    Returns:
        StatePreparation: Preparation handle of the discrete distribution with amplitudes ``sqrt(p_i)``.
    """
    values = _probabilities(probabilities, "sde_state_preparation.probabilities")
    amplitudes = _amplitudes(values, encoding)
    if implementation == "gate":
        prep = gate_state_prep(amplitudes, work_width=work_width)
    elif implementation == "qram":
        positive_integer(angle_width, "sde_state_preparation.angle_width")
        prep = qram_state_prep((len(values) - 1).bit_length(), angle_width)
    else:
        raise ValidationError("Unknown state preparation implementation: " + repr(implementation))
    return StatePreparation(
        annotate(
            prep.operation,
            "state_prep_isometry",
            sde_encoding=encoding,
            density_norm=math.hypot(*values),
        )
    )


def _amplitudes(values: tuple[float, ...], encoding: str) -> list[float]:
    if encoding == "density":
        return list(values)
    if encoding == "sampling":
        return [math.sqrt(v) for v in values]
    raise ValidationError("encoding must be density or sampling")


def sde_state_angles(
    probabilities: Iterable[float], *, angle_width: int = 8, encoding: str = "sampling"
) -> dict[int, int]:
    """Angle-table binding data of the QRAM implementation; keys are rotation-tree node addresses.

    Args:
        probabilities: Non-negative discrete probabilities of power-of-two length; normalized internally.
        angle_width: Quantization bit width of the angle-table words; a positive integer.

    Returns:
        dict[int, int]: Binding data keyed by rotation-tree node address with quantized angle integers as values.
    """
    values = _probabilities(probabilities, "sde_state_angles.probabilities")
    positive_integer(angle_width, "sde_state_angles.angle_width")
    return qram_state_angles(_amplitudes(values, encoding), angle_width)


def _square_matrix(matrix: Iterable[Iterable[float]], path: str) -> tuple[tuple[float, ...], ...]:
    """Validate a nonempty square matrix with finite entries and convert it to a float-tuple representation."""
    result = tuple(tuple(row) for row in matrix)
    size = len(result)
    if size < 1 or any(len(row) != size for row in result):
        raise ValidationError(path + " must be a nonempty square matrix")
    for row in result:
        for value in row:
            finite_real(value, path)
    return tuple(tuple(float(v) for v in row) for row in result)


def _matvec(matrix: Sequence[Sequence[float]], vector: Sequence[float]) -> list[float]:
    """Compute the matrix-vector product, accumulating row by row with ``math.fsum``."""
    return [math.fsum(row[j] * vector[j] for j in range(len(vector))) for row in matrix]


def _matmul(a: Sequence[Sequence[float]], b: Sequence[Sequence[float]]) -> list[list[float]]:
    """Compute the product of two square matrices of equal order, accumulating entry by entry with ``math.fsum``."""
    size = len(a)
    columns = [[b[i][j] for i in range(size)] for j in range(size)]
    return [
        [math.fsum(x * y for x, y in zip(row, col, strict=True)) for col in columns] for row in a
    ]


def matrix_exponential(matrix: Iterable[Iterable[float]], time: float = 1.0) -> list[list[float]]:
    """Pure-Python matrix exponential by scaling-and-squaring plus Taylor; only for small-scale classical witnesses.

    Args:
        matrix: A nonempty square matrix with finite real entries.
        time: Duration scaling factor; a finite real number.

    Returns:
        list[list[float]]: The matrix exp(matrix*time), as row-nested lists.
    """
    finite_real(time, "matrix_exponential.time")
    a = [list(row) for row in _square_matrix(matrix, "matrix_exponential.matrix")]
    size = len(a)
    for i in range(size):
        for j in range(size):
            a[i][j] *= time
    norm = max((math.fsum(abs(v) for v in row) for row in a), default=0.0)
    halvings = max(0, math.ceil(math.log2(norm / 0.5))) if norm > 0.5 else 0
    if halvings:
        shrink = 2.0**halvings
        a = [[v / shrink for v in row] for row in a]
    result = [[float(i == j) for j in range(size)] for i in range(size)]
    term = [row[:] for row in result]
    for order in range(1, 200):
        term = [[v / order for v in row] for row in _matmul(term, a)]
        result = [
            [x + y for x, y in zip(rx, tx, strict=True)]
            for rx, tx in zip(result, term, strict=True)
        ]
        if max(abs(v) for row in term for v in row) < 1e-17:
            break
    for _ in range(halvings):
        result = _matmul(result, result)
    return result


def evolve_distribution(
    matrix: Iterable[Iterable[float]],
    initial: Iterable[float],
    time: float,
    *,
    steps: int | None = None,
) -> list[float]:
    """Classical reference evolution; uses the matrix exponential when steps is None, explicit Euler otherwise.

    Args:
        matrix: Generator square matrix under the convention ``p' = matrix * p``.
        initial: Initial vector of the same dimension as the matrix.
        time: Evolution duration; a non-negative finite real number.
        steps: Explicit Euler step count; when omitted, the solve is a single matrix-exponential call.

    Returns:
        list[float]: The distribution vector evolved to the given time.
    """
    g = _square_matrix(matrix, "evolve_distribution.matrix")
    initial = tuple(initial)
    if len(initial) != len(g):
        raise ValidationError("evolve_distribution.initial length does not match the matrix")
    for value in initial:
        finite_real(value, "evolve_distribution.initial")
    finite_real(time, "evolve_distribution.time", minimum=0)
    vector = [float(v) for v in initial]
    if steps is None:
        return _matvec(matrix_exponential(g, time), vector)
    positive_integer(steps, "evolve_distribution.steps")
    dt = time / steps
    for _ in range(steps):
        delta = _matvec(g, vector)
        vector = [v + dt * dv for v, dv in zip(vector, delta, strict=True)]
    return vector


def distribution_moments(
    points: Iterable[float],
    probabilities: Iterable[float],
    orders: tuple[int, ...] = (1, 2),
) -> tuple[float, ...]:
    """Compute the moments ``<x^k>`` from grid coordinates and a probability vector; defaults to ``(<x>, <x^2>)``.

    Args:
        points: Grid coordinate sequence, of the same length as the probability vector.
        probabilities: Per-point probability weights; the sum must be positive; normalized internally.
        orders: Moment orders to compute; a tuple of positive integers.

    Returns:
        tuple[float, ...]: Normalized moments ``<x^k>`` corresponding one-to-one with the orders.
    """
    points = tuple(points)
    values = tuple(probabilities)
    if len(points) != len(values) or not points:
        raise ValidationError(
            "distribution_moments requires nonempty coordinates and probabilities of equal length"
        )
    for value in (*points, *values):
        finite_real(value, "distribution_moments")
    if any(type(k) is not int or k < 1 for k in orders):
        raise ValidationError("distribution_moments.orders requires positive integer orders")
    total = math.fsum(values)
    if total <= 0:
        raise ValidationError("The distribution_moments probability sum must be positive")
    return tuple(
        math.fsum(p * x**k for x, p in zip(points, values, strict=True)) / total for k in orders
    )


def _interface_ratio(problem: FokkerPlanckProblem, face: int) -> float:
    """Effective grid Péclet number at a zero-flux face, u = a h / (2 D)."""
    if not isinstance(problem, FokkerPlanckProblem):
        raise ValidationError("A FokkerPlanckProblem is required")
    a_face = 0.5 * (
        cast("tuple[float, ...]", problem.drift)[face]
        + cast("tuple[float, ...]", problem.drift)[face + 1]
    )
    d_face = 0.5 * (
        cast("tuple[float, ...]", problem.diffusion)[face]
        + cast("tuple[float, ...]", problem.diffusion)[face + 1]
    )
    if d_face <= 0:
        raise ValidationError(
            "The stationary reference requires strictly positive diffusion coefficients at the interfaces"
        )
    return a_face * problem.spacing / (2 * d_face)


def stationary_distribution(problem: FokkerPlanckProblem) -> tuple[float, ...]:
    """Exact stationary state obtained by equating the two interface fluxes.

    Args:
        problem: A normalized Fokker–Planck discrete problem; the diffusion coefficients at all faces must be positive.

    Returns:
        tuple[float, ...]: Discrete stationary probabilities, one per grid point, summing to one.
    """
    weights = [1.0]
    for face in range(problem.size - 1):
        u = _interface_ratio(problem, face)
        d = cast("tuple[float,...]", problem.diffusion)
        drift = u * (d[face] + d[face + 1]) / 2
        if d[face] + drift <= 0 or d[face + 1] - drift <= 0:
            raise ValidationError(
                "The grid Péclet number is too large; the central-difference stationary state is no longer positive"
            )
        weights.append(weights[-1] * (d[face] + drift) / (d[face + 1] - drift))
    total = math.fsum(weights)
    return tuple(w / total for w in weights)


def boltzmann_distribution(problem: FokkerPlanckProblem) -> tuple[float, ...]:
    """Continuous stationary reference ``p ∝ exp(∫ a/D dx)/D``, differing from the discrete stationary state by O(h^2).

    Args:
        problem: A normalized Fokker–Planck discrete problem; the diffusion coefficients at all faces must be positive.

    Returns:
        tuple[float, ...]: Continuous stationary reference probabilities, one per grid point, summing to one.
    """
    weights = [1.0]
    for face in range(problem.size - 1):
        u = _interface_ratio(problem, face)
        d = cast("tuple[float,...]", problem.diffusion)
        if d[face] <= 0 or d[face + 1] <= 0:
            raise ValidationError("Stationary reference requires positive diffusion")
        weights.append(weights[-1] * math.exp(2 * u) * d[face] / d[face + 1])
    total = math.fsum(weights)
    return tuple(w / total for w in weights)
