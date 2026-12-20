"Structured PDE ports on periodic grids: shifted LCU, component selection, and same-point contraction."

from __future__ import annotations

import cmath
import math
from collections.abc import Callable, Sequence
from functools import partial

from oracq.algorithms.input_model.block_encoding import lcu, shift_by
from oracq.algorithms.input_model.fields import FieldOracleInput
from oracq.algorithms.input_model.geometry import Discretization, Grid
from oracq.algorithms.input_model.operators import (
    BlockEncoding,
    _name,
    identity,
    product,
    scale,
    zero,
)
from oracq.algorithms.input_model.oracles import (
    StatePreparation,
    abstract_database,
    annotate,
    diagonal_block_encoding,
    gate_state_prep,
    invoke,
    resources_for,
)
from oracq.algorithms.input_model.polynomial import EquationTerm, Monomial
from oracq.algorithms.input_model.qham import PortBinding, QHAMBindings, port_contract
from oracq.infrastructure.builder import Builder
from oracq.infrastructure.ir import Bits, Ref, ValidationError, fuse


def _band(grid: Grid, axis: int, lo: int, hi: int, delta: int) -> BlockEncoding:
    """Map columns to rows in one band, using reversible long division for mixed radices."""
    from oracq.algorithms.input_model.block_encoding import toggle_interval
    from oracq.infrastructure.ir import Adjoint

    width = grid.spatial_width
    stride = math.prod(grid.shape[:axis])
    modulus = stride * grid.shape[axis]
    size = 1 << width
    b = Builder(
        _name("band", grid.shape, axis, lo, hi, delta), {"target": Bits(width), "signal": Bits(1)}
    )
    x = b["target"]
    # The input column belongs to [lo+delta, hi+delta) on this axis.
    start, stop = (lo + delta) * stride, (hi + delta) * stride
    if modulus == grid.size:
        b.x(b["signal"])
        toggle_interval(b, x, b["signal"], start, stop)
    else:
        valid = b.local("physical", Bits(1))
        inside = b.local("inside", Bits(1))
        toggle_interval(b, x, valid, 0, grid.size)
        if modulus & (modulus - 1):
            remainder = b.local("remainder", Bits(width))
            b.xor(x, remainder)
            for bit in reversed(range(((size - 1) // modulus).bit_length())):
                divisor = modulus << bit
                flag = b.local(f"quotient_{bit}", Bits(1))
                toggle_interval(b, remainder, flag, divisor, size)
                with b.control(flag):
                    shift_by(b, remainder, -divisor)
        else:
            remainder = x[: modulus.bit_length() - 1]
        toggle_interval(b, remainder, inside, start, stop)
        compute = tuple(b._frames[0])
        b.x(b["signal"])
        with b.control(fuse(valid, inside)):
            b.x(b["signal"])
        b.emit(Adjoint(compute))
    if delta:
        shift_by(b, x, -delta * stride)
    return BlockEncoding(annotate(b.finish(), "block_encoding", be_alpha=1.0))


def boundary_field(grid: Grid, axis: str, order: int) -> FieldOracleInput | None:
    """Represent a constant face source by a few diagonal row masks.

    The logical support can cover an entire face. Construction accesses
    only the one-dimensional boundary bands, never all physical nodes.
    """
    d = grid.axes.index(axis)
    bands: dict[tuple[int, int], float] = {}
    for lo, hi, offset, c in grid.bands(d, order):
        if offset is None:
            bands[lo, hi] = bands.get((lo, hi), 0.0) + c
    terms = [(c, _band(grid, d, lo, hi, 0)) for (lo, hi), c in bands.items() if c]
    if not terms:
        return None

    def reference(row: int) -> complex:
        coord = grid.coordinates(row)[d]
        return sum(c for (lo, hi), c in bands.items() if lo <= coord < hi)

    return FieldOracleInput(grid.size, lcu(terms), reference)


def _spectral(grid: Grid, axis: int, order: int) -> BlockEncoding:
    """Fourier differentiation with the real Nyquist convention for odd orders."""
    from oracq.algorithms.common.fourier import qft_with_work
    from oracq.algorithms.input_model.block_encoding import projector
    from oracq.algorithms.qode.schrodingerization import fourier_momentum

    width = grid.spatial_width
    length = grid.shape[axis]
    if order == 0:
        return identity(width)
    if length == 1:
        return zero(width)
    bits = length.bit_length() - 1
    start = math.prod(grid.shape[:axis]).bit_length() - 1
    momentum = fourier_momentum(bits, length * grid.spacing[axis])
    diagonal = identity(bits)
    for _ in range(order):
        diagonal = product(diagonal, momentum)
    if order % 2:
        diagonal = product(
            lcu([(1, identity(bits)), (-1, projector(bits, [length // 2]))]), diagonal
        )
    b = Builder(
        _name("spectral_fd", grid, axis, order),
        {"target": Bits(width), "signal": Bits(diagonal.signal_qubits)},
    )
    x = b["target"][start : start + bits]
    transform = qft_with_work(bits)
    invoke(b, transform, target=x, work=x[:0])
    invoke(b, diagonal.operation, target=x, signal=b["signal"])
    with b.adjoint():
        invoke(b, transform, target=x, work=x[:0])
    b.global_phase(-math.pi * order / 2)
    return BlockEncoding(annotate(b.finish(), "block_encoding", be_alpha=diagonal.alpha))


def derivative_encoding(grid: Grid, derivative: tuple[tuple[str, int], ...]) -> BlockEncoding:
    """Compile the linear stencil with zero padding. Affine face data are separate."""
    from oracq.algorithms.input_model.block_encoding import projector

    width = grid.spatial_width
    result = identity(width)
    if not derivative and grid.size != 1 << width:
        return projector(width, range(grid.size))
    for name, order in derivative:
        if name not in grid.axes or type(order) is not int or order < 0:
            raise ValidationError("invalid derivative axis or order")
        axis = grid.axes.index(name)
        if grid.scheme == "spectral":
            result = product(result, _spectral(grid, axis, order))
            continue
        length = grid.shape[axis]
        stride = math.prod(grid.shape[:axis])
        if (
            grid.boundaries(axis)[0].kind == "periodic"
            and grid.size == 1 << width
            and grid.scheme == "centered"
        ):
            # A complete binary axis wraps for free. Keep the shift unitary
            # and combine coincident offsets on very small periodic meshes.
            from oracq.algorithms.input_model.geometry import centered_weights

            grouped: dict[int, float] = {}
            for offset, weight in centered_weights(order, grid.accuracy):
                step = (-offset) % length
                grouped[step] = grouped.get(step, 0.0) + weight / grid.spacing[axis] ** order
            terms: list[tuple[float, BlockEncoding]] = []
            for step, c in grouped.items():
                if not c:
                    continue
                b = Builder(
                    _name("axis_shift", grid.shape, axis, step),
                    {"target": Bits(width), "signal": Bits(0)},
                )
                start = stride.bit_length() - 1
                if step:
                    shift_by(b, b["target"][start : start + length.bit_length() - 1], step)
                terms.append(
                    (c, BlockEncoding(annotate(b.finish(), "block_encoding", be_alpha=1.0)))
                )
            result = product(result, lcu(terms)) if terms else zero(width)
            continue
        terms = [
            (c, _band(grid, axis, lo, hi, delta))
            for lo, hi, delta, c in grid.bands(axis, order)
            if delta is not None and c
        ]
        result = product(result, lcu(terms)) if terms else zero(width)
    return result


def coefficient_encoding(
    discretization: Discretization, monomial: Monomial, *, max_words: int = 4096
) -> BlockEncoding:
    """Build a gate-implemented block encoding of the known-coefficient diagonal multiplier.

    The product of the known fields, including their spatial derivatives, and
    the monomial coefficient is evaluated address by address; a single signal
    qubit is rotated under address control with the complex phase compensated
    so that projecting the signal back to zero applies the diagonal value
    divided by ``alpha``; values range over the whole spatial address
    register, with padded addresses outside the grid equal to 0.

    Args:
        discretization: The ``Discretization`` providing the grid and known
            field data.
        monomial: The monomial to encode; degenerates to a constant scaling
            when there are no known fields and the grid has no padding bits.
        max_words: Maximum number of addresses allowed for the gate
            coefficient table.

    Returns:
        BlockEncoding: Block encoding whose target is the spatial register and
        whose ``alpha`` is the largest modulus of the diagonal values; returns
        the zero operator when all diagonal values are zero.

    Raises:
        ValidationError: The coefficient table exceeds the ``max_words``
            budget.
    """
    grid = discretization.grid
    width = grid.spatial_width

    if any(isinstance(discretization.known[v.name], FieldOracleInput) for v in monomial.known):
        result = scale(monomial.coefficient, identity(width))
        for atom in monomial.known:
            field = discretization.known[atom.name]
            if isinstance(field, FieldOracleInput):
                diagonal = field.diagonal
                if atom.derivative:
                    encoder = getattr(grid, "derivative_encoding", None)
                    if not callable(encoder):
                        raise ValidationError(
                            "differentiated fields require a mesh derivative encoding"
                        )
                    diagonal = field.derivative_diagonal(encoder(atom.derivative))
                result = product(result, diagonal)
            else:
                result = product(
                    result,
                    coefficient_encoding(
                        discretization, Monomial(known=(atom,)), max_words=max_words
                    ),
                )
        return result
    if not monomial.known:
        from oracq.algorithms.input_model.block_encoding import projector

        mask = identity(width) if grid.size == 1 << width else projector(width, range(grid.size))
        return scale(monomial.coefficient, mask)
    if 1 << width > max_words:
        raise ValidationError(
            "the gate implementation of known coefficients exceeds the budget; bind a QRAM or custom coefficient BE instead"
        )
    values = [
        discretization.known_product(monomial, row) if row < grid.size else 0j
        for row in range(1 << width)
    ]
    alpha = max((abs(v) for v in values), default=0)
    if not alpha:
        return zero(width)
    b = Builder(_name("known_multiplier", values), {"target": Bits(width), "signal": Bits(1)})
    for address, value in enumerate(values):
        with b.control(b["target"], address):
            b.ry(b["signal"], 2 * math.acos(min(1, abs(value) / alpha)))
            if value:
                b.global_phase(cmath.phase(value))
    return BlockEncoding(
        annotate(
            b.finish(), "block_encoding", be_alpha=alpha, implementation="known_diagonal_multiplier"
        )
    )


def qram_coefficient_encoding(
    discretization: Discretization,
    monomial: Monomial,
    *,
    angle_width: int = 8,
    max_words: int = 4096,
) -> BlockEncoding:
    """Open angle-database encoding of the known-coefficient diagonal; the same program can bind either a gate or a QRAM database.

    The contract matches coefficient_encoding (target on the spatial bits and
    the same alpha), but the coefficient data is not burned into gates: the
    angle words for diagonal values alpha*cos(theta_a/2) stay in open XOR
    database slots, and the runtime table is computed separately by
    qram_coefficient_memory. Only real coefficient data is accepted; angle
    quantization introduces an amplitude error of at most
    alpha*pi/2**angle_width.

    Args:
        discretization: The ``Discretization`` providing the grid and known
            field data.
        monomial: The monomial to encode; degenerates to a constant scaling
            when there are no known fields and the grid has no padding bits.
        angle_width: Bit width of an angle word, determining the quantization
            precision of diagonal values.
        max_words: Maximum number of addresses allowed for the angle
            database.

    Returns:
        BlockEncoding: Block encoding with diagonal values left in open XOR
        database slots, ``alpha`` equal to the largest modulus of the diagonal
        values; returns the zero operator when all diagonal values are zero.
    """
    grid = discretization.grid
    width = grid.spatial_width

    if any(isinstance(discretization.known[v.name], FieldOracleInput) for v in monomial.known):
        result = scale(monomial.coefficient, identity(width))
        for atom in monomial.known:
            field = discretization.known[atom.name]
            if isinstance(field, FieldOracleInput):
                diagonal = field.diagonal
                if atom.derivative:
                    encoder = getattr(grid, "derivative_encoding", None)
                    if not callable(encoder):
                        raise ValidationError(
                            "differentiated fields require a mesh derivative encoding"
                        )
                    diagonal = field.derivative_diagonal(encoder(atom.derivative))
                result = product(result, diagonal)
            else:
                result = product(
                    result,
                    coefficient_encoding(
                        discretization, Monomial(known=(atom,)), max_words=max_words
                    ),
                )
        return result
    if not monomial.known:
        from oracq.algorithms.input_model.block_encoding import projector

        mask = identity(width) if grid.size == 1 << width else projector(width, range(grid.size))
        return scale(monomial.coefficient, mask)
    if 1 << width > max_words:
        raise ValidationError(
            "the QRAM angle table of known coefficients exceeds the budget; provide a custom coefficient BE instead"
        )
    values = [
        discretization.known_product(monomial, row) if row < grid.size else 0j
        for row in range(1 << width)
    ]
    if any(v.imag for v in values):
        raise ValidationError("coefficient data for QRAM angle encoding must be real")
    alpha = max((abs(v.real) for v in values), default=0)
    if not alpha:
        return zero(width)
    db = abstract_database(_name("coefficient_angles", values), width, angle_width)
    return diagonal_block_encoding(db, alpha=alpha)


def qram_coefficient_memory(
    discretization: Discretization, monomial: Monomial, *, angle_width: int = 8
) -> dict[int, int]:
    """Runtime angle table matching qram_coefficient_encoding (address -> angle word).

    Args:
        discretization: The ``Discretization`` providing the grid and known
            field data.
        monomial: The same monomial used at encoding time; must agree with the
            encoding call.
        angle_width: Bit width of an angle word; must agree with the encoding
            call.

    Returns:
        dict[int, int]: Mapping from spatial address to angle word; an empty
        table when the encoding degenerates to a constant scaling or all
        diagonal values are zero.
    """
    grid = discretization.grid
    width = grid.spatial_width
    if not monomial.known and grid.size == 1 << width:
        return {}
    values = [
        discretization.known_product(monomial, row) if row < grid.size else 0j
        for row in range(1 << width)
    ]
    alpha = max((abs(v.real) for v in values), default=0)
    if not alpha:
        return {}
    step = 2 * math.pi / (1 << angle_width)
    return {
        address: round(2 * math.acos(min(1, max(-1, v.real / alpha))) / step) % (1 << angle_width)
        for address, v in enumerate(values)
    }


def term_encoding(
    discretization: Discretization,
    term: EquationTerm,
    *,
    max_coefficient_words: int = 4096,
    coefficient_encoder: Callable[..., BlockEncoding] = coefficient_encoding,
    derivative_encoder: Callable[[tuple[tuple[str, int], ...]], BlockEncoding] | None = None,
) -> BlockEncoding:
    """Build the multilinear block encoding of the structured difference port for a single PDE equation term.

    The port is assembled from the centered-difference derivatives of each
    factor field, the known-coefficient diagonal multiplier, component
    selection, and the outer derivative: each factor is differentiated on its
    own spatial bits, and in the multi-factor case the factors are contracted
    to the same point before the diagonal merge; the two reject bits in the
    signal flag input coordinates whose components mismatch and, for multiple
    factors, factors not at the same point, while order-zero terms flag
    nonzero addresses and prepare a uniform superposition on the spatial
    bits. The port matrix is never materialized.

    Args:
        discretization: The ``Discretization`` providing the grid, component
            layout, and known data.
        term: An ``EquationTerm`` carrying the output component and one
            monomial.
        max_coefficient_words: Address budget passed to the coefficient
            encoder.
        coefficient_encoder: Encoding function for the coefficient diagonal
            multiplier, with the same contract as ``coefficient_encoding``
            (e.g. ``qram_coefficient_encoding``).
        derivative_encoder: Optional spatial derivative adapter, allowing a
            custom grid representation instead of periodic structured shifts.

    Returns:
        BlockEncoding: Rectangular block encoding whose target width is
        ``max(1, arity)*discretization.width``, with the arity recorded in the
        ``rectangular_arity`` attribute; ``alpha`` is the product of the
        alphas of the coefficient, the outer derivative, and each factor
        derivative, with an extra factor ``sqrt(2**spatial_width)`` for
        order-zero terms.

    Raises:
        ValidationError: The coefficient
            encoder reports an exceeded budget.
    """
    n = discretization.width
    ns = discretization.grid.spatial_width
    nc = discretization.component_width
    monomial = term.monomial
    arity = len(monomial.fields)
    width = max(1, arity) * n
    if derivative_encoder is None:
        if not isinstance(discretization.grid, Grid):
            raise ValidationError("this grid requires an explicit quantum derivative encoder")
        grid = discretization.grid
        derivative_encoder = partial(derivative_encoding, grid)
    derivatives = [derivative_encoder(a.derivative) for a in monomial.fields]
    outer = derivative_encoder(monomial.outer_derivative)
    if any(op.width != ns for op in [*derivatives, outer]):
        raise ValidationError("the derivative encoding target width must match the grid")
    coefficient = coefficient_encoder(discretization, monomial, max_words=max_coefficient_words)
    operands = [(f"d{i}", op.operation) for i, op in enumerate(derivatives)]
    operands += [("coefficient", coefficient.operation), ("outer", outer.operation)]
    signal_width = (
        sum(op.signal_qubits for op in derivatives)
        + coefficient.signal_qubits
        + outer.signal_qubits
        + 2
    )
    b = Builder(
        _name(
            "pde_multilinear_term",
            term,
            discretization.grid.axes,
            discretization.grid.size,
            *(d.operation for d in derivatives),
            discretization.pde.fields,
            coefficient.operation,
            outer.operation,
        ),
        {"target": Bits(width), "signal": Bits(signal_width)},
        resources_for(*operands),
        attributes={
            "pde_arity": arity,
            "input_coordinate_order": "factor 0 low",
            "structured_stencil": True,
        },
    )
    cursor = 0
    signal_views: list[Ref] = []
    for op in derivatives:
        signal_views.append(b["signal"][cursor : cursor + op.signal_qubits])
        cursor += op.signal_qubits
    coeff_signal = b["signal"][cursor : cursor + coefficient.signal_qubits]
    cursor += coefficient.signal_qubits
    outer_signal = b["signal"][cursor : cursor + outer.signal_qubits]
    cursor += outer.signal_qubits
    reject_input, reject_diagonal = b["signal"][cursor], b["signal"][cursor + 1]
    if arity == 0:
        b.x(reject_input)
        with b.control(b["target"], 0):
            b.x(reject_input)
        b.h(b["target"][:ns])
    else:
        component_refs: list[Ref] = []
        for i, atom in enumerate(monomial.fields):
            field = discretization.pde.fields.index(atom.name)
            component = b["target"][i * n + ns : (i + 1) * n]
            for bit in range(nc):
                if (field >> bit) & 1:
                    b.x(component[bit])
            component_refs.append(component)
        if nc:
            b.x(reject_input)
            with b.control(fuse(*component_refs), 0):
                b.x(reject_input)
        for i, op in enumerate(derivatives):
            invoke(
                b,
                op.operation,
                f"d{i}",
                target=b["target"][i * n : i * n + ns],
                signal=signal_views[i],
            )
    invoke(b, coefficient.operation, "coefficient", target=b["target"][:ns], signal=coeff_signal)
    if arity > 1:
        for i in range(1, arity):
            b.xor(b["target"][:ns], b["target"][i * n : i * n + ns])
        b.x(reject_diagonal)
        with b.control(b["target"][n:], 0):
            b.x(reject_diagonal)
    output = discretization.pde.fields.index(term.output)
    for bit in range(nc):
        if (output >> bit) & 1:
            b.x(b["target"][ns + bit])
    invoke(b, outer.operation, "outer", target=b["target"][:ns], signal=outer_signal)
    alpha = coefficient.alpha * outer.alpha * math.prod(op.alpha for op in derivatives)
    if arity == 0:
        alpha *= math.sqrt(1 << ns)
    return BlockEncoding(
        annotate(
            b.finish(),
            "block_encoding",
            be_alpha=alpha,
            rectangular_arity=arity,
            implementation="shifts_components_diagonal_contraction",
        )
    )


def structured_fd_bindings(
    discretization: Discretization,
    initial: Sequence[complex] | StatePreparation,
    *,
    max_coefficient_words: int = 4096,
    coefficient_encoder: Callable[..., BlockEncoding] = coefficient_encoding,
    derivative_encoder: Callable[[tuple[tuple[str, int], ...]], BlockEncoding] | None = None,
    initial_norm: float | None = None,
) -> QHAMBindings:
    """Base matrices are generated from shifts and contractions, without materializing N^r x N^r port matrices.

    Args:
        discretization: The ``Discretization`` providing the grid, component
            layout, and known data.
        initial: Initial vector of length ``discretization.dimension`` or an
            existing physical preparation oracle. A zero vector uses the
            first basis vector as its normalized preparation.
        max_coefficient_words: Address budget passed to the coefficient
            encoder.
        coefficient_encoder: Encoding function for the coefficient diagonal
            multiplier, with the same contract as ``coefficient_encoding``
            (e.g. ``qram_coefficient_encoding``).
        derivative_encoder: Optional quantum spatial derivative adapter for
            the chosen grid representation.
        initial_norm: Explicit physical norm required with an oracle initial
            input; sample arrays retain their computed norm.

    Returns:
        QHAMBindings: QHAM binding set with each port bound to a shifted-LCU
        block encoding, including the initial-state preparation and norm.
    """
    if isinstance(initial, StatePreparation):
        if initial.width != discretization.width or initial_norm is None:
            raise ValidationError(
                "an initial oracle requires the physical state width and an explicit norm"
            )
        norm = float(initial_norm)
        if not math.isfinite(norm) or norm < 0:
            raise ValidationError("the physical initial norm must be finite and nonnegative")
        prep = initial
    elif len(initial) != discretization.dimension:
        raise ValidationError("initial values require the full register layout")
    else:
        if any(
            not math.isfinite(complex(v).real) or not math.isfinite(complex(v).imag)
            for v in initial
        ):
            raise ValidationError("initial values must be finite")
        norm = math.sqrt(sum(abs(v) ** 2 for v in initial))
        prep = gate_state_prep(initial if norm else [1.0] + [0.0] * (discretization.dimension - 1))
    ports: list[tuple[str, PortBinding]] = []
    for port in discretization.pde.ports:
        encoded = lcu(
            [
                (
                    1,
                    term_encoding(
                        discretization,
                        term,
                        max_coefficient_words=max_coefficient_words,
                        coefficient_encoder=coefficient_encoder,
                        derivative_encoder=derivative_encoder,
                    ),
                )
                for term in port.terms
            ]
        )
        encoded = port_contract(encoded, discretization, port.name, port.arity)
        ports.append((port.name, PortBinding(encoded, port.arity)))
    return QHAMBindings(discretization.width, tuple(ports), prep, norm)
