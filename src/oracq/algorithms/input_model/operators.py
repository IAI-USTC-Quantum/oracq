"Block-encoding composition library; alpha is stored as an RIR module attribute and precision is not part of the language core."

from __future__ import annotations

import cmath
import hashlib
import json
import math
from collections.abc import Mapping
from dataclasses import dataclass, replace
from fractions import Fraction
from typing import Protocol, cast

from oracq.algorithms.input_model.contracts import OracleView, validate_signature, with_view_role
from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.ir import QRAM, Bits, Ref, ValidationError
from oracq.infrastructure.serialization import dumps


class Generator(Protocol):
    """Structural protocol for quantum-operation generators.

    Any callable that is invoked with arbitrary positional and keyword arguments
    and returns an ``Operation`` structurally satisfies this protocol; the
    algorithm side thereby accepts operation factories without binding a
    concrete generation signature.
    """

    def __call__(self, *args: object, **kwargs: object) -> Operation:
        """Invoke the generator and return the operation it produces."""
        ...


def _name(kind: str, *values: object) -> str:
    """Generate a deterministic module name with the ``kind_`` prefix from the serialized content of the values."""
    serialized = [dumps(v.program()) if isinstance(v, Operation) else repr(v) for v in values]
    return kind + "_" + hashlib.sha256("\n".join(serialized).encode()).hexdigest()[:20]


def _normalization(attrs: Mapping[str, str | float | int | bool]) -> Fraction:
    """Check agreement between the executable scale and its optional rational form."""
    value = attrs.get("be_alpha")
    if (
        type(value) not in (int, float)
        or not math.isfinite(cast(float, value))
        or cast(float, value) <= 0
    ):
        raise ValidationError("a BE must declare a finite positive be_alpha")
    if "alpha_numerator" not in attrs and "alpha_denominator" not in attrs:
        return Fraction(str(value))
    num, den = attrs.get("alpha_numerator"), attrs.get("alpha_denominator")
    if type(num) is not int or type(den) is not int or num <= 0 or den <= 0:
        raise ValidationError("invalid exact block normalization")
    alpha = Fraction(num, den)
    try:
        if float(alpha) != value:
            raise ValidationError("be_alpha disagrees with the exact normalization")
    except OverflowError as exc:
        raise ValidationError("exact normalization is out of range") from exc
    return alpha


def _layout(
    attrs: Mapping[str, str | float | int | bool], size: int
) -> tuple[tuple[str, int, int], ...]:
    """Decode consecutive, named zero-projection spans in little-endian order."""
    selector = attrs.get("selector_width", 0)
    if type(selector) is not int or not 0 <= selector <= size:
        raise ValidationError("invalid selector width")
    if "signal_layout" not in attrs:
        return tuple(
            (name, start, width)
            for name, start, width in (
                ("selector", 0, selector),
                ("branch" if selector else "subspace", selector, size - selector),
            )
            if width
        )
    try:
        spans = json.loads(str(attrs["signal_layout"]))
    except ValueError as exc:
        raise ValidationError("invalid signal layout") from exc
    if not isinstance(spans, list):
        raise ValidationError("expected signal spans")
    result = []
    offset = 0
    for item in spans:
        if not isinstance(item, list) or len(item) != 3:
            raise ValidationError("invalid signal span")
        name, start, width = item
        if (
            not isinstance(name, str)
            or not name
            or type(start) is not int
            or start != offset
            or type(width) is not int
            or width < 1
        ):
            raise ValidationError("signal spans must partition the signal register")
        offset += width
        result.append((name, start, width))
    if offset != size or (selector and result[0] != ("selector", 0, selector)):
        raise ValidationError("signal layout disagrees with the register")
    return tuple(result)


@dataclass(frozen=True)
class BlockEncoding(OracleView):
    """View representing a linear operator by its zero-signal projected corner block.

    The wrapped ``Operation`` contains exactly the two bits registers ``target``
    and ``signal``, and declares a finite positive normalization constant
    through the module attribute ``be_alpha``: if the zero-signal corner block
    of the unitary ``U`` satisfies ``<0|U|0> = A/alpha``, this view treats ``U``
    as a block encoding of the operator ``A``. alpha participates in the
    composition algebra at generation time only; the executor does not scale
    quantum states by it.

    Attributes:
        operation: The wrapped ``Operation``.
    """

    oracle_kind = "block_encoding"
    operation: Operation

    def block_encoding(self) -> BlockEncoding:
        """Return self; the view-adaptation method implementing ``BlockEncodingProtocol``.

        Returns:
            BlockEncoding: This view itself.
        """
        return self

    def __post_init__(self) -> None:
        """Validate the target/signal signature and the finite-positive ``be_alpha`` attribute constraint."""
        validate_signature(self.operation, ("target", "signal"), "BlockEncoding")
        registers = {r.name: r.type for r in self.operation.module.registers}
        if set(registers) != {"target", "signal"} or any(
            t.kind != "bits" for t in registers.values()
        ):
            raise ValidationError(
                "a BE must have exactly the two bits interfaces target and signal"
            )
        if not registers["target"].width:
            raise ValidationError("a BE target cannot be empty")
        object.__setattr__(self, "operation", with_view_role(self.operation, self.oracle_kind))
        attrs = dict(self.operation.module.attributes)
        _normalization(attrs)
        _layout(attrs, registers["signal"].width)

    @property
    def alpha(self) -> float:
        """The normalization constant declared in the ``be_alpha`` module attribute."""
        return cast("float", dict(self.operation.module.attributes)["be_alpha"])

    @property
    def exact_alpha(self) -> Fraction:
        """Exact rational normalization, using serialized decimal semantics by default."""
        return _normalization(dict(self.operation.module.attributes))

    @property
    def signal_layout(self) -> tuple[tuple[str, int, int], ...]:
        """Ordered spans as role, start bit and width. Every span is projected onto zero."""
        return _layout(dict(self.operation.module.attributes), self.signal_qubits)

    @property
    def width(self) -> int:
        """Bit width of the ``target`` register."""
        return next(r.type.width for r in self.operation.module.registers if r.name == "target")

    @property
    def signal_qubits(self) -> int:
        """Bit width of the ``signal`` register."""
        return next(r.type.width for r in self.operation.module.registers if r.name == "signal")


def block_encoding(operation: Operation, alpha: float | Fraction = 1.0) -> BlockEncoding:
    """Wrap an operation with the ``target``/``signal`` signature as a block encoding.

    Writes ``be_alpha`` and ``oracle_paradigm`` into the module attributes and
    deterministically renames the module by content; the signature and alpha
    constraints are checked by the ``BlockEncoding`` constructor.

    Args:
        operation: An ``Operation`` containing exactly the ``target`` and ``signal`` bits registers.
        alpha: Finite positive normalization constant, defaulting to one.

    Returns:
        BlockEncoding: Block-encoding view with the attributes filled in.

    Raises:
        ValidationError: The operation violates the block-encoding signature or alpha constraint.
    """
    attributes = dict(operation.module.attributes)
    scale_key = alpha
    if isinstance(alpha, Fraction):
        attributes["alpha_numerator"] = alpha.numerator
        attributes["alpha_denominator"] = alpha.denominator
        alpha = float(alpha)
    else:
        attributes.pop("alpha_numerator", None)
        attributes.pop("alpha_denominator", None)
    attributes["be_alpha"] = alpha
    attributes["oracle_paradigm"] = "block_encoding"
    module = replace(
        operation.module,
        name=_name("be", operation, scale_key),
        attributes=tuple(sorted(attributes.items())),
    )
    return BlockEncoding(Operation(module, operation.dependencies))


def identity(width: int) -> BlockEncoding:
    """Build the block encoding of the identity operator; alpha is one and no signal bit is needed.

    Args:
        width: Target register bit width.

    Returns:
        BlockEncoding: Block encoding of the identity operator.
    """
    b = Builder(f"identity_{width}", {"target": Bits(width), "signal": Bits(0)})
    return block_encoding(b.finish())


def pauli_x(width: int) -> BlockEncoding:
    """Build the block encoding of the tensor power of ``width`` X gates; alpha is one with no signal bit.

    Args:
        width: Target register bit width.

    Returns:
        BlockEncoding: Block encoding of ``X^⊗width``.
    """
    b = Builder(f"pauli_x_{width}", {"target": Bits(width), "signal": Bits(0)})
    b.x(b["target"])
    return block_encoding(b.finish())


def zero(width: int) -> BlockEncoding:
    """Build the block encoding of the zero operator; a flipped signal bit makes the zero-signal corner block identically zero, with alpha one.

    Args:
        width: Target register bit width.

    Returns:
        BlockEncoding: Block encoding of the zero operator.
    """
    b = Builder(f"zero_{width}", {"target": Bits(width), "signal": Bits(1)})
    b.x(b["signal"])
    return block_encoding(b.finish())


def _resources(a: BlockEncoding, b: BlockEncoding | None = None) -> dict[str, QRAM]:
    """Collect the resources declared by each operation and rename them with the ``a__``/``b__`` prefixes."""
    result: dict[str, QRAM] = {}
    for prefix, operand in (("a", a), ("b", b)):
        if operand is not None:
            for resource in operand.operation.module.resources:
                result[prefix + "__" + resource.name] = resource.type
    return result


def _call(builder: Builder, operand: BlockEncoding, target: Ref, signal: Ref, prefix: str) -> None:
    """Invoke the block-encoding operation in ``builder`` after mapping resources by prefix."""
    resources = {r.name: prefix + "__" + r.name for r in operand.operation.module.resources}
    builder.call(operand.operation, target=target, signal=signal, resources=resources)


def _composed_attributes(
    kind: str, *terms: tuple[complex, BlockEncoding]
) -> dict[str, str | int | float | bool]:
    """Combine declared bounds without upgrading evidence to a proof."""
    attrs = [dict(be.operation.module.attributes) for _, be in terms]
    result: dict[str, str | int | float | bool] = {}
    if kind in {"product", "tensor"}:
        left, right = terms[0][1], terms[1][1]
        result["signal_layout"] = json.dumps(
            (
                *left.signal_layout,
                *(
                    (name, start + left.signal_qubits, width)
                    for name, start, width in right.signal_layout
                ),
            ),
            separators=(",", ":"),
        )
    elif kind == "scale":
        for key in ("signal_layout", "selector_width", "physical_dim"):
            if key in attrs[0]:
                result[key] = attrs[0][key]
    if (
        kind in {"product", "lcu"}
        and "physical_dim" in attrs[0]
        and all(d.get("physical_dim") == attrs[0]["physical_dim"] for d in attrs)
    ):
        result["physical_dim"] = attrs[0]["physical_dim"]
    if all("block_error" in d for d in attrs):
        errors = [float(d["block_error"]) for d in attrs]
        if kind in {"product", "tensor"}:
            a, b = terms[0][1], terms[1][1]
            result["block_error"] = (
                errors[0] * b.alpha + errors[1] * a.alpha + errors[0] * errors[1]
            )
        else:
            result["block_error"] = sum(abs(c) * e for (c, _), e in zip(terms, errors, strict=True))
        result["block_error_tier"] = "declared"
    if kind != "product" and all(
        d.get("hermitian") is True and c.imag == 0 for d, (c, _) in zip(attrs, terms, strict=True)
    ):
        result["hermitian"] = True
        result["hermitian_tier"] = "declared"
    return result


def product(a: BlockEncoding, b: BlockEncoding) -> BlockEncoding:
    """Compose the matrix product ``A·B`` of two block encodings.

    The two operations act in turn on the shared ``target`` (``b`` first, then
    ``a``), with the signal bits concatenated at the low end for ``a``; the
    returned block encoding has alpha ``a.alpha * b.alpha`` and a signal width
    equal to the sum of both.

    Args:
        a: Left-factor block encoding.
        b: Right-factor block encoding.

    Returns:
        BlockEncoding: Block encoding of ``A·B``, with both operations kept as module calls.

    Raises:
        ValidationError: The two target widths differ.
    """
    if a.width != b.width:
        raise ValidationError("BE product has mismatched target widths")
    builder = Builder(
        _name("product", a.operation, b.operation),
        {"target": Bits(a.width), "signal": Bits(a.signal_qubits + b.signal_qubits)},
        _resources(a, b),
        attributes=_composed_attributes("product", (1, a), (1, b)),
    )
    signal = builder["signal"]
    _call(builder, b, builder["target"], signal[a.signal_qubits :], "b")
    _call(builder, a, builder["target"], signal[: a.signal_qubits], "a")
    return block_encoding(builder.finish(), a.exact_alpha * b.exact_alpha)


def scale(coefficient: complex, a: BlockEncoding) -> BlockEncoding:
    """Scale the operator represented by a block encoding by a complex coefficient.

    The coefficient phase is booked with ``global_phase``, and the returned
    block encoding has alpha ``abs(coefficient) * a.alpha``; when the
    coefficient is zero, ``zero(a.width)`` is returned directly.

    Args:
        coefficient: Finite complex coefficient.
        a: The block encoding being scaled.

    Returns:
        BlockEncoding: Block encoding of ``coefficient * A``.

    Raises:
        ValidationError: The real or imaginary part of the coefficient is not finite.
    """
    if not (math.isfinite(coefficient.real) and math.isfinite(coefficient.imag)):
        raise ValidationError("BE coefficient must be finite")
    if coefficient == 0:
        return zero(a.width)
    builder = Builder(
        _name("scale", a.operation, coefficient),
        {"target": Bits(a.width), "signal": Bits(a.signal_qubits)},
        _resources(a),
        attributes=_composed_attributes("scale", (coefficient, a)),
    )
    builder.global_phase(cmath.phase(coefficient))
    _call(builder, a, builder["target"], builder["signal"], "a")
    return block_encoding(builder.finish(), Fraction(str(abs(coefficient))) * a.exact_alpha)


def linear_combination(
    ca: complex, a: BlockEncoding, cb: complex, b: BlockEncoding
) -> BlockEncoding:
    """Compose the linear combination ``ca*A + cb*B`` of two block encodings.

    A single select bit branches in the weight ratio of ``abs(ca)*a.alpha`` and
    ``abs(cb)*b.alpha``; each branch compensates its coefficient phase via
    ``global_phase`` before acting on the shared ``target``. The returned block
    encoding has alpha equal to the sum of the two weights, and its signal bits
    share the wider branch workspace and add one select bit. When one
    coefficient is zero it degenerates to ``scale``.

    Args:
        ca: Finite complex coefficient of ``a``.
        a: First block encoding.
        cb: Finite complex coefficient of ``b``.
        b: Second block encoding.

    Returns:
        BlockEncoding: Block encoding of ``ca*A + cb*B``.

    Raises:
        ValidationError: The target widths differ, or any coefficient contains a non-finite component.
    """
    if a.width != b.width:
        raise ValidationError("BE sum has mismatched target widths")
    if not all(math.isfinite(x) for c in (ca, cb) for x in (c.real, c.imag)):
        raise ValidationError("BE coefficients must be finite")
    if ca == 0:
        return scale(cb, b)
    if cb == 0:
        return scale(ca, a)
    from oracq.algorithms.input_model.block_encoding import lcu

    return lcu(((ca, a), (cb, b)))
