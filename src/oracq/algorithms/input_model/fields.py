"""Interchangeable gate, signed QRAM and compiled diagonal mesh fields."""

from __future__ import annotations

import cmath
import math
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, overload

from oracq.algorithms.input_model.block_encoding import lcu, projector, reflect_zero
from oracq.algorithms.input_model.initial import (
    ArrayInput,
    InitialInput,
    InitialStateLayout,
    OracleInput,
    PreparedInitial,
)
from oracq.algorithms.input_model.operators import BlockEncoding, _name, product, zero
from oracq.algorithms.input_model.oracles import (
    StatePreparation,
    annotate,
    basis_state,
    invoke,
    resources_for,
)
from oracq.algorithms.input_model.sparse import prefix_state
from oracq.infrastructure.builder import Builder
from oracq.infrastructure.ir import Bits, ValidationError, fuse
from oracq.infrastructure.qram_schema import RegisteredQRAM, register_qram

if TYPE_CHECKING:
    from oracq.infrastructure.mathfunc import CompiledFunction


@dataclass(frozen=True)
class FieldOracleInput(Sequence[complex]):
    """A diagonal block with separate reference access and optional clean preparation."""

    size: int
    diagonal: BlockEncoding
    reference: Callable[[int], complex] | None
    qrams: tuple[RegisteredQRAM, ...] = ()
    initial: InitialInput | None = None

    def __post_init__(self) -> None:
        if self.size < 1 or self.diagonal.width != max(1, (self.size - 1).bit_length()):
            raise ValidationError("field size disagrees with its target width")

    def __len__(self) -> int:
        return self.size

    @overload
    def __getitem__(self, key: int) -> complex: ...
    @overload
    def __getitem__(self, key: slice) -> Sequence[complex]: ...

    def __getitem__(self, key: int | slice) -> complex | Sequence[complex]:
        if self.reference is None:
            raise ValidationError("classical field evaluation needs an explicit reference")
        if isinstance(key, slice):
            return tuple(self.reference(i) for i in range(*key.indices(self.size)))
        return self.reference(range(self.size)[key])

    def prepare_initial(self, layout: InitialStateLayout) -> PreparedInitial:
        """Prepare a clean amplitude state only when a preparation was provided."""
        if self.initial is None:
            raise ValidationError("compiled diagonal access also needs a clean initial preparation")
        if self.size != layout.size:
            raise ValidationError("field and initial layout differ")
        return self.initial.prepare_initial(layout)

    @classmethod
    def samples(
        cls, values: Sequence[complex], *, encoding: str = "gates", angle_width: int = 16
    ) -> FieldOracleInput:
        """Encode complex coefficients as a gate table or two zero-default words."""
        data = tuple(map(complex, values))
        if (
            not data
            or any(not math.isfinite(abs(x)) for x in data)
            or type(angle_width) is not int
            or angle_width < 2
        ):
            raise ValidationError("expected finite field samples and at least two angle bits")
        initial = ArrayInput(data, encoding=encoding, angle_width=angle_width)
        n = max(1, (len(data) - 1).bit_length())
        alpha = max(map(abs, data))
        if not alpha:
            return cls(len(data), zero(n), data.__getitem__, initial=initial)
        banks: tuple[RegisteredQRAM, ...] = ()
        if encoding == "qram":
            unit = math.tau / (1 << angle_width)
            banks = tuple(
                register_qram(
                    {
                        i: round(func(x) / unit) % (1 << angle_width)
                        for i, x in enumerate(data)
                        if x
                    },
                    n,
                    angle_width,
                )
                for func in (lambda x: math.asin(min(1, abs(x) / alpha)), cmath.phase)
            )
        b = Builder(
            _name("field", data, encoding, angle_width),
            {"target": Bits(n), "signal": Bits(1)},
            {r.name: r.type for r in banks},
        )
        x, flag = b["target"], b["signal"]
        b.x(flag)
        if banks:
            word = b.local("word", Bits(angle_width))
            for j, bank in enumerate(banks):
                b.qram(bank.name, x, word)
                for k in range(angle_width):
                    with b.control(word[k]):
                        if j:
                            b.global_phase(unit * (1 << k))
                        else:
                            b.ry(flag, -2 * unit * (1 << k))
                b.qram(bank.name, x, word)
        else:
            for i, v in enumerate(data):
                if v:
                    with b.control(x, i):
                        b.ry(flag, -2 * math.asin(min(1, abs(v) / alpha)))
                        b.global_phase(cmath.phase(v))
        be = BlockEncoding(
            annotate(
                b.finish(),
                "block_encoding",
                be_alpha=alpha,
                physical_dim=len(data),
                block_error=alpha * math.tau / (1 << angle_width) if banks else 0.0,
                **{r.name + "_encoding": "dyadic_angle" for r in banks},
                **{r.name + "_zero_safe": True for r in banks},
            )
        )
        return cls(len(data), be, data.__getitem__, banks, initial)

    @classmethod
    def compiled(
        cls,
        size: int,
        function: CompiledFunction,
        reference: Callable[[int], complex] | None = None,
        *,
        initial: InitialInput | None = None,
        initial_norm: float | None = None,
    ) -> FieldOracleInput:
        """Use a reversible address-to-fixed-point function without sampling its domain.

        Contract: one Index input and one real or complex output. Nonzero
        arithmetic status is projected out. A bitwise LCU implements the
        numeric word including its two's-complement sign.

        For initial-state use, supply an independent preparation or the
        exact Euclidean norm of the encoded fixed-point field, including
        zeroed invalid rows. In the second case clean work is conditional
        on that promise. No reference values are sampled during construction.
        """
        if type(size) is not int or size < 1:
            raise ValidationError("compiled fields need a positive integer size")
        if initial is not None and initial_norm is not None:
            raise ValidationError("supply either initial or initial_norm")
        op, fmt = function.operation, function.fmt
        n = max(1, (size - 1).bit_length())
        if (
            len(function.input_layout) != 1
            or len(function.output_layout) != 1
            or op.module.resources
        ):
            raise ValidationError(
                "field function needs one address and one output with no resources"
            )
        if function.math_ir.function_map[function.math_ir.entry].parameters[0].kind != "index":
            raise ValidationError("compiled field needs an Index input")
        (arg,) = function.input_layout[0][1]
        names = function.output_layout[0][1]
        ports = {r.name: r.type.width for r in op.module.registers}
        if ports[arg] != n or any(ports[key] != fmt.width for key in names):
            raise ValidationError("field function port widths disagree with the mesh")
        terms = []
        for part, name in enumerate(names):
            for bit in range(fmt.width):
                b = Builder(
                    _name("field_bit", op, part, bit), {"target": Bits(n), "signal": Bits(1)}
                )
                words = {key: b.local(key, Bits(fmt.width)) for key in names}
                status = b.local("arithmetic_status", Bits(2))
                args = {arg: b["target"], **words, "status": status}
                b.call(op, resources={}, **args)
                b.x(b["signal"])
                with b.control(status, 0), b.control(words[name][bit]):
                    b.x(b["signal"])
                with b.adjoint():
                    b.call(op, resources={}, **args)
                weight = (1j**part) * 2.0 ** (bit - fmt.fraction)
                if fmt.signed and bit == fmt.width - 1:
                    weight = -weight
                terms.append(
                    (weight, BlockEncoding(annotate(b.finish(), "block_encoding", be_alpha=1.0)))
                )
        result = lcu(terms)
        if size != 1 << n:
            result = product(result, projector(n, range(size)))
        if initial_norm is not None:
            initial = _diagonal_initial(result, size, initial_norm)
        return cls(size, result, reference, initial=initial)

    def derivative_diagonal(self, derivative: BlockEncoding) -> BlockEncoding:
        """Encode diag(D f) with a projected uniform index, without sampling f.

        D must be the linear part on the same padded coordinates. This
        generic reduction pays sqrt(size) in normalization. Supplying an
        independent compiled derivative can give a tighter scale.
        """
        combined = product(derivative, self.diagonal)
        n = combined.width
        b = Builder(
            _name("differentiated_field", combined.operation, self.size),
            {"target": Bits(n), "signal": Bits(n + combined.signal_qubits)},
            resources_for(("operator", combined.operation)),
        )
        index = b["signal"][:n]
        b.call(prefix_state(n, self.size), target=index)
        invoke(b, combined.operation, "operator", target=index, signal=b["signal"][n:])
        b.xor(b["target"], index)
        return BlockEncoding(
            annotate(
                b.finish(),
                "block_encoding",
                physical_dim=self.size,
                be_alpha=math.sqrt(self.size) * combined.alpha,
            )
        )


def _diagonal_initial(diagonal: BlockEncoding, size: int, norm: float) -> OracleInput:
    """Prepare a diagonal column sum by exact, norm-dependent amplitude amplification."""
    if type(norm) not in (int, float) or not math.isfinite(norm) or norm < 0:
        raise ValidationError("initial norm must be finite and nonnegative")
    n = diagonal.width
    if norm == 0:
        return OracleInput(basis_state(n), 0.0)
    probability_root = norm / (diagonal.alpha * math.sqrt(size))
    if not 0 < probability_root <= 1:
        raise ValidationError("initial norm exceeds the diagonal block bound")
    steps = max(0, math.ceil((math.pi / (2 * math.asin(probability_root)) - 1) / 2))
    if steps > 2**63 - 1:
        raise ValidationError("initial amplification exceeds the repetition range")
    # Attenuate the known success amplitude to sin(pi / (4m+2)).
    # Each Grover iterate rotates by twice that initial angle.
    ratio = math.sin(math.pi / (4 * steps + 2)) / probability_root
    regs = {"target": Bits(n), "work": Bits(diagonal.signal_qubits + 1)}
    a = Builder(_name("field_amplitude", diagonal.operation, size, norm), regs)
    a.call(prefix_state(n, size), target=a["target"])
    a.call(diagonal.operation, target=a["target"], signal=a["work"][: diagonal.signal_qubits])
    a.ry(a["work"][diagonal.signal_qubits], 2 * math.acos(min(1.0, ratio)))
    prepare = a.finish()
    b = Builder(_name("field_initial", prepare, steps), regs)
    b.call(prepare, target=b["target"], work=b["work"])
    if steps:
        with b.repeat(steps):
            reflect_zero(b, b["work"])
            with b.adjoint():
                b.call(prepare, target=b["target"], work=b["work"])
            reflect_zero(b, fuse(b["target"], b["work"]), positive=True)
            b.call(prepare, target=b["target"], work=b["work"])
    return OracleInput(
        StatePreparation(
            annotate(
                b.finish(),
                "state_prep_isometry",
                zero_input=True,
                clean_work=True,
                norm=norm,
                norm_tier="declared",
                amplification_steps=steps,
                input_assumption="exact norm of the quantized zero-status field",
            )
        ),
        norm,
    )
