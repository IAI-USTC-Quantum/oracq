"""Structure-preserving rewrites and optional operator-norm translation validation."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass, replace
from fractions import Fraction
from functools import cache

from oracq.infrastructure.builder import Operation
from oracq.infrastructure.circuit import Circuit
from oracq.infrastructure.ir import (
    Adjoint,
    Call,
    Control,
    Instruction,
    Primitive,
    Program,
    Repeat,
    ValidationError,
)
from oracq.infrastructure.validation import validate
from oracq.infrastructure.verification import (
    CompilerVerifier,
    RationalInput,
    VerificationReport,
    _budget,
)

_PHASE = {"phase", "gphase"}
_SUPPORTED = {"x", "z", "h", "ry", "xor", "swap", "add_const"} | _PHASE


def _magnitude(node: Primitive) -> Fraction:
    # RIR denotes the exact decimal in the serialized JSON token.
    return abs(Fraction(str(node.angle)))


def _weights(program: Program) -> Counter[Fraction]:
    """Count phase applications in the entry, sharing the cost of every module body."""
    modules = program.module_map

    def visit(body: tuple[Instruction, ...], counts: Counter[Fraction], times: int) -> None:
        for node in body:
            if isinstance(node, Primitive):
                if node.op not in _SUPPORTED:
                    raise ValidationError(f"unsupported optimization primitive: {node.op}")
                if node.op in _PHASE:
                    width = 1 if node.op == "gphase" else node.operands[0].width
                    counts[_magnitude(node)] += width * times
            elif isinstance(node, Call):
                for angle, uses in definition(node.module).items():
                    counts[angle] += times * uses
            elif isinstance(node, (Control, Adjoint, Repeat)):
                visit(node.body, counts, times * node.count if isinstance(node, Repeat) else times)
            else:
                raise ValidationError("unsupported optimization instruction")

    @cache
    def definition(name: str) -> Counter[Fraction]:
        module = modules[name]
        if module.body is None or module.resources or module.locals:
            raise ValidationError("optimization requires closed modules without memory or locals")
        counts: Counter[Fraction] = Counter()
        visit(module.body, counts, 1)
        return counts

    for name in modules:
        definition(name)
    return definition(program.entry)


def _allowance(program: Program, budget: Fraction) -> tuple[Fraction, Fraction, int]:
    """Largest uniform cutoff whose entire weighted prefix fits the budget."""
    program.require_static()
    validate(program, require_closed=True)
    cutoff = spent = Fraction(0)
    dropped = 0
    for angle, uses in sorted(_weights(program).items()):
        if not uses:
            continue
        cost = angle * uses
        if spent + cost > budget:
            break
        cutoff = angle
        spent += cost
        dropped += uses
    return cutoff, spent, dropped


def _has_call(node: Instruction) -> bool:
    if isinstance(node, (Control, Adjoint, Repeat)):
        return any(_has_call(item) for item in node.body)
    return isinstance(node, Call)


def _inverse(first: Instruction, second: Instruction) -> bool:
    if isinstance(first, Primitive) and first.op in {"h", "x", "z"}:
        if first.operands[0].width == 1 and first == second:
            return True
    # Keep the lexical call graph. Shared modules can still be optimized independently.
    if isinstance(first, Adjoint) and first.body == (second,):
        return not _has_call(second)
    if isinstance(second, Adjoint) and second.body == (first,):
        return not _has_call(first)
    return False


def _rewrite(body: tuple[Instruction, ...], cutoff: Fraction) -> tuple[Instruction, ...]:
    # Right-to-left cancellation works on adjacent instructions only.
    stack: list[Instruction] = []
    for node in reversed(body):
        if isinstance(node, Primitive) and node.op in _PHASE and _magnitude(node) <= cutoff:
            continue
        if isinstance(node, (Control, Repeat, Adjoint)):
            children = _rewrite(node.body, cutoff)
            if not children:
                continue
            if isinstance(node, Repeat) and node.count == 0 and not _has_call(node):
                continue
            if isinstance(node, Repeat) and node.count == 1 and len(children) == 1:
                node = children[0]
            elif (
                isinstance(node, Adjoint)
                and len(children) == 1
                and isinstance(children[0], Adjoint)
                and len(children[0].body) == 1
            ):
                node = children[0].body[0]
            else:
                node = replace(node, body=children)
        if stack and _inverse(node, stack[-1]):
            stack.pop()
        else:
            stack.append(node)
    return tuple(reversed(stack))


@dataclass(frozen=True)
class OptimizationResult:
    """A candidate RIR program with explicit accounting and optional checked evidence.

    Attributes:
        program: Transformed RIR with the original module interfaces and attributes.
        phase_cutoff: Largest magnitude removed by the uniform phase rule, in radians.
        phase_charge: Sum of absolute dropped angles over all dynamic applications.
        dropped_phases: Number of one-wire or global phase applications charged.
        verification: Report from the independent checker, or None for an unchecked pass.
    """

    program: Program
    phase_cutoff: Fraction
    phase_charge: Fraction
    dropped_phases: int
    verification: VerificationReport | None

    @property
    def circuit(self) -> Circuit:
        """Wrap the result as a callable static circuit with the original RIR interface."""
        return Circuit(Operation.from_program(self.program))


def optimize(
    program: Program,
    *,
    max_operator_error: RationalInput = 0,
    verifier: CompilerVerifier | None = None,
) -> OptimizationResult:
    """Simplify a static RIR program and optionally validate the translation.

    Exact rewrites include adjacent single-wire H, X or Z cancellations,
    adjacent inverse pairs and simplifications of empty or trivial blocks.
    A positive budget enables phase pruning. One uniform cutoff is chosen
    from serialized phase magnitudes, weighted by broadcasts, call sites
    and repetitions. Global phases are charged even outside control.

    Args:
        program: Closed, bank-free static RIR without private registers.
        max_operator_error: Absolute Euclidean operator-norm budget, as an
            integer, Fraction or exact string. Defaults to zero.
        verifier: Explicit CompilerVerifier. When present, no candidate is
            returned until its serialized translation passes the Lean checker.

    Returns:
        OptimizationResult: Candidate, accounting and any requested verification.
    """
    budget = _budget(max_operator_error)
    cutoff, charge, dropped = _allowance(program, budget)
    modules = tuple(
        replace(module, body=_rewrite(module.body or (), cutoff)) for module in program.modules
    )
    target = validate(replace(program, modules=modules), require_closed=True)
    report = None
    if verifier is not None:
        report = verifier.verify_optimization(
            program, target, max_operator_error=budget, phase_cutoff=cutoff
        )
        if report.operator_bound != charge:
            raise ValidationError("optimizer and verifier disagree on phase accounting")
    return OptimizationResult(target, cutoff, charge, dropped, report)
