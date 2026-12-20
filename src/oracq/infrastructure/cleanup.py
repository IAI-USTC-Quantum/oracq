"""Deterministic X-measurement cleanup for Boolean computations.

The supported compute map sends (x,0) to (x,g(x)). Each work bit is
represented by its algebraic normal form over the data bits. Measuring in
the X basis contributes phase (-1)^(m.g(x)). A controlled sign per monomial
cancels that polynomial for every measurement string, including relative
phases of entangled inputs. This does not implement a controlled channel.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from fractions import Fraction
from math import isfinite
from typing import TypeAlias

from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.execution import LocalEnter, LocalExit, events
from oracq.infrastructure.ir import Bits, Primitive, Program, Ref, ValidationError, fuse
from oracq.infrastructure.linking import BindingResult

# A mask is a product of variables. Symmetric difference is addition over GF(2).
_Poly: TypeAlias = frozenset[int]
_ONE: _Poly = frozenset({0})
_ZERO: _Poly = frozenset()


def _product(left: _Poly, right: _Poly, limit: int) -> _Poly:
    if len(left) * len(right) > limit:
        raise ValidationError("symbolic phase expansion exceeds the product budget")
    terms: set[int] = set()
    for a in left:
        for b in right:
            terms.symmetric_difference_update((a | b,))
    return frozenset(terms)


def phase_polynomials(compute: Operation, *, limit: int = 100_000) -> tuple[tuple[int, ...], ...]:
    """Derive exact phase corrections for a static data/work computation."""
    regs = compute.module.registers
    if tuple(r.name for r in regs) != ("data", "work") or any(
        r.type.kind != "bits" or not r.type.width for r in regs
    ):
        raise ValidationError("cleanup needs nonempty data and work bit registers")
    if compute.module.resources:
        raise ValidationError("measurement cleanup does not accept memory effects")
    n, m = (r.type.width for r in regs)
    if type(limit) is not int or not 0 < n + m <= limit:
        raise ValidationError("symbolic width exceeds budget")
    original = [frozenset({1 << i}) for i in range(n)]
    state: dict[str, list[_Poly]] = {"data": original.copy(), "work": [_ZERO] * m}

    def wires(view: Ref) -> list[tuple[str, int]]:
        return [
            (part.register, j)
            for part in view.parts
            for j in range(part.start, part.start + part.width)
        ]

    for node, controls, _ in events(compute.program(), max_steps=limit):
        if isinstance(node, LocalEnter):
            state[node.name] = [_ZERO] * node.type.width
            continue
        if isinstance(node, LocalExit):
            if any(state.pop(node.name)):
                raise ValidationError("nonzero private workspace at scope exit")
            continue
        if not isinstance(node, Primitive) or node.op not in {"x", "xor", "swap"}:
            raise ValidationError("symbolic cleanup supports X, XOR and SWAP only")
        enable = _ONE
        for view, value in controls:
            for j, (name, k) in enumerate(wires(view)):
                factor = state[name][k] ^ (_ZERO if (value >> j) & 1 else _ONE)
                enable = _product(enable, factor, limit)
        targets = wires(node.operands[-1])
        for j, (dest, k) in enumerate(targets):
            delta = enable
            if node.op != "x":
                src, source_index = wires(node.operands[0])[j]
                delta = _product(
                    enable,
                    state[src][source_index] ^ (state[dest][k] if node.op == "swap" else _ZERO),
                    limit,
                )
                if node.op == "swap":
                    state[src][source_index] ^= delta
            state[dest][k] ^= delta
            if len(state[dest][k]) > limit:
                raise ValidationError("symbolic polynomial exceeds budget")
    if state["data"] != original:
        raise ValidationError("cleanup requires unchanged data")
    return tuple(tuple(sorted(poly)) for poly in state["work"])


def measurement_cleanup(
    compute: Operation,
    corrections: tuple[tuple[int, ...], ...] | None = None,
    *,
    provider: Operation | None = None,
) -> Program:
    """Compile an audited Boolean compute operation to RIR 0.2 with feed-forward.

    The public work register must start at zero. Its measured bits are reset
    and the random classical outputs are independent of the data.
    """
    polys = phase_polynomials(compute)
    if corrections is not None and corrections != polys:
        raise ValidationError("phase corrections disagree with the computed work polynomials")
    n = compute.module.registers[0].type.width
    b = Builder(
        "Cleanup_" + compute.module.name,
        {"data": Bits(n), "work": Bits(len(polys))},
        attributes={"cleanup_mode": "mbu_phase_tracked", "zero_work_input": True},
    )
    if provider is not None:
        from oracq.infrastructure.linking import uses_store

        if uses_store(provider.program()):
            raise ValidationError("cleanup provider must be reversible")
        b.call(provider, data=b["data"])
    b.call(compute, data=b["data"], work=b["work"])
    b.h(b["work"])
    outcomes = []
    for i, poly in enumerate(polys):
        name = f"mx_{i}"
        outcomes.append(name)
        b.measure(b["work"][i], name, reset=True)
        if poly:
            with b.if_equal(name):
                for mask in poly:
                    factors = [b["data"][k] for k in range(n) if (mask >> k) & 1]
                    if not factors:
                        # XZXZ is exactly -I, including the branch-global sign.
                        for _ in range(2):
                            b.x(b["data"][0])
                            b.z(b["data"][0])
                    elif len(factors) == 1:
                        b.z(factors[0])
                    elif factors:
                        with b.control(fuse(*factors[:-1])):
                            b.z(factors[-1])
    return b.finish_hybrid(*outcomes)


@dataclass(frozen=True)
class TailBound:
    """Check a trace-distance budget using an exact weighted isometry witness.

    For a classical input ensemble, the mean trace distance after discarding
    an environment is bounded by the RMS distance between paired purified
    outputs. Off the declared good set the trace distance is at most one.
    """

    tail_mass: Fraction
    good_distance_squared: Fraction
    budget: Fraction

    def check(self) -> bool:
        """Check the squared bound by rational arithmetic without square roots."""
        for x in (self.tail_mass, self.good_distance_squared, self.budget):
            if not isinstance(x, Fraction) or not 0 <= x <= 1:
                raise ValidationError("tail inputs must be rational numbers in [0,1]")
        return self.tail_mass + (1 - self.tail_mass) * self.good_distance_squared <= self.budget**2


@dataclass(frozen=True)
class PhysicalCost:
    """A user-supplied serial patch and factory model for an estimated program."""

    physical_qubits: int
    cycles: int
    seconds: float
    qubit_seconds: float

    @classmethod
    def estimate(
        cls,
        operation: Operation,
        *,
        physical_per_logical: int,
        factory_qubits: int,
        cycles_per_gate: int,
        cycles_per_t: int,
        cycle_seconds: float,
        epsilon: float = 1e-10,
    ) -> PhysicalCost:
        """Assume serial execution, one factory and no overlap with T production."""
        if any(
            type(v) is not int or v < 1
            for v in (physical_per_logical, factory_qubits, cycles_per_gate, cycles_per_t)
        ):
            raise ValidationError("physical cost factors must be positive integers")
        if not isfinite(cycle_seconds) or cycle_seconds <= 0:
            raise ValidationError("cycle_seconds must be positive and finite")
        cost = operation.estimate()
        if cost.qubits is None or cost.qram_total or cost.qram_write_total:
            raise ValidationError("physical model requires closed memory-free circuits")
        qubits = physical_per_logical * cost.qubits + factory_qubits
        cycles = cycles_per_gate * (
            cost.gate_total + cost.t_synthesis(epsilon) + 7 * cost.toffoli
        ) + cycles_per_t * (cost.t_total(epsilon) + 7 * cost.toffoli)
        seconds = cycles * cycle_seconds
        return cls(qubits, cycles, seconds, qubits * seconds)


@dataclass(frozen=True)
class StinespringWitness:
    """Finite real-rational isometry columns and a classical input distribution.

    Each row of the input tables is one column of the corresponding
    dilation. Output coordinates include any discarded environment.
    The squared pure-state distance is computed exactly as one minus the
    squared overlap. The resulting bound concerns average trace distance
    after a common channel and does not apply to coherent input mixtures.
    """

    ideal: tuple[tuple[Fraction, ...], ...]
    actual: tuple[tuple[Fraction, ...], ...]
    probabilities: tuple[Fraction, ...]
    good_distance_squared: Fraction
    budget: Fraction

    def bound(self) -> TailBound:
        """Check both Gram matrices and derive the mass outside the good set."""
        count = len(self.probabilities)
        if not 1 <= count <= 64 or len(self.ideal) != count or len(self.actual) != count:
            raise ValidationError("expected one pair of columns for each of 1..64 inputs")
        if (
            any(not isinstance(p, Fraction) or p < 0 for p in self.probabilities)
            or sum(self.probabilities) != 1
        ):
            raise ValidationError("expected a normalized distribution of rational probabilities")
        if any(
            not isinstance(b, Fraction) or not 0 <= b <= 1
            for b in (self.good_distance_squared, self.budget)
        ):
            raise ValidationError("tail inputs must be rational numbers in [0,1]")
        dimension = len(self.ideal[0])
        if not count <= dimension <= 1024:
            raise ValidationError("expected a common output dimension up to 1024")

        def overlap(left: tuple[Fraction, ...], right: tuple[Fraction, ...]) -> Fraction:
            return sum((x * y for x, y in zip(left, right, strict=True)), start=Fraction(0))

        for columns in (self.ideal, self.actual):
            for i, column in enumerate(columns):
                if len(column) != dimension or any(not isinstance(x, Fraction) for x in column):
                    raise ValidationError("expected equal-length rational columns")
                for j in range(i + 1):
                    if overlap(column, columns[j]) != int(i == j):
                        raise ValidationError("the columns do not define an isometry")
        tail = sum(
            (
                p
                for p, u, v in zip(self.probabilities, self.ideal, self.actual, strict=True)
                if 1 - overlap(u, v) ** 2 > self.good_distance_squared
            ),
            start=Fraction(0),
        )
        return TailBound(tail, self.good_distance_squared, self.budget)

    def dumps(self) -> str:
        """Serialize the checked inputs for independent verification of every column."""
        import json

        def pair(x: Fraction) -> list[int]:
            return [x.numerator, x.denominator]

        result = self.bound()
        return json.dumps(
            {
                "tail_mass": pair(result.tail_mass),
                "good_distance_squared": pair(self.good_distance_squared),
                "budget": pair(self.budget),
                "columns": [
                    {
                        "probability": pair(p),
                        "ideal": list(map(pair, u)),
                        "actual": list(map(pair, v)),
                    }
                    for p, u, v in zip(self.probabilities, self.ideal, self.actual, strict=True)
                ],
            },
            sort_keys=True,
        )


@dataclass(frozen=True)
class CleanupBinding:
    """A static source link, its Boolean computation and the executable hybrid entry."""

    link: BindingResult
    compute: Operation
    hybrid: Program

    def phase_contract(self) -> dict[str, object]:
        """Supply data width and correction polynomials for the compute certificate."""
        return {
            "inputs": self.compute.module.registers[0].type.width,
            "polynomials": phase_polynomials(self.compute),
        }


def bind_measurement_cleanup(
    source: Program | Operation, slot: str, provider: Operation, compute: Operation
) -> CleanupBinding:
    """Bind one forward data slot and insert X-basis cleanup after the call.

    The source is a static, memory-free caller with one public data register.
    The slot must be called once on all data, outside of controlled, repeated
    or adjoint contexts. The executable entry adds a zero-initialized work
    register. The static link and the correction proof remain separate so
    no hybrid entry is ever presented as a coherent unitary.
    """
    from oracq.infrastructure.ir import Call, Span
    from oracq.infrastructure.linking import bind_with_report, calls, uses_store
    from oracq.infrastructure.validation import validate

    p = source.program() if isinstance(source, Operation) else validate(source)
    p.require_static()
    if p.main.body is None or p.main.resources or p.main.locals or uses_store(p):
        raise ValidationError("cleanup requires a static caller without local or memory effects")
    clean = measurement_cleanup(compute)
    data = clean.main.registers[0]
    if p.main.registers != (data,):
        raise ValidationError("cleanup expects a caller with one data register")
    expected = Call(slot, (Ref((Span("data", 0, data.type.width),), data.type),))
    uses = [call for mod in p.modules for call in calls(mod.body) if call.module == slot]
    if uses != [expected] or expected not in p.main.body:
        raise ValidationError("cleanup expects exactly one forward call on the data register")
    result = bind_with_report(p, {slot: provider})
    bound = validate(result.require(), require_closed=True)
    if bound.main.resources or uses_store(bound):
        raise ValidationError("cleanup binding requires a memory-free provider")
    body = bound.main.body or ()
    cut = body.index(expected) + 1
    entry = replace(
        bound.main,
        registers=clean.main.registers,
        body=body[:cut] + (clean.main.body or ()) + body[cut:],
        attributes=tuple(
            sorted(
                {
                    **dict(bound.main.attributes),
                    **dict(clean.main.attributes),
                    "cleanup_slot": slot,
                    "supports_adjoint": False,
                    "supports_controlled": False,
                }.items()
            )
        ),
    )
    merged = bound.module_map
    merged[p.entry] = entry
    for module in clean.modules:
        if module.name != clean.entry and merged.setdefault(module.name, module) != module:
            raise ValidationError("conflicting cleanup dependency " + module.name)
    hybrid = replace(clean, entry=p.entry, modules=tuple(merged[name] for name in sorted(merged)))
    return CleanupBinding(result, compute, validate(hybrid, require_closed=True))
