"""Object syntax for building static RIR operations and hybrid entry programs.

A decorated function runs once, at definition time. Its arguments are views
owned by that invocation of the builder. Calling a compiled circuit emits
a module call, including when nested under a control, adjoint or repeat.
"""

from __future__ import annotations

import inspect
import keyword
from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import AbstractContextManager, contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from typing import TYPE_CHECKING

from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.ir import QRAM, Program, Ref, RegType, ValidationError, fuse
from oracq.infrastructure.validation import locations

if TYPE_CHECKING:
    from oracq.infrastructure.estimate import ResourceEstimate
    from oracq.infrastructure.execution import RegisterState
    from oracq.infrastructure.optimization import OptimizationResult
    from oracq.infrastructure.verification import CompilerVerifier, RationalInput

_active: ContextVar[Builder | None] = ContextVar("oracq_builder", default=None)


def _current() -> Builder:
    builder = _active.get()
    if builder is None:
        raise ValidationError("use inside a @circuit or @hybrid_entry body")
    return builder


@dataclass(frozen=True, eq=False)
class _Port:
    _owner: Builder

    def _builder(self) -> Builder:
        if self._owner is not _current():
            raise ValidationError("cannot capture a view from another circuit")
        return self._owner

    def __bool__(self) -> bool:
        raise ValidationError("a circuit port has no Python truth value; use control() or when()")

    def __eq__(self, other: object) -> bool:
        raise ValidationError("use control(value) or when(value) for a circuit condition")


def _views(*registers: QReg) -> tuple[Ref, ...]:
    """Check ownership and aliasing at the user's call site, including fused views."""
    used: set[tuple[str, int]] = set()
    for reg in registers:
        if not isinstance(reg, QReg):
            raise ValidationError("expected a quantum register")
        reg._builder()
        for location in locations(reg._ref):
            if location in used:
                raise ValidationError(f"overlapping views at {location[0]}[{location[1]}]")
            used.add(location)
    return tuple(reg._ref for reg in registers)


@dataclass(frozen=True, eq=False)
class QReg(_Port):
    """A register or view supplied to a circuit body. Bit zero is the low bit."""

    _ref: Ref

    @property
    def width(self) -> int:
        """Return the number of wires in this view."""
        return self._ref.width

    def __getitem__(self, key: int | slice) -> QReg:
        """Select a bit or a contiguous slice with the bits interpretation."""
        return QReg(self._builder(), self._ref[key])

    def reinterpret(self, kind: str) -> QReg:
        """Change the interpretation without emitting a gate."""
        return QReg(self._builder(), self._ref.reinterpret(kind))

    def join(self, *higher: QReg) -> QReg:
        """Fuse this low part with disjoint higher parts, returning a bits view."""
        return QReg(self._builder(), fuse(*_views(self, *higher)))

    def gate(self, name: str, angle: float | None = None) -> None:
        """Broadcast a single-qubit gate, with an optional angle in radians."""
        self._builder().gate(name, self._ref, angle)

    def h(self) -> None:
        """Apply Hadamard to each bit."""
        self.gate("h")

    def x(self) -> None:
        """Flip each bit."""
        self.gate("x")

    def z(self) -> None:
        """Apply Pauli Z to each bit."""
        self.gate("z")

    def ry(self, angle: float) -> None:
        """Rotate each bit around Y by the given angle in radians."""
        self.gate("ry", angle)

    def rz(self, angle: float) -> None:
        """Rotate each bit around Z by the given angle in radians."""
        self.gate("rz", angle)

    def xor_into(self, target: QReg) -> None:
        """XOR this view into a disjoint target of equal width."""
        source, dest = _views(self, target)
        self._builder().xor(source, dest)

    def swap(self, other: QReg) -> None:
        """Swap two disjoint views of equal width."""
        left, right = _views(self, other)
        self._builder().swap(left, right)

    def add_const(self, value: int) -> None:
        """Add a nonnegative fitting constant to a uint view, wrapping at its width."""
        self._builder().add_const(self._ref, value)

    def control(self, value: int | None = None) -> AbstractContextManager[None]:
        """Guard a coherent block on this value, defaulting to all ones."""
        return _scope(self._builder(), self._owner.control(self._ref, value))

    def measure(self, name: str, *, reset: bool = False) -> Word:
        """Measure this live view into a named classical word in a hybrid entry."""
        b = self._builder()
        b.measure(self._ref, name, reset=reset)
        return Word(b, name)


@dataclass(frozen=True, eq=False)
class Memory(_Port):
    """A circuit-local handle to a declared QRAM resource."""

    _name: str
    _type: QRAM

    def _ports(self, address: QReg, data: QReg) -> tuple[Ref, Ref]:
        left, right = _views(address, data)
        if (left.width, right.width) != (self._type.address_width, self._type.data_width):
            raise ValidationError(f"QRAM width mismatch for {self._name}")
        return left, right

    def xor_into(self, address: QReg, target: QReg) -> None:
        """XOR the word at address into target, preserving the address."""
        a, d = self._ports(address, target)
        self._builder().qram(self._name, a, d)

    def store(self, address: QReg, data: QReg) -> None:
        """Write data to the selected cell under the static RIR store restrictions."""
        a, d = self._ports(address, data)
        self._builder().store(self._name, a, d)


@dataclass(frozen=True, eq=False)
class Word(_Port):
    """A reference to a named classical word, including later assignments to it."""

    _name: str

    def when(self, value: int = 1) -> AbstractContextManager[None]:
        """Execute the block if this classical word equals value on block entry."""
        return _scope(self._builder(), self._owner.if_equal(self._name, value))


def classical(name: str, op: str, *args: Word | int) -> Word:
    """Emit a hybrid classical operation and return the word it assigns."""
    b = _current()
    values: list[str | int] = []
    for arg in args:
        if isinstance(arg, Word):
            arg._builder()
            values.append(arg._name)
        elif type(arg) is int:
            values.append(arg)
        else:
            raise ValidationError("classical inputs must be words or natural literals")
    b.classical(name, op, *values)
    return Word(b, name)


@contextmanager
def _scope(owner: Builder, block: AbstractContextManager[Builder]) -> Iterator[None]:
    if _current() is not owner:
        raise ValidationError("cannot enter a block from another circuit")
    with block:
        yield


def repeat(count: int) -> AbstractContextManager[None]:
    """Retain a static repetition as a single RIR block."""
    b = _current()
    return _scope(b, b.repeat(count))


def adjoint() -> AbstractContextManager[None]:
    """Take the adjoint of a static block without expanding it."""
    b = _current()
    return _scope(b, b.adjoint())


def local(name: str, dtype: RegType) -> QReg:
    """Declare private workspace. The circuit must return it to zero."""
    b = _current()
    return QReg(b, b.local(name, dtype))


class Circuit:
    """Callable static module. Wrap an existing Operation or use the circuit decorator.

    Wrapped operations take public registers followed by banks in declaration
    order. Decorated circuits retain the function's positional and keyword rules.
    """

    def __init__(self, operation: Operation) -> None:
        if not isinstance(operation, Operation):
            raise TypeError("Circuit requires a static Operation")
        self.operation = operation
        module = operation.module
        names = [r.name for r in module.registers] + [bank.name for bank in module.resources]
        # RIR names may be Python keywords. Such ports and the ports before
        # them are positional-only in a signature synthesized from an Operation.
        last = max((i for i, name in enumerate(names) if keyword.iskeyword(name)), default=-1)
        param = inspect.Parameter
        self.__signature__ = inspect.Signature(
            [
                param(name, param.POSITIONAL_ONLY if i <= last else param.POSITIONAL_OR_KEYWORD)
                for i, name in enumerate(names)
            ]
        )

    def __repr__(self) -> str:
        """Display the interface without expanding large module bodies."""
        module = self.operation.module
        types = {"bits": "Bits", "uint": "UInt", "sint": "SInt", "rational": "Rational"}
        ports = {r.name: f"{types[r.type.kind]}({r.type.width})" for r in module.registers}
        ports.update(
            {
                bank.name: f"QRAM({bank.type.address_width}, {bank.type.data_width})"
                for bank in module.resources
            }
        )
        fields = ", ".join(f"{name}={ports[name]}" for name in self.__signature__.parameters)
        return f"Circuit({module.name}, {fields})"

    def program(self) -> Program:
        """Return the static entry and its dependencies as a validated RIR program."""
        return self.operation.program()

    def estimate(self, *, require_closed: bool = True) -> ResourceEstimate:
        """Estimate the retained module graph with the regular resource estimator."""
        return self.operation.estimate(require_closed=require_closed)

    def optimize(
        self,
        *,
        max_operator_error: RationalInput = 0,
        verifier: CompilerVerifier | None = None,
    ) -> OptimizationResult:
        """Simplify a supported circuit and optionally check the result with OracqVerify."""
        from oracq.infrastructure.optimization import optimize

        return optimize(self.program(), max_operator_error=max_operator_error, verifier=verifier)

    def simulate(
        self,
        memory: Mapping[str, Sequence[int] | Mapping[int, int]] | None = None,
        *,
        initial: Mapping[str, int] | None = None,
        max_steps: int = 1_000_000,
        max_states: int = 65536,
    ) -> RegisterState:
        """Run the closed circuit on the sparse reference executor with explicit budgets."""
        from oracq.infrastructure.execution import simulate

        return simulate(
            self.program(), memory, initial=initial, max_steps=max_steps, max_states=max_states
        )

    def quantikz(self, *, wire_labels: bool = True, name: str | None = None) -> str:
        """Draw the retained entry structure using the existing quantikz exporter."""
        return self.operation.quantikz(wire_labels=wire_labels, name=name)

    def _banks(self, banks: dict[str, Memory]) -> dict[str, str]:
        result = {}
        formals = self.operation.module.resources
        if banks.keys() != {r.name for r in formals}:
            raise ValidationError("QRAM port names do not match")
        for formal in formals:
            bank = banks[formal.name]
            if not isinstance(bank, Memory) or bank._type != formal.type:
                raise ValidationError(f"QRAM argument type mismatch: {formal.name}")
            bank._builder()
            result[formal.name] = bank._name
        return result

    def __call__(self, /, *args: QReg | Memory, **kwargs: QReg | Memory) -> None:
        """Bind ports by name or position and emit one RIR Call."""
        b = _current()
        ports = self.__signature__.bind(*args, **kwargs).arguments
        module = self.operation.module
        regs = [ports[p.name] for p in module.registers]
        refs = _views(*regs)
        actuals = {}
        for formal, ref in zip(module.registers, refs, strict=True):
            if ref.type != formal.type:
                raise ValidationError(f"{module.name} argument type mismatch: {formal.name}")
            actuals[formal.name] = ref
        banks = self._banks({p.name: ports[p.name] for p in module.resources})
        b._call_views(self.operation, banks, actuals)

    def sample(
        self,
        register: str | Ref,
        name: str,
        *,
        shots: int = 1,
        value: int | None = None,
        resources: dict[str, Memory] | None = None,
    ) -> Word:
        """Sample a fresh preparation, returning its measurement or a match count."""
        b = _current()
        b.sample(
            self.operation,
            register,
            name,
            shots=shots,
            value=value,
            resources=self._banks(resources or {}),
        )
        return Word(b, name)


def _build(
    fn: Callable[..., object],
    name_override: str | None,
    ports: dict[str, RegType | QRAM],
    hybrid: bool,
) -> Circuit | Program:
    if (
        inspect.iscoroutinefunction(fn)
        or inspect.isgeneratorfunction(fn)
        or inspect.isasyncgenfunction(fn)
    ):
        raise TypeError("circuit bodies must be synchronous functions")
    signature = inspect.signature(fn)
    if set(signature.parameters) != ports.keys():
        raise TypeError("circuit function parameters must match the declared ports")
    registers: dict[str, RegType] = {}
    banks: dict[str, QRAM] = {}
    for name, param in signature.parameters.items():
        if (
            param.kind not in (param.POSITIONAL_OR_KEYWORD, param.KEYWORD_ONLY)
            or param.default is not param.empty
        ):
            raise TypeError(
                "ports must be required positional-or-keyword or keyword-only parameters"
            )
        spec = ports[name]
        if isinstance(spec, RegType):
            registers[name] = spec
        elif isinstance(spec, QRAM):
            banks[name] = spec
        else:
            raise TypeError(f"expected a register or QRAM type for {name}")
    b = Builder(fn.__name__ if name_override is None else name_override, registers, banks)
    inputs: dict[str, QReg | Memory] = {k: QReg(b, b[k]) for k in registers}
    inputs.update({k: Memory(b, k, t) for k, t in banks.items()})
    token = _active.set(b)
    try:
        result = fn(**inputs)
        if hybrid:
            words = result if isinstance(result, tuple) else (result,)
            outputs = []
            for word in words:
                if not isinstance(word, Word):
                    raise TypeError("a hybrid entry must return a Word or tuple of words")
                word._builder()
                outputs.append(word._name)
            return b.finish_hybrid(*outputs)
        if result is not None:
            raise TypeError("a static circuit writes to its ports and must return None")
        compiled = Circuit(b.finish())
        compiled.__signature__ = signature
        if fn.__doc__:
            compiled.__doc__ = fn.__doc__
        return compiled
    finally:
        _active.reset(token)


def circuit(
    module_name: str | None = None, /, **ports: RegType | QRAM
) -> Callable[[Callable[..., None]], Circuit]:
    """Compile once with the function parameters as ports.

    The optional first positional argument overrides the function name. Use
    it to distinguish specializations generated by a parameterized factory.
    """

    def decorate(fn: Callable[..., None]) -> Circuit:
        result = _build(fn, module_name, ports, False)
        assert isinstance(result, Circuit)
        return result

    return decorate


def hybrid_entry(
    module_name: str | None = None,
    /,
    **ports: RegType | QRAM,
) -> Callable[[Callable[..., Word | tuple[Word, ...]]], Program]:
    """Compile a function returning ordered classical words into a RIR 0.2 entry."""

    def decorate(fn: Callable[..., Word | tuple[Word, ...]]) -> Program:
        result = _build(fn, module_name, ports, True)
        assert isinstance(result, Program)
        return result

    return decorate
