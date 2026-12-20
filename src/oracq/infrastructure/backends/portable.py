"""Small static circuit adapters for OpenQASM 3, Qualtran and Qrisp."""

from __future__ import annotations

from collections.abc import Iterator
from typing import Any, cast

from oracq.infrastructure.execution import LocalEnter, LocalExit, events
from oracq.infrastructure.ir import Primitive, Program, Ref, ValidationError
from oracq.infrastructure.layout import workspace_table

_Gate = tuple[str, tuple[int, ...], float | None]


def _flat(program: Program, limit: int) -> Iterator[_Gate]:
    """Expand within a budget. Use negative-control conjugation on each event."""
    offsets = {}
    cursor = 0
    for reg in program.main.registers:
        offsets[reg.name] = cursor
        cursor += reg.type.width

    def wires(ref: Ref) -> tuple[int, ...]:
        return tuple(offsets[s.register] + s.start + i for s in ref.parts for i in range(s.width))

    for node, conditions, inverse in events(program, max_steps=limit):
        if isinstance(node, LocalEnter):
            offsets[node.name] = cursor
            cursor += node.type.width
            continue
        if isinstance(node, LocalExit):
            cursor = offsets.pop(node.name)
            continue
        if not isinstance(node, Primitive):
            raise ValidationError("portable gates require a static memory-free program")
        controls = tuple(
            (w, (v >> i) & 1) for ref, v in conditions for i, w in enumerate(wires(ref))
        )
        ctrl = tuple(w for w, _ in controls)
        flips = tuple(w for w, v in controls if not v)
        for w in flips:
            yield "x", (w,), None
        args = [wires(r) for r in node.operands]
        sign = -1 if inverse else 1
        if node.op in {"xor", "swap"}:
            for x, y in zip(*args, strict=True):
                yield "x", (*ctrl, x, y), None
                if node.op == "swap":
                    yield "x", (*ctrl, y, x), None
                    yield "x", (*ctrl, x, y), None
        elif node.op == "add_const":
            bits = args[0]
            addend = sign * cast(int, node.value) % (1 << len(bits))
            for offset in range(len(bits)):
                if (addend >> offset) & 1:
                    for k in reversed(range(offset, len(bits))):
                        yield "x", (*ctrl, *bits[offset : k + 1]), None
        elif node.op == "gphase":
            yield "gphase", ctrl, sign * cast(float, node.angle)
        else:
            op = node.op + "dg" if inverse and node.op in {"s", "t"} else node.op
            for w in args[0]:
                yield op, (*ctrl, w), None if node.angle is None else sign * node.angle
        for w in reversed(flips):
            yield "x", (w,), None


def _width(program: Program) -> int:
    return (
        sum(r.type.width for r in program.main.registers) + workspace_table(program)[program.entry]
    )


def openqasm3(program: Program, *, max_steps: int = 100_000) -> str:
    """Lower static memory-free circuits to a flat little-endian OpenQASM 3 register."""
    statements = []
    for name, args, angle in _flat(program, max_steps):
        nctrl = len(args) - (name != "gphase")
        head = f"ctrl({nctrl}) @ " if nctrl else ""
        op = "p" if name == "phase" else name
        params = "" if angle is None else f"({angle!r})"
        refs = ", ".join(f"q[{w}]" for w in args)
        statements.append(f"{head}{op}{params}{' ' if refs else ''}{refs};")
    return "\n".join(
        [
            "OPENQASM 3.0;",
            'include "stdgates.inc";',
            f"qubit[{_width(program)}] q;",
            *statements,
            "",
        ]
    )


def _basis(program: Program, limit: int) -> Iterator[tuple[str, tuple[int, ...]]]:
    for name, args, _ in _flat(program, limit):
        if name == "x" and 1 <= len(args) <= 3:
            yield ("x", "cx", "ccx")[len(args) - 1], args
        elif name in {"h", "z"} and len(args) == 1:
            yield name, args
        else:
            raise ValidationError("this adapter accepts only H, X, Z, CNOT and Toffoli")


def to_qrisp(program: Program, *, max_steps: int = 100_000) -> Any:
    """Create a Qrisp QuantumCircuit on public bits followed by zero-initialized locals."""
    from qrisp import QuantumCircuit

    gates = list(_basis(program, max_steps))
    circuit = QuantumCircuit(_width(program))
    for op, args in gates:
        getattr(circuit, op)(*(circuit.qubits[i] for i in args))
    return circuit


def to_qualtran(program: Program, *, max_steps: int = 100_000) -> Any:
    """Build a Qualtran CompositeBloq with one through-register per wire."""
    import numpy as np
    from qualtran import BloqBuilder
    from qualtran.bloqs.basic_gates import CNOT, Hadamard, Toffoli, XGate, ZGate

    gates = list(_basis(program, max_steps))
    builder = BloqBuilder()
    wires = [builder.add_register(f"q{i}", 1) for i in range(_width(program))]
    for name, args in gates:
        t = args[-1]
        if name == "cx":
            c = args[0]
            wires[c], wires[t] = builder.add(CNOT(), ctrl=wires[c], target=wires[t])
        elif name == "ccx":
            a, b = args[:2]
            pair, wires[t] = builder.add(
                Toffoli(), ctrl=np.array([wires[a], wires[b]]), target=wires[t]
            )
            wires[a], wires[b] = pair
        else:
            gate = {"x": XGate, "z": ZGate, "h": Hadamard}[name]()
            wires[t] = builder.add(gate, q=wires[t])
    return builder.finalize(**{f"q{i}": w for i, w in enumerate(wires)})
