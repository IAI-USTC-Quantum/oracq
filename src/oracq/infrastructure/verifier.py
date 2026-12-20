"""Portable gate decompositions for the static verifier's named source language."""

from __future__ import annotations

import math
from dataclasses import replace

from oracq.infrastructure.ir import (
    Adjoint,
    Call,
    Control,
    Instruction,
    Module,
    Primitive,
    Program,
    Ref,
    Repeat,
    Span,
    Store,
    ValidationError,
)
from oracq.infrastructure.validation import validate


def _primitive(node: Primitive) -> tuple[Primitive, ...]:
    args = node.operands
    if node.op == "swap":
        forward = Primitive("xor", args)
        return forward, Primitive("xor", args[::-1]), forward
    if node.op not in {"y", "s", "t", "rx", "rz", "phase"}:
        return (node,)
    target = args[0]
    width = target.width
    if node.op == "y":
        return (
            Primitive("z", args),
            Primitive("x", args),
            Primitive("gphase", (), width * math.pi / 2),
        )
    angle = {"s": math.pi / 2, "t": math.pi / 4}.get(node.op, node.angle)
    assert angle is not None
    phases = tuple(Primitive("phase", (target[i],), angle) for i in range(width))
    if node.op in {"rx", "rz"}:
        phases += (Primitive("gphase", (), -width * angle / 2),)
    if node.op == "rx":
        h = Primitive("h", args)
        return h, *phases, h
    return phases


def verifier_program(program: Program) -> Program:
    """Lower a static, read-only circuit for the verifier's named source check.

    Decompose Y, S, T, Rx, Rz and SWAP, preserving relative phases under control.
    Distribute controls and adjoints over single instructions. Repeated blocks
    share a logarithmic number of power-of-two definitions. The original RIR
    and its ordinary serialization keep their structured loops.
    """
    program.require_static()
    validate(program)
    names = set(program.module_map)
    helpers: list[Module] = []

    def powers(owner: Module, count: int, body: tuple[Instruction, ...]) -> tuple[Instruction, ...]:
        if not count or not body:
            return ()
        if count == 1:
            return body
        # Share the enclosing frame, including live scratch, across iterations.
        registers = owner.registers + owner.locals
        args = tuple(Ref((Span(r.name, 0, r.type.width),), r.type) for r in registers)
        banks = tuple(r.name for r in owner.resources)
        result: list[Instruction] = []
        while count:
            name = f"{owner.name}_power_{len(helpers)}"
            while name in names:
                name += "_"
            names.add(name)
            helpers.append(Module(name, registers, owner.resources, body))
            call = Call(name, args, banks)
            if count & 1:
                result.append(call)
            body = (call, call)
            count >>= 1
        return tuple(result)

    def lower(
        owner: Module,
        nodes: tuple[Instruction, ...],
        guards: tuple[Control, ...] = (),
        adjoints: int = 0,
    ) -> tuple[Instruction, ...]:
        result: list[Instruction] = []
        inverse = adjoints % 2
        for node in nodes[::-1] if inverse else nodes:
            if isinstance(node, Control):
                result.extend(lower(owner, node.body, (*guards, node), adjoints))
            elif isinstance(node, Adjoint):
                result.extend(lower(owner, node.body, guards, adjoints + 1))
            elif isinstance(node, Repeat):
                # Apply the context inside the shared body. The enclosing frame
                # can contain a control and a target in the same root register.
                if node.count:
                    result.extend(
                        powers(owner, node.count, lower(owner, node.body, guards, adjoints))
                    )
            elif isinstance(node, Store):
                raise ValidationError("the static verifier requires read-only QRAM")
            else:
                steps = _primitive(node) if isinstance(node, Primitive) else (node,)
                step: Instruction
                for step in steps[::-1] if inverse else steps:
                    for _ in range(adjoints):
                        step = Adjoint((step,))
                    for guard in reversed(guards):
                        step = replace(guard, body=(step,))
                    result.append(step)
        return tuple(result)

    modules = [
        replace(m, body=lower(m, m.body)) if m.body is not None else m for m in program.modules
    ]
    modules.extend(helpers)
    return validate(replace(program, modules=tuple(sorted(modules, key=lambda m: m.name))))
