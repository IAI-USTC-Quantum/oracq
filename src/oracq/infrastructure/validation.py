"Closed operation set, type, aliasing, resource and acyclic call checks for RIR."

from __future__ import annotations

import json
import math
import re
from typing import cast

from oracq.infrastructure.ir import (
    HYBRID_VERSION,
    QRAM,
    VERSION,
    Adjoint,
    Call,
    Classical,
    Control,
    If,
    Instruction,
    Load,
    Measure,
    Module,
    Primitive,
    Program,
    Ref,
    Register,
    RegType,
    Repeat,
    Resource,
    Sample,
    Store,
    ValidationError,
)

KINDS = {"bits", "uint", "sint", "rational"}
"""Set of register kinds that are allowed."""
UNARY = {"h", "x", "y", "z", "s", "t", "rx", "ry", "rz", "phase"}
"""Set of allowed unary quantum primitive operation names."""
ROTATIONS = {"rx", "ry", "rz", "phase"}
"""Set of rotation primitive names that carry an angle argument; a subset of ``UNARY``."""
BINARY = {"xor", "swap"}
"""Set of allowed binary quantum primitive operation names."""
CLASSICAL_ARITY = {
    "copy": 1, "parity": 1, "popcount": 1,
    "add": 2, "sub": 2, "xor": 2, "and": 2, "or": 2, "eq": 2, "lt": 2, "ge": 2,
    "select": 3,
}
"""Number of natural-number arguments for each classical operation."""
IDENTIFIER = re.compile(r"[A-Za-z_][A-Za-z0-9_]*\Z")
"""Regex pattern for valid identifiers: starts with a letter or underscore, followed by letters, digits or underscores."""


def require(condition: object, message: str) -> None:
    """Assert that a structural check condition holds, otherwise raise ``ValidationError``.

    Args:
        condition: check result interpreted with boolean semantics.
        message: error description written into the exception on failure.

    Raises:
        ValidationError: ``condition`` is false.
    """
    if not condition:
        raise ValidationError(message)


def integer(value: object, lo: int, hi: int, message: str) -> None:
    """Assert that ``value`` is an integer within the closed interval ``lo..hi``.

    Args:
        value: value to check.
        lo: minimum allowed value, inclusive.
        hi: maximum allowed value, inclusive.
        message: error description written into the exception on failure.

    Raises:
        ValidationError: ``value`` is not an ``int`` or lies outside the interval.
    """
    require(type(value) is int and lo <= value <= hi, message)


def name(value: object) -> None:
    """Assert that ``value`` is a valid identifier string matching the ``IDENTIFIER`` pattern.

    Args:
        value: identifier to check, such as a register name, resource name or module name.

    Raises:
        ValidationError: ``value`` is not a string or contains illegal characters.
    """
    require(
        isinstance(value, str) and IDENTIFIER.fullmatch(value) is not None, f"invalid identifier: {value!r}"
    )


def reg_type(dtype: RegType) -> None:
    """Assert that ``dtype`` has a known kind and a nonnegative logical qubit width.

    Args:
        dtype: storage type object to check.

    Raises:
        ValidationError: ``dtype`` is not a ``RegType``, its kind is unknown, or its width is out of range.
    """
    require(isinstance(dtype, RegType) and dtype.kind in KINDS, "unknown register type")
    require(type(dtype.width) is int and dtype.width >= 0,
            "width of every register or view must be a nonnegative integer")


def locations(ref: Ref) -> tuple[tuple[str, int], ...]:
    """Expand all qubit coordinates covered by a view reference.

    Args:
        ref: register view to expand.

    Returns:
        tuple: tuple of ``(register name, bit index)`` pairs in view segment order.
    """
    return tuple((s.register, bit) for s in ref.parts for bit in range(s.start, s.start + s.width))


_ACCESS_LAYOUTS = {
    ("database_xor", ("address", "data")): (("address",), ("data",)),
    ("database_xor", ("vertex", "index", "neighbor")): (("vertex", "index"), ("neighbor",)),
    ("sparse_location_inplace", ("column", "index", "work")): (("column", "work"), ("index",)),
    ("sparse_entry_xor", ("row", "column", "data")): (("row", "column"), ("data",)),
    ("reversible_function", ("value", "amplitude")): (("value",), ("amplitude",)),
}


def access_ports(module: Module) -> tuple[tuple[str, ...], tuple[str, ...]]:
    """Validate ordered read and write lists for a reversible oracle.

    A default applies only to a complete standard role and signature.
    All other layouts must enumerate both lists, including an empty side.
    """
    attrs = dict(module.attributes)
    role = str(attrs.get("oracle_paradigm", ""))
    ports = tuple(reg.name for reg in module.registers)
    standard = (ports, ()) if role == "phase_oracle" else _ACCESS_LAYOUTS.get((role, ports))
    if standard is not None and "read_ports" not in attrs and "write_ports" not in attrs:
        return standard

    def decode(key: str) -> tuple[str, ...]:
        raw = attrs.get(key)
        if not isinstance(raw, str):
            raise ValidationError(f"{module.name} needs an explicit JSON list for {key}")
        try:
            values = json.loads(raw)
        except ValueError as exc:
            raise ValidationError(f"invalid {key}") from exc
        if not isinstance(values, list) or not all(isinstance(v, str) for v in values):
            raise ValidationError(f"invalid {key}")
        return tuple(values)

    reads, writes = decode("read_ports"), decode("write_ports")
    if set(reads + writes) != set(ports) or len(reads + writes) != len(ports):
        raise ValidationError("read and write ports must partition the public signature")
    if standard is not None and (reads, writes) != standard:
        raise ValidationError(f"read and write ports contradict {role} signature")
    return reads, writes


def capture_map(module: Module) -> dict[str, str]:
    """Parse the linker resource-origin attribute; ensures the referenced mapping exists and is one-to-one."""
    from oracq.infrastructure.serialization import _unique

    raw = dict(module.attributes).get("binding_captures", "{}")
    require(isinstance(raw, str), "binding_captures must be a JSON string")
    try:
        result = json.loads(cast(str, raw), object_pairs_hook=_unique)
    except ValueError as exc:
        raise ValidationError("binding_captures is not valid JSON") from exc
    require(isinstance(result, dict), "binding_captures must be an object")
    existing = {r.name for r in module.resources}
    for logical, local in result.items():
        name(logical)
        name(local)
        require(local in existing, "binding_captures references a nonexistent resource")
    require(len(set(result.values())) == len(result), "binding_captures has duplicate local resource names")
    return cast(dict[str, str], result)


def _validate(program: Program) -> Program:
    """Run all cross-node structural checks on the program and return it unchanged on success."""
    require(isinstance(program, Program) and type(program.modules) is tuple, "an immutable Program is required")
    require(program.version in (VERSION, HYBRID_VERSION), f"unsupported RIR version: {program.version}")
    hybrid = program.version == HYBRID_VERSION
    require(type(program.outputs) is tuple, "classical outputs must be immutable")
    require(bool(program.outputs) == hybrid, "only RIR 0.2 requires nonempty classical outputs")
    for output in program.outputs:
        name(output)
    require(len(set(program.outputs)) == len(program.outputs), "duplicate classical output")
    name(program.entry)
    modules = program.module_map
    require(len(modules) == len(program.modules), "duplicate module name")
    require(program.entry in modules, "entry module does not exist")
    graph: dict[str, set[str]] = {key: set() for key in modules}

    for module in program.modules:
        name(module.name)
        entry = hybrid and module.name == program.entry
        if entry:
            require(module.body is not None, "a hybrid entry must have a body")
            require(not module.locals, "put private workspaces inside static subroutines")
        require(
            type(module.registers) is tuple and type(module.resources) is tuple,
            "module signature must be immutable",
        )
        require(type(module.attributes) is tuple, "module attributes must be immutable")
        require(
            all(type(pair) is tuple and len(pair) == 2 for pair in module.attributes),
            "attribute entries must be pairs",
        )
        attributes = dict(module.attributes)
        require(len(attributes) == len(module.attributes), "duplicate module attribute key")
        for key, value in attributes.items():
            name(key)
            require(type(value) in (str, int, float, bool), "attributes must be scalars")
            if type(value) is float:
                require(math.isfinite(value), "attribute floats must be finite")
        for capability in ("supports_adjoint", "supports_controlled", "zero_input", "clean_work"):
            if capability in attributes:
                require(
                    type(attributes[capability]) is bool,
                    "capability fields and preparation promises must be booleans",
                )
        if "work_mode" in attributes:
            mode = attributes["work_mode"]
            require(
                mode in {"clean_exit", "postselect_zero", "purification_env"}, "invalid work mode"
            )
            if "clean_work" in attributes:
                require(
                    (mode == "clean_exit") == attributes["clean_work"],
                    "inconsistent work mode and clean_work",
                )
        if "cleanup_mode" in attributes:
            require(
                attributes["cleanup_mode"] in {"unitary", "mbu_phase_tracked"},
                "invalid cleanup mode",
            )
        if "error_model" in attributes:
            require(
                attributes["error_model"] in {"worst_case_op", "block_op", "tail_trace_distance"},
                "invalid error model",
            )
        require(type(module.locals) is tuple, "local register list must be immutable")
        if module.body is None:
            require(not module.locals, "open declarations cannot define a private workspace")
        all_registers = module.registers + module.locals
        require(all(isinstance(reg, Register) for reg in all_registers),
                "register declarations must use Register")
        require(all(isinstance(res, Resource) and isinstance(res.type, QRAM)
                    for res in module.resources), "resource declarations must use Resource and QRAM")
        regs = {reg.name: reg.type for reg in all_registers}
        resources = {res.name: res.type for res in module.resources}
        require(len(regs) == len(all_registers), "duplicate register name")
        require(len(resources) == len(module.resources), "duplicate resource name")
        require(not regs.keys() & resources.keys(), "register and resource names conflict")
        for reg in all_registers:
            name(reg.name)
            reg_type(reg.type)
        require(sum(reg.type.width for reg in module.registers) > 0, "module must have a nonempty quantum interface")
        for resource in module.resources:
            name(resource.name)
            require(type(resource.type.address_width) is int and resource.type.address_width >= 1,
                    "QRAM address width must be a positive integer")
            require(type(resource.type.data_width) is int and resource.type.data_width >= 1,
                    "QRAM data width must be a positive integer")
        if "binding_captures" in attributes:
            capture_map(module)
        if "read_ports" in attributes or "write_ports" in attributes:
            access_ports(module)

        def check_ref(ref: Ref, regs: dict[str, RegType] = regs) -> set[tuple[str, int]]:
            """Validate a single view for legality and non-overlap, returning the set of qubits it covers."""
            require(isinstance(ref, Ref), "a register view is required")
            reg_type(ref.type)
            require(type(ref.parts) is tuple, "view must be immutable")
            require(sum(s.width for s in ref.parts) == ref.width, "view width does not match its segments")
            for span in ref.parts:
                require(span.register in regs, f"unknown register: {span.register}")
                width = regs[span.register].width
                integer(span.start, 0, width, "view start out of range")
                integer(span.width, 0, width - span.start, "view end out of range")
            locs = locations(ref)
            require(len(set(locs)) == len(locs), "overlapping qubits within a view")
            return set(locs)

        def distinct(refs: tuple[Ref, ...], protected: frozenset[tuple[str, int]]) -> None:
            """Assert that operands do not overlap each other and do not modify protected control qubits."""
            used: set[tuple[str, int]] = set()
            for ref in refs:
                current = check_ref(ref)
                require(not current & used, "operands alias or overlap")
                require(not current & protected, "operands modify a protected control register")
                used |= current

        def body(
            nodes: tuple[Instruction, ...],
            protected: frozenset[tuple[str, int]] = frozenset(),
            depth: int = 0,
            resources: dict[str, QRAM] = resources,
            regs: dict[str, RegType] = regs,
            module: Module = module,
            unitary: bool = True,
            assigned: set[str] | None = None,
        ) -> None:
            """Recursively validate an instruction body: primitive arity, aliasing, control protection and call matching."""
            require(depth < 128, "nesting depth exceeds 127")
            require(type(nodes) is tuple, "instruction body must be immutable")
            for node in nodes:
                if isinstance(node, (Classical, If, Measure, Sample)):
                    if assigned is None:
                        raise ValidationError(
                            "classical effects require a hybrid entry outside Control and Adjoint"
                        )
                    if isinstance(node, If):
                        name(node.condition)
                        require(node.condition in assigned, f"unassigned classical word: {node.condition}")
                        require(type(node.value) is int and node.value >= 0, "invalid If value")
                        body(node.body, protected, depth + 1, assigned=assigned.copy())
                        continue
                    name(node.target)
                    require(node.target not in regs and node.target not in resources,
                            f"classical word conflicts with interface: {node.target}")
                    if isinstance(node, Classical):
                        require(node.op in CLASSICAL_ARITY, f"unknown classical operation: {node.op}")
                        require(type(node.arguments) is tuple and
                                len(node.arguments) == CLASSICAL_ARITY[node.op],
                                "classical operation argument count mismatch")
                        for arg in node.arguments:
                            if isinstance(arg, str):
                                require(arg in assigned, f"unassigned classical word: {arg}")
                            else:
                                require(type(arg) is int and arg >= 0, "expected a natural literal")
                    elif isinstance(node, Measure):
                        require(bool(check_ref(node.register)), "measurement view cannot be empty")
                        require(type(node.reset) is bool, "measurement reset must be a boolean")
                    else:
                        require(node.module in modules, f"unknown sampler: {node.module}")
                        require(node.module != program.entry, "cannot sample a hybrid entry")
                        sampler = modules[node.module]
                        layout = {reg.name: reg.type for reg in sampler.registers}
                        require(bool(check_ref(node.register, layout)), "sampler view cannot be empty")
                        integer(node.shots, 1, 2**63 - 1, "sample shots must be 1..2^63-1")
                        if node.value is None:
                            require(node.shots == 1, "raw sampling requires one shot")
                        else:
                            integer(node.value, 0, (1 << node.register.width) - 1,
                                    "sample comparison out of range")
                        require(type(node.resources) is tuple and
                                len(node.resources) == len(sampler.resources),
                                "sampler resource argument count mismatch")
                        for bank, param in zip(node.resources, sampler.resources, strict=True):
                            require(bank in resources and resources[bank] == param.type,
                                    "sampler QRAM argument type mismatch")
                        graph[module.name].add(node.module)
                    assigned.add(node.target)
                elif isinstance(node, Primitive):
                    require(type(node.operands) is tuple, "primitive operands must be immutable")
                    require(node.op in UNARY | BINARY | {"add_const", "gphase"}, "unknown primitive")
                    expected = 2 if node.op in BINARY else 0 if node.op == "gphase" else 1
                    require(len(node.operands) == expected, "primitive operand count mismatch")
                    distinct(node.operands, protected)
                    if node.op in BINARY:
                        require(
                            node.operands[0].width == node.operands[1].width, "binary operation width mismatch"
                        )
                    if node.op in ROTATIONS | {"gphase"}:
                        require(
                            # short-circuiting of and guarantees angle is already of a finite real type when isfinite runs.
                            type(node.angle) in (float, int) and math.isfinite(cast(float, node.angle)),
                            "rotation angle must be a finite real number",
                        )
                    else:
                        require(node.angle is None, "this primitive does not accept an angle")
                    if node.op == "add_const":
                        require(node.operands[0].type.kind == "uint", "add_const requires uint")
                        integer(
                            node.value,
                            0,
                            (1 << node.operands[0].width) - 1,
                            "addition constant exceeds the register range",
                        )
                    else:
                        require(node.value is None, "this primitive does not accept an integer argument")
                elif isinstance(node, Load):
                    require(node.resource in resources, "QRAM resource is not declared")
                    spec = resources[node.resource]
                    # A query only reads its address and XORs into the data word,
                    # so the address view may share qubits with protected controls.
                    address, data = check_ref(node.address), check_ref(node.data)
                    require(not address & data, "operands alias or overlap")
                    require(not data & protected, "operands modify a protected control register")
                    require(node.address.width == spec.address_width, "QRAM address width mismatch")
                    require(node.data.width == spec.data_width, "QRAM data width mismatch")
                elif isinstance(node, Store):
                    require(not hybrid, "hybrid programs require read-only QRAM")
                    require(unitary, "Store is a non-unitary side effect and cannot appear inside a Control or Adjoint body")
                    require(node.resource in resources, "QRAM resource is not declared")
                    spec = resources[node.resource]
                    distinct((node.address, node.data), protected)
                    require(node.address.width == spec.address_width, "QRAM address width mismatch")
                    require(node.data.width == spec.data_width, "QRAM data width mismatch")
                elif isinstance(node, Call):
                    require(
                        type(node.arguments) is tuple and type(node.resources) is tuple,
                        "call arguments must be immutable",
                    )
                    require(node.module in modules, f"unknown module: {node.module}")
                    require(not hybrid or node.module != program.entry, "cannot call a hybrid entry")
                    target = modules[node.module]
                    require(len(node.arguments) == len(target.registers), "module quantum argument count mismatch")
                    require(len(node.resources) == len(target.resources), "module resource argument count mismatch")
                    distinct(node.arguments, protected)
                    for actual, formal in zip(node.arguments, target.registers, strict=True):
                        require(actual.type == formal.type, f"module argument type mismatch: {formal.name}")
                    # actual/formal are bound to Ref/Register in the loop above and carry str/Resource in this one.
                    for actual, formal in zip(  # type: ignore[assignment]
                        node.resources, target.resources, strict=True
                    ):
                        require(
                            actual in resources and resources[cast(str, actual)] == formal.type,
                            "module QRAM argument type mismatch",
                        )
                    graph[module.name].add(node.module)
                elif isinstance(node, Repeat):
                    integer(node.count, 0, 2**63 - 1, "repeat count must be 0..2^63-1")
                    inner = assigned.copy() if assigned is not None and not node.count else assigned
                    body(node.body, protected, depth + 1, unitary=unitary, assigned=inner)
                elif isinstance(node, Control):
                    locs = check_ref(node.register)
                    require(bool(locs), "control register cannot be empty")
                    integer(node.value, 0, (1 << node.register.width) - 1, "control value out of range")
                    require(not locs & protected, "nested control registers overlap")
                    body(node.body, protected | locs, depth + 1, unitary=False)
                elif isinstance(node, Adjoint):
                    body(node.body, protected, depth + 1, unitary=False)
                else:
                    raise ValidationError(f"unknown instruction type: {type(node).__name__}")

        if module.body is None:
            require(
                isinstance(attributes.get("oracle_paradigm"), str),
                "open declarations must specify oracle_paradigm",
            )
        elif entry:
            words: set[str] = set()
            body(module.body, assigned=words)
            for output in program.outputs:
                require(output in words, f"unassigned classical output: {output}")
        else:
            body(module.body)

    heights: dict[str, int] = {}
    active: set[str] = set()

    def visit(key: str) -> int:
        """Count the longest path in call edges, including previously checked subgraphs."""
        require(key not in active, "module call graph contains recursion")
        require(len(active) < 128, "module call depth exceeds 127")
        if key in heights:
            return heights[key]
        active.add(key)
        height = 0
        for child in sorted(graph[key]):
            height = max(height, 1 + visit(child))
        active.remove(key)
        require(height < 128, "module call depth exceeds 127")
        heights[key] = height
        return height

    for key in modules:
        visit(key)
    from oracq.infrastructure.linking import capability_table

    inferred = capability_table(program)

    def check_demands(
        nodes: tuple[Instruction, ...] | None, controlled: bool = False, inverse: bool = False
    ) -> None:
        """Check that modules called in a controlled or adjoint context provide the corresponding capabilities."""
        for node in nodes or ():
            if isinstance(node, Call):
                if controlled:
                    require(
                        inferred[node.module]["supports_controlled"],
                        f"{node.module} lacks supports_controlled",
                    )
                if inverse:
                    require(
                        inferred[node.module]["supports_adjoint"],
                        f"{node.module} lacks supports_adjoint",
                    )
            elif isinstance(node, Control):
                check_demands(node.body, True, inverse)
            elif isinstance(node, Adjoint):
                check_demands(node.body, controlled, True)
            elif isinstance(node, (Repeat, If)):
                check_demands(node.body, controlled, inverse)

    for module in program.modules:
        check_demands(module.body)
    return program


def validate(program: Program, *, require_closed: bool = False) -> Program:
    """Run full structural validation on an RIR program and return it unchanged.

    Covers cross-node rules such as module signatures and attributes, register
    and view rules, primitive arity and aliasing constraints, control register
    protection, QRAM resource matching and an acyclic call graph, and checks
    that modules called in a controlled or adjoint context provide the
    corresponding capabilities; the rules stay consistent with
    docs/reference/rir.md.

    Args:
        program: ``Program`` to validate.
        require_closed: when true, additionally require the program to contain no unbound open oracle declarations.

    Returns:
        Program: the same ``program`` object that passed validation.

    Raises:
        ValidationError: the program violates a structural or semantic constraint; or a standard
            exception indicating that the input is not a valid RIR object was caught.
    """
    try:
        result = _validate(program)
        if require_closed:
            from oracq.infrastructure.linking import unresolved

            missing = unresolved(result)
            if missing:
                raise ValidationError(
                    "unbound oracle: "
                    + "; ".join(f"{r.name} {r.paradigm}; {' -> '.join(r.path)}" for r in missing)
                )
        return result
    except ValidationError:
        raise
    except (AttributeError, TypeError, KeyError, ValueError, OverflowError, RecursionError) as exc:
        raise ValidationError(f"invalid RIR object: {exc}") from exc
