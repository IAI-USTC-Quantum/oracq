"""Compare the structured and bit-level encodings of one unsigned sum.

The small reader below only handles the adder's own generated strict netlist.
It checks the top-level wiring, follows DEF calls, reverses the self-inverse
atoms in a DAGGER and schedules the resulting operations by wire dependencies.
"""

from __future__ import annotations

import argparse
import json
import re
import tracemalloc
from collections import Counter
from collections.abc import Iterator
from pathlib import Path
from time import perf_counter

from oracq import (
    Adjoint,
    Bits,
    Circuit,
    Control,
    FixedFormat,
    Repeat,
    UnsignedSumCost,
    circuit,
    dumps,
    estimate_resources,
    export_strict,
    fixed_arithmetic,
    loads,
    simulate,
    unsigned_sum,
)


def _call(line):
    match = re.fullmatch(r"(m_\w+)\((.+)\)", line)
    if not match:
        raise ValueError(f"invalid sum call: {line[:80]}")
    return match[1], match[2].split(", ")


def strict_trace(text: str) -> list[tuple[str, tuple[int, ...]]]:
    """Expand one or two DEFs in a generated strict sum, resolving their actual wires."""
    lines = iter(text.splitlines())
    init = next(lines)
    if not init.startswith("QINIT ") or next(lines) != "CREG 0":
        raise ValueError("missing sum headers")
    width = int(init[6:])
    definitions = {}
    for line in lines:
        if not line.startswith("DEF "):
            break
        name, ports = _call(line[4:])
        if name in definitions or len(definitions) >= 2:
            raise ValueError("unexpected sum definition")
        formals = []
        for port in ports:
            bank, size = port.removesuffix("]").split("[")
            formals.extend(f"{bank}[{i}]" for i in range(int(size)))
        body = []
        for instruction in lines:
            if instruction == "ENDDEF":
                break
            body.append(instruction)
        definitions[name] = (formals, body)
    entry, actuals = _call(line)
    if actuals != [f"q[{i}]" for i in range(width)] or list(lines):
        raise ValueError("unexpected top-level sum wiring")

    def expand(name, physical, nested=False):
        formals, body = definitions[name]
        wiring = dict(zip(formals, physical, strict=True))
        if len(set(physical)) != len(physical) or len(wiring) != len(formals):
            raise ValueError("overlap in sum wiring")
        result = []
        start = None
        for line in body:
            if line == "DAGGER" and start is None:
                start = len(result)
            elif line == "ENDDAGGER" and start is not None:
                result[start:] = reversed(result[start:])
                start = None
            elif line.startswith("m_") and not nested:
                callee, ports = _call(line)
                result.extend(expand(callee, [wiring[p] for p in ports], True))
            else:
                gate, _, operands = line.partition(" ")
                wires = tuple(wiring[w] for w in operands.split(", "))
                if {"H": 1, "CZ": 2, "TOFFOLI": 3}.get(gate) != len(wires):
                    raise ValueError("unexpected sum atom")
                result.append((gate, wires))
        if start is not None:
            raise ValueError("unterminated sum adjoint")
        return result

    return expand(entry, list(range(width)))


def _nodes(body):
    return sum(
        1 + (_nodes(i.body) if isinstance(i, (Control, Repeat, Adjoint)) else 0) for i in body
    )


def _depth(trace, width):
    finish = [0] * width
    for _, operands in trace:
        layer = 1 + max(finish[i] for i in operands)
        for i in operands:
            finish[i] = layer
    return max(finish)


def compare(width: int, output: Path | None = None, memory: bool = False) -> Iterator[dict]:
    """Check both encodings, reporting one row per encoding. Timings exclude file writes."""
    cost = UnsignedSumCost(width)
    previous = None
    for flat in (False, True):
        mode = "flat" if flat else "structured"
        if memory:
            tracemalloc.start()
        try:
            start = perf_counter()
            p = unsigned_sum(width, expanded=flat).program()
            built = perf_counter()
            text = dumps(p, format="json")
            decoded = loads(text)
            if decoded != p:
                raise ValueError("RIR round trip changed the program")
            serialized = perf_counter()
            estimate = estimate_resources(decoded)
            estimated = perf_counter()
            artifact = export_strict(decoded)
            exported = perf_counter()
            trace = strict_trace(artifact.text)
            if previous is not None and previous != trace:
                raise ValueError("strict gate order or wiring differs between encodings")
            previous = trace
            atoms = Counter(g.lower() for g, _ in trace)
            expected = Counter(toffoli=cost.toffoli, cz=cost.cnot, h=2 * cost.cnot)
            if atoms != expected or estimate.atoms != expected:
                raise ValueError("gate counts disagree")
            if (
                estimate.qubits - estimate.mcx_ancilla != cost.public + cost.workspace
                or estimate.mcx_ancilla != 1
                or artifact.text.splitlines()[0] != f"QINIT {cost.strict_qubits}"
            ):
                raise ValueError("qubit allocation disagrees")
            depth = _depth(trace, cost.strict_qubits)
            if depth != cost.strict_depth or depth > cost.strict_depth_bound:
                raise ValueError("strict dependency depth disagrees")
            checked = perf_counter()
            mask = (1 << width) - 1
            for a, b in ((mask, 1), (mask, mask), (0, mask), (0, 0)):
                initial = dict(a=a, b=b, out=mask, carry=1)
                result = simulate(decoded, initial=initial, max_steps=20 * width**2 + 300 * width)
                high, low = divmod(a + b, 1 << width)
                if result.amplitudes != {(a, b, mask ^ low, high ^ 1): 1}:
                    raise ValueError("basis-state sum witness failed")
            finished = perf_counter()
            peak = tracemalloc.get_traced_memory()[1] if memory else None
        finally:
            if memory:
                tracemalloc.stop()
        if output is not None:
            output.mkdir(parents=True, exist_ok=True)
            stem = output / f"sum-{width}-{mode}"
            stem.with_suffix(".json").write_text(text, encoding="utf-8")
            stem.with_suffix(".strict").write_text(artifact.text, encoding="utf-8")
        yield {
            "width": width,
            "mode": mode,
            "rir_nodes": sum(_nodes(m.body) for m in p.modules),
            "rir_bytes": len(text.encode()),
            "strict_bytes": len(artifact.text.encode()),
            "public": cost.public,
            "local": cost.workspace,
            "strict_qubits": cost.strict_qubits,
            **dict(atoms),
            "depth": depth,
            "serial_depth_bound": cost.strict_depth_bound,
            "build_s": built - start,
            "round_trip_s": serialized - built,
            "estimate_s": estimated - serialized,
            "export_s": exported - estimated,
            "trace_check_s": checked - exported,
            "basis_check_s": finished - checked,
            "peak_traced_bytes": peak,
        }


def compare_fixed(width: int) -> Iterator[dict]:
    """Compare two implementations with identical public ports and status convention."""
    fmt = FixedFormat(width, 0, False)
    add = Circuit(unsigned_sum(width))

    @circuit(f"adapted_sum_{width}", a=Bits(width), b=Bits(width), out=Bits(width), status=Bits(2))
    def adapted(a, b, out, status):
        add(a.reinterpret("uint"), b.reinterpret("uint"), out.reinterpret("uint"), status[1])

    baseline = fixed_arithmetic("add", fmt)
    if baseline.module.registers != adapted.operation.module.registers:
        raise ValueError("unsigned addition interfaces disagree")
    mask = (1 << width) - 1
    for mode, operation in (("fixed_add", baseline), ("adapted_sum", adapted.operation)):
        program = operation.program()
        estimate = operation.estimate()
        qinit = int(export_strict(program).text.splitlines()[0].split()[1])
        if estimate.qubits != qinit:
            raise ValueError("strict qubit count differs from the estimate")
        for a, b, initial_status in ((mask, 1, 3), (mask, mask, 0), (1, 0, 1), (0, mask, 2)):
            initial = dict(a=a, b=b, out=mask, status=initial_status)
            state = simulate(program, initial=initial, max_steps=20 * width**2 + 300 * width)
            high, low = divmod(a + b, 1 << width)
            expected = (a, b, mask ^ low, initial_status ^ (high << 1))
            if state.amplitudes != {expected: 1}:
                raise ValueError("sum or two-bit status witness failed")
        yield {"width": width, "mode": mode, "strict_qubits": qinit, "toffoli": estimate.toffoli}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int, default=[1, 8, 64, 249, 250, 1000])
    parser.add_argument("--output", type=Path, help="also save RIR JSON and strict netlists")
    parser.add_argument("--memory", action="store_true", help="trace Python allocations (slower)")
    parser.add_argument(
        "--fixed",
        action="store_true",
        help="also compare the existing two-bit status interface at widths >= 2",
    )
    args = parser.parse_args()
    for width in args.widths:
        for result in compare(width, args.output, args.memory):
            print(json.dumps(result, sort_keys=True), flush=True)
        if args.fixed and width >= 2:
            for result in compare_fixed(width):
                print(json.dumps(result, sort_keys=True), flush=True)
