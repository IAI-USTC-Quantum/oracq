"""Local, counterbalanced code-reading and repair exercise for the two RIR front ends.

Only fixed, built-in snippets execute in --check. A participant enters menu
numbers. No participant code runs, and no data leaves the machine.
"""

from __future__ import annotations

import argparse
import itertools
import json
import random
import time
from dataclasses import dataclass
from pathlib import Path

from oracq import QRAM, Bits, Builder, Program, adjoint, circuit, repeat, simulate


@circuit(address=Bits(2), data=Bits(2), table=QRAM(2, 2))
def lookup(address, data, table):
    table.xor_into(address, data)


@circuit(source=Bits(2), target=Bits(2))
def mix(source, target):
    source.xor_into(target)
    target[0].h()


@dataclass(frozen=True)
class Task:
    question: str
    answer: str
    alternatives: tuple[str, ...]
    goal: str
    code: tuple[str, ...]
    line: int
    edits: tuple[str, ...]  # Correct replacement first, shuffled only for display.


def task(kind: str, variant: int, style: str) -> Task:
    """Return a matched faulty program and three single-line replacement candidates."""
    builder = style == "builder"
    x, y = ("y", "x") if variant else ("x", "y")
    first, second = ("blue", "red") if variant else ("red", "blue")
    head = (
        (
            'b = Builder("trial", {"x": Bits(2), "y": Bits(2)}, '
            '{"red": QRAM(2, 2), "blue": QRAM(2, 2)})',
            'x, y = b["x"], b["y"]',
        )
        if builder
        else (
            "@circuit(x=Bits(2), y=Bits(2), red=QRAM(2, 2), blue=QRAM(2, 2))",
            "def trial(x, y, red, blue):",
        )
    )
    pad = "" if builder else "    "

    def call(src, dst, bank=None):
        name = "lookup" if bank else "mix"
        args = f"address={src}, data={dst}" if bank else f"source={src}, target={dst}"
        if builder:
            banks = f', resources={{"table": "{bank}"}}' if bank else ""
            return f"b.call({name}.operation, {args}{banks})"
        if style == "positional":
            args = f"{src}, {dst}" + (f", {bank}" if bank else "")
        elif bank:
            args += f", table={bank}"
        return f"{name}({args})"

    prep = f"b.h({x})" if builder else f"{x}.h()"
    if kind == "lookup":
        return Task(
            "Which register does lookup XOR into? Its ports are address, data, table.",
            y,
            ("x", "y"),
            f"Read {first} at address {x} into {y}. Keep the preparation.",
            (*head, pad + prep, pad + call(x, y, second)),
            4,
            (call(x, y, first), call(y, x, first), call(y, x, second)),
        )
    if kind == "slice":

        def update(i):
            view = f'{y}[{i}:{i + 1}].reinterpret("uint")'
            return f"b.add_const({view}, 1)" if builder else f"{view}.add_const(1)"

        guard = f"b.control({x}[{variant}])" if builder else f"{x}[{variant}].control()"
        return Task(
            "Which bit is updated when the control is active?",
            f"{y}[{variant}]",
            ("x[0]", "x[1]", "y[0]", "y[1]"),
            f"Increment only {y}[{1 - variant}], keeping the control.",
            (*head, pad + f"with {guard}:", pad + "    " + update(variant)),
            4,
            (
                update(1 - variant),
                update(variant).replace(", 1)", ", 0)")
                if builder
                else update(variant).replace("const(1)", "const(0)"),
                f"b.x({y})" if builder else f"{y}.x()",
            ),
        )
    times = 3 + 2 * variant
    prefix = "b." if builder else ""

    def block(n, inverse):
        extra = f", {prefix}adjoint()" if inverse else ""
        return f"with {prefix}repeat({n}){extra}:"

    return Task(
        "Which register is mix's target? Its ports are source, target.",
        y,
        ("x", "y"),
        f"Apply the inverse of mix exactly {times} times. Keep its wiring.",
        (*head, pad + block(times, False), pad + "    " + call(x, y)),
        3,
        (block(times, True), block(1, True), block(times + 1, False)),
    )


def schedule(slot: int):
    """Counterbalance task order, starting API, variant assignment and argument style."""
    order = list(itertools.permutations(("lookup", "slice", "inverse")))[slot % 6]
    obj = "positional" if slot // 24 else "named"
    for period in range(2):
        variant = (slot // 12 + period) % 2
        style = (obj, "builder")[(slot // 6 + period) % 2]
        for kind in order:
            yield kind, variant, style


def check():
    """Compile only the built-in cases and compare every edit's RIR across APIs."""
    for kind in ("lookup", "slice", "inverse"):
        for variant in (0, 1):
            compiled = {}
            for edit in (None, 0, 1, 2):
                programs: list[Program] = []
                for style in ("builder", "named", "positional"):
                    case = task(kind, variant, style)
                    lines = list(case.code)
                    if edit is not None:
                        line = lines[case.line - 1]
                        lines[case.line - 1] = (
                            line[: len(line) - len(line.lstrip())] + case.edits[edit]
                        )
                    scope = {
                        "__builtins__": {},
                        "Bits": Bits,
                        "QRAM": QRAM,
                        "Builder": Builder,
                        "circuit": circuit,
                        "adjoint": adjoint,
                        "repeat": repeat,
                        "lookup": lookup,
                        "mix": mix,
                    }
                    exec(compile("\n".join(lines), "<built-in study case>", "exec"), scope)
                    program = (
                        scope["b"].finish() if style == "builder" else scope["trial"]
                    ).program()
                    programs.append(program)
                if not all(p == programs[0] for p in programs[1:]):
                    raise RuntimeError(f"Non-equivalent study programs: {kind}, {variant}, {edit}")
                compiled[edit] = programs[0]
            memory = {"red": [1, 0, 2, 3], "blue": [2, 3, 1, 0]}
            for edit in (None, 1, 2):
                for x, y in itertools.product(range(4), repeat=2):
                    initial = {"x": x, "y": y}
                    goal = simulate(compiled[0], memory, initial=initial).statevector()
                    other = simulate(compiled[edit], memory, initial=initial).statevector()
                    if any(abs(a - b) > 1e-10 for a, b in zip(goal, other, strict=True)):
                        break
                else:
                    raise RuntimeError(f"Ambiguous exercise: {kind}, {variant}, {edit}")
    print("All 24 program variants match across API styles. Every distractor has a witness.")


def choose(prompt, choices):
    print(prompt)
    for i, choice in enumerate(choices, 1):
        print(f"  {i}. {choice}")
    while True:
        answer = input("Choice: ").strip()
        if answer in {str(i) for i in range(1, len(choices) + 1)}:
            return choices[int(answer) - 1]


def session(slot: int, output: Path):
    rng = random.Random(slot)
    with output.open("x", encoding="utf-8") as log:
        for order, (kind, variant, style) in enumerate(schedule(slot)):
            case = task(kind, variant, style)
            input("Press Enter to start the next task.")
            start = time.perf_counter()
            for n, line in enumerate(case.code, 1):
                print(f"{n:2}  {line}")
            correct = choose(case.question, case.alternatives) == case.answer
            read = time.perf_counter()
            print(case.goal)
            guesses = 1
            while input("Which line needs to change? ").strip() != str(case.line):
                guesses += 1
            found = time.perf_counter()
            edits = list(case.edits)
            rng.shuffle(edits)
            attempts = 1
            while choose("Choose a replacement.", edits) != case.edits[0]:
                attempts += 1
            end = time.perf_counter()
            result = dict(
                slot=slot,
                order=order,
                task=kind,
                variant=variant,
                style=style,
                read_correct=correct,
                read_s=read - start,
                locate_s=found - read,
                repair_s=end - found,
                total_s=end - start,
                line_attempts=guesses,
                edit_attempts=attempts,
            )
            print(json.dumps(result), file=log, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--check", action="store_true")
    choice.add_argument("--slot", type=int, choices=range(48))
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.check:
        check()
    elif args.output is None:
        parser.error("a local session needs a new --output file")
    else:
        session(args.slot, args.output)
