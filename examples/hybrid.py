"""Export small RIR 0.2 programs and print their classical output laws."""

from __future__ import annotations

import argparse
from pathlib import Path

from oracq import Bits, Builder, Program, dumps, fuse, loads, simulate_hybrid
from oracq.algorithms.qec.error_correction import repetition_encode


def bell_feedback() -> Program:
    """Measure one Bell wire, reset it, and use the record to correct its partner."""
    b = Builder("bell_feedback", {"q": Bits(2)})
    b.h(b["q"][0])
    b.xor(b["q"][0], b["q"][1])
    b.measure(b["q"][0], "record", reset=True)
    with b.if_equal("record"):
        b.x(b["q"][1])
    b.measure(b["q"], "after")
    return b.finish_hybrid("record", "after")


def sampled_vote() -> Program:
    """Count 11 on three fresh two-bit registers and feed the majority to a live qubit."""
    source = Builder("pair", {"coins": Bits(2)})
    source.h(source["coins"])
    b = Builder("sampled_vote", {"live": Bits(1)})
    b.classical("threshold", "add", 1, 1)
    b.h(b["live"])
    b.sample(source.finish(), "coins", "hits", shots=3, value=3)
    b.classical("majority", "ge", "hits", "threshold")
    with b.if_equal("majority"):
        b.z(b["live"])
    b.h(b["live"])
    b.measure(b["live"], "vote")
    b.classical("correct", "eq", "vote", "majority")
    return b.finish_hybrid("hits", "vote", "correct")


def retry() -> Program:
    """Stop trying after the first success, keeping the exhaustion event explicit."""
    b = Builder("retry", {"flag": Bits(1)})
    b.classical("success", "copy", 0)
    b.classical("attempts", "copy", 0)
    with b.repeat(3):
        with b.if_equal("success", 0):
            b.classical("attempts", "add", "attempts", 1)
            b.h(b["flag"])
            b.measure(b["flag"], "success", reset=True)
    return b.finish_hybrid("success", "attempts")


def syndrome(error: int = 0) -> Program:
    """Protect half of a Bell pair from a bit flip, then check its correlations."""
    if type(error) is not int or error not in range(3):
        raise ValueError("expected an error position in 0..2")
    b = Builder("syndrome", {"word": Bits(3), "reference": Bits(1)})
    data, check = b["word"][0], b["word"][1:]
    b.h(b["reference"])
    b.xor(b["reference"], data)
    encoder = repetition_encode()
    b.call(encoder, target=data, syndrome=check)
    b.x(b["word"][error])
    with b.adjoint():
        b.call(encoder, target=data, syndrome=check)
    b.measure(check, "syndrome", reset=True)
    with b.if_equal("syndrome", 3):
        b.x(data)
    b.xor(b["reference"], data)
    b.h(b["reference"])
    b.measure(fuse(b["word"], b["reference"]), "decoded")
    return b.finish_hybrid("syndrome", "decoded")


def teleport() -> Program:
    """Teleport one half of a Bell pair and test the pair with an inverse preparation."""
    b = Builder("teleport", {"reference": Bits(1), "alice": Bits(2), "bob": Bits(1)})
    ref, data, link, bob = b["reference"], b["alice"][0], b["alice"][1], b["bob"]
    b.h(ref)
    b.xor(ref, data)
    b.h(link)
    b.xor(link, bob)
    b.xor(data, link)
    b.h(data)
    b.measure(b["alice"], "message", reset=True)
    b.classical("flip", "ge", "message", 2)
    b.classical("phase", "and", "message", 1)
    with b.if_equal("flip"):
        b.x(bob)
    with b.if_equal("phase"):
        b.z(bob)
    b.xor(ref, bob)
    b.h(ref)
    b.measure(fuse(ref, bob, b["alice"]), "check")
    return b.finish_hybrid("message", "check")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="directory for the generated JSON programs")
    args = parser.parse_args()
    if args.output is not None:
        args.output.mkdir(parents=True, exist_ok=True)
    for program in (bell_feedback(), sampled_vote(), retry(), syndrome(), teleport()):
        text = dumps(program, format="json")
        if args.output is not None:
            (args.output / (program.entry + ".json")).write_text(text, encoding="utf-8")
        result = simulate_hybrid(loads(text))
        print(program.entry, result.outputs, result.distribution())


if __name__ == "__main__":
    main()
