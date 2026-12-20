"""Check translations and optionally save a replayable arithmetic example."""

from __future__ import annotations

import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path

from oracq import (
    Bits,
    CompilerVerifier,
    FixedFormat,
    Index,
    MathConfig,
    QReg,
    circuit,
    compile_function,
    dumps,
    export_originir,
)


@circuit(q=Bits(2))
def pulse(q: QReg) -> None:
    """Cancel a pair of gates and optionally drop a small controlled phase."""
    q[1].x()
    q[1].x()
    q[0].h()
    with q[0].control():
        q[1].gate("phase", 0.015625)


def response(verifier: CompilerVerifier, folder: Path) -> dict[str, object]:
    """Check a wide reversible rational function, then save the exact input files."""
    compiled = compile_function(
        "def response(x): return 1 / (1 + x*x)",
        inputs={"x": Index(3)},
        fmt=FixedFormat(13, 6),
        config=MathConfig(checkpoint_size=0),
    )
    program = compiled.program()
    text = export_originir(program).text
    report = compiled.verify(verifier, max_error="1/64", originir=text)
    # On this grid x*x + 1 is exactly representable. Only the division rounds.
    expected = max(Fraction(1, 1 + x * x) - Fraction(64 // (1 + x * x), 64) for x in range(8))
    if report.maximum_error != expected:
        raise ValueError("the exact grid maximum differs from the independent calculation")
    files = {
        "source.mir.json": compiled.math_ir.dumps(),
        "target.rir.json": dumps(program, format="json"),
        "target.originir": text,
        "contract.json": json.dumps(report.contract, sort_keys=True) + "\n",
    }
    data = {name: content.encode("utf-8") for name, content in files.items()}
    if {name: hashlib.sha256(raw).hexdigest() for name, raw in data.items()} != report.sha256:
        raise ValueError("attempted to save different files from those verified")
    folder.mkdir(exist_ok=True, parents=True)
    for name, raw in data.items():
        (folder / name).write_bytes(raw)
    (folder / "report.json").write_text(json.dumps(report.to_dict(), indent=2) + "\n")
    return report.to_dict()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-with", type=Path, required=True)
    parser.add_argument(
        "--response", type=Path, help="verify a rational function and save its files"
    )
    args = parser.parse_args()
    verifier = CompilerVerifier(args.verify_with)

    half = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
    numerical = half.verify(verifier, max_error="1/8")
    assert numerical.maximum_error == Fraction(1, 8)

    result = pulse.optimize(verifier=verifier, max_operator_error="1/64")
    assert result.verification is not None
    assert result.verification.operator_bound == Fraction(1, 64)
    artifact = export_originir(result.program)
    exported = verifier.verify_originir(result.program, artifact.text)

    reports = {
        "math": numerical.to_dict(),
        "optimization": result.verification.to_dict(),
        "export": exported.to_dict(),
    }
    if args.response:
        reports["response"] = response(verifier, args.response)
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()
