"""Search 12-bit implementations of pressure in conserved_to_primitive.

The verifier evaluates all 64 triples on the declared grid. Density is
1..4, momentum is -2..1, energy is 0..3, and gamma is 1.4. The public
inputs are three two-bit indices. All candidates use signed Q6.6 words.
The equivalence check includes status and uncomputation. The error claim
is relative to the original rational MIR on this grid only.
"""

import argparse
import json
from pathlib import Path

from oracq import CompilerVerifier, FixedFormat, ValidationError, compile_function
from oracq.infrastructure.mathfunc import FunctionCompileError, Index, MathConfig

SOURCE = """def pressure(density, flow, energy):
    rho = density + 1
    momentum = flow - 2
    velocity = momentum / rho
    return (1.4 - 1.0) * (energy - 0.5 * momentum * velocity)
"""


def proposals() -> dict[str, str]:
    """Try a square rewrite, then specialize the reciprocal to the density grid.

    Changing where a quotient rounds can alter fixed-point behavior. Keep
    the early-rounding candidate as a negative control for the search.
    """
    square = SOURCE.replace("    velocity = momentum / rho\n", "").replace(
        "0.5 * momentum * velocity", "0.5 * ((momentum * momentum) / rho)"
    )
    lookup = square.replace(
        "    rho = density + 1",
        "    inv = 1.0 if density == 0 else (0.5 if density == 1 else (0.25 if density == 3 else 0.3333333333333333))",
    ).replace("(1.4 - 1.0)", "0.4")
    candidate = lookup.replace(
        "0.5 * ((momentum * momentum) / rho)", "(0.5 * (momentum * momentum)) * inv"
    )
    early = lookup.replace(
        "0.5 * ((momentum * momentum) / rho)", "(momentum * momentum) * (0.5 * inv)"
    )
    return {"square": square, "early_rounding": early, "density_reciprocal": candidate}


def search(verifier: CompilerVerifier, candidates: dict[str, str]) -> dict[str, object]:
    """Select an improvement only among translations accepted against the original."""
    fmt = FixedFormat(12, 6)
    inputs = {name: Index(2) for name in ("density", "flow", "energy")}

    def compile_candidate(source):
        return compile_function(
            source, fmt=fmt, inputs=inputs, config=MathConfig(checkpoint_size=0)
        )

    base = compile_candidate(SOURCE)
    baseline = base.operation.estimate()
    best = (baseline.toffoli, baseline.qubits)
    results = {}
    winner = None
    original = base.verify(verifier, max_error="1/16")
    for name, source in candidates.items():
        try:
            candidate = compile_candidate(source)
            cost = candidate.operation.estimate()
            if cost.toffoli >= baseline.toffoli or cost.qubits >= baseline.qubits:
                results[name] = {"skipped": "does not improve both resources"}
                continue
            report = verifier.verify_lowering(
                base.math_ir, candidate.program(), fmt=fmt, max_error="1/16"
            )
        except (ValidationError, FunctionCompileError) as exc:
            results[name] = {"rejected": str(exc)}
            continue
        results[name] = {
            "toffoli": cost.toffoli,
            "qubits": cost.qubits,
            "verification": report.to_dict(),
        }
        score = (cost.toffoli, cost.qubits)
        if score < best:
            best, winner = score, name
    return {
        "baseline": {
            "toffoli": baseline.toffoli,
            "qubits": baseline.qubits,
            "verification": original.to_dict(),
        },
        "candidates": results,
        "winner": winner,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-with", type=Path, required=True)
    parser.add_argument(
        "--candidate",
        type=Path,
        action="append",
        default=[],
        help="additional restricted Python source with the same grid and signature",
    )
    args = parser.parse_args()
    candidates = proposals()
    for path in args.candidate:
        if path.name in candidates:
            parser.error("duplicate candidate name")
        candidates[path.name] = path.read_text(encoding="utf-8")
    result = search(CompilerVerifier(args.verify_with, timeout=1200), candidates)
    print(json.dumps(result, indent=2))
    if result["winner"] is None:
        raise SystemExit("no checked candidate improved both resources")
    if "Wrong XOR" not in result["candidates"]["early_rounding"].get("rejected", ""):
        raise SystemExit("the early rounding negative control must be rejected")


if __name__ == "__main__":
    main()
