"Validation, backend export and small-scale execution of serialized RIR."

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from oracq import (
    HYBRID_VERSION,
    Binding,
    CompilerVerifier,
    Operation,
    RegisterState,
    VerificationReport,
    bind_with_report,
    describe_oracle,
    dumps,
    estimate_resources,
    export_originir,
    load_qram_yaml,
    loads,
    optimize,
    run_originir,
    run_pysparq,
    sample_hybrid,
    simulate,
    simulate_hybrid,
    unresolved,
)


def _record_verification(report: VerificationReport, path: Path | None) -> None:
    text = json.dumps(report.to_dict(), indent=2, ensure_ascii=False) + "\n"
    if path is None:
        sys.stderr.write(text)
    else:
        path.write_text(text, encoding="utf-8")


def _verification_options(args: argparse.Namespace) -> CompilerVerifier | None:
    if args.max_operator_error is not None and args.command != "optimize":
        raise ValueError("--max-operator-error requires optimize")
    if args.command == "verify-lowering" and not (args.verify_with and args.mir_input):
        raise ValueError("verify-lowering requires --verify-with and --mir-input")
    math_export = args.command == "emit" and args.mir_input is not None
    if args.mir_input and args.command != "verify-lowering" and not (math_export and args.verify_with):
        raise ValueError("--mir-input requires verify-lowering or emit with --verify-with")
    if args.max_error is not None or args.domain is not None:
        if not args.verify_with or not (
            math_export or args.command in {"compile-function", "verify-lowering"}
        ):
            raise ValueError("--max-error and --domain require MIR verification with --verify-with")
        if args.domain is not None and args.max_error is None:
            raise ValueError("--domain requires --max-error")
    if args.report and args.command != "bind" and not args.verify_with:
        raise ValueError("--report requires bind or a verified translation")
    if not args.verify_with:
        return None
    if args.command not in {"compile-function", "verify-lowering", "emit", "optimize"}:
        raise ValueError("--verify-with requires compile-function, verify-lowering, optimize or emit")
    if args.command == "emit" and args.basis != "default":
        raise ValueError("OriginIR translation validation requires --basis default")
    if args.command == "verify-lowering" and args.output and args.report:
        raise ValueError("use either --output or --report for verify-lowering")
    paths = [args.input, args.output, args.mir_output, args.mir_input, args.report, args.verify_with]
    resolved = [p.resolve() for p in paths if p is not None]
    if len(set(resolved)) != len(resolved):
        raise ValueError("verification inputs, outputs, executable and report must be distinct")
    return CompilerVerifier(args.verify_with)


def main() -> None:
    """Command-line entry point: validate, inspect, canonicalize, export or execute serialized RIR per subcommand.

    Subcommands include validate, inspect, canonicalize, emit, run, requirements,
    bind, compile-function, verify-lowering, optimize and gui. Errors are reported
    through ``parser.exit`` with exit code 2.
    """
    parser = argparse.ArgumentParser(prog="oracq")
    parser.add_argument(
        "command",
        choices=[
            "validate",
            "inspect",
            "canonicalize",
            "emit",
            "run",
            "requirements",
            "bind",
            "compile-function",
            "verify-lowering",
            "optimize",
            "estimate",
            "gui",
        ],
    )
    parser.add_argument("input", type=Path, nargs="?")
    parser.add_argument("-o", "--output", type=Path)
    parser.add_argument("--format", choices=["yaml", "json"], default="yaml", help="RIR output text format")
    parser.add_argument("--memory", type=Path)
    parser.add_argument("--shots", type=int, help="RIR 0.2 run: sample this many trajectories")
    parser.add_argument("--seed", type=int, help="random seed for --shots")
    parser.add_argument("--bindings", type=Path)
    parser.add_argument("--report", type=Path, help="binding or compiler verification JSON report")
    parser.add_argument("--verify-with", type=Path, help="path to a trusted oracq-verify executable")
    parser.add_argument("--mir-input", type=Path, help="independent MIR JSON for verify-lowering or emit")
    parser.add_argument("--max-error", help="absolute error on the input grid, e.g. 1/8")
    parser.add_argument("--max-operator-error", help="optimization operator-norm budget, default 0")
    parser.add_argument("--domain", help="JSON map of MIR inputs to inclusive grid intervals")
    parser.add_argument("--allow-open", action="store_true", help="keep the call ledger of unimplemented oracles in resource analysis")
    parser.add_argument(
        "--backend", choices=["reference", "originir", "pysparq"], default="reference"
    )
    parser.add_argument("--basis", choices=["default", "toffoli-u3-cz"], default="default")
    parser.add_argument("--native-arithmetic", action="store_true")
    parser.add_argument("--native-cache", default="out/native-cache")
    parser.add_argument("--function")
    parser.add_argument("--width", type=int, default=12)
    parser.add_argument("--fraction", type=int, default=6)
    parser.add_argument("--degree", type=int, default=6)
    parser.add_argument("--checkpoint-size", type=int, default=16,
                        help="math MIR operations per clean region; 0 retains intermediates")
    parser.add_argument("--port", type=int, default=0, help="local GUI port; 0 chooses a free port")
    parser.add_argument("--no-browser", action="store_true", help="print the GUI URL without opening a browser")
    parser.add_argument("--constants", default="{}", help="JSON object of generation-time constants")
    parser.add_argument("--inputs", help="JSON object of input types")
    parser.add_argument("--gate-times", type=Path, help="estimate only: JSON with per-gate atom seconds and per-resource/axis 'qram_queries'/'qram_writes'/'rotations' tables")
    parser.add_argument("--mir-output", type=Path)
    args = parser.parse_args()
    try:
        verifier = _verification_options(args)
        domain = None
        if args.domain is not None:
            from oracq.infrastructure.verification import _unique

            domain = json.loads(args.domain, object_pairs_hook=_unique, parse_float=str)
            if not isinstance(domain, dict):
                raise ValueError("--domain must be a JSON object")
        if args.command == "gui":
            from oracq.applications.studio.server import serve

            if args.input is not None:
                raise ValueError("gui does not take an input path; edit source in the studio")
            serve(port=args.port, open_browser=not args.no_browser)
            return
        if args.input is None:
            parser.error("the input path is required for this command")
        if args.command in {"compile-function", "verify-lowering"}:
            from oracq.algorithms.common.arithmetic import FixedFormat
            from oracq.infrastructure.mathfunc import Index, MathConfig, compile_function

            fmt = FixedFormat(args.width, args.fraction)
            if args.command == "verify-lowering" and verifier is not None:
                checked = verifier.verify_lowering(
                    args.mir_input.read_text(encoding="utf-8"),
                    loads(args.input.read_text(encoding="utf-8")),
                    fmt=fmt,
                    max_error=args.max_error,
                    domain=domain,
                )
                output = args.report or args.output
                if output:
                    _record_verification(checked, output)
                else:
                    print(json.dumps(checked.to_dict(), indent=2, ensure_ascii=False))
                return
            inputs = json.loads(args.inputs) if args.inputs else None
            if inputs is not None and not isinstance(inputs, dict):
                raise ValueError("--inputs must be a JSON object")
            if inputs is not None:
                if any(isinstance(v, dict) and set(v) != {"index"} for v in inputs.values()):
                    raise ValueError("index types require an index bit width")
                inputs = {
                    k: Index(v["index"]) if isinstance(v, dict) else v for k, v in inputs.items()
                }
            constants = json.loads(args.constants)
            if not isinstance(constants, dict):
                raise ValueError("--constants must be a JSON object")
            compiled = compile_function(
                args.input.read_text(),
                entry=args.function,
                fmt=fmt,
                config=MathConfig(degree=args.degree, checkpoint_size=args.checkpoint_size),
                constants=constants,
                inputs=inputs,
            )
            rendered = dumps(compiled.program(), format=args.format)
            mir = compiled.math_ir.dumps()
            if verifier is not None:
                checked = verifier.verify_lowering(
                    mir, loads(rendered), fmt=fmt, max_error=args.max_error, domain=domain
                )
                _record_verification(checked, args.report)
            if args.mir_output:
                args.mir_output.write_text(mir, encoding="utf-8")
            if args.output:
                args.output.write_text(rendered, encoding="utf-8")
            else:
                print(rendered, end="")
            return
        program = loads(args.input.read_text())
        hybrid = program.version == HYBRID_VERSION
        if args.shots is not None or args.seed is not None:
            if args.command != "run" or not hybrid or args.shots is None:
                raise ValueError("--shots and --seed require a hybrid run with --shots")
        if args.command == "inspect" and hybrid:
            result = json.dumps({
                "version": program.version, "entry": program.entry,
                "registers": [asdict(r) for r in program.main.registers],
                "resources": [asdict(r) for r in program.main.resources],
                "outputs": program.outputs, "modules": sorted(program.module_map),
            }, indent=2) + "\n"
        elif args.command == "inspect":
            result = (
                json.dumps(
                    describe_oracle(Operation.from_program(program)).to_dict(),
                    ensure_ascii=False,
                    indent=2,
                )
                + "\n"
            )
        elif args.command == "validate":
            missing = unresolved(program)
            # state is a status description string in the validate branch and the final execution state in the run branch.
            state: str | RegisterState = (
                f"open ({len(missing)} unresolved oracles)" if missing else "closed"
            )
            result = f"RIR {program.version}: {len(program.modules)} modules; valid; {state}\n"
        elif args.command == "requirements":
            result = (
                json.dumps(
                    [asdict(item) for item in unresolved(program)], ensure_ascii=False, indent=2
                )
                + "\n"
            )
        elif args.command == "bind":
            if args.bindings is None:
                raise ValueError("bind requires a --bindings JSON manifest")
            manifest = json.loads(args.bindings.read_text())
            bindings: dict[str, Binding | Operation] = {}
            for name, item in manifest.items():
                path = args.bindings.parent / item["program"]
                implementation = loads(path.read_text())
                op = Operation.from_program(implementation)
                bindings[name] = Binding(op, item.get("resources", {}))
            linked = bind_with_report(program, bindings)
            if args.report:
                args.report.write_text(json.dumps(linked.report.to_dict(), ensure_ascii=False, indent=2) + "\n")
            result = dumps(linked.require(), format=args.format)
        elif args.command == "estimate":
            ledger = estimate_resources(program, require_closed=not args.allow_open)
            ledger_report: dict[str, object] = ledger.to_dict()
            if args.gate_times:
                tables = json.loads(args.gate_times.read_text())
                if not isinstance(tables, dict) or not {"atoms"} <= set(tables) or not set(tables) <= {
                    "atoms", "qram_queries", "qram_writes", "rotations",
                }:
                    raise ValueError(
                        "--gate-times must be a JSON object with an 'atoms' table and optional "
                        "'qram_queries', 'qram_writes' and 'rotations' tables"
                    )
                ledger_report["wall_time"] = ledger.wall_time(
                    tables["atoms"],
                    qram_query_times=tables.get("qram_queries"),
                    qram_write_times=tables.get("qram_writes"),
                    rotation_times=tables.get("rotations"),
                )
            result = json.dumps(ledger_report, ensure_ascii=False, indent=2) + "\n"
        elif args.command == "canonicalize":
            result = dumps(program, format=args.format)
        elif args.command == "optimize":
            budget = args.max_operator_error if args.max_operator_error is not None else "0"
            candidate = optimize(program, max_operator_error=budget)
            result = dumps(candidate.program, format=args.format)
            if verifier is not None:
                verified = verifier.verify_optimization(
                    program,
                    loads(result),
                    max_operator_error=budget,
                    phase_cutoff=candidate.phase_cutoff,
                )
                if verified.operator_bound != candidate.phase_charge:
                    raise ValueError("optimizer and verifier disagree on phase accounting")
                _record_verification(verified, args.report)
        elif args.command == "emit":
            from oracq.infrastructure.backends.basis import export_toffoli_u3_cz

            exporter = export_toffoli_u3_cz if args.basis == "toffoli-u3-cz" else export_originir
            result = exporter(program).text
            if verifier is not None:
                if args.mir_input:
                    from oracq.algorithms.common.arithmetic import FixedFormat

                    checked = verifier.verify_lowering(
                        args.mir_input.read_text(encoding="utf-8"),
                        program,
                        fmt=FixedFormat(args.width, args.fraction),
                        max_error=args.max_error,
                        domain=domain,
                        originir=result,
                    )
                else:
                    checked = verifier.verify_originir(program, result)
                _record_verification(checked, args.report)
        else:
            memory = load_qram_yaml(args.memory) if args.memory else None
            if hybrid:
                if args.backend != "reference" or args.native_arithmetic:
                    raise ValueError("RIR 0.2 requires the reference backend")
                if args.shots is None:
                    law = simulate_hybrid(program, memory).distribution()
                    rows = [{"values": key, "probability": p} for key, p in law.items()]
                    payload = {"outputs": program.outputs, "distribution": rows}
                else:
                    samples = sample_hybrid(program, args.shots, memory, seed=args.seed)
                    counts = [{"values": key, "count": n} for key, n in samples.items()]
                    payload = {"outputs": program.outputs, "shots": args.shots, "counts": counts}
                result = json.dumps(payload, indent=2) + "\n"
            elif args.backend == "originir":
                vector = run_originir(program, memory)
                amplitudes = {
                    str(i): [complex(v).real, complex(v).imag]
                    for i, v in enumerate(vector)
                    if abs(v) > 1e-14
                }
                result = (
                    json.dumps(
                        {"basis": "qubit_index_lsb_first", "amplitudes": amplitudes}, indent=2
                    )
                    + "\n"
                )
            else:
                runner = simulate if args.backend == "reference" else run_pysparq
                options: dict[str, object]
                report: dict[str, int | list[str] | str]
                options, report = {}, {}
                if args.native_arithmetic:
                    if args.backend != "pysparq":
                        raise ValueError("--native-arithmetic requires --backend pysparq")
                    from oracq.algorithms.common.arithmetic import arithmetic_native_registry

                    options = {
                        "native_registry": arithmetic_native_registry(
                            program, cache_dir=args.native_cache
                        ),
                        "report": report,
                    }
                # runner is chosen dynamically by backend; **options is a heterogeneous keyword pack that cannot be statically verified.
                state = runner(program, memory, **options)  # type: ignore[arg-type]
                result = (
                    json.dumps(
                        {
                            "execution": report,
                            "registers": [r.name for r in state.registers],
                            "amplitudes": [
                                {"values": list(key), "real": value.real, "imag": value.imag}
                                for key, value in sorted(state.amplitudes.items())
                            ],
                        },
                        indent=2,
                    )
                    + "\n"
                )
        if args.output:
            args.output.write_text(result)
        else:
            print(result, end="")
    except (ValueError, OSError) as exc:
        parser.exit(2, f"oracq: {exc}\n")


if __name__ == "__main__":
    main()
