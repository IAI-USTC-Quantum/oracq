"Validation, backend export and small-scale execution of serialized RIR."

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from oracq import (
    HYBRID_VERSION,
    Binding,
    Operation,
    RegisterState,
    bind_with_report,
    describe_oracle,
    dumps,
    estimate_resources,
    export_originir,
    load_qram_yaml,
    loads,
    run_originir,
    run_pysparq,
    sample_hybrid,
    simulate,
    simulate_hybrid,
    unresolved,
)


def main() -> None:
    """Command-line entry point: validate, inspect, canonicalize, export or execute serialized RIR per subcommand.

    Subcommands include validate, inspect, canonicalize, emit, run, requirements,
    bind, compile-function and gui; input and value errors are uniformly reported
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
    parser.add_argument("--report", type=Path, help="JSON path for the binding diagnostic report")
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
        if args.command == "gui":
            from oracq.applications.studio.server import serve

            if args.input is not None:
                raise ValueError("gui does not take an input path; edit source in the studio")
            serve(port=args.port, open_browser=not args.no_browser)
            return
        if args.input is None:
            parser.error("the input path is required for this command")
        if args.command == "compile-function":
            from oracq.algorithms.common.arithmetic import FixedFormat
            from oracq.infrastructure.mathfunc import Index, MathConfig, compile_function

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
                fmt=FixedFormat(args.width, args.fraction),
                config=MathConfig(degree=args.degree, checkpoint_size=args.checkpoint_size),
                constants=constants,
                inputs=inputs,
            )
            if args.mir_output:
                args.mir_output.write_text(compiled.math_ir.dumps())
            if args.output:
                args.output.write_text(dumps(compiled.program(), format=args.format))
            else:
                print(dumps(compiled.program(), format=args.format), end="")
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
        elif args.command == "emit":
            from oracq.infrastructure.backends.basis import export_toffoli_u3_cz

            exporter = export_toffoli_u3_cz if args.basis == "toffoli-u3-cz" else export_originir
            result = exporter(program).text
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
