"""Exercise the scoped linking, arithmetic and optional measurement contracts."""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from fractions import Fraction
from functools import partial
from pathlib import Path

from oracq import (
    Binding,
    Bits,
    Builder,
    CompilerVerifier,
    FixedFormat,
    bind_with_report,
    block_encoding,
    compile_function,
    dumps,
    verifier_program,
)
from oracq.algorithms.common.hamiltonian import (
    PauliHamiltonian,
    hamiltonian_simulation,
    taylor_hamiltonian,
    trotter_hamsim,
)
from oracq.algorithms.common.prepare_select import select_pauli
from oracq.algorithms.input_model.oracles import (
    abstract_database,
    annotate,
    basis_state,
    declare,
    qram_database,
)
from oracq.algorithms.qode.lchs import QuadraturePlan
from oracq.algorithms.qode.ode import QODEProblem, linear_qode
from oracq.infrastructure.cleanup import StinespringWitness, bind_measurement_cleanup
from oracq.infrastructure.mathfunc import MathConfig


def check(executable: Path, command: str, *documents: str, accept: bool = True) -> None:
    with tempfile.TemporaryDirectory() as directory:
        files = []
        for i, doc in enumerate(documents):
            path = Path(directory) / f"input{i}.json"
            path.write_text(doc)
            files.append(path)
        proc = subprocess.run(
            [executable, command, *files], capture_output=True, text=True, timeout=300
        )
        if accept:
            if proc.returncode:
                raise RuntimeError(f"{command} failed: {proc.stderr}")
            report = json.loads(proc.stdout)
            if not isinstance(report, dict) or report.get("verified", True) is not True:
                raise RuntimeError(f"{command} returned an invalid report")
            if command == "check-source" and report.get("verified") is not True:
                raise RuntimeError("missing source certificate")
        elif proc.returncode != 1:
            raise RuntimeError(f"{command} did not reject the negative control")
        print(command, "accepted" if accept else "rejected as expected")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-with", type=Path, required=True)
    parser.add_argument("--compiler", action="store_true")
    parser.add_argument("--cleanup", action="store_true")
    parser.add_argument("--extended-math", action="store_true")
    args = parser.parse_args()
    exe = args.verify_with.resolve()
    h = PauliHamiltonian(((0.3, "YX"), (0.15, "ZZ"), (0.55, "IZ")))
    for op in (
        select_pauli(h),
        trotter_hamsim(h.terms, 0.75, steps=3),
        hamiltonian_simulation(h, 0.75, steps=3).operation,
    ):
        check(exe, "check-source", dumps(verifier_program(op.program()), format="json"))
    b = Builder("Diagonal", {"target": Bits(1), "signal": Bits(1)})
    slot = abstract_database("Lookup", 1, 1)
    b.call(slot.operation, address=b["target"], data=b["signal"])
    # G = -diag(1,0) at the supplied snapshot.
    b.global_phase(3.141592653589793)
    be = block_encoding(b.finish())
    evo = linear_qode(
        "lchs",
        plan=QuadraturePlan((1.0,), (1.0,)),
        hamiltonian_function=partial(taylor_hamiltonian, degree=1),
    )
    state = evo.solve(QODEProblem(be, basis_state(1), dissipative=True), 0.1)
    source = verifier_program(state.operation.program())
    result = bind_with_report(
        source, {"Lookup": Binding(qram_database(1, 1).operation, {"table": "data"})}
    )
    if result.snapshot_image({"data": {1: 1}}) != {"data": [0, 1]}:
        raise RuntimeError("unexpected snapshot")
    pair = (dumps(source, format="json"), dumps(result.require(), format="json"))
    check(exe, "check-scoped-link", *pair, json.dumps(result.report.scoped_capture_plan))
    check(exe, "check-scoped-link", *pair, "{}", accept=False)
    if args.compiler:
        f = compile_function(
            "def square(x):\n    return x*x\n", inputs={"x": "real"}, fmt=FixedFormat(4, 1)
        )
        report = f.verify(CompilerVerifier(exe), max_error="1/4", domain={"x": (-1, 1)})
        print("verified maximum error", report.maximum_error)
    if args.extended_math:
        verifier = CompilerVerifier(exe, timeout=600)
        guarded = compile_function(
            "def scale(x, ratio): return x*ratio",
            inputs={"x": "real"},
            constants={"ratio": Fraction(1, 3)},
            fmt=FixedFormat(4, 2),
            config=MathConfig(guard_bits=2),
        )
        print("guarded rational", guarded.verify(verifier, max_error="1/3").maximum_error)
        for source, kind in (
            ("import math\ndef f(x): return math.sqrt(x)", "real"),
            ("def f(x): return (1/x)**0", "real"),
            ("def f(x): return x*0.5+1j", "complex"),
            ("import cmath\ndef f(x): return cmath.sqrt(x)", "complex"),
        ):
            op = compile_function(
                source, inputs={"x": kind}, fmt=FixedFormat(3, 1), config=MathConfig(guard_bits=1)
            )
            print(kind, source.splitlines()[-1], op.verify(verifier).evidence["checked_inputs"])
    if args.cleanup:
        b = Builder("Compute", {"data": Bits(2), "work": Bits(2)})
        b.xor(b["data"][0], b["work"][0])
        with b.control(b["data"]):
            b.x(b["work"][1])
        op = b.finish()
        caller = Builder("Caller", {"data": Bits(2)})
        oracle = declare("Slot", {"data": Bits(2)})
        caller.h(caller["data"])
        caller.call(oracle, data=caller["data"])
        caller.h(caller["data"])
        program = caller.finish().program()
        provider = Builder("Provider", {"data": Bits(2)})
        provider.z(provider["data"][0])
        binding = bind_measurement_cleanup(
            program, "Slot", annotate(provider.finish(), "unitary"), op
        )
        check(
            exe,
            "check-scoped-link",
            dumps(program, format="json"),
            dumps(binding.link.require(), format="json"),
            json.dumps(binding.link.report.scoped_capture_plan),
        )
        check(exe, "check-hybrid", dumps(binding.hybrid, format="json"))
        rir = dumps(op.program(), format="json")
        check(exe, "check-measurement-cleanup", rir, json.dumps(binding.phase_contract()))
        check(
            exe,
            "check-measurement-cleanup",
            rir,
            json.dumps({"inputs": 2, "polynomials": [[1], [2]]}),
            accept=False,
        )
        tail = {"tail_mass": [1, 100], "good_distance_squared": [0, 1], "budget": [1, 10]}
        check(exe, "check-tail-bound", json.dumps(tail))
        check(exe, "check-tail-bound", json.dumps({**tail, "budget": [1, 11]}), accept=False)
        z, o = Fraction(0), Fraction(1)
        a, b, c = (o, z, z), (z, o, z), (z, z, o)
        witness = StinespringWitness(
            (a, b), (a, c), (Fraction(99, 100), Fraction(1, 100)), z, Fraction(1, 10)
        )
        check(exe, "check-tail-bound", witness.dumps())
        forged = json.loads(witness.dumps())
        forged["tail_mass"] = [0, 1]
        check(exe, "check-tail-bound", json.dumps(forged), accept=False)


if __name__ == "__main__":
    main()
