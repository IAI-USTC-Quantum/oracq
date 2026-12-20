"""Translation contracts and independent witnesses with only the standard library."""

from __future__ import annotations

import json
import math
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

from oracq import (
    Adjoint,
    Bits,
    Builder,
    Call,
    Circuit,
    CompilerVerifier,
    Control,
    FixedFormat,
    Primitive,
    Repeat,
    ValidationError,
    circuit,
    compile_function,
    dumps,
    loads,
    optimize,
    simulate,
)
from oracq.algorithms.common.fourier import qft
from oracq.infrastructure.verification import _check_math_report


def distance(a, b):
    return math.sqrt(sum(abs(a.get(key, 0) - b.get(key, 0)) ** 2 for key in a.keys() | b.keys()))


class OptimizationTests(unittest.TestCase):
    def test_exact_and_unchanged_interface(self):
        b = Builder("cleanup", {"x": Bits(2)}, attributes={"purpose": "test"})
        b.h(b["x"][0])
        b.x(b["x"][1])
        b.x(b["x"][1])
        b.h(b["x"][0])
        b.ry(b["x"][0], 0.4)
        with b.adjoint():
            b.ry(b["x"][0], 0.4)
        with b.adjoint(), b.adjoint():
            b.h(b["x"][0])
        with b.repeat(0):
            b.x(b["x"][0])
        with b.repeat(1):
            b.xor(b["x"][0], b["x"][1])
        with b.control(b["x"][1]):
            b.gate("phase", b["x"][0], 0)
        original = b.finish().program()
        before = dumps(original)
        result = optimize(original)
        self.assertEqual(dumps(original), before)
        self.assertEqual(result.phase_charge, 0)
        self.assertIsNone(result.verification)
        self.assertEqual(result.program.main.registers, original.main.registers)
        self.assertEqual(result.program.main.attributes, original.main.attributes)
        self.assertEqual([op.op for op in result.program.main.body], ["h", "xor"])
        for i in range(4):
            expected = simulate(original, initial={"x": i})
            actual = result.circuit.simulate(initial={"x": i})
            self.assertLess(distance(actual.amplitudes, expected.amplitudes), 1e-12)
        self.assertEqual(loads(dumps(result.program)), result.program)

    def test_controlled_global_phase_is_charged(self):
        b = Builder("relative_phase", {"q": Bits(1)})
        b.h(b["q"])
        with b.control(b["q"]):
            b.global_phase(-0.125)
        source = b.finish().program()
        self.assertEqual(optimize(source, max_operator_error="1/9").program, source)
        result = optimize(source, max_operator_error=Fraction(1, 8))
        self.assertEqual(result.phase_charge, Fraction(1, 8))
        self.assertEqual(result.dropped_phases, 1)
        self.assertEqual(len(result.program.main.body), 1)
        delta = distance(simulate(source).amplitudes, simulate(result.program).amplitudes)
        self.assertGreater(delta, 0.08)
        self.assertLess(delta, result.phase_charge)

    def test_shared_module_and_broadcast_accounting(self):
        child = Builder("child", {"x": Bits(2)})
        child.gate("phase", child["x"], 0.125)
        child.global_phase(-0.0625)
        op = child.finish()
        root = Builder("multiple", {"q": Bits(3)})
        with root.repeat(3), root.control(root["q"][2]):
            root.call(op, x=root["q"][:2])
        with root.adjoint():
            root.call(op, x=root["q"][:2])
        source = root.finish().program()
        self.assertEqual(optimize(source, max_operator_error="0.249").program, source)
        partial = optimize(source, max_operator_error="1/4")
        self.assertEqual(partial.phase_charge, Fraction(1, 4))
        self.assertEqual(partial.dropped_phases, 4)
        self.assertEqual(len(partial.program.module_map["child"].body), 1)
        full = optimize(source, max_operator_error="5/4")
        self.assertEqual(full.phase_charge, Fraction(5, 4))
        self.assertEqual(full.dropped_phases, 12)
        self.assertFalse(full.program.module_map["child"].body)
        loop, adjoint = full.program.main.body
        self.assertIsInstance(loop, Repeat)
        self.assertIsInstance(loop.body[0], Control)
        self.assertIsInstance(adjoint, Adjoint)
        self.assertIsInstance(adjoint.body[0], Call)
        for i in range(8):
            expected = simulate(source, initial={"q": i}).amplitudes
            actual = simulate(partial.program, initial={"q": i}).amplitudes
            self.assertLessEqual(distance(expected, actual), partial.phase_charge)

    def test_billion_rounds_do_not_expand(self):
        b = Builder("wide", {"q": Bits(1000)})
        with b.repeat(10**9), b.control(b["q"][0]):
            b.gate("phase", b["q"][1:], 1e-16)
        source = b.finish().program()
        limit = Fraction(999, 10**7)
        self.assertEqual(
            optimize(source, max_operator_error=limit - Fraction(1, 10**10)).program, source
        )
        result = optimize(source, max_operator_error=limit)
        self.assertEqual(result.phase_charge, limit)
        self.assertEqual(result.dropped_phases, 999 * 10**9)
        self.assertEqual(result.program.main.body, ())

    def test_qft_against_each_basis_column(self):
        original = qft(5).program()
        result = optimize(original, max_operator_error="1/4")
        self.assertEqual(result.dropped_phases, 1)
        self.assertEqual(result.phase_charge, Fraction(str(math.pi / 16)))
        for x in range(32):
            before = simulate(original, initial={"target": x})
            after = simulate(result.program, initial={"target": x})
            self.assertLess(distance(before.amplitudes, after.amplitudes), result.phase_charge)

    def test_object_api_and_nonadjacent_gates(self):
        @circuit(x=Bits(1))
        def demo(x):
            x.x()
            x.h()
            x.x()
            x.z()
            x.z()

        result = demo.optimize()
        self.assertIsInstance(result.circuit, Circuit)
        self.assertEqual(result.program.main.body, demo.program().main.body[:3])
        self.assertTrue(all(isinstance(node, Primitive) for node in result.program.main.body))

    def test_no_implicit_approximation_or_unsupported_rewrites(self):
        b = Builder("unknown", {"x": Bits(1)})
        b.rz(b["x"], 0.01)
        with self.assertRaisesRegex(ValidationError, "unsupported optimization primitive"):
            optimize(b.finish().program(), max_operator_error="1/10")
        b = Builder("local_workspace", {"x": Bits(1)})
        b.local("work", Bits(1))
        with self.assertRaisesRegex(ValidationError, "locals"):
            optimize(b.finish().program())
        for invalid in (True, -1, "1/0", "nan", 0.2, "0.1x"):
            with self.subTest(value=invalid), self.assertRaises(ValidationError):
                optimize(qft(2).program(), max_operator_error=invalid)


class VerificationBoundaryTests(unittest.TestCase):
    def setUp(self):
        self.compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
        self.missing = CompilerVerifier("no-such-verifier-in-test")

    def test_bad_options_do_not_fall_back_to_unchecked_code(self):
        for opts in (
            {"domain": {"x": (-1, 1)}},
            {"max_error": True},
            {"max_error": "1/0"},
            {"max_error": "1/8", "domain": {"x": (1, -1)}},
            {"max_error": "1/8", "domain": {"x": ["0"]}},
        ):
            with self.subTest(options=opts), self.assertRaises(ValidationError):
                self.compiled.verify(self.missing, **opts)
        with self.assertRaisesRegex(ValidationError, "cannot complete check-math-lowering"):
            self.compiled.verify(self.missing)
        with self.assertRaisesRegex(ValidationError, "cannot complete check-optimization"):
            optimize(qft(2).program(), verifier=self.missing)
        with self.assertRaisesRegex(ValidationError, "timeout"):
            self.compiled.verify(CompilerVerifier(sys.executable, timeout=0))

    def test_malformed_evidence_is_never_accepted(self):
        target = self.compiled.program()
        budget = Fraction(1, 8)
        fields = {
            "verified": True,
            "version": "0.1",
            "mode": "math-lowering",
            "equivalence": "fixed-point-xor-matrix",
            "entry": target.entry,
            "input_bits": 4,
            "public_wires": 10,
            "definitions": 2,
            "peak_local_wires": 1,
            "checked_inputs": 16,
            "flagged_inputs": 0,
            "accuracy": {
                "budget": [1, 8],
                "maximum": [1, 8],
                "checked_inputs": 16,
                "metric": "grid-max-absolute",
                "witness": [[1, 4]],
            },
        }
        for changes in (
            {"verified": False},
            {"entry": "another"},
            {"checked_inputs": 15},
            {"accuracy": None},
            {"accuracy": {**fields["accuracy"], "budget": [1, 7]}},
            {"accuracy": {**fields["accuracy"], "maximum": [1, 7]}},
            {"accuracy": {**fields["accuracy"], "checked_inputs": 0}},
            {"accuracy": {**fields["accuracy"], "maximum": [True, 8]}},
        ):
            with self.subTest(changes=changes), self.assertRaises(ValidationError):
                _check_math_report({**fields, **changes}, target, 4, budget)

    def test_cli_verification_rejection_does_not_publish_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            source = folder / "f.py"
            source.write_text("def f(x): return x * 0.5\n", encoding="utf-8")
            output = folder / "target.json"
            output.write_text("previous output", encoding="utf-8")
            mir = folder / "f.mir.json"
            report = folder / "report.json"
            common = [
                sys.executable,
                "-m",
                "oracq",
                "compile-function",
                str(source),
                "--width",
                "4",
                "--fraction",
                "2",
                "-o",
                str(output),
                "--mir-output",
                str(mir),
            ]
            for opts in (
                ["--max-error", "1/8"],
                ["--verify-with", str(folder / "missing"), "--report", str(report)],
                ["--verify-with", str(folder / "missing"), "--report", str(output)],
                [
                    "--verify-with",
                    str(folder / "missing"),
                    "--max-error",
                    "1/8",
                    "--domain",
                    json.dumps({"x": [0]}),
                ],
            ):
                r = subprocess.run([*common, *opts], capture_output=True, text=True, check=False)
                self.assertEqual(r.returncode, 2, r.stderr)
                self.assertFalse(r.stdout)
                self.assertFalse(mir.exists())
                self.assertFalse(report.exists())
                self.assertEqual(output.read_text(encoding="utf-8"), "previous output")


if __name__ == "__main__":
    unittest.main()
