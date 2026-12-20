"""Behavioral and negative witnesses for live and independently sampled RIR control."""

import json
import math
import subprocess
import sys
import tempfile
import unittest
from dataclasses import replace
from decimal import Decimal, Inexact, localcontext
from pathlib import Path

from oracq import (
    HYBRID_VERSION,
    QRAM,
    Bits,
    Builder,
    Classical,
    If,
    Measure,
    Operation,
    Sample,
    ValidationError,
    bind,
    capabilities,
    compile_qram,
    declare,
    dumps,
    estimate_resources,
    export_originir,
    export_strict,
    fuse,
    loads,
    quantikz,
    run_originir,
    run_pysparq,
    run_pysparq_rir,
    sample_hybrid,
    simulate,
    simulate_hybrid,
    unresolved,
    validate,
)
from oracq.algorithms.qec.error_correction import repetition_encode
from oracq.infrastructure.execution import events, expanded_steps


def coin():
    b = Builder("coin", {"x": Bits(1)})
    b.h(b["x"])
    return b.finish()


def bell():
    b = Builder("bell", {"q": Bits(2)})
    b.h(b["q"][0])
    b.xor(b["q"][0], b["q"][1])
    b.measure(b["q"][0], "a", reset=True)
    with b.if_equal("a"):
        b.x(b["q"][1])
    b.measure(b["q"], "out")
    return b.finish_hybrid("a", "out")


class HybridTests(unittest.TestCase):
    def law(self, program, expected, memory=None):
        for fmt in ("yaml", "json"):
            with self.subTest(format=fmt):
                encoded = dumps(program, format=fmt)
                decoded = loads(encoded)
                self.assertEqual(decoded, program)
                self.assertEqual(dumps(decoded, format=fmt), encoded)
                result = simulate_hybrid(decoded, memory)
                actual = result.distribution()
                self.assertEqual(set(actual), set(expected))
                for key in expected:
                    self.assertAlmostEqual(actual[key], expected[key], places=12)
                for branch in result.branches:
                    self.assertAlmostEqual(
                        sum(abs(z) ** 2 for z in branch.state.amplitudes.values()), 1
                    )
        return result

    def test_bell_feedback_and_reset(self):
        result = self.law(bell(), {(0, 0): 0.5, (1, 0): 0.5})
        for branch in result.branches:
            self.assertEqual(set(branch.state.amplitudes), {(0,)})

    def test_live_read_is_repeatable_and_destroys_interference(self):
        b = Builder("dephase", {"q": Bits(1)})
        b.h(b["q"])
        b.measure(b["q"], "first")
        b.measure(b["q"], "again")
        b.h(b["q"])
        b.measure(b["q"], "last")
        self.law(
            b.finish_hybrid("first", "again", "last"),
            {(i, i, j): 0.25 for i in range(2) for j in range(2)},
        )

    def test_indistinguishable_outputs_do_not_recombine_amplitudes(self):
        b = Builder("mixture", {"q": Bits(1)})
        b.h(b["q"])
        b.measure(b["q"], "lost")
        b.classical("lost", "copy", 0)
        b.h(b["q"])
        result = self.law(b.finish_hybrid("lost"), {(0,): 1})
        self.assertEqual(len(result.branches), 2)
        self.assertGreater(result.branches[0].state.amplitudes[(1,)].real, 0)
        self.assertLess(result.branches[1].state.amplitudes[(1,)].real, 0)

    def test_only_measured_bits_lose_coherence_and_view_order_is_preserved(self):
        b = Builder("views", {"a": Bits(2), "b": Bits(1)})
        b.x(b["a"][0])
        b.h(b["a"][1])
        b.h(b["b"])
        b.measure(fuse(b["b"], b["a"][0]), "pair", reset=True)
        b.h(b["a"][1])
        b.measure(fuse(b["a"], b["b"]), "rest")
        self.law(b.finish_hybrid("pair", "rest"), {(2, 0): 0.5, (3, 0): 0.5})

    def test_fresh_raw_samples_are_independent_of_live_state_and_each_other(self):
        b = Builder("fresh", {"x": Bits(1)})
        b.h(b["x"])
        op = coin()
        b.sample(op, "x", "a")
        b.sample(op, "x", "b")
        b.h(b["x"])
        b.measure(b["x"], "live")
        p = b.finish_hybrid("live", "a", "b")
        self.assertEqual(len(p.modules), 2)
        self.law(p, {(0, i, j): 0.25 for i in range(2) for j in range(2)})

    def test_count_mode_and_phase_feedback(self):
        c = Builder("pair", {"bits": Bits(2)})
        c.h(c["bits"])
        b = Builder("vote", {"q": Bits(1)})
        b.classical("threshold", "add", 1, 1)
        b.h(b["q"])
        b.sample(c.finish(), "bits", "hits", shots=3, value=3)
        b.classical("pick", "ge", "hits", "threshold")
        with b.if_equal("pick"):
            b.z(b["q"])
        b.h(b["q"])
        b.measure(b["q"], "vote")
        p = b.finish_hybrid("hits", "vote")
        expected = {(k, int(k >= 2)): v / 64 for k, v in enumerate((27, 27, 9, 1))}
        result = self.law(p, expected)
        self.assertAlmostEqual(result.probability({"vote": 1}), 5 / 32)
        self.assertAlmostEqual(result.probability({"hits": 3}, given={"vote": 1}), 1 / 10)
        self.assertEqual(result.probability({"vote": 0}, given={"vote": 1}), 0)
        with self.assertRaisesRegex(ValidationError, "zero-probability"):
            result.probability({"vote": 0}, given={"hits": 4})
        for invalid in ({}, {"threshold": 2}, {"vote": True}, {"hits": -1}):
            with self.assertRaises(ValidationError):
                result.probability(invalid)
        counts = sample_hybrid(p, 2000, seed=122)
        self.assertEqual(counts, sample_hybrid(p, 2000, seed=122))
        self.assertEqual(sum(counts.values()), 2000)
        self.assertEqual(set(counts), set(expected))
        for key, weight in expected.items():
            self.assertLess(abs(counts[key] / 2000 - weight), 0.04)

    def test_large_sample_and_deterministic_counts(self):
        b = Builder("statistics", {"q": Bits(1)})
        b.sample(coin(), "x", "hits", value=1, shots=2048)
        b.classical("tail", "ge", "hits", 1024)
        p = b.finish_hybrid("tail")
        self.assertAlmostEqual(
            simulate_hybrid(p).distribution()[(1,)], 0.5 + math.comb(2048, 1024) / 2**2049
        )
        with self.assertRaisesRegex(ValidationError, "branch budget"):
            simulate_hybrid(p, max_branches=32)
        self.assertEqual(sum(sample_hybrid(p, 3, seed=1).values()), 3)
        b = Builder("fixed", {"q": Bits(1)})
        op = Builder("zero", {"z": Bits(1)}).finish()
        b.sample(op, "z", "none", value=1, shots=7)
        b.sample(op, "z", "all", value=0, shots=7)
        self.law(b.finish_hybrid("none", "all"), {(0, 7): 1})

    def test_conditioning_on_a_rare_count_preserves_relative_weights(self):
        b = Builder("rare_vote", {"q": Bits(1)})
        b.sample(coin(), "x", "hits", shots=2048, value=1)
        b.classical("rare", "lt", "hits", 2)
        with b.if_equal("rare"):
            b.h(b["q"])
        b.measure(b["q"], "flag")
        program = b.finish_hybrid("hits", "rare", "flag")
        with localcontext() as caller:
            caller.prec = 6
            caller.traps[Inexact] = True
            result = simulate_hybrid(program)
            tail = result.probability_decimal({"hits": 0})
        # Both conditioning masses round to zero in binary64. Their exact ratio
        # is 1 to 2048, and a subsequent fair observation must split both.
        self.assertEqual(len(result.branches), 2051)
        self.assertLess(abs(tail * 2**2048 - 1), Decimal("1e-14"))
        self.assertEqual(result.probability({"hits": 0}), 0.0)
        self.assertAlmostEqual(result.probability({"flag": 1}, given={"hits": 0}), 0.5)
        self.assertAlmostEqual(result.probability({"hits": 0}, given={"rare": 1}), 1 / 2049)
        with self.assertRaisesRegex(ValidationError, "zero-probability"):
            result.probability({"flag": 0}, given={"hits": 2049})

    def test_bounded_retry_checks_condition_once_and_retains_exhaustion(self):
        b = Builder("bounded", {"q": Bits(1)})
        b.classical("done", "copy", 0)
        b.classical("used", "copy", 0)
        with b.repeat(3):
            with b.if_equal("done", 0):
                b.h(b["q"])
                b.measure(b["q"], "done", reset=True)
                b.classical("used", "add", "used", 1)
        p = b.finish_hybrid("done", "used")
        self.law(p, {(1, 1): 1 / 2, (1, 2): 1 / 4, (1, 3): 1 / 8, (0, 3): 1 / 8})
        self.assertEqual(dumps(p).count("tag: Measure"), 1)

    def test_classical_preprocessing_and_operators(self):
        b = Builder("classical", {"q": Bits(1)})
        b.classical("seed", "copy", 0b1011)
        b.classical("odd", "parity", "seed")
        with b.if_equal("odd"):
            b.x(b["q"])
        b.measure(b["q"], "value")
        b.classical("n", "popcount", "seed")
        b.classical("m", "and", 6, "seed")
        b.classical("x", "xor", 3, "seed")
        b.classical("o", "or", "seed", 4)
        b.classical("s", "sub", 1, 6)
        b.classical("e", "eq", 1, "value")
        b.classical("less", "lt", "x", "o")
        b.classical("sel", "select", "less", "n", "o")
        b.classical("other", "select", "s", "n", "o")
        self.law(
            b.finish_hybrid("value", "n", "m", "x", "o", "s", "e", "less", "sel", "other"),
            {(1, 3, 2, 8, 15, 0, 1, 1, 3, 15): 1},
        )

    def test_phases_and_conditional_calls_with_clean_locals(self):
        c = Builder("flip", {"x": Bits(1)})
        temp = c.local("temp", Bits(1))
        c.x(temp)
        c.xor(temp, c["x"])
        c.x(temp)
        b = Builder("angle", {"q": Bits(2)})
        b.ry(b["q"][0], math.pi / 3)
        b.measure(b["q"][0], "a")
        with b.if_equal("a"):
            b.call(c.finish(), x=b["q"][1])
        b.measure(b["q"], "out")
        self.law(b.finish_hybrid("out"), {(0,): 0.75, (3,): 0.25})

    def test_private_workspace_cannot_shadow_a_live_register(self):
        phase = Builder("phase", {"x": Bits(1)})
        temp = phase.local("temp", Bits(1))
        phase.xor(phase["x"], temp)
        phase.z(temp)
        phase.xor(phase["x"], temp)

        # The subroutine implements Z by computing and uncomputing a private copy.
        # Renaming either public register must preserve the interference test.
        b = Builder("fresh", {"__local_1": Bits(1), "__local_2": Bits(1)})
        target, flag = b["__local_1"], b["__local_2"]
        b.h(target)
        b.h(flag)
        b.measure(flag, "enabled", reset=True)
        with b.if_equal("enabled"):
            b.call(phase.finish(), x=target)
        b.h(target)
        b.measure(target, "out")
        program = b.finish_hybrid("enabled", "out")
        self.law(program, {(0, 0): 0.5, (1, 1): 0.5})
        self.assertEqual(set(sample_hybrid(program, 64, seed=13)), {(0, 0), (1, 1)})

    def test_measurement_based_recovery_for_each_single_x_error(self):
        for error in range(3):
            b = Builder("correction", {"q": Bits(3), "ref": Bits(1)})
            data, checks = b["q"][0], b["q"][1:]
            b.h(b["ref"])
            b.xor(b["ref"], data)
            encode = repetition_encode()
            b.call(encode, target=data, syndrome=checks)
            b.x(b["q"][error])
            with b.adjoint():
                b.call(encode, target=data, syndrome=checks)
            b.measure(checks, "syndrome", reset=True)
            with b.if_equal("syndrome", 3):
                b.x(data)
            b.xor(b["ref"], data)
            b.h(b["ref"])
            b.measure(fuse(b["q"], b["ref"]), "decoded")
            p = b.finish_hybrid("syndrome", "decoded")
            self.law(p, {((3, 1, 2)[error], 0): 1})
            if error == 0:
                # Omitting the physical correction must flip the low test bit.
                broken = replace(
                    p.main, body=tuple(n for n in p.main.body if not isinstance(n, If))
                )
                self.law(replace(p, modules=(broken, *p.modules[1:])), {(3, 1): 1})

    def test_slot_binding_tracks_sampling_and_conditional_calls(self):
        op = declare("oracle", {"q": Bits(2)})
        b = Builder("consumer", {"x": Bits(2)})
        b.sample(op, "q", "raw")
        with b.if_equal("raw", 2):
            b.call(op, q=b["x"])
        b.measure(b["x"], "after")
        opened = b.finish_hybrid("raw", "after")
        self.assertEqual([r.name for r in unresolved(opened)], ["oracle"])
        with self.assertRaisesRegex(ValidationError, "unbound oracle"):
            simulate_hybrid(opened)
        impl = Builder("read", {"q": Bits(2)}, {"mem": QRAM(1, 1)})
        impl.qram("mem", impl["q"][0], impl["q"][1])
        from oracq.algorithms.input_model.oracles import annotate

        linked = bind(loads(dumps(opened)), {"oracle": annotate(impl.finish(), "unitary")})
        self.assertEqual(linked.version, HYBRID_VERSION)
        self.assertFalse(unresolved(linked))
        self.law(linked, {(2, 2): 1}, {"oracle__mem": [1, 0]})
        self.law(linked, {(0, 0): 1}, {"oracle__mem": [0, 0]})

    def test_advancing_existing_calls_on_live_superpositions(self):
        c = Builder("observe", {"x": Bits(1)})
        c.h(c["x"])
        b = Builder("live", {"q": Bits(2)})
        b.h(b["q"])
        b.measure(b["q"][0], "record")
        b.call(c.finish(), x=b["q"][1])
        b.measure(b["q"][1], "other")
        self.law(b.finish_hybrid("other"), {(0,): 1})


class HybridBoundaryTests(unittest.TestCase):
    def test_static_contracts_fail_closed(self):
        p = bell()
        self.assertEqual(capabilities(p), {"supports_adjoint": False, "supports_controlled": False})
        for fn in (
            simulate,
            Operation.from_program,
            export_originir,
            export_strict,
            estimate_resources,
            run_originir,
            run_pysparq,
            run_pysparq_rir,
            quantikz,
            expanded_steps,
            lambda p: list(events(p)),
            compile_qram,
        ):
            with self.subTest(boundary=fn), self.assertRaisesRegex(ValidationError, "static RIR"):
                fn(p)
        with self.assertRaisesRegex(ValidationError, "requires RIR 0.2"):
            simulate_hybrid(coin().program())
        b = Builder("hybrid", {"x": Bits(1)})
        b.measure(b["x"], "r")
        with self.assertRaisesRegex(ValidationError, "hybrid entry"):
            b.finish()

    def test_malformed_effects_and_output_definiteness(self):
        q = Builder("x", {"q": Bits(2)})["q"]
        for node in (
            Measure(q[:0], "v"),
            Measure(q, "q"),
            Measure(q, "v", 1),
            Measure(q, "bad id"),
            Classical("v", "eval", (1,)),
            Classical("v", "add", (1,)),
            Classical("v", "copy", (True,)),
            Classical("v", "copy", (-1,)),
            Classical("v", "copy", ("v",)),
            If("absent", 0, ()),
            Sample("missing", q, "v"),
        ):
            with self.subTest(node=node), self.assertRaises(ValidationError):
                b = Builder("x", {"q": Bits(2)})
                b.emit(node)
                b.finish_hybrid("v")
        for scope in ("if", "repeat", "control", "adjoint"):
            b = Builder("x", {"q": Bits(2)})
            b.classical("a", "copy", 0)
            blocks = {
                "if": b.if_equal("a", 0),
                "repeat": b.repeat(0),
                "control": b.control(b["q"][0]),
                "adjoint": b.adjoint(),
            }
            with blocks[scope]:
                b.measure(b["q"][1], "v")
            with self.subTest(scope=scope), self.assertRaises(ValidationError):
                b.finish_hybrid("v")
        for outputs in ((), ("a", "a"), ("missing",)):
            with self.subTest(outputs=outputs), self.assertRaises(ValidationError):
                b = Builder("bad", {"q": Bits(1)})
                b.classical("a", "copy", 1)
                b.finish_hybrid(*outputs)

    def test_sampler_scope_bounds_and_read_only_memory(self):
        for shots, value in ((True, 1), (0, 1), (1, True), (2, None), (1, 2), (2**63, 1)):
            b = Builder("main", {"q": Bits(1)})
            b.sample(coin(), "x", "raw", shots=shots, value=value)
            with self.assertRaises(ValidationError):
                b.finish_hybrid("raw")
        b = Builder("main", {"q": Bits(1)})
        b.sample(coin(), b["q"], "raw")
        with self.assertRaisesRegex(ValidationError, "unknown register"):
            b.finish_hybrid("raw")
        b = Builder("write", {"q": Bits(2)}, {"bank": QRAM(1, 1)})
        b.store("bank", b["q"][0], b["q"][1])
        c = Builder("main", {"t": Bits(1)}, {"data": QRAM(1, 1)})
        c.sample(b.finish(), "q", "v", resources={"bank": "data"})
        with self.assertRaisesRegex(ValidationError, "read-only"):
            c.finish_hybrid("v")

    def test_signature_tags_are_not_interchangeable(self):
        b = Builder("banked", {"q": Bits(1)}, {"bank": QRAM(1, 1)})
        b.measure(b["q"], "bit")
        raw = dumps(b.finish_hybrid("bit"), format="json")
        for field, wrong in (("registers", "Resource"), ("resources", "Register")):
            with self.subTest(field=field), self.assertRaises(ValidationError):
                data = json.loads(raw)
                data["modules"][0][field][0]["tag"] = wrong
                loads(json.dumps(data))

    def test_sampler_call_depth_is_independent_of_definition_order(self):
        source = coin()
        wrapper = Builder("wrapper", {"x": Bits(1)})
        wrapper.call(source, x=wrapper["x"])
        b = Builder("main", {"q": Bits(1)})
        b.sample(wrapper.finish(), "x", "raw")
        p = b.finish_hybrid("raw")
        template = p.module_map["wrapper"]
        chain = [source.module]
        for i in range(1, 128):
            link = replace(template.body[0], module=chain[-1].name)
            chain.append(replace(template, name=f"m{i}", body=(link,)))
        for depth in (127, 128):
            sample = replace(p.main.body[0], module=chain[depth - 1].name)
            modules = (*chain[:depth], replace(p.main, body=(sample,)))
            for reverse in (False, True):
                with self.subTest(depth=depth, reverse=reverse):
                    program = replace(p, modules=modules[::-1] if reverse else modules)
                    if depth == 127:
                        validate(program)
                    else:
                        with self.assertRaisesRegex(ValidationError, "call depth"):
                            validate(program)

    def test_limits_and_versions(self):
        p = bell()
        for bad in (
            replace(p, version="0.1"),
            replace(p, outputs=()),
            replace(coin().program(), outputs=("fake",)),
        ):
            with self.assertRaises(ValidationError):
                validate(bad)
        for bound in ({"max_steps": 1}, {"max_branches": 1}, {"max_states": 1}):
            with self.assertRaisesRegex(ValidationError, "budget"):
                simulate_hybrid(p, **bound)
        b = Builder("many", {"q": Bits(1)})
        with b.repeat(2**63 - 1):
            b.measure(b["q"], "flag")
        with self.assertRaisesRegex(ValidationError, "budget"):
            simulate_hybrid(b.finish_hybrid("flag"), max_steps=5)
        self.assertNotIn("outputs", json.loads(dumps(coin().program(), format="json")))
        with self.assertRaises(ValidationError):
            loads(dumps(p, format="json").replace('"version": "0.2"', '"version": "0.1"'))
        with self.assertRaises(ValidationError):
            sample_hybrid(p, True)

    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bell.yaml"
            path.write_text(dumps(bell()), encoding="utf-8")

            def cli(command, *options, success=True):
                p = subprocess.run(
                    [sys.executable, "-m", "oracq", command, str(path), *options],
                    text=True,
                    capture_output=True,
                )
                self.assertEqual(p.returncode, 0 if success else 2, p.stderr)
                return p.stdout if success else p.stderr

            self.assertIn("RIR 0.2", cli("validate"))
            self.assertEqual(json.loads(cli("inspect"))["outputs"], ["a", "out"])
            self.assertEqual(loads(cli("canonicalize", "--format", "json")), bell())
            self.assertEqual(len(json.loads(cli("run"))["distribution"]), 2)
            counts = json.loads(cli("run", "--shots", "32", "--seed", "7"))["counts"]
            self.assertEqual(sum(row["count"] for row in counts), 32)
            self.assertIn("reference backend", cli("run", "--backend", "originir", success=False))
            self.assertIn("static RIR", cli("emit", success=False))
