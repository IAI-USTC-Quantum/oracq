"""Object fronts must preserve the Builder program, including all block boundaries."""

import inspect
import unittest

from examples import circuit_objects as objects
from examples import hybrid, qram_modules
from oracq import (
    QRAM,
    Binding,
    Bits,
    Builder,
    Circuit,
    UInt,
    ValidationError,
    adjoint,
    bind,
    circuit,
    classical,
    dumps,
    hybrid_entry,
    loads,
    local,
    repeat,
    simulate,
    simulate_hybrid,
    unresolved,
    unsigned_sum,
)
from oracq.algorithms.input_model.oracles import abstract_database, qram_database


class CircuitTests(unittest.TestCase):
    def same_program(self, actual, expected):
        self.assertEqual(actual, expected)
        for fmt in ("yaml", "json"):
            text = dumps(actual, format=fmt)
            self.assertEqual(text, dumps(expected, format=fmt))
            self.assertEqual(loads(text), expected)

    def test_forwarded_banks_and_ordered_ports(self):
        self.same_program(objects.demo.program(), qram_modules.make_program())
        self.assertEqual(
            list(inspect.signature(objects.lookup_2_3).parameters), ["address", "data", "table"]
        )
        state = objects.demo.simulate({"values": [1, 2, 4, 7]})
        self.assertEqual(
            objects.demo.quantikz(name="test"), objects.demo.operation.quantikz(name="test")
        )
        with self.assertRaisesRegex(ValidationError, "expansion budget"):
            objects.demo.simulate({"values": [1, 2, 4, 7]}, max_steps=1)
        with self.assertRaisesRegex(TypeError, "static Operation"):
            Circuit(objects.bell_feedback)
        self.assertEqual(set(state.amplitudes), {(0, 0), (1, 3), (2, 5), (3, 6)})
        for amplitude in state.amplitudes.values():
            self.assertAlmostEqual(amplitude, 0.5)

    def test_interface_display_and_reserved_names(self):
        self.assertEqual(
            repr(objects.demo), "Circuit(demo, address=UInt(2), data=UInt(3), values=QRAM(2, 3))"
        )
        large = Circuit(unsigned_sum(64))
        self.assertEqual(
            repr(large),
            "Circuit(unsigned_sum_64, a=UInt(64), b=UInt(64), out=UInt(64), carry=Bits(1))",
        )
        b = Builder("reserved", {"from": Bits(1), "target": Bits(1)})
        b.xor(b["from"], b["target"])
        copy = Circuit(b.finish())

        @circuit(q=Bits(2))
        def apply_copy(q):
            """Copy the low bit."""
            copy(q[0], target=q[1])

        self.assertEqual(apply_copy.__doc__, "Copy the low bit.")
        self.assertEqual(apply_copy.simulate(initial={"q": 1}).amplitudes, {(3,): 1})

    def test_open_slot_and_late_binding(self):
        oracle = Circuit(abstract_database("lookup", 2, 1).operation)

        @circuit(a=Bits(2), d=Bits(1))
        def query(a, d):
            oracle(address=a, data=d)

        self.assertFalse(query.estimate(require_closed=False).complete)
        program = query.program()
        self.assertEqual([req.name for req in unresolved(program)], ["lookup"])
        bound = bind(program, {"lookup": Binding(qram_database(2, 1).operation, {"table": "data"})})
        result = simulate(bound, {"data": [0, 0, 1, 0]}, initial={"a": 2})
        self.assertEqual(result.amplitudes, {(2, 1): 1})

    def test_specialized_names_and_nested_owners(self):
        def increment(width):
            @circuit(f"increment_{width}", word=UInt(width))
            def inner(word):
                word.add_const(1)

            return inner

        @circuit(x=UInt(2), y=UInt(3))
        def outer(x, y):
            increment(2)(x)
            increment(3)(y)

        self.assertEqual(list(outer.program().module_map), ["increment_2", "increment_3", "outer"])
        self.assertEqual(
            simulate(outer.program(), initial={"x": 3, "y": 3}).amplitudes, {(0, 4): 1}
        )

    def test_arithmetic_operators_cannot_partially_emit(self):
        @circuit(x=UInt(3))
        def leaves_no_gate(x):
            with self.assertRaises(TypeError):
                x += 1
            with self.assertRaises(TypeError):
                x[1:] += 1
            with self.assertRaises(TypeError):
                _ = x + x

        self.assertEqual(leaves_no_gate.program().main.body, ())

    def test_hybrid_record_and_sampling(self):
        self.same_program(objects.bell_feedback, hybrid.bell_feedback())
        self.same_program(objects.sampled_vote, hybrid.sampled_vote())
        feedback = simulate_hybrid(objects.bell_feedback).distribution()
        self.assertEqual(set(feedback), {(0, 0), (1, 0)})
        for p in feedback.values():
            self.assertAlmostEqual(p, 0.5)
        vote = simulate_hybrid(objects.sampled_vote).distribution()
        self.assertAlmostEqual(sum(p for (_, v, _), p in vote.items() if v), 5 / 32)
        self.assertTrue(all(correct == 1 for _, _, correct in vote))
        with self.assertRaises(ValidationError):
            simulate(objects.sampled_vote)

    def test_retained_arithmetic_call(self):
        count = 2**50 + 1
        b = Builder(
            "accumulate",
            {"flag": Bits(1), "a": UInt(4), "b": UInt(4), "out": UInt(4), "carry": Bits(1)},
        )
        op = unsigned_sum(4)
        with b.control(b["flag"]), b.repeat(count), b.adjoint():
            b.call(op, a=b["a"], b=b["b"], out=b["out"], carry=b["carry"])
        obj = objects.conditional_sum(4, count)
        self.same_program(obj.program(), b.finish().program())
        self.assertEqual(
            obj.estimate().toffoli, count * objects.conditional_sum(4, 1).estimate().toffoli
        )
        for repetitions in (0, 1, 2, 3):
            program = objects.conditional_sum(4, repetitions).program()
            for flag in (0, 1):
                state = simulate(
                    program, initial={"flag": flag, "a": 15, "b": 2, "out": 4, "carry": 1}
                )
                bit = flag & repetitions
                self.assertEqual(state.amplitudes, {(flag, 15, 2, 4 ^ bit, 1 ^ bit): 1})

    def test_two_term_fixed_point_inner_product(self):
        # Two fractional-bit inputs give a four-fractional-bit output.
        for flat in (False, True):
            op = objects.dot_pair(3, expanded_sum=flat)
            program = op.program()
            for u, v in ((0, 0), (1, 8), (55, 27), (63, 63), (58, 45)):
                total = (u & 7) * (v & 7) + (u >> 3) * (v >> 3)
                initial = {"u": u, "v": v, "out": 33, "carry": 1}
                state = simulate(program, initial=initial)
                self.assertEqual(state.amplitudes, {(u, v, 33 ^ (total & 63), 1 ^ (total >> 6)): 1})

    def test_slices_masks_and_private_workspace(self):
        @circuit(word=UInt(5), flags=Bits(2))
        def masked(word, flags):
            tmp = local("tmp", Bits(2))
            with flags.control(1):
                word[:2].xor_into(tmp)
                tmp.swap(word[:2])
                word[:2].swap(tmp)
                word[:2].xor_into(tmp)
                with adjoint(), repeat(2):
                    word[0].join(word[3]).reinterpret("uint").add_const(1)

        for flags in range(4):
            for word in (0, 1, 12, 31):
                state = simulate(masked.program(), initial={"word": word, "flags": flags})
                self.assertEqual(state.amplitudes, {(word ^ (8 if flags == 1 else 0), flags): 1})

    def test_parameters_named_like_builder_keywords(self):
        @circuit(operation=Bits(1), resources=Bits(1))
        def special(operation, *, resources):
            operation.xor_into(resources)

        @circuit(q=Bits(2))
        def use(q):
            special(q[0], resources=q[1])

        self.assertEqual(simulate(use.program(), initial={"q": 1}).amplitudes, {(3,): 1})
        with self.assertRaises(TypeError):
            circuit(q=Bits(2))(lambda_for_test(lambda q: special(q[0], q[1])))

    def test_errors_do_not_leak_builder_or_allow_captured_views(self):
        saved = []

        @circuit(q=Bits(1))
        def outer(q):
            saved.append(q)
            with self.assertRaisesRegex(ValidationError, "another circuit"):

                @circuit(q=Bits(1))
                def inner(q):
                    saved[0].x()

            q.x()

        self.assertEqual(simulate(outer.program()).amplitudes, {(1,): 1})
        for fn in (saved[0].h, lambda: outer(saved[0]), lambda: repeat(2)):
            with self.assertRaisesRegex(ValidationError, "inside"):
                fn()
        with self.assertRaisesRegex(ValidationError, "another circuit"):

            @circuit(q=Bits(1))
            def bad(q):
                q.xor_into(saved[0])

    def test_object_syntax_rejects_aliases_and_accidental_classical_conditions(self):
        for body, error in [
            (lambda q: q[:2].xor_into(q[1:]), "overlapping views"),
            (lambda q: q.join(q[0]), "overlapping views"),
            (lambda q: bool(q), "truth value"),
            (lambda q: q == 1, "condition"),
            (lambda q: q.add_const(1), "requires uint"),
            (lambda q: q[0].xor_into(q[1:]), "width mismatch"),
            (lambda q: q.measure("m"), "return None"),
        ]:
            with (
                self.subTest(error=error),
                self.assertRaisesRegex((TypeError, ValidationError), error),
            ):
                circuit(q=Bits(3))(lambda_for_test(body))
        with self.assertRaisesRegex(ValidationError, "protected"):

            @circuit(q=Bits(2))
            def overwrite(q):
                with q[0].control():
                    q.x()

    def test_bind_checks_and_bad_signatures(self):
        with self.assertRaisesRegex(ValidationError, "QRAM argument type mismatch"):

            @circuit(a=UInt(2), d=UInt(3), bank=QRAM(2, 4))
            def bad_memory(a, d, bank):
                objects.lookup_2_3(a, d, bank)

        with self.assertRaisesRegex(ValidationError, "argument type mismatch: address"):

            @circuit(a=Bits(2), d=UInt(3), bank=QRAM(2, 3))
            def bad_type(a, d, bank):
                objects.lookup_2_3(a, d, bank)

        with self.assertRaisesRegex(ValidationError, "overlapping"):

            @circuit(q=UInt(2), carry=Bits(1))
            def alias(q, carry):
                Circuit(unsigned_sum(2))(q, q, q, carry)

        for body in (lambda other: None, lambda q=None: None, lambda *q: None, lambda q: q):
            with self.assertRaises(TypeError):
                circuit(q=Bits(1))(lambda_for_test(body))

    def test_hybrid_words_are_scoped(self):
        saved = []

        @hybrid_entry(q=Bits(1))
        def source(q):
            bit = q.measure("result")
            saved.append(bit)
            return bit

        with self.assertRaisesRegex(ValidationError, "another circuit"):

            @hybrid_entry(q=Bits(1))
            def bad(q):
                return classical("new", "copy", saved[0])

        with self.assertRaisesRegex(ValidationError, "truth value"):

            @hybrid_entry(q=Bits(1))
            def branch(q):
                if q.measure("x"):
                    q.x()
                return q.measure("y")

        with self.assertRaisesRegex(ValidationError, "unassigned"):

            @hybrid_entry(q=Bits(1))
            def conditional(q):
                with q.measure("x").when():
                    y = q.measure("y")
                return y

    def test_controlled_measurement_is_rejected(self):
        with self.assertRaisesRegex(ValidationError, "classical effects"):

            @hybrid_entry(q=Bits(2))
            def bad(q):
                with q[0].control():
                    q[1].measure("x")
                return q.measure("y")


def lambda_for_test(fn):
    """Give a deliberately invalid test body a valid RIR module name."""
    fn.__name__ = "test_body"
    return fn
