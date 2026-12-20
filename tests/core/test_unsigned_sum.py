"""Reference execution, phase and resource checks for the XOR-output adder."""

import itertools
import unittest
from collections import Counter
from dataclasses import replace

from oracq import (
    Adjoint,
    Bits,
    Builder,
    Call,
    Circuit,
    UInt,
    UnsignedSumCost,
    ValidationError,
    circuit,
    dumps,
    export_strict,
    fuse,
    loads,
    simulate,
    unsigned_sum,
)


def builder_reference(n, flat):
    """Independent Builder construction of both object-generated forms."""
    inputs = {"a": UInt(n), "b": UInt(n)}
    entry = Builder(
        f"unsigned_sum_{'flat_' if flat else ''}{n}", {**inputs, "out": UInt(n), "carry": Bits(1)}
    )
    work = entry.local("work", Bits(n + 1))
    setup = entry if flat else Builder(f"sum_carries_{n}", {**inputs, "work": Bits(n + 1)})
    columns = []
    for i in range(n):
        sources = (setup["a"][i], setup["b"][i], setup["work"][i])
        for x, y in itertools.combinations(sources, 2):
            columns.append((fuse(x, y), setup["work"][i + 1]))
    for controls, target in columns:
        with setup.control(controls):
            setup.x(target)
    if not flat:
        op = setup.finish()
        entry.call(op, a=entry["a"], b=entry["b"], work=work)
    for source in [entry["a"], entry["b"], work[:n]]:
        if flat:
            for i in range(n):
                entry.xor(source[i], entry["out"][i])
        else:
            entry.xor(source, entry["out"])
    entry.xor(work[n], entry["carry"])
    if flat:
        for controls, target in reversed(columns):
            with setup.control(controls):
                setup.x(target)
    else:
        with entry.adjoint():
            entry.call(op, a=entry["a"], b=entry["b"], work=work)
    return entry.finish().program()


class UnsignedSumTests(unittest.TestCase):
    def test_exhaustive_arbitrary_targets(self):
        for width in (1, 2):
            words = range(1 << width)
            for flat in (False, True):
                program = unsigned_sum(width, expanded=flat).program()
                for a, b, out, bit in itertools.product(words, words, words, range(2)):
                    state = simulate(program, initial=dict(a=a, b=b, out=out, carry=bit))
                    high, low = divmod(a + b, len(words))
                    self.assertEqual(state.amplitudes, {(a, b, out ^ low, bit ^ high): 1})

    def test_structured_round_trip_and_resources(self):
        for n in (1, 2, 8, 32):
            cost = UnsignedSumCost(n)
            for flat in (False, True):
                op = unsigned_sum(n, expanded=flat)
                program = op.program()
                self.assertEqual(program, builder_reference(n, flat))
                self.assertEqual(loads(dumps(program, format="json")), program)
                if not flat:
                    self.assertEqual(len(program.main.body), 6)
                    self.assertIsInstance(program.main.body[0], Call)
                    self.assertEqual(program.main.body[-1], Adjoint((program.main.body[0],)))
                    self.assertEqual(len(program.modules), 2)
                else:
                    self.assertEqual(len(program.main.body), 9 * n + 1)
                    self.assertEqual(len(program.modules), 1)
                estimate = op.estimate()
                self.assertEqual(
                    estimate.qubits - estimate.mcx_ancilla, cost.public + cost.workspace
                )
                self.assertEqual(estimate.qubits, cost.strict_qubits)
                self.assertEqual(
                    estimate.atoms,
                    Counter(toffoli=cost.toffoli, h=2 * cost.cnot, cz=cost.cnot),
                )
                self.assertEqual(sum(estimate.atoms.values()), cost.strict_depth_bound)
                strict = export_strict(program)
                self.assertEqual(strict.text.splitlines()[0], f"QINIT {cost.strict_qubits}")
                self.assertEqual(len(strict.workspace_qubits), cost.workspace + 1)
                # Counts on the artifact describe definition text, including a shared body once.
                self.assertEqual(strict.counts["toffoli"], (6 if flat else 3) * n)

    def test_depth_and_executed_trace(self):
        from tools.benchmark_unsigned_sum import compare

        for width in (1, 2, 3, 8, 17):
            structured, expanded = compare(width)
            self.assertEqual(structured["depth"], 4 * width + 8)
            self.assertEqual(expanded["depth"], structured["depth"])

    def test_steps_above_budget_are_explicit(self):
        self.assertEqual(UnsignedSumCost(249).strict_qubits, 999)
        self.assertEqual(UnsignedSumCost(250).strict_qubits, 1003)
        self.assertEqual(UnsignedSumCost(1000).strict_qubits, 4003)
        for n in (0, -1, False, 1.5, "8"):
            with self.assertRaises(ValidationError):
                unsigned_sum(n)
        with self.assertRaises(ValidationError):
            unsigned_sum(1, expanded=1)

    def test_control_relative_phase_and_spectator(self):
        def controlled_add(flat):
            add = Circuit(unsigned_sum(2, expanded=flat))

            @circuit(q=Bits(2), a=UInt(2), b=UInt(2), out=UInt(2), carry=Bits(1))
            def coherent(q, a, b, out, carry):
                q[0].h()
                q[0].gate("s")
                a.h()
                with q[0].control():
                    add(a, b, out, carry)

            return coherent.program()

        for flat in (False, True):
            state = simulate(controlled_add(flat), initial={"q": 2, "b": 3, "out": 3, "carry": 1})
            expected = {}
            for enabled, a in itertools.product(range(2), range(4)):
                high, low = divmod((a + 3) * enabled, 4)
                expected[(2 + enabled, a, 3, 3 ^ low, 1 ^ high)] = (1j**enabled) / 8**0.5
            self.assertEqual(set(state.amplitudes), set(expected))
            for key, amp in expected.items():
                self.assertAlmostEqual(state.amplitudes[key], amp)

    def test_missing_uncompute_and_phase_mutants(self):
        op = unsigned_sum(2)
        dirty = replace(op, module=replace(op.module, body=op.module.body[:-1]))
        with self.assertRaisesRegex(ValidationError, "not restored"):
            simulate(dirty.program(), initial={"a": 1, "b": 1})

        def state(phase):
            b = Builder("sign_test", {r.name: r.type for r in op.module.registers})
            b.h(b["a"][0])
            if phase:
                b.z(b["a"][0])
            b.call(op, a=b["a"], b=b["b"], out=b["out"], carry=b["carry"])
            return simulate(b.finish().program()).amplitudes

        good, bad = state(False), state(True)
        self.assertEqual({k: abs(v) for k, v in good.items()}, {k: abs(v) for k, v in bad.items()})
        self.assertNotEqual(good, bad)
