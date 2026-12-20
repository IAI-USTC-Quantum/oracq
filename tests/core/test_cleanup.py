"""Symbolic branch cancellation and limited hardware export witnesses."""

import unittest
from dataclasses import replace
from fractions import Fraction

from oracq import Bits, Builder, ValidationError, dumps, loads, simulate_hybrid
from oracq.infrastructure.backends.portable import openqasm3
from oracq.infrastructure.cleanup import (
    PhysicalCost,
    TailBound,
    measurement_cleanup,
    phase_polynomials,
)
from oracq.infrastructure.ir import Primitive, Ref, Span


class CleanupTests(unittest.TestCase):
    def test_phase_cancellation_all_outcomes(self):
        b = Builder("Compute", {"data": Bits(2), "work": Bits(2)})
        with b.control(b["data"]):
            b.x(b["work"][0])
        b.xor(b["data"][0], b["work"][1])
        with b.control(b["data"][1], 0):
            b.x(b["work"][1])
        op = b.finish()
        self.assertEqual(phase_polynomials(op), ((3,), (0, 1, 2)))
        with self.assertRaisesRegex(ValidationError, "corrections"):
            measurement_cleanup(op, ((1,), (0, 1, 2)))
        p = measurement_cleanup(op)
        data = Ref((Span("data", 0, 2),), Bits(2))
        entry = replace(
            p.main, body=(Primitive("h", (data,)), *p.main.body, Primitive("h", (data,)))
        )
        p = replace(p, modules=tuple(entry if m.name == p.entry else m for m in p.modules))
        result = simulate_hybrid(loads(dumps(p)))
        self.assertEqual(len(result.branches), 4)
        for branch in result.branches:
            self.assertAlmostEqual(branch.probability, 0.25)
            self.assertAlmostEqual(abs(branch.state.amplitudes[(0, 0)]), 1)

    def test_side_effect_and_data_rejection(self):
        b = Builder("Bad", {"data": Bits(2), "work": Bits(1)})
        b.x(b["data"])
        with self.assertRaisesRegex(ValidationError, "unchanged"):
            measurement_cleanup(b.finish())

    def test_tail_and_cost(self):
        bound = TailBound(Fraction(1, 100), Fraction(0), Fraction(1, 10))
        self.assertTrue(bound.check())
        self.assertFalse(replace(bound, good_distance_squared=Fraction(1, 100)).check())
        b = Builder("Q", {"x": Bits(3)})
        with b.control(b["x"][:2], 1):
            b.x(b["x"][2])
        op = b.finish()
        text = openqasm3(op.program())
        self.assertIn("ctrl(2) @ x q[0], q[1], q[2];", text)
        self.assertEqual(text.count("x q[1];"), 2)
        report = PhysicalCost.estimate(
            op,
            physical_per_logical=10,
            factory_qubits=5,
            cycles_per_gate=1,
            cycles_per_t=2,
            cycle_seconds=0.25,
        )
        self.assertEqual(report.physical_qubits, op.estimate().qubits * 10 + 5)
        self.assertGreater(report.cycles, 14)

    def test_stinespring_witness(self):
        from oracq.infrastructure.cleanup import StinespringWitness

        zero, one = Fraction(0), Fraction(1)
        first = (one, zero, zero)
        second = (zero, one, zero)
        third = (zero, zero, one)
        w = StinespringWitness(
            (first, second),
            (first, third),
            (Fraction(99, 100), Fraction(1, 100)),
            zero,
            Fraction(1, 10),
        )
        self.assertEqual(w.bound().tail_mass, Fraction(1, 100))
        self.assertTrue(w.bound().check())
        with self.assertRaisesRegex(ValidationError, "isometry"):
            replace(w, actual=(first, first)).bound()
        changed = replace(w, probabilities=(Fraction(98, 100), Fraction(2, 100)))
        self.assertFalse(changed.bound().check())

    def test_scoped_provider_and_rejected_adjoint(self):
        from oracq import ContractManifest, declare
        from oracq.algorithms.input_model.oracles import annotate
        from oracq.infrastructure.cleanup import bind_measurement_cleanup

        slot = declare("Slot", {"data": Bits(2)})
        b = Builder("Identity", {"data": Bits(2)})
        provider = annotate(b.finish(), "unitary")
        b = Builder("And", {"data": Bits(2), "work": Bits(1)})
        with b.control(b["data"]):
            b.x(b["work"])
        compute = b.finish()
        caller = Builder("Caller", {"data": Bits(2)})
        caller.h(caller["data"])
        caller.call(slot, data=caller["data"])
        caller.h(caller["data"])
        result = bind_measurement_cleanup(caller.finish(), "Slot", provider, compute)
        self.assertEqual(result.phase_contract()["polynomials"], ((3,),))
        self.assertEqual(result.link.require().version, "0.1")
        self.assertEqual(result.hybrid.version, "0.2")
        c = ContractManifest.from_program(result.hybrid)
        entry = next(m for m in c.modules if m.name == c.entry)
        self.assertEqual(entry.cleanup_mode, "mbu_phase_tracked")
        self.assertFalse(entry.supports_adjoint or entry.supports_controlled)
        for branch in simulate_hybrid(loads(dumps(result.hybrid))).branches:
            self.assertAlmostEqual(branch.probability, 0.5)
            self.assertAlmostEqual(abs(branch.state.amplitudes[(0, 0)]), 1.0)
        bad = Builder("Inverse", {"data": Bits(2)})
        with bad.adjoint():
            bad.call(slot, data=bad["data"])
        with self.assertRaisesRegex(ValidationError, "forward"):
            bind_measurement_cleanup(bad.finish(), "Slot", provider, compute)
