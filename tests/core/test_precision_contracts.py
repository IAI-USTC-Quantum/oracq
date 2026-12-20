"""Small basis checks for arithmetic status, guard bits and memory contracts."""

import unittest
from fractions import Fraction

import oracq as oq
from oracq.infrastructure.mathfunc import MathConfig


class PrecisionTests(unittest.TestCase):
    def test_status_survives_constant_power(self):
        compiled = oq.compile_function(
            "def f(x):\n    return (1/x)**0\n", inputs={"x": "real"}, fmt=oq.FixedFormat(4, 1)
        )
        result = oq.simulate(compiled.program())
        self.assertEqual(result.amplitudes, {(0, 2, 1): 1})

    def test_complex_guarded_products(self):
        fmt = oq.FixedFormat(5, 2)
        compiled = oq.compile_function(
            "def f(z):\n    return (z*0.5)*2\n",
            inputs={"z": "complex"},
            fmt=fmt,
            config=MathConfig(guard_bits=2),
        )
        state = oq.simulate(compiled.program(), initial={"z_real": 1, "z_imag": 31})
        self.assertEqual(state.amplitudes, {(1, 31, 1, 31, 0): 1})
        contract = oq.ContractManifest.from_program(compiled.program())
        entry = next(m for m in contract.modules if m.name == contract.entry)
        self.assertEqual(entry.reads, ("z_real", "z_imag"))
        self.assertEqual(entry.writes, ("out_real", "out_imag", "status"))

    def test_sqrt_signed_status(self):
        fmt = oq.FixedFormat(5, 2)
        compiled = oq.compile_function(
            "import math\ndef f(x):\n    return math.sqrt(x)\n",
            inputs={"x": "real"},
            fmt=fmt,
            config=MathConfig(guard_bits=2),
        )
        for value in (0, 1, 4, 9):
            result = oq.simulate(compiled.program(), initial={"x": value})
            self.assertEqual(next(iter(result.amplitudes)), (value, int((value * 4) ** 0.5), 0))
        state = oq.simulate(compiled.program(), initial={"x": 31})
        self.assertEqual(next(iter(state.amplitudes))[-1] & 1, 1)

    def test_fraction(self):
        a = oq.block_encoding(oq.identity(1).operation, Fraction(2, 3))
        b = oq.product(a, a)
        self.assertEqual(
            oq.restore_view(oq.loads(oq.dumps(b.operation.program()))).exact_alpha, Fraction(4, 9)
        )

    def test_rational_mir_and_pi_rotation(self):
        from oracq.infrastructure.mathfunc import MathProgram, lower_math_ir

        compiled = oq.compile_function(
            "def multiply(x, ratio):\n    return x*ratio\n",
            inputs={"x": "real"},
            constants={"ratio": Fraction(1, 3)},
            fmt=oq.FixedFormat(6, 3),
        )
        restored = MathProgram.loads(compiled.math_ir.dumps())
        self.assertIn((1, 3), [n.data for n in restored.function_map[restored.entry].nodes])
        self.assertEqual(lower_math_ir(restored, fmt=compiled.fmt).program(), compiled.program())
        state = oq.simulate(compiled.program(), initial={"x": 8})
        self.assertEqual(state.amplitudes, {(8, 2, 0): 1})
        op = oq.ExactConstant(1, 4, True).rotation("rz")
        attrs = dict(oq.loads(oq.dumps(op.program())).main.attributes)
        self.assertEqual(
            (attrs["angle_numerator"], attrs["angle_denominator"], attrs["angle_times_pi"]),
            (1, 4, True),
        )

    def test_exact_composition_and_layout(self):
        from oracq.algorithms.input_model.block_encoding import adjoint_be, lcu, pad_signal, tensor
        from oracq.algorithms.input_model.oracles import annotate

        base = oq.block_encoding(oq.identity(1).operation, Fraction(1, 3))
        terms = lcu(((2, base), (-1, oq.zero(1))))
        self.assertEqual(terms.exact_alpha, Fraction(5, 3))
        padded = pad_signal(adjoint_be(terms), 4)
        self.assertEqual(padded.exact_alpha, Fraction(5, 3))
        both = tensor(terms, padded)
        self.assertEqual(both.exact_alpha, Fraction(25, 9))
        self.assertEqual(
            both.signal_layout,
            (
                ("selector", 0, 1),
                ("branch", 1, 1),
                ("selector", 2, 1),
                ("branch", 3, 1),
                ("padding", 4, 2),
            ),
        )
        self.assertEqual(
            oq.restore_view(oq.loads(oq.dumps(both.operation.program()))).signal_layout,
            both.signal_layout,
        )
        for attrs in (
            {"alpha_numerator": 1, "alpha_denominator": 0},
            {"alpha_numerator": True},
            {"alpha_numerator": 1, "alpha_denominator": 9},
            {"signal_layout": "[["},
        ):
            with self.assertRaises(oq.ValidationError):
                oq.BlockEncoding(annotate(base.operation, "block_encoding", **attrs))

    def test_explicit_legacy_role(self):
        op = oq.Builder("Preparation", {"target": oq.Bits(1), "work": oq.Bits(0)}).finish()
        view = oq.StatePreparation(op)
        restored = oq.restore_view(oq.loads(oq.dumps(view.operation.program())))
        self.assertIsInstance(restored, oq.StatePreparation)
        self.assertNotIn("clean_work", dict(restored.operation.module.attributes))
        self.assertNotIn("zero_input", dict(restored.operation.module.attributes))

    def test_canonical_yaml_composition(self):
        from dataclasses import replace

        from oracq.infrastructure.cleanup import measurement_cleanup
        from oracq.infrastructure.serialization import _yaml, encode

        b = oq.Builder(
            "Compute", {"data": oq.Bits(1), "work": oq.Bits(1)}, attributes={"note": "p = α\n  •\n"}
        )
        b.xor(b["data"], b["work"])
        compute = b.finish()
        for p in (
            compute.program(),
            measurement_cleanup(compute),
            oq.product(oq.zero(2), oq.identity(2)).operation.program(),
        ):
            canonical = replace(p, modules=tuple(sorted(p.modules, key=lambda m: m.name)))
            self.assertEqual(oq.dumps(p), _yaml(encode(canonical)))
            self.assertEqual(oq.loads(oq.dumps(p)), canonical)
