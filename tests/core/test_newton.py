"""Numerical finite-difference Jacobian witnesses with sparse row layouts."""

import unittest

from oracq import (
    FixedFormat,
    SpectralPromise,
    ValidationError,
    newton_linear_step,
    simulate,
    simulate_hybrid,
)
from oracq.algorithms.qnlss.newton import NewtonFunction, NewtonTree, newton_fd_entry


def reciprocal(x):
    return 1 / x


def linear(x):
    return x


def negative(x):
    return -x


def quadratic(x):
    return x * x - 0.5625


class NewtonTests(unittest.TestCase):
    def test_sparse_update_refreshes_only_affected_equations_and_changed_words(self):
        fn = NewtonFunction.declare([([1], linear), ([0], negative)])
        tree = NewtonTree(fn, [0, 1], fmt=FixedFormat(4, 1), delta=0.5)
        patch = tree.update([0.5, 0])
        self.assertEqual((patch.changed, patch.recomputed), ((0,), (1,)))
        self.assertEqual(tree.banks["x"], {0: 1, 1: 2})
        self.assertEqual(tree.f, [1, -0.5])
        self.assertEqual(
            tree.memories(), NewtonTree(fn, tree.x, fmt=tree.fmt, delta=0.5).memories()
        )
        with self.assertRaises(ValidationError):
            tree.update([1])

    def test_step_is_exact_and_overflow_is_flagged(self):
        fn = NewtonFunction.declare([([0], linear), ([1], linear)])
        fmt = FixedFormat(4, 1)
        for delta in (0, 0.6, 4.0):
            with self.assertRaisesRegex(ValidationError, "exactly representable"):
                NewtonTree(fn, [0, 1], fmt=fmt, delta=delta)
        for value, delta in ((3.5, 0.5), (-4.0, -0.5)):
            tree = NewtonTree(fn, [value, 0], fmt=fmt, delta=delta)
            p = newton_fd_entry(fn, fmt, delta=delta, max_scale=1).program()
            mem = {
                "x__table": tree.banks["x"],
                "pattern__table": tree.pattern_memories()["pattern_forward"],
            }
            result = simulate(p, mem)
            self.assertEqual(next(iter(result.amplitudes))[-1] & 2, 2)
        tree = NewtonTree(fn, [0, 0], fmt=fmt, delta=0.5)
        with self.assertRaisesRegex(ValidationError, "zero residual"):
            newton_linear_step(tree, spectrum=SpectralPromise(1, 1))

    def test_solve_and_signed_hadamard_readout(self):
        fn = NewtonFunction.declare([([1], linear), ([0], negative)])
        tree = NewtonTree(fn, [1, 0], fmt=FixedFormat(4, 1), delta=0.5, angle_width=4)
        step = newton_linear_step(tree, spectrum=SpectralPromise(1, 1))
        tree.update([-1, 0])
        self.assertEqual(tree.norm_f, 0)
        self.assertEqual(step.run_reference(), (-1.0, 0.0))
        circuit = step.tomography(1)
        result = simulate_hybrid(circuit.program, circuit.memory, max_steps=5_000_000)
        self.assertAlmostEqual(result.probability({"success": 1, "joint": 1}), 1)
        self.assertAlmostEqual(result.probability({"real_0": 1}), 0)
        self.assertAlmostEqual(result.probability({"real_1": 1}), 0.5)
        counts = {key: round(result.probability({key: 1}) * 100) for key in result.outputs}
        self.assertEqual(step.update_from_counts(counts, 100), (-1, 0))
        with self.assertRaises(ValidationError):
            step.update_from_counts(dict(counts, joint=0), 100)

    def test_nonlinear_forward_difference_reference(self):
        fn = NewtonFunction.declare([([0], quadratic), ([1], quadratic)])
        tree = NewtonTree(fn, [0.25, 0.25], fmt=FixedFormat(7, 4), delta=0.5, angle_width=3)
        step = newton_linear_step(tree, spectrum=SpectralPromise(1, 1))
        for value in step.run_reference(max_steps=5_000_000):
            self.assertAlmostEqual(value, 0.5)

    def test_sparse_fd_and_status_union(self):
        fn = NewtonFunction.declare(
            [([2], linear), ([3], linear), ([1], reciprocal), ([0], linear)]
        )
        fmt = FixedFormat(5, 2)
        tree = NewtonTree(fn, [1, 1, 1, 1], fmt=fmt, delta=0.5)
        p = newton_fd_entry(fn, fmt, delta=0.5, max_scale=1.0).program()
        tables = tree.pattern_memories()
        for address, column in tables["pattern_forward"].items():
            row = address % 4
            self.assertEqual(tables["pattern_inverse"][row + 4 * column], address // 4)
        memory = {"x__table": {0: 4, 1: 0, 2: 2, 3: 3}, "pattern__table": tables["pattern_forward"]}
        self.assertEqual(simulate(p, memory, initial={"row": 1}).amplitudes, {(1, 0, 4, 0): 1})
        state = simulate(p, memory, initial={"row": 2})
        self.assertTrue(next(iter(state.amplitudes))[-1] & 1)
