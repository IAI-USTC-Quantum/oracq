"""The Hermitian dilation must recover the signed update in the original variable order."""

import unittest

import oracq as oq


def linear(x):
    return x


def negative(x):
    return -x


class NewtonNativeTests(unittest.TestCase):
    def test_nonsymmetric_dilation_and_norm_probe(self):
        function = oq.NewtonFunction.declare([([1], linear), ([0], negative)])
        tree = oq.NewtonTree(
            function, [0.5, -0.5], fmt=oq.FixedFormat(4, 1), delta=0.5, angle_width=4
        )
        step = oq.newton_linear_step(tree, spectrum=oq.SpectralPromise(1, 1))
        state = step.circuit().run_pysparq()
        joint = step.circuit(norm_probe=True).run_pysparq()
        update = step.physical_values(state, joint)
        self.assertAlmostEqual(update[0], -0.5)
        self.assertAlmostEqual(update[1], 0.5)
