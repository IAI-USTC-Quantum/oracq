"""Cross-check solver normalization against independent small matrices."""

import cmath
import math
import unittest

import oracq as oq
from oracq.algorithms.common.qsvt import qsvt_matrix_inversion
from oracq.algorithms.common.solve import resolve_memory
from oracq.algorithms.input_model.block_encoding import matrix_pauli_encoding
from oracq.algorithms.input_model.oracles import basis_state
from oracq.algorithms.input_model.sparse import magnitude_rotation
from oracq.algorithms.qode.lchs import QuadraturePlan
from oracq.algorithms.qode.planning import ReadoutPlan
from oracq.algorithms.qode.sde import FokkerPlanckProblem, sde_state_preparation
from oracq.infrastructure.mathfunc import Index


class ScientificSolverTests(unittest.TestCase):
    def values(self, instance):
        instance.prepare()
        return instance.run_reference(max_steps=10_000_000).physical_values()

    def test_linear_and_carleman(self):
        for method in ("qham", "linear", "carleman"):
            p = oq.PDEProblem(
                oq.UniformGrid1D(0, 1, 2),
                oq.ArrayInput([0.25, -0.125]),
                type="heat",
                final_time=0.01,
            )
            result = self.values(oq.qpde_solve(p, method=method))
            self.assertAlmostEqual(result["u"][0], 0.247)
            self.assertAlmostEqual(result["u"][1], -0.122)

    def test_affine_face_source(self):
        mesh = oq.CartesianGridND(
            ("x",), (2,), (0.25,), faces=((oq.Boundary("dirichlet", 1), oq.Boundary("neumann")),)
        )
        p = oq.PDEProblem(mesh, oq.ArrayInput([0.0, 0.0]), type="heat", final_time=0.01)
        values = self.values(oq.qpde_solve(p, method="carleman"))
        self.assertAlmostEqual(values["u"][0], 0.016)
        self.assertAlmostEqual(values["u"][1], 0)

    def test_fields(self):
        for field in (
            oq.FieldOracleInput.samples([1, -1j, 0, 1j]),
            oq.FieldOracleInput.samples([1, -1j, 0, 1j], encoding="qram"),
            oq.FieldOracleInput.compiled(
                4,
                oq.compile_function(
                    "def f(i):\n    return i - 1\n",
                    inputs={"i": Index(2)},
                    fmt=oq.FixedFormat(5, 1),
                ),
                lambda i: i - 1,
            ),
        ):
            p = field.diagonal.operation.program()
            memory = resolve_memory(p, field.qrams)
            for j in range(4):
                state = oq.simulate(p, memory, initial={"target": j})
                self.assertAlmostEqual(
                    state.amplitudes.get((j, 0), 0) * field.diagonal.alpha, field[j]
                )

    def test_qsvt_inverse_orientation(self):
        # Orthogonal rotation, whose transpose differs from its forward action.
        a = matrix_pauli_encoding([[0, 1], [-1, 0]])
        inverse = qsvt_matrix_inversion(a, 1)
        actual = oq.simulate(inverse.operation.program()).amplitudes
        self.assertAlmostEqual(actual[(1, 0)] * inverse.alpha, 1)
        solver = oq.make_qsvt_qlss()
        result = solver.solve(
            oq.LinearSystem(block=oq.BlockSystem(a, basis_state(1), oq.SpectralPromise(1, 1)))
        )
        self.assertGreater(
            abs(oq.simulate(result.operation.program()).amplitudes.get((1, 0), 0)), 0.1
        )

    def test_qsvt_time_and_readout(self):
        p = oq.ODEProblem(
            oq.MatrixInput([[1j, 0], [0, -1j]]), oq.ArrayInput([1, 0]), 0.5, skew_hermitian=True
        )
        instance = oq.qode_solve(p, method="qsvt", epsilon=0.02)
        self.assertAlmostEqual(self.values(instance)[0], cmath.exp(0.5j), delta=0.02)
        for shots in (None, 4):
            program = ReadoutPlan(shots).program(instance.prepared.state)
            self.assertEqual(program.version, "0.2")
            self.assertEqual(oq.loads(oq.dumps(program)), program)

    def test_taylor_plan_and_sharing(self):
        p = oq.ODEProblem(
            oq.MatrixInput([[-1, 0], [0, -1]]), oq.ArrayInput([1, 0]), 0.1, dissipative=True
        )
        instance = oq.qode_solve(p, epsilon=oq.ErrorBudget(0.001, loading=0.0001))
        self.assertAlmostEqual(self.values(instance)[0], math.exp(-0.1), delta=0.001)
        self.assertLessEqual(instance.prepared.plan.bound, 0.0009)
        plan = QuadraturePlan.stretched_exponential(1, 0.5)
        p = oq.ODEProblem(
            oq.MatrixInput([[-1, 0], [0, -1]], encoding="qram"), final_time=0.01, dissipative=True
        )
        instance = oq.qode_solve(p, method="lchs", config=oq.ODEConfig(plan=plan)).prepare()
        self.assertEqual(len(instance.circuit().memory), 1)

    def test_density_and_dissipation(self):
        fp = FokkerPlanckProblem(drift=1, diffusion=1, grid=(0.0, 1.0))
        prep = sde_state_preparation([0.25, 0.75], encoding="density")
        model = fp.qode_problem(prep)
        self.assertFalse(model.dissipative)
        amps = oq.simulate(model.initial.operation.program()).amplitudes
        self.assertAlmostEqual(amps[(0, 0)] * model.initial_norm, 0.25)

    def test_rotation(self):
        op = magnitude_rotation(oq.FixedFormat(13, 4), 1, angle_bits=5)
        for x in (0, 4, 8, 16, 8192 - 8):
            s = oq.simulate(op.program(), initial={"value": x}, max_steps=10_000_000)
            expected = math.sqrt(abs(oq.FixedFormat(13, 4).decode(x)))
            self.assertAlmostEqual(
                s.amplitudes.get((x, 0), 0), expected, delta=0.05 if x else 1e-10
            )

    def test_ito_flux_and_shift(self):
        from oracq.algorithms.qode.sde import stationary_distribution

        fp = FokkerPlanckProblem(drift=0, diffusion=(1, 2), grid=(0.0, 1.0))
        self.assertEqual(fp.generator_matrix(), ((-1.0, 2.0), (1.0, -2.0)))
        self.assertEqual(stationary_distribution(fp), (2 / 3, 1 / 3))
        model = fp.evolution([1.0, 0.0], 0.01, angle_width=12, shift=1.0)
        self.assertTrue(model.dissipative)
        values = self.values(oq.qode_solve(model, config=oq.ODEConfig(taylor_degree=1)))
        for v, c in zip(values, (0.98, 0.01), strict=True):
            self.assertAlmostEqual(v, c * math.exp(0.01), delta=3e-5)
        small = fp.qode_problem(sde_state_preparation([1.0, 0.0], encoding="density"), shift=1.0)
        other = oq.EvolutionProblem.from_quantum(small, 0.01)
        self.assertAlmostEqual(
            self.values(oq.qode_solve(other, config=oq.ODEConfig(taylor_degree=1)))[1],
            0.01 * math.exp(0.01),
        )

    def test_budgeted_plans(self):
        from oracq.algorithms.qode.schrodingerization import SchrodingerPlan

        budget = oq.ErrorBudget(0.05)
        plan = oq.SolverPlan.lchs(1, 0.1, budget)
        self.assertLessEqual(plan.bound, 0.05)
        self.assertLess(
            abs(
                sum(
                    w * cmath.exp(-0.1j * k)
                    for w, k in zip(plan.quadrature.weights, plan.quadrature.nodes, strict=True)
                )
                - math.exp(-0.1)
            ),
            plan.bound,
        )
        self.assertLessEqual(0.75 ** budget.cks(2).order, 0.05)
        self.assertGreaterEqual(budget.vtaa(2).order, budget.cks(2).order)
        SchrodingerPlan.for_evolution(1, 0.1, 0.02).check_window(1, 0.1)
        with self.assertRaises(oq.ValidationError):
            SchrodingerPlan().check_window(1, 4)

    def test_weighted_mesh_and_ellpack(self):
        grid = oq.SparseGraphMesh.from_ellpack(
            [(0.0,), (1.0,)], (1.0, 4.0), (("x", 2),), [(0, 1), (0, 1)], [(-1.0, 1.0), (1.0, -1.0)]
        )
        p = oq.PDEProblem(
            grid, oq.ArrayInput([1.0, 2.0]), type="heat", final_time=0.1, viscosity=1.0
        )
        instance = oq.qpde_solve(p, method="linear").prepare()
        self.assertEqual(instance.prepared.node_weights, (1.0, 2.0))
        values = instance.run_reference().physical_values()["u"]
        self.assertAlmostEqual(values[0], 1.1, delta=5e-5)
        self.assertAlmostEqual(values[1], 1.9, delta=5e-5)

    def test_automatic_lchs_all_nodes(self):
        duration = 0.01
        p = oq.EvolutionProblem(
            oq.MatrixInput([[-1, 0], [0, -1]]), oq.ArrayInput([1, 0]), duration, dissipative=True
        )
        instance = oq.qode_solve(p, method="lchs", epsilon=0.4)
        actual = self.values(instance)[0]
        plan = instance.prepared.plan
        self.assertEqual(plan.degree, 1)
        reference = sum(
            w * (1 - 1j * k * duration)
            for w, k in zip(plan.quadrature.weights, plan.quadrature.nodes, strict=True)
        )
        self.assertAlmostEqual(actual, reference)
        self.assertLess(abs(actual - math.exp(-duration)), plan.bound)

    def test_cbmd_noncommuting_parts(self):
        from oracq.algorithms.qode.cbmd import cbmd_function

        # A=Z+iX, H+2L=X+2Z. Interchanging H and L changes both columns.
        a = matrix_pauli_encoding([[1, 1j], [1j, -1]])
        b = cbmd_function(a, [2], [1], lambda h: h)
        for col, expected in enumerate(((2, 1), (1, -2))):
            state = oq.simulate(b.operation.program(), initial={"target": col})
            for row, value in enumerate(expected):
                self.assertAlmostEqual(state.amplitudes.get((row, 0), 0) * b.alpha, value)

    def test_dissipation_consistent_across_lifts(self):
        from functools import partial

        from oracq.algorithms.common.hamiltonian import taylor_hamiltonian
        from oracq.algorithms.qode.ode import linear_qode

        solver = linear_qode(
            "lchs",
            plan=QuadraturePlan((0,), (1,)),
            hamiltonian_function=partial(taylor_hamiltonian, degree=0),
        )
        for lift in ("linear", "carleman", "qham"):
            problem = oq.PDEProblem(
                oq.UniformGrid1D(0, 1, 2), oq.ArrayInput([1.0, 0]), type="heat", final_time=0
            )
            with self.assertRaises(oq.ContractError):
                oq.qpde_solve(
                    problem, method=lift, config=oq.QHAMConfig(linear_solver=solver)
                ).prepare()
            instance = oq.qpde_solve(
                problem,
                method=lift,
                config=oq.QHAMConfig(linear_solver=solver, dissipative_shift=True),
            )
            self.assertAlmostEqual(self.values(instance)["u"][0], 1.0)

    def test_warp_window_rejection(self):
        from oracq.algorithms.qode.schrodingerization import SchrodingerPlan

        p = oq.EvolutionProblem(oq.MatrixInput([[-1, 0], [0, -1]]), final_time=0.1)
        cfg = oq.ODEConfig(plan=SchrodingerPlan(selected_index=3))
        with self.assertRaisesRegex(oq.ValidationError, "non-aliased"):
            oq.qode_solve(p, method="schrodingerization", config=cfg).prepare()

    def test_costa_reuses_banks(self):
        from oracq.algorithms.input_model.ode import ODELayout
        from oracq.algorithms.qlss.qlss import CostaConfig, costa_qlss

        matrix = oq.MatrixInput([[1, 0], [0, -1]], encoding="qram").prepare_generator(ODELayout(2))
        prep = oq.ArrayInput([1, 0], encoding="qram").prepare_initial(ODELayout(2))
        for steps in (1, 4):
            state = costa_qlss(matrix.encoding, prep.preparation, CostaConfig(steps=steps))
            self.assertEqual(len(state.operation.module.resources), 2)
            self.assertEqual(
                len(resolve_memory(state.operation.program(), matrix.qrams + prep.qrams)), 2
            )

    def test_segment_budget_and_pricing(self):
        p = oq.EvolutionProblem(
            oq.MatrixInput([[1j, 0], [0, -1j]]), final_time=1.2, skew_hermitian=True
        )
        report = oq.compare_evolution_plans(p, 0.05, methods=("qsvt",))
        self.assertEqual(report["qsvt"]["segments"], 2)
        self.assertAlmostEqual(sum(report["qsvt"]["operator_error"].values()), 0.05)
        self.assertGreater(report["qsvt"]["gate_total"], 0)
        b = oq.segmented_hamiltonian(oq.identity(1), 1e-15)
        self.assertAlmostEqual(oq.simulate(b.operation.program()).amplitudes[(0, 0)] * b.alpha, 1)

    def test_compiled_field_initial_and_derivative(self):
        fn = oq.compile_function(
            "def f(i): return i-1", inputs={"i": Index(1)}, fmt=oq.FixedFormat(3, 1)
        )
        field = oq.FieldOracleInput.compiled(2, fn, initial_norm=1)
        prep = field.prepare_initial(oq.ODELayout(2)).preparation
        state = oq.simulate(prep.operation.program())
        self.assertAlmostEqual(state.amplitudes[(0, 0)], -1.0)
        self.assertEqual(set(state.amplitudes), {(0, 0)})
        derivative = field.derivative_diagonal(oq.pauli_x(1))
        for j, expected in enumerate((0, -1)):
            state = oq.simulate(derivative.operation.program(), initial={"target": j})
            self.assertAlmostEqual(state.amplitudes.get((j, 0), 0) * derivative.alpha, expected)
        with self.assertRaisesRegex(oq.ValidationError, "norm"):
            oq.FieldOracleInput.compiled(2, fn, initial_norm=20)
        fn = oq.compile_function(
            "def f(i): return i+1j", inputs={"i": Index(1)}, fmt=oq.FixedFormat(3, 1)
        )
        field = oq.FieldOracleInput.compiled(2, fn, initial_norm=math.sqrt(3))
        state = oq.simulate(
            field.prepare_initial(oq.ODELayout(2)).preparation.operation.program(),
            max_steps=5_000_000,
        )
        for j in range(2):
            self.assertAlmostEqual(state.amplitudes[(j, 0)] * math.sqrt(3), j + 1j)

    def test_burgers_first_step_both_lifts(self):
        v = (0.2, 0.1, -0.25, 0.35)
        h, dt = 0.5, 0.01
        expected = []
        for j, x in enumerate(v):
            left, right = v[j - 1], v[(j + 1) % len(v)]
            gradient = (right - left) / (2 * h)
            laplacian = (left - 2 * x + right) / h**2
            expected.append(x + dt * (0.1 * laplacian - x * gradient))
        p = oq.PDEProblem(
            oq.CartesianGridND(("x",), (len(v),), (h,)),
            oq.ArrayInput(v),
            type="burgers",
            final_time=dt,
            viscosity=0.1,
        )
        for method in ("qham", "carleman"):
            result = self.values(oq.qpde_solve(p, method=method))
            for actual, reference in zip(result["u"], expected, strict=True):
                self.assertAlmostEqual(actual, reference, places=12)

    def test_affine_face_uses_bands_without_a_dense_array(self):
        faces = (
            (oq.Boundary("periodic"), oq.Boundary("periodic")),
            (oq.Boundary("dirichlet", 2.0), oq.Boundary("dirichlet_zero")),
        )
        grid = oq.CartesianGridND(("x", "y"), (4096, 1024), (1.0, 1.0), faces=faces)
        p = oq.PDEProblem(grid, type="heat")
        (source,) = p.known.values()
        self.assertIsInstance(source, oq.FieldOracleInput)
        self.assertEqual([source[0], source[4095], source[4096], source[-1]], [2.0, 2.0, 0.0, 0.0])
        self.assertLess(source.diagonal.operation.estimate().gate_total, 1000)
        for row in (0, 4095, 4096):
            amplitudes = oq.simulate(
                source.diagonal.operation.program(), initial={"target": row}
            ).amplitudes
            self.assertAlmostEqual(amplitudes.get((row, 0), 0) * source.diagonal.alpha, source[row])

    def test_pde_budget_limits_the_discrete_propagator(self):
        p = oq.PDEProblem(
            oq.UniformGrid1D(0, 2, 2), oq.ArrayInput([1, 0]), type="heat", final_time=0.01
        )
        exact = (0.5 + 0.5 * math.exp(-0.004), 0.5 - 0.5 * math.exp(-0.004))
        budget = oq.ErrorBudget(0.0005, loading=0.00001)
        for method in ("linear", "qham", "carleman"):
            case = oq.qpde_solve(p, method=method, epsilon=budget)
            values = self.values(case)["u"]
            self.assertLessEqual(sum(case.prepared.plan.contributions.values()), budget.epsilon)
            for actual, expected in zip(values, exact, strict=True):
                self.assertAlmostEqual(actual, expected, delta=budget.epsilon)
