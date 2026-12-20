"""Prepared quantum PDE instances, backend execution, and physical readout."""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import Protocol

from oracq.algorithms.common.solve import SolveCircuit, shared_memory
from oracq.algorithms.input_model.block_encoding import lcu, tensor
from oracq.algorithms.input_model.contracts import (
    AlgorithmContract,
    ContractReport,
    InputRequirement,
    positive_integer,
    require_instance,
)
from oracq.algorithms.input_model.discretization import structured_fd_bindings
from oracq.algorithms.input_model.fields import FieldOracleInput
from oracq.algorithms.input_model.geometry import Discretization, Grid
from oracq.algorithms.input_model.graph_mesh import SparseGraphMesh
from oracq.algorithms.input_model.initial import ArrayInput, UniformInput
from oracq.algorithms.input_model.interfaces import (
    BlockEncodingProtocol,
    StatePreparationProtocol,
    as_block_encoding,
    as_state_preparation,
)
from oracq.algorithms.input_model.linearization import QHAMPlan
from oracq.algorithms.input_model.operators import BlockEncoding, identity, product
from oracq.algorithms.input_model.operators import scale as scale_block
from oracq.algorithms.input_model.oracles import StateOracle, StatePreparation, annotate
from oracq.algorithms.input_model.pde import (
    InitialLayout,
    PDEProblem,
    PreparedInitial,
    UniformGrid1D,
)
from oracq.algorithms.input_model.qham import PortBinding, qham_input_model, taylor_qode
from oracq.algorithms.qnlss.carleman import PolynomialODE, carleman_qode
from oracq.algorithms.qode.ode import QODESolver
from oracq.algorithms.qode.planning import ErrorBudget, SolverPlan, planned_taylor
from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.execution import RegisterState
from oracq.infrastructure.ir import Bits, ValidationError
from oracq.infrastructure.native import NativeRegistry
from oracq.infrastructure.qram_schema import RegisteredQRAM
from oracq.infrastructure.validation import validate


@dataclass(frozen=True)
class QHAMConfig:
    """HAM truncation and independent linear evolution configuration.

    The default linear solver is a finite Taylor polynomial of the lifted
    generator. HAM convergence, spatial error, angle quantization, and Taylor
    error remain separate approximation questions. Supply ``linear_solver``
    to use an existing QODE protocol with its own input requirements.
    """

    order: int = 1
    eta: complex = -1.0
    taylor_degree: int = 1
    linear_solver: Callable[[BlockEncoding, StatePreparation, float], StateOracle] | None = None
    max_blocks: int = 256
    max_terms: int = 4096
    max_initial_words: int = 4096
    max_coefficient_words: int = 4096
    measure_weighted: bool = True
    carleman_cutoff: int = 2
    dissipative_shift: bool = False

    def __post_init__(self) -> None:
        if type(self.measure_weighted) is not bool or type(self.dissipative_shift) is not bool:
            raise ValidationError("measure_weighted and dissipative_shift must be boolean")
        positive_integer(self.carleman_cutoff, "Carleman.cutoff")
        positive_integer(self.order, "QHAM.order", minimum=0)
        positive_integer(self.taylor_degree, "QHAM.taylor_degree", minimum=0)
        for key in ("max_blocks", "max_terms", "max_initial_words", "max_coefficient_words"):
            positive_integer(getattr(self, key), "QHAM." + key)
        if not math.isfinite(complex(self.eta).real) or not math.isfinite(complex(self.eta).imag):
            raise ValidationError("QHAM eta must be finite")
        if self.linear_solver is not None and not callable(self.linear_solver):
            raise ValidationError("QHAM linear_solver must be a three-argument QODE protocol")


@dataclass(frozen=True)
class PreparedPDE:
    """A method's generated state oracle and its validated input contract.

    ``amplitude_scale`` recovers physical values from unnormalized success
    amplitudes when the chosen method supplies this normalization information.
    Custom methods may leave it unresolved and still support state readout.
    """

    state: StateOracle
    report: ContractReport
    qrams: tuple[RegisteredQRAM, ...] = ()
    model: object | None = None
    amplitude_scale: float | None = None
    node_weights: tuple[float, ...] = ()
    plan: SolverPlan | None = None


class PDEMethod(Protocol):
    """An algorithm that owns the contracts and adaptations for its PDE inputs.

    Implementations check their own grid, oracle capabilities, and mathematical
    promises, returning a physical ``target/signal`` state oracle. There is no
    implicit conversion from a raw value query into amplitude preparation.
    """

    def prepare(self, problem: PDEProblem) -> PreparedPDE:
        """Adapt the problem's inputs and return the validated state oracle."""


@dataclass(frozen=True)
class QHAMMethod:
    """QHAM adaptation from independently chosen grid and initial inputs."""

    config: QHAMConfig = QHAMConfig()
    method: str = "qham"
    budget: ErrorBudget | None = None

    def prepare(self, problem: PDEProblem) -> PreparedPDE:
        """Check oracle contracts, lift HAM, and generate the selected QODE circuit."""
        cfg = self.config
        layout = InitialLayout(problem.grid, problem.equation.fields, cfg.max_initial_words)
        node_weights: tuple[float, ...] = ()
        initial_source = problem.initial
        if cfg.measure_weighted and isinstance(problem.grid, SparseGraphMesh):
            node_weights = tuple(math.sqrt(v) for v in problem.grid.measures)
            if isinstance(initial_source, FieldOracleInput) and initial_source.initial is not None:
                initial_source = initial_source.initial
            if isinstance(initial_source, UniformInput):
                initial_source = ArrayInput([initial_source.value] * layout.size)
            if not isinstance(initial_source, ArrayInput):
                raise ValidationError(
                    "nonuniform weighting needs samples or measure_weighted=False"
                )
            raw = layout.encode(initial_source.values)
            stride = 1 << problem.grid.spatial_width
            initial_source = replace(
                initial_source,
                values=tuple(
                    raw[j * stride + k] * w
                    for j in range(len(layout.fields))
                    for k, w in enumerate(node_weights)
                ),
            )
        initial = require_instance(
            initial_source.prepare_initial(layout), PreparedInitial, "QHAM.initial"
        )
        initial_requirement = InputRequirement(
            "initial",
            (StatePreparationProtocol,),
            adapter=as_state_preparation,
            main_qubit=layout.width,
            adjoint=True,
            controlled=True,
            zero_input=True,
            clean_work=True,
        )
        # Reject a bad initial view before spending the spatial generation budget.
        AlgorithmContract("QHAM", (initial_requirement,)).check(
            initial=initial.preparation
        ).require()
        plan = QHAMPlan(problem.equation, cfg.order)
        if initial.norm == 0 and not plan.has_forcing:
            b = Builder("zero_pde_solution", {"target": Bits(layout.width), "signal": Bits(1)})
            b.x(b["signal"])
            state = StateOracle(annotate(b.finish(), "unitary", algorithm="zero_pde_solution"))
            report = AlgorithmContract("QHAM", (initial_requirement,)).check(
                initial=initial.preparation
            )
            return PreparedPDE(state, report, amplitude_scale=1.0)
        space = Discretization(problem.equation, problem.grid, problem.known)
        bindings = structured_fd_bindings(
            space,
            initial.preparation,
            initial_norm=initial.norm,
            derivative_encoder=problem.grid.derivative_encoding,
            max_coefficient_words=cfg.max_coefficient_words,
        ).validate(plan)
        requirements = (initial_requirement,) + tuple(
            InputRequirement(
                name,
                (BlockEncodingProtocol,),
                adapter=as_block_encoding,
                main_qubit=max(1, port.arity) * layout.width,
                adjoint=True,
                controlled=True,
            )
            for name, port in bindings.ports
        )
        report = (
            AlgorithmContract(
                "QHAM",
                requirements,
                assumptions=(
                    "The grid encodings implement the declared discrete PDE ports.",
                    "HAM convergence and the linear solver approximation need separate error validation.",
                ),
            )
            .check(
                initial=initial.preparation,
                **{name: port.encoding for name, port in bindings.ports},
            )
            .require()
        )
        banks = (
            *problem.grid.qrams,
            *initial.qrams,
            *(
                bank
                for v in problem.known.values()
                if isinstance(v, FieldOracleInput)
                for bank in v.qrams
            ),
        )
        weight = 1.0
        if cfg.measure_weighted and isinstance(problem.grid, (Grid, UniformGrid1D)):
            measure = (
                math.prod(problem.grid.spacing)
                if isinstance(problem.grid, Grid)
                else problem.grid.spacing
            )
            weight = math.sqrt(measure)
            # For v = weight*u each degree-r term scales by weight^(1-r).
            bindings = replace(
                bindings,
                initial_norm=weight * initial.norm,
                ports=tuple(
                    (
                        name,
                        PortBinding(
                            scale_block(weight ** (1 - port.arity), port.encoding), port.arity
                        ),
                    )
                    for name, port in bindings.ports
                ),
            )
        if node_weights:
            # Each tensor input is converted from weighted to physical
            # coordinates, and only the low output factor is reweighted.
            forward = FieldOracleInput.samples(node_weights, encoding="qram")
            backward = FieldOracleInput.samples(tuple(1 / w for w in node_weights), encoding="qram")
            banks = (*banks, *forward.qrams, *backward.qrams)

            def on_component(op: BlockEncoding) -> BlockEncoding:
                return tensor(identity(space.component_width), op) if space.component_width else op

            def weighted(port: PortBinding) -> PortBinding:
                encoded = port.encoding
                if port.arity:
                    one = on_component(backward.diagonal)
                    inverse = one
                    for _ in range(port.arity - 1):
                        inverse = tensor(one, inverse)
                    encoded = product(encoded, inverse)
                output = on_component(forward.diagonal)
                if port.arity > 1:
                    output = tensor(identity((port.arity - 1) * layout.width), output)
                return PortBinding(product(output, encoded), port.arity)

            bindings = replace(
                bindings, ports=tuple((name, weighted(port)) for name, port in bindings.ports)
            )
        selected_plan: SolverPlan | None = None
        budget = self.budget

        def adapt_taylor(
            generator: BlockEncoding, preparation: StatePreparation, time: float
        ) -> StateOracle:
            nonlocal selected_plan
            if budget is None:
                return taylor_qode(generator, preparation, time, degree=cfg.taylor_degree)
            selected_plan = SolverPlan.taylor(generator.alpha, time, budget)
            return planned_taylor(generator, preparation, time, plan=selected_plan)

        linear_solver = cfg.linear_solver or adapt_taylor
        model: object
        if self.method == "linear":
            if len(bindings.ports) != 1 or bindings.ports[0][1].arity != 1:
                raise ValidationError(
                    "linear evolution requires an autonomous homogeneous linear PDE"
                )
            from oracq.algorithms.input_model.initial import OracleInput
            from oracq.algorithms.input_model.ode import ODEProblem, OracleGeneratorInput
            from oracq.algorithms.qode.solver import qode_solve

            generator = bindings.ports[0][1].encoding
            shift = generator.alpha if cfg.dissipative_shift else 0.0
            if shift:
                generator = lcu(((1, generator), (-shift, identity(generator.width))))
            ode = ODEProblem(
                OracleGeneratorInput(generator, 1 << layout.width, banks),
                OracleInput(initial.preparation, bindings.initial_norm, initial.qrams),
                problem.final_time,
                dissipative=shift > 0,
                growth_shift=shift,
                evidence=f"Linear PDE generator shift {shift}",
            )
            solver = (
                linear_solver
                if isinstance(linear_solver, QODESolver)
                else QODESolver("linear_pde", linear_solver)
            )
            prepared = qode_solve(ode, method=solver).prepare().prepared
            return PreparedPDE(
                prepared.state,
                report,
                banks,
                prepared.model,
                prepared.amplitude_scale / weight if prepared.amplitude_scale is not None else None,
                node_weights,
                selected_plan,
            )
        if self.method == "carleman":
            by_degree: dict[int, list[tuple[complex, BlockEncoding]]] = {}
            for _, port in bindings.ports:
                by_degree.setdefault(port.arity, []).append((1, port.encoding))
            poly = PolynomialODE(
                layout.width,
                tuple((r, lcu(terms)) for r, terms in sorted(by_degree.items())),
                initial.preparation,
                bindings.initial_norm,
            )
            model = poly
            state = carleman_qode(
                poly,
                problem.final_time,
                linear_solver,
                cutoff=cfg.carleman_cutoff,
                dissipative_shift=cfg.dissipative_shift,
            )
            initial_factor = math.hypot(
                *(bindings.initial_norm**k for k in range(cfg.carleman_cutoff + 1))
            )
            initial_factor *= math.exp(
                float(dict(state.operation.module.attributes)["growth_rescale_log"])
            )
        else:
            lifted = qham_input_model(
                plan, bindings, eta=cfg.eta, max_blocks=cfg.max_blocks, max_terms=cfg.max_terms
            )
            if cfg.dissipative_shift:
                lifted = lifted.dissipative_shift()
            model = lifted
            state = lifted.solve(linear_solver, problem.final_time)
            try:
                initial_factor = math.exp(
                    lifted.log_initial_norm + lifted.growth_shift * problem.final_time
                )
            except OverflowError:
                initial_factor = math.inf
        attrs = dict(state.operation.module.attributes)
        scale = None
        if attrs.get("recovery_window_valid") is False:
            raise ValidationError(
                "selected Schrodinger channel is outside the non-aliased recovery window"
            )
        if "evolution_alpha" in attrs:
            try:
                scale = initial_factor / weight
                for key in ("evolution_alpha", "warp_norm", "recovery_scale"):
                    factor = attrs.get(key, 1.0)
                    if not isinstance(factor, (int, float)):
                        raise ValidationError(f"invalid QHAM normalization {key}")
                    scale *= factor
                if not math.isfinite(scale):
                    scale = None
            except OverflowError:
                scale = None
        return PreparedPDE(state, report, banks, model, scale, node_weights, selected_plan)


@dataclass(frozen=True)
class PDECircuit(SolveCircuit):
    """A prepared PDE circuit with shared export, estimation, and execution."""


@dataclass(frozen=True)
class PDEResult:
    """Backend state and physical success-channel readout of a prepared PDE."""

    state: RegisterState
    layout: InitialLayout
    backend: str
    amplitude_scale: float | None = None
    node_weights: tuple[float, ...] = ()

    def _physical(self) -> dict[str, tuple[complex, ...]]:
        names = [r.name for r in self.state.registers]
        target, signal = names.index("target"), names.index("signal")
        amplitudes = {
            values[target]: amplitude
            for values, amplitude in self.state.amplitudes.items()
            if values[signal] == 0
        }
        storage = 1 << self.layout.grid.spatial_width
        return {
            name: tuple(
                amplitudes.get(i * storage + node, 0j) for node in range(self.layout.grid.size)
            )
            for i, name in enumerate(self.layout.fields)
        }

    @property
    def success_probability(self) -> float:
        """Joint probability of zero signal and a physical output address."""
        return sum(abs(value) ** 2 for values in self._physical().values() for value in values)

    def physical_amplitudes(self, *, normalize: bool = True) -> dict[str, tuple[complex, ...]]:
        """Read physical samples; optionally normalize the joint success channel."""
        values = self._physical()
        if not normalize:
            return values
        probability = self.success_probability
        if probability <= 0:
            raise ValidationError("the physical success channel has zero probability")
        return {
            name: tuple(v / math.sqrt(probability) for v in row) for name, row in values.items()
        }

    def physical_values(self) -> dict[str, tuple[complex, ...]]:
        """Recover physical values of the generated approximation when its scale is known."""
        if self.amplitude_scale is None:
            raise ValidationError(
                "this linear solver did not supply physical magnitude recovery; read conditional amplitudes instead"
            )
        weights = self.node_weights or (1.0,) * self.layout.grid.size
        return {
            name: tuple(v * self.amplitude_scale / w for v, w in zip(row, weights, strict=True))
            for name, row in self._physical().items()
        }


class PDESolveInstance:
    """Explicit prepare/inspect/execute lifecycle for a quantum PDE algorithm.

    Preparation is cached and imports no optional quantum backend. Execution
    requires successful preparation and never silently regenerates a circuit.
    """

    def __init__(self, problem: PDEProblem, method: PDEMethod) -> None:
        self._problem = problem
        self._method = method
        self._prepared: PreparedPDE | None = None
        self._circuit: PDECircuit | None = None

    @property
    def problem(self) -> PDEProblem:
        """The problem whose configuration is captured by this instance."""
        return self._problem

    @property
    def method(self) -> PDEMethod:
        """The algorithm implementation selected for this instance."""
        return self._method

    @property
    def prepared(self) -> PreparedPDE:
        """Inspect the method's model and checked contract after preparation."""
        if self._prepared is None:
            raise ValidationError("call prepare() before inspecting or running the PDE instance")
        return self._prepared

    def prepare(self) -> PDESolveInstance:
        """Generate and validate once, then resolve every entry QRAM snapshot."""
        if self._prepared is None:
            prepared = require_instance(
                self.method.prepare(self.problem), PreparedPDE, "PDE.method"
            )
            prepared.report.require()
            layout = InitialLayout(self.problem.grid, self.problem.equation.fields)
            if prepared.state.width != layout.width:
                raise ValidationError("a PDE method must return the physical target register width")
            program = validate(prepared.state.operation.program(), require_closed=True)
            program, memory = shared_memory(program, prepared.qrams)
            if program.main != prepared.state.operation.module:
                prepared = replace(prepared, state=StateOracle(Operation.from_program(program)))
            circuit = PDECircuit(
                program,
                tuple(
                    (name, tuple(sorted(cells.items()))) for name, cells in sorted(memory.items())
                ),
            )
            self._prepared, self._circuit = prepared, circuit
        return self

    def circuit(self) -> PDECircuit:
        """Inspect or export the generated circuit after preparation."""
        if self._circuit is None:
            raise ValidationError("call prepare() before inspecting or running the PDE instance")
        return self._circuit

    def _result(self, state: RegisterState, backend: str) -> PDEResult:
        return PDEResult(
            state,
            InitialLayout(self.problem.grid, self.problem.equation.fields),
            backend,
            self.prepared.amplitude_scale,
            self.prepared.node_weights,
        )

    def run_reference(self, *, max_steps: int = 1_000_000, max_states: int = 65536) -> PDEResult:
        """Execute the prepared RIR using the reference simulator, including its snapshots."""
        from oracq.infrastructure.execution import simulate

        circuit = self.circuit()
        state = simulate(
            circuit.program, circuit.memory, max_steps=max_steps, max_states=max_states
        )
        return self._result(state, "reference")

    def run_pysparq(
        self,
        *,
        max_steps: int = 1_000_000,
        max_states: int = 65536,
        native_registry: NativeRegistry | None = None,
    ) -> PDEResult:
        """Execute with the real optional PySparQ backend and registered memory."""
        circuit = self.circuit()
        state = circuit.run_pysparq(
            max_steps=max_steps, max_states=max_states, native_registry=native_registry
        )
        return self._result(state, "pysparq")

    def run_originir_ext(self, *, max_qubits: int = 24, max_steps: int = 1_000_000) -> PDEResult:
        """Export and execute through the real optional UnifiedQuantum backend."""
        circuit = self.circuit()
        return self._result(
            circuit.run_originir_ext(max_qubits=max_qubits, max_steps=max_steps), "originir_ext"
        )


def qpde_solve(
    problem: PDEProblem,
    *,
    method: str | PDEMethod = "QHAM",
    config: QHAMConfig | None = None,
    epsilon: float | ErrorBudget | None = None,
) -> PDESolveInstance:
    """Create an unprepared solve instance with a named or application-defined method.

    Built-in methods are QHAM, linear and Carleman. Other methods implement ``PDEMethod``
    and own their input contracts. With the built-in Taylor propagator, epsilon
    applies to the discrete (possibly lifted) propagator before conditioning.
    Discretization and nonlinear truncation are separate errors.
    """
    require_instance(problem, PDEProblem, "PDE.problem")
    if isinstance(method, str):
        if method.lower() not in {"qham", "linear", "carleman"}:
            raise ValidationError("unknown PDE method; use QHAM, linear, Carleman or a PDEMethod")
        cfg = config or QHAMConfig()
        budget = (
            epsilon
            if isinstance(epsilon, ErrorBudget)
            else ErrorBudget(epsilon)
            if epsilon is not None
            else None
        )
        if budget is not None and cfg.linear_solver is not None:
            raise ValidationError("a custom linear solver owns its error budget")
        selected: PDEMethod = QHAMMethod(cfg, method.lower(), budget)
    else:
        if config is not None or epsilon is not None:
            raise ValidationError(
                "configure a custom PDE method directly instead of passing QHAM config"
            )
        if not callable(getattr(method, "prepare", None)):
            raise ValidationError("a PDE method must implement prepare(problem)")
        selected = method
    return PDESolveInstance(problem, selected)
