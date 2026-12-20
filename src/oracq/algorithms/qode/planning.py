"""Error allocation, segmented evolution and explicit hybrid readout."""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from oracq.algorithms.qlss.qlss import CKSConfig
    from oracq.algorithms.qlss.vtaa_cks import VTAAConfig
    from oracq.algorithms.qode.lchs import QuadraturePlan

from oracq.algorithms.common.qsvt import _jacobi_anger, qsvt_hamiltonian_simulation
from oracq.algorithms.common.state_preparation import apply_be_to_state
from oracq.algorithms.input_model.contracts import finite_real, positive_integer
from oracq.algorithms.input_model.operators import BlockEncoding, identity, scale
from oracq.algorithms.input_model.oracles import StateOracle, StatePreparation, annotate
from oracq.infrastructure.builder import Builder, Operation
from oracq.infrastructure.ir import Bits, Program, ValidationError


@dataclass(frozen=True)
class ErrorBudget:
    """Absolute operator error on the discrete propagator, before conditioning."""

    epsilon: float
    loading: float = 0.0
    discretization: float = 0.0
    synthesis: float = 0.0

    def __post_init__(self) -> None:
        finite_real(self.epsilon, "epsilon", minimum=0, strict=True)
        for x in (self.loading, self.discretization, self.synthesis):
            finite_real(x, "error contribution", minimum=0)
        if self.epsilon >= 1 or self.evolution <= 0:
            raise ValidationError("epsilon must be below one with positive evolution budget")

    @property
    def evolution(self) -> float:
        """Error remaining after reserving the declared contributions."""
        return self.epsilon - math.fsum((self.loading, self.discretization, self.synthesis))

    def inverse_order(self, kappa: float) -> int:
        """Full CKS series order for relative inverse error at most evolution."""
        finite_real(kappa, "kappa", minimum=1)
        if kappa == 1:
            return 1
        if kappa > 1e8:
            raise ValidationError("condition number exceeds supported CKS order")
        order = math.ceil(math.log(self.evolution) / math.log1p(-1 / kappa**2))
        if order > 128:
            raise ValidationError("requested inverse precision requires CKS order above 128")
        return max(1, order)

    def cks(self, kappa: float) -> CKSConfig:
        """Keep every Chebyshev term of the budgeted inverse polynomial."""
        from oracq.algorithms.qlss.qlss import CKSConfig

        return CKSConfig(order=self.inverse_order(kappa))

    def vtaa(self, kappa: float) -> VTAAConfig:
        """Budget the inverse polynomial and distribute marker tolerance across bands.

        This allocates errors at the component level. Amplification and
        success conditioning require a separate analysis.
        """
        from oracq.algorithms.qlss.vtaa_cks import VTAAConfig

        order = ErrorBudget(self.evolution / 2).inverse_order(kappa)
        bands = max(1, math.ceil(math.log2(kappa)))
        return VTAAConfig(
            order=order, clock_steps=bands, marker_epsilon=min(0.1, self.evolution / (2 * bands))
        )


@dataclass(frozen=True)
class SolverPlan:
    """Taylor truncation derived from the exponential remainder at alpha*time."""

    budget: ErrorBudget
    degree: int
    bound: float
    alpha_time: float
    quadrature: QuadraturePlan | None = None
    tail_bound: float = 0.0
    quadrature_bound: float = 0.0
    segments: int = 1
    segment_error: float = 0.0
    method: str = "taylor"

    @property
    def contributions(self) -> dict[str, float]:
        """Individual operator-error allocations before postselection."""
        return {
            "loading": self.budget.loading,
            "discretization": self.budget.discretization,
            "synthesis": self.budget.synthesis,
            "tail": self.tail_bound,
            "quadrature": self.quadrature_bound,
            "propagation": max(0.0, self.bound - self.tail_bound - self.quadrature_bound),
        }

    @classmethod
    def qsvt(cls, alpha: float, time: float, budget: ErrorBudget) -> SolverPlan:
        """Segment the normalized duration and allocate multiplicative error growth."""
        finite_real(alpha, "alpha", minimum=0, strict=True)
        finite_real(time, "time")
        x = abs(alpha * time)
        if not math.isfinite(x) or x > 1024:
            raise ValidationError("more than 1024 independent QSVT segments required")
        steps = max(1, math.ceil(x))
        local = math.expm1(math.log1p(budget.evolution) / steps)
        if x / steps <= min(1e-12, local / 2):
            return cls(budget, 0, x, x, segments=steps, segment_error=local, method="qsvt")
        if local < 1e-15:
            raise ValidationError("requested accuracy is below the phase synthesis precision")
        degree = _jacobi_anger(x / steps, local)[-1]
        return cls(
            budget, degree, budget.evolution, x, segments=steps, segment_error=local, method="qsvt"
        )

    @classmethod
    def lchs(cls, alpha: float, time: float, budget: ErrorBudget) -> SolverPlan:
        """Plan the square-root exponential kernel and a common Taylor degree.

        On the two lines Im(k)=±1/2 the kernel magnitude is bounded by
        exp(sqrt(2)-sqrt(abs(Re(k))/2))/pi. The Hamiltonian exponential
        contributes at most exp(alpha*time/2). Use the analytic strip
        trapezoid bound and a decreasing integral for the two discarded tails.
        All estimates assume the promised dissipative generator.
        """
        from oracq.algorithms.qode.lchs import QuadraturePlan

        finite_real(alpha, "alpha", minimum=0, strict=True)
        finite_real(time, "time", minimum=0)
        x = alpha * time
        if not math.isfinite(x) or x > 128:
            raise ValidationError("LCHS evolution exceeds the supported Taylor window")
        if x == 0:
            return cls(
                budget, 0, 0.0, 0.0, QuadraturePlan((0.0,), (1.0,), "identity"), method="lchs"
            )
        allocation = budget.evolution / 3
        c = math.exp(math.sqrt(2)) / math.pi
        strip = 16 * c * math.exp(x / 2)
        spacing = math.pi / math.log1p(strip / allocation)
        # The real-axis denominator is at least |k|. Substitute u=sqrt(k/2).
        u = max(1.0, math.log(2 * c / allocation))
        cutoff = math.ceil(2 * u * u / spacing)
        if cutoff > 10000:
            raise ValidationError("LCHS quadrature exceeds 10000 positive nodes")
        quad = QuadraturePlan.stretched_exponential(cutoff, spacing)
        mass = math.fsum(map(abs, quad.weights))
        branch = cls.taylor(
            alpha * (1 + cutoff * spacing), time, ErrorBudget(allocation / max(1.0, mass))
        )
        tail = 2 * c * math.exp(-u) / u
        disc = strip / math.expm1(math.pi / spacing)
        return cls(
            budget,
            branch.degree,
            tail + disc + branch.bound * mass,
            x,
            quad,
            tail,
            disc,
            method="lchs",
        )

    @classmethod
    def taylor(cls, alpha: float, time: float, budget: ErrorBudget) -> SolverPlan:
        """Find the smallest d with exp(x)*x^(d+1)/(d+1)! within budget."""
        finite_real(alpha, "alpha", minimum=0, strict=True)
        finite_real(time, "time", minimum=0)
        x = alpha * time
        if x == 0:
            return cls(budget, 0, 0.0, x)
        for degree in range(129):
            log_bound = x + (degree + 1) * math.log(x) - math.lgamma(degree + 2)
            if log_bound <= math.log(budget.evolution):
                return cls(budget, degree, math.exp(log_bound), x)
        raise ValidationError("Taylor degree above 128 required, reduce time or split the problem")


def segmented_hamiltonian(
    hamiltonian: BlockEncoding, time: float, *, error: float = 0.01
) -> BlockEncoding:
    """Encode exp(-iHt) with independent signal registers per QSVT segment."""
    finite_real(time, "time")
    budget = ErrorBudget(error)
    if time == 0:
        return identity(hamiltonian.width)
    from oracq.algorithms.input_model.operators import _name, block_encoding
    from oracq.algorithms.input_model.oracles import invoke, resources_for

    plan = SolverPlan.qsvt(hamiltonian.alpha, time, budget)
    steps = plan.segments
    segment = qsvt_hamiltonian_simulation(
        hamiltonian, -time * hamiltonian.alpha / steps, error=plan.segment_error
    )
    if steps * math.log(segment.alpha) > math.log(float.fromhex("0x1.fffffffffffffp+1023")):
        raise ValidationError("segmented QSVT normalization exceeds the floating-point range")
    s = segment.signal_qubits
    b = Builder(
        _name("qsvt_segments", segment.operation, steps),
        {"target": Bits(segment.width), "signal": Bits(s * steps)},
        resources_for(("segment", segment.operation)),
        attributes={
            "segments": steps,
            "segment_error": plan.segment_error,
            "requested_error": error,
            "block_error": plan.bound,
            "block_error_tier": "declared",
        },
    )
    for j in range(steps):
        invoke(
            b,
            segment.operation,
            "segment",
            target=b["target"],
            signal=b["signal"][j * s : (j + 1) * s],
        )
    return block_encoding(b.finish(), segment.alpha**steps)


def qsvt_evolution(
    generator: BlockEncoding, initial: StatePreparation, time: float, *, error: float
) -> StateOracle:
    """Evolve a declared skew-Hermitian generator G using H=iG."""
    evolution = segmented_hamiltonian(scale(1j, generator), time, error=error)
    state = apply_be_to_state(evolution, initial)
    return StateOracle(
        annotate(
            state.operation,
            "unitary",
            algorithm="qsvt_evolution",
            evolution_alpha=evolution.alpha,
            requested_error=error,
        )
    )


@dataclass(frozen=True)
class ReadoutPlan:
    """Observe a joint basis outcome or count zero-signal successes on fresh shots."""

    shots: int | None = None

    def program(self, state: StateOracle) -> Program:
        """Build RIR 0.2. Neither observations nor counts recover complex phases."""
        op: Operation = state.operation
        banks = {r.name: r.type for r in op.module.resources}
        mapping = {name: name for name in banks}
        registers = {r.name: r.type for r in op.module.registers}
        if self.shots is not None:
            positive_integer(self.shots, "shots")
            if not state.signal_qubits:
                raise ValidationError("sampling success requires a nonempty signal")
            b = Builder("CountSuccess", {"idle": Bits(1)}, banks)
            b.sample(op, "signal", "hits", shots=self.shots, value=0, resources=mapping)
            return b.finish_hybrid("hits")
        b = Builder("ObserveSolution", registers, banks)
        b.call(op, target=b["target"], signal=b["signal"], resources=mapping)
        b.measure(b["target"], "index")
        if state.signal_qubits:
            b.measure(b["signal"], "flags")
            return b.finish_hybrid("index", "flags")
        return b.finish_hybrid("index")


def _taylor_evolution(hamiltonian: BlockEncoding, time: float, degree: int) -> BlockEncoding:
    """Implement the Taylor sum with one call per power and a shared order register."""
    from oracq.algorithms.input_model.block_encoding import toggle_interval
    from oracq.algorithms.input_model.operators import _name, block_encoding
    from oracq.algorithms.input_model.oracles import gate_state_prep, invoke, resources_for

    if not degree or not time:
        return identity(hamiltonian.width)
    weights = [1.0]
    for j in range(1, degree + 1):
        weights.append(weights[-1] * (hamiltonian.alpha * time) / j)
    alpha = math.fsum(weights)
    order_width = degree.bit_length()
    prep = gate_state_prep(
        [math.sqrt(v / alpha) for v in weights] + [0] * ((1 << order_width) - len(weights))
    )
    step = hamiltonian.signal_qubits
    b = Builder(
        _name("taylor_orders", hamiltonian.operation, time, degree),
        {"target": Bits(hamiltonian.width), "signal": Bits(order_width + degree * step)},
        resources_for(("h", hamiltonian.operation)),
        attributes={"selector_width": order_width},
    )
    order = b["signal"][:order_width]
    flags = b["signal"][order_width:]
    enabled = b.local("enabled", Bits(1))
    invoke(b, prep.operation, target=order, work=order[:0])
    # On branch j, apply (-i H/alpha)^j. Independent signals ensure that
    # projections compose even when the block has a nontrivial complement.
    for j in range(degree):
        toggle_interval(b, order, enabled, j + 1, 1 << order_width)
        with b.control(enabled):
            b.global_phase(-math.pi / 2)
            invoke(
                b,
                hamiltonian.operation,
                "h",
                target=b["target"],
                signal=flags[j * step : (j + 1) * step],
            )
        toggle_interval(b, order, enabled, j + 1, 1 << order_width)
    with b.adjoint():
        invoke(b, prep.operation, target=order, work=order[:0])
    return block_encoding(b.finish(), alpha)


def planned_taylor(
    generator: BlockEncoding, initial: StatePreparation, time: float, *, plan: SolverPlan
) -> StateOracle:
    """Apply the planned Taylor polynomial to an autonomous generator."""
    if plan.method != "taylor" or plan.alpha_time != generator.alpha * time or time < 0:
        raise ValidationError("Taylor plan does not match this generator and duration")
    evolution = _taylor_evolution(scale(1j, generator), time, plan.degree)
    state = apply_be_to_state(evolution, initial)
    return StateOracle(
        annotate(
            state.operation,
            "unitary",
            algorithm="finite_taylor_qode",
            degree=plan.degree,
            evolution_alpha=evolution.alpha,
            error=plan.bound,
        )
    )


def planned_lchs(
    generator: BlockEncoding, initial: StatePreparation, time: float, *, plan: SolverPlan
) -> StateOracle:
    """Evolve all quadrature nodes in one block-diagonal Hamiltonian.

    The high-order index stores a quadrature node. Diagonal addressing is
    independent of the input operator. One Taylor circuit serves the whole
    superposition, including repeated reads from the same operator banks.
    """
    import cmath

    from oracq.algorithms.input_model.block_encoding import lcu, tensor
    from oracq.algorithms.input_model.operators import _name, block_encoding
    from oracq.algorithms.input_model.oracles import gate_state_prep, invoke, resources_for
    from oracq.algorithms.qode.ode_models import HermitianParts
    from oracq.infrastructure.ir import fuse

    quad = plan.quadrature
    if quad is None or plan.alpha_time != generator.alpha * time or time < 0:
        raise ValidationError("LCHS plan does not match this generator and duration")
    if time == 0:
        state = apply_be_to_state(identity(generator.width), initial)
        return StateOracle(
            annotate(state.operation, "unitary", algorithm="lchs_qode", evolution_alpha=1.0)
        )
    width = (len(quad.nodes) - 1).bit_length()
    bound = max(map(abs, quad.nodes))
    if not width or not bound:
        raise ValidationError("expected nonzero quadrature nodes")
    diagonal = Builder(_name("lchs_nodes", quad.nodes), {"target": Bits(width), "signal": Bits(1)})
    for i, node in enumerate(quad.nodes):
        with diagonal.control(diagonal["target"], i):
            diagonal.ry(diagonal["signal"], 2 * math.acos(node / bound))
    k = block_encoding(diagonal.finish(), bound)
    parts = HermitianParts.from_operator(scale(-1, generator))
    h = lcu(((1, tensor(identity(width), parts.h)), (1, tensor(k, parts.hermitian))))
    evolution = _taylor_evolution(h, time, plan.degree)
    mass = math.fsum(map(abs, quad.weights))
    weights = [math.sqrt(abs(v) / mass) for v in quad.weights]
    prep = gate_state_prep(weights + [0] * ((1 << width) - len(weights)))
    b = Builder(
        _name("lchs_plan", evolution.operation, quad.weights),
        {"target": Bits(generator.width), "signal": Bits(width + evolution.signal_qubits)},
        resources_for(("evolution", evolution.operation)),
        attributes={"selector_width": width},
    )
    index = b["signal"][:width]
    invoke(b, prep.operation, target=index, work=index[:0])
    for i, weight in enumerate(quad.weights):
        with b.control(index, i):
            b.global_phase(cmath.phase(weight))
    invoke(
        b,
        evolution.operation,
        "evolution",
        target=fuse(b["target"], index),
        signal=b["signal"][width:],
    )
    with b.adjoint():
        invoke(b, prep.operation, target=index, work=index[:0])
    block = block_encoding(b.finish(), mass * evolution.alpha)
    state = apply_be_to_state(block, initial)
    return StateOracle(
        annotate(
            state.operation,
            "unitary",
            algorithm="lchs_qode",
            quadrature_kernel=quad.kernel,
            branch_count=len(quad.nodes),
            evolution_alpha=block.alpha,
            taylor_degree=plan.degree,
            tail_bound=plan.tail_bound,
            quadrature_bound=plan.quadrature_bound,
            error=plan.bound,
        )
    )
