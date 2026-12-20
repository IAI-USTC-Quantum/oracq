"""Reference execution of RIR 0.2 with live projections and fresh sampler invocations."""

from __future__ import annotations

import math
import random
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace
from decimal import MAX_EMAX, MIN_EMIN, Context, Decimal, localcontext

from oracq.infrastructure import ir
from oracq.infrastructure.execution import (
    RegisterState,
    _evolve,
    _read_view,
    _reference_events,
    _ReferenceEvent,
    _write_view,
    check_memory,
    expanded_steps,
    simulate,
)
from oracq.infrastructure.ir import (
    Classical,
    If,
    Instruction,
    Measure,
    Program,
    Ref,
    Repeat,
    Sample,
    ValidationError,
)
from oracq.infrastructure.validation import require, validate

_Memory = Mapping[str, Sequence[int] | Mapping[int, int]]
_Amplitudes = dict[tuple[int, ...], complex]
# Inner sample counts can be exponentially unlikely. Keep the scale through
# subsequent measurements, independent of the caller's decimal context.
_WEIGHTS = Context(prec=40, Emin=MIN_EMIN, Emax=MAX_EMAX)
_ONE = Decimal(1)
_ZERO = Decimal(0)


@dataclass(frozen=True)
class HybridBranch:
    """Probability, final classical store and normalized live state of one history."""

    probability: float
    words: dict[str, int]
    state: RegisterState
    _weight: Decimal | None = field(default=None, repr=False, compare=False, kw_only=True)

    def _mass(self) -> Decimal:
        return self._weight if self._weight is not None else Decimal.from_float(self.probability)


@dataclass(frozen=True)
class HybridResult:
    """A mixture of histories, including those that yield identical output words."""

    outputs: tuple[str, ...]
    branches: tuple[HybridBranch, ...]

    def distribution(self) -> dict[tuple[int, ...], float]:
        """Sum probabilities for equal outputs, in the requested word order."""
        groups: dict[tuple[int, ...], Decimal] = defaultdict(Decimal)
        with localcontext(_WEIGHTS):
            for branch in self.branches:
                groups[tuple(branch.words[k] for k in self.outputs)] += branch._mass()
        return {key: float(value) for key, value in sorted(groups.items())}

    def probability(
        self, event: Mapping[str, int], *, given: Mapping[str, int] | None = None
    ) -> float:
        """Return the probability of named output equalities, optionally conditioned.

        Each map denotes a conjunction. Omitted outputs are marginalized. A
        condition of zero probability raises ValidationError.
        """
        return float(self.probability_decimal(event, given=given))

    def probability_decimal(
        self, event: Mapping[str, int], *, given: Mapping[str, int] | None = None
    ) -> Decimal:
        """Return a numerical probability with a wider exponent range than a float.

        The underlying quantum evolution still uses floating-point amplitudes.
        The extra range preserves rare binomial tails and their conditional ratios.
        """
        condition = {} if given is None else given
        for terms in (event, condition):
            require(isinstance(terms, Mapping), "expected a map of output equalities")
            for name, value in terms.items():
                require(name in self.outputs, f"unknown hybrid output: {name}")
                require(type(value) is int and value >= 0, "expected a natural output value")
        require(bool(event), "expected a nonempty output event")

        def matches(branch: HybridBranch, terms: Mapping[str, int]) -> bool:
            return all(branch.words[k] == v for k, v in terms.items())

        selected = [b for b in self.branches if matches(b, condition)]
        with localcontext(_WEIGHTS):
            total = sum((b._mass() for b in selected), _ZERO)
            require(total > 0, "cannot condition on a zero-probability event")
            joint = sum((b._mass() for b in selected if matches(b, event)), _ZERO)
            return joint / total


def _classical(node: Classical, words: dict[str, int]) -> int:
    args = [words[arg] if isinstance(arg, str) else arg for arg in node.arguments]
    a = args[0]
    match node.op:
        case "copy":
            return a
        case "popcount":
            return a.bit_count()
        case "parity":
            return a.bit_count() % 2
        case "add":
            return a + args[1]
        case "sub":
            return max(a - args[1], 0)
        case "xor":
            return a ^ args[1]
        case "and":
            return a & args[1]
        case "or":
            return a | args[1]
        case "eq":
            return int(a == args[1])
        case "lt":
            return int(a < args[1])
        case "ge":
            return int(a >= args[1])
        case "select":
            return args[1] if a else args[2]
    raise ValidationError(f"unknown classical operation: {node.op}")


def _project(state: RegisterState, view: Ref, reset: bool) -> dict[int, _Amplitudes]:
    """Keep unmeasured amplitudes coherent inside each outcome sector."""
    index = {r.name: i for i, r in enumerate(state.registers)}
    sectors: dict[int, _Amplitudes] = defaultdict(dict)
    for basis, amp in state.amplitudes.items():
        word = _read_view(index, view, basis)
        target = _write_view(index, view, basis, 0) if reset else basis
        sectors[word][target] = amp
    return sectors


def _masses(sectors: dict[int, _Amplitudes]) -> dict[int, float]:
    weights = {
        word: math.fsum(abs(amp) ** 2 for amp in sector.values())
        for word, sector in sorted(sectors.items())
    }
    require(math.isclose(math.fsum(weights.values()), 1, abs_tol=1e-12), "lost probability mass")
    return weights


def _binomial(n: int, hit: float, miss: float, limit: int) -> dict[int, Decimal]:
    """Compute the hit-count law in linear space and time, starting at its mode."""
    if hit == 0 or miss == 0:
        return {n if hit else 0: _ONE}
    require(n + 1 <= limit, "sample count exceeds the branch budget")
    mode = min(n, int((n + 1) * hit / (hit + miss)))
    odds = Decimal.from_float(hit) / Decimal.from_float(miss)
    weights = [_ZERO] * (n + 1)
    weights[mode] = _ONE
    for k in range(mode, 0, -1):
        weights[k - 1] = weights[k] * k / ((n - k + 1) * odds)
    for k in range(mode, n):
        weights[k + 1] = weights[k] * (n - k) * odds / (k + 1)
    total = sum(weights, _ZERO)
    return {k: w / total for k, w in enumerate(weights)}


def _draw(weights: dict[int, float], rng: random.Random) -> int:
    if len(weights) == 1:
        return next(iter(weights))
    return rng.choices(tuple(weights), weights=tuple(weights.values()))[0]


class _Machine:
    def __init__(
        self,
        program: Program,
        memory: _Memory | None,
        max_steps: int,
        max_states: int,
        max_branches: int,
        rng: random.Random | None,
    ) -> None:
        validate(program, require_closed=True)
        require(program.version == ir.HYBRID_VERSION, "hybrid execution requires RIR 0.2")
        for bound in (max_steps, max_states, max_branches):
            require(type(bound) is int and bound > 0, "execution budgets must be positive integers")
        self.main = program.main
        self.dependencies = tuple(m for m in program.modules if m.name != program.entry)
        self.memory = check_memory(program, memory)
        self.max_branches = max_branches
        self.max_states = max_states
        self.max_steps = max_steps
        self.remaining = max_steps
        self.rng = rng
        self.samplers: dict[Sample, tuple[int, dict[int, float]]] = {}
        self.segments: dict[
            tuple[Instruction, ...], tuple[int, Program, tuple[_ReferenceEvent, ...] | None]
        ] = {}

    def charge(self, steps: int) -> None:
        self.remaining -= steps
        require(self.remaining >= 0, "hybrid execution exceeds the step budget")

    def choices(self, weights: dict[int, float]) -> dict[int, Decimal]:
        if self.rng is not None:
            return {_draw(weights, self.rng): _ONE}
        return {word: Decimal.from_float(p) for word, p in weights.items()}

    def sample(self, node: Sample) -> dict[int, Decimal]:
        if node not in self.samplers:
            source = Program(node.module, self.dependencies)
            cost = 1 + expanded_steps(source, self.max_steps)
            self.charge(cost * node.shots)
            banks = {
                r.name: self.memory[actual]
                for r, actual in zip(source.main.resources, node.resources, strict=True)
            }
            state = simulate(source, banks, max_steps=self.max_steps, max_states=self.max_states)
            weights = _masses(_project(state, node.register, False))
            self.samplers[node] = cost, weights
        else:
            cost, weights = self.samplers[node]
            self.charge(cost * node.shots)
        if node.value is None:
            return self.choices(weights)
        hit = weights.get(node.value, 0.0)
        miss = math.fsum(w for k, w in weights.items() if k != node.value)
        if self.rng is not None:
            p = hit / (hit + miss)
            return {sum(self.rng.random() < p for _ in range(node.shots)): _ONE}
        return _binomial(node.shots, hit, miss, self.max_branches)

    def observe(self, node: Measure | Sample, branch: HybridBranch) -> list[HybridBranch]:
        if isinstance(node, Measure):
            sectors = _project(branch.state, node.register, node.reset)
            weights = _masses(sectors)
            choices = self.choices(weights)
        else:
            choices = self.sample(node)
        require(len(choices) <= self.max_branches, "observation exceeds the branch budget")
        result = []
        for word, probability in choices.items():
            state = branch.state
            if isinstance(node, Measure):
                norm = math.sqrt(weights[word])
                state = RegisterState(
                    state.registers, {k: a / norm for k, a in sectors[word].items()}
                )
            weight = _ONE if self.rng is not None else branch._mass() * probability
            result.append(
                HybridBranch(float(weight), branch.words | {node.target: word}, state, _weight=weight)
            )
        return result

    def evolve(
        self, segment: tuple[Instruction, ...], branches: list[HybridBranch]
    ) -> list[HybridBranch]:
        if segment not in self.segments:
            entry = replace(self.main, body=segment)
            circuit = Program(entry.name, (entry, *self.dependencies))
            cost = expanded_steps(circuit, self.max_steps)
            # Reuse small immutable event streams across histories and trajectories.
            # Retain lazy traversal for large calls and structured repetitions.
            stream = tuple(_reference_events(circuit, self.max_steps)) if cost <= 4096 else None
            self.segments[segment] = cost, circuit, stream
        cost, circuit, stream = self.segments[segment]
        self.charge(cost * len(branches))
        return [
            replace(
                b,
                state=_evolve(
                    circuit,
                    self.memory,
                    b.state.amplitudes,
                    stream if stream is not None else _reference_events(circuit, self.max_steps),
                    self.max_states,
                ),
            )
            for b in branches
        ]

    def execute(
        self, nodes: tuple[Instruction, ...], branches: list[HybridBranch]
    ) -> list[HybridBranch]:
        # Run consecutive circuit instructions as a single static segment.
        start = 0
        for i, node in enumerate(nodes):
            if not isinstance(node, (Classical, If, Repeat, Measure, Sample)):
                continue
            if start < i:
                branches = self.evolve(nodes[start:i], branches)
            start = i + 1
            self.charge(len(branches))
            if isinstance(node, Repeat):
                if node.body:
                    for _ in range(node.count):
                        self.charge(len(branches))
                        branches = self.execute(node.body, branches)
                continue
            result: list[HybridBranch] = []
            for branch in branches:
                if isinstance(node, Classical):
                    value = _classical(node, branch.words)
                    result.append(replace(branch, words=branch.words | {node.target: value}))
                elif isinstance(node, If):
                    if branch.words[node.condition] == node.value:
                        result.extend(self.execute(node.body, [branch]))
                    else:
                        result.append(branch)
                else:
                    result.extend(self.observe(node, branch))
                require(
                    len(result) <= self.max_branches, "hybrid execution exceeds the branch budget"
                )
            branches = result
        if start < len(nodes):
            branches = self.evolve(nodes[start:], branches)
        return branches

    def run(self) -> list[HybridBranch]:
        self.remaining = self.max_steps
        initial = RegisterState(self.main.registers, {(0,) * len(self.main.registers): 1 + 0j})
        return self.execute(self.main.body or (), [HybridBranch(1.0, {}, initial)])


def simulate_hybrid(
    program: Program,
    memory: _Memory | None = None,
    *,
    max_steps: int = 1_000_000,
    max_states: int = 65536,
    max_branches: int = 4096,
) -> HybridResult:
    """Enumerate RIR 0.2 histories from zero using floating-point amplitudes.

    The step budget includes all executed branches and fresh preparations.
    The state bound applies per history. The branch bound limits live histories.
    Equal outputs are combined only when requesting the classical distribution.
    """
    machine = _Machine(program, memory, max_steps, max_states, max_branches, None)
    with localcontext(_WEIGHTS):
        result = HybridResult(program.outputs, tuple(machine.run()))
    require(math.isclose(math.fsum(result.distribution().values()), 1), "lost probability mass")
    return result


def sample_hybrid(
    program: Program,
    shots: int,
    memory: _Memory | None = None,
    *,
    seed: int | None = None,
    max_steps: int = 1_000_000,
    max_states: int = 65536,
) -> dict[tuple[int, ...], int]:
    """Run independent whole-program trajectories and return observed output counts.

    Each trajectory starts with zeroed live registers and a new classical store.
    The step budget applies per trajectory. Inner Sample shots are independent
    of the outer shot count. Supplying a seed makes the draws reproducible.
    """
    require(type(shots) is int and shots > 0, "shots must be a positive integer")
    machine = _Machine(program, memory, max_steps, max_states, 1, random.Random(seed))
    counts: Counter[tuple[int, ...]] = Counter()
    for _ in range(shots):
        (branch,) = machine.run()
        counts[tuple(branch.words[key] for key in program.outputs)] += 1
    return dict(sorted(counts.items()))
