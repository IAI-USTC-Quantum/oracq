"""Lossless scientific views and evidence attached to an immutable RIR program."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass
from enum import StrEnum
from typing import cast

from oracq.algorithms.common.arithmetic import FixedFormat
from oracq.algorithms.input_model.operators import BlockEncoding, _layout, _normalization
from oracq.algorithms.input_model.oracles import StatePreparation, XorDatabase
from oracq.infrastructure.builder import Operation
from oracq.infrastructure.ir import Module, Program, ValidationError
from oracq.infrastructure.linking import capability_table
from oracq.infrastructure.serialization import _unique, dumps
from oracq.infrastructure.validation import access_ports, validate


class EvidenceTier(StrEnum):
    """Origin of a claim. A reference to a theorem still needs independent checking."""

    DECLARED = "declared"
    WITNESSED = "witnessed"
    CERTIFIED = "certified"


@dataclass(frozen=True)
class Evidence:
    """A mathematical claim and its external evidence reference."""

    claim: str
    tier: EvidenceTier = EvidenceTier.DECLARED
    theorem: str = ""
    digest: str = ""

    def __post_init__(self) -> None:
        if not self.claim or not isinstance(self.tier, EvidenceTier):
            raise ValidationError("evidence requires a claim and a tier")
        if self.tier != EvidenceTier.DECLARED and (
            len(self.digest) != 64 or any(c not in "0123456789abcdef" for c in self.digest)
        ):
            raise ValidationError("evidence requires a SHA-256 digest")
        if self.tier == EvidenceTier.CERTIFIED and not self.theorem:
            raise ValidationError("certified references require a theorem")


@dataclass(frozen=True)
class ExactConstant:
    """A rational coefficient, optionally multiplied by pi."""

    numerator: int
    denominator: int = 1
    times_pi: bool = False

    def __post_init__(self) -> None:
        if (
            type(self.numerator) is not int
            or type(self.denominator) is not int
            or self.denominator <= 0
        ):
            raise ValidationError("expected integer numerator and positive denominator")
        if type(self.times_pi) is not bool:
            raise ValidationError("times_pi must be boolean")

    def rotation(self, axis: str) -> Operation:
        """Serialize the exact angle alongside its executable floating-point rotation."""
        from oracq.algorithms.input_model.operators import _name
        from oracq.infrastructure.builder import Builder
        from oracq.infrastructure.ir import Bits

        if axis not in {"rx", "ry", "rz", "phase"}:
            raise ValidationError("expected a single-axis rotation or phase")
        b = Builder(
            _name("exact", axis, self),
            {"target": Bits(1)},
            attributes={
                "angle_numerator": self.numerator,
                "angle_denominator": self.denominator,
                "angle_times_pi": self.times_pi,
                "oracle_paradigm": "unitary",
            },
        )
        b.gate(axis, b["target"], float(self))
        return b.finish()

    def __float__(self) -> float:
        return self.numerator / self.denominator * (math.pi if self.times_pi else 1.0)


@dataclass(frozen=True)
class MemoryBankContract:
    """A named little-endian bank with zero-default cells."""

    name: str
    address_width: int
    data_width: int
    encoding: str = "uint"
    zero_safe: bool | None = None

    def __post_init__(self) -> None:
        if (
            not self.name
            or type(self.address_width) is not int
            or type(self.data_width) is not int
            or (self.zero_safe is not None and type(self.zero_safe) is not bool)
            or self.encoding not in {"uint", "fixed", "dyadic_angle"}
            or min(self.address_width, self.data_width) < 1
        ):
            raise ValidationError("unsupported bank format")


@dataclass(frozen=True)
class UnitaryContract:
    """Ordered public ports and private work, in low-to-high wire order."""

    name: str
    role: str
    ports: tuple[tuple[str, str, int], ...]
    locals: tuple[tuple[str, int], ...]
    banks: tuple[MemoryBankContract, ...]
    supports_controlled: bool
    supports_adjoint: bool
    cleanup_mode: str
    error_model: str
    attributes: tuple[tuple[str, str | bool | int | float], ...]
    evidence: tuple[Evidence, ...]


@dataclass(frozen=True)
class BlockEncodingContract(UnitaryContract):
    """Projected block, with exact normalization and named zero-projection spans."""

    alpha: tuple[int, int]
    signal_layout: tuple[tuple[str, int, int], ...]
    physical_dim: int
    block_error: float | None
    hermitian: bool | None
    self_adjoint_extension: bool | None


@dataclass(frozen=True)
class StatePrepContract(UnitaryContract):
    """Preparation with explicit input and auxiliary output obligations."""

    work_mode: str | None
    zero_input: bool | None
    norm: float | None
    state_error: float | None


@dataclass(frozen=True)
class ReversibleOracleContract(UnitaryContract):
    """Read and write roles for a reversible database, phase or arithmetic oracle."""

    reads: tuple[str, ...]
    writes: tuple[str, ...]
    fixed_format: FixedFormat | None
    rounding: str | None
    address_order: str | None
    sparsity: int | None
    domain: str | None
    max_error: float | None


@dataclass(frozen=True)
class ReversibleOracle:
    """A reversible role whose access pattern is defined by its serialized contract."""

    operation: Operation

    @property
    def contract(self) -> ReversibleOracleContract:
        """Extract and validate the actual read/write layout and numerical format."""
        p = self.operation.program()
        contract = _contract(p.main, capability_table(p)[p.entry])
        if not isinstance(contract, ReversibleOracleContract):
            raise ValidationError("expected a declared reversible oracle")
        return contract


def restore_view(
    program: Program | Operation,
) -> BlockEncoding | StatePreparation | XorDatabase | ReversibleOracle | Operation:
    """Restore the declared role only. Other reversible roles retain their operation."""
    op = Operation.from_program(program) if isinstance(program, Program) else program
    op.program().require_static()
    role = dict(op.module.attributes).get("oracle_paradigm")
    if role == "block_encoding":
        return BlockEncoding(op)
    if role == "state_prep_isometry":
        return StatePreparation(op)
    if role == "database_xor" and tuple(r.name for r in op.module.registers) == ("address", "data"):
        return XorDatabase(op)
    if role in {
        "database_xor",
        "sparse_location_inplace",
        "sparse_entry_xor",
        "reversible_function",
        "phase_oracle",
    }:
        view = ReversibleOracle(op)
        _ = view.contract
        return view
    return op


def _contract(m: Module, caps: dict[str, bool]) -> UnitaryContract:
    attrs = dict(m.attributes)
    role = str(attrs.get("oracle_paradigm", "unitary"))
    cleanup = str(attrs.get("cleanup_mode", "unitary"))
    error = str(
        attrs.get("error_model", "block_op" if role == "block_encoding" else "worst_case_op")
    )
    if cleanup not in {"unitary", "mbu_phase_tracked"} or error not in {
        "worst_case_op",
        "block_op",
        "tail_trace_distance",
    }:
        raise ValidationError("unknown cleanup mode or error model")
    for key in ("zero_input", "clean_work", "hermitian", "self_adjoint_extension", "dissipative"):
        if key in attrs and type(attrs[key]) is not bool:
            raise ValidationError(f"expected boolean {key}")
    for key in ("block_error", "sigma_min", "max_error", "state_error", "norm"):
        if key in attrs and (type(attrs[key]) not in (int, float) or float(attrs[key]) < 0):
            raise ValidationError(f"expected nonnegative {key}")
    claims = []
    for key in (
        "hermitian",
        "self_adjoint_extension",
        "dissipative",
        "sigma_min",
        "error",
        "max_error",
        "block_error",
        "state_error",
        "norm",
        "zero_input",
        "clean_work",
    ):
        if key in attrs:
            try:
                tier = EvidenceTier(str(attrs.get(key + "_tier", "declared")))
            except ValueError as exc:
                raise ValidationError("invalid claim tier") from exc
            claims.append(
                Evidence(
                    key,
                    tier,
                    str(attrs.get(key + "_theorem", "")),
                    str(attrs.get(key + "_digest", "")),
                )
            )
    ports = tuple((r.name, r.type.kind, r.type.width) for r in m.registers)
    widths = {name: w for name, _, w in ports}
    common = (
        m.name,
        role,
        ports,
        tuple((r.name, r.type.width) for r in m.locals),
        tuple(
            MemoryBankContract(
                r.name,
                r.type.address_width,
                r.type.data_width,
                str(attrs.get(r.name + "_encoding", "uint")),
                cast(bool | None, attrs.get(r.name + "_zero_safe")),
            )
            for r in m.resources
        ),
        caps["supports_controlled"],
        caps["supports_adjoint"],
        cleanup,
        error,
        m.attributes,
        tuple(claims),
    )
    if role == "block_encoding":
        if tuple(widths) != ("target", "signal") or "be_alpha" not in attrs:
            raise ValidationError("block encoding requires target, signal and alpha")
        alpha = _normalization(attrs)
        layout = _layout(attrs, widths["signal"])
        dim = attrs.get("physical_dim", 1 << widths["target"])
        if type(dim) is not int or not 0 < dim <= 1 << widths["target"]:
            raise ValidationError("invalid physical dimension")
        return BlockEncodingContract(
            *common,
            alpha=(alpha.numerator, alpha.denominator),
            signal_layout=layout,
            physical_dim=dim,
            block_error=cast(float | None, attrs.get("block_error")),
            hermitian=cast(bool | None, attrs.get("hermitian")),
            self_adjoint_extension=cast(bool | None, attrs.get("self_adjoint_extension")),
        )
    if (
        role == "unitary"
        and attrs.get("density_model") == "purification_access"
        and "environment" in widths
    ):
        return StatePrepContract(
            *common,
            work_mode="purification_env",
            zero_input=cast(bool | None, attrs.get("zero_input")),
            norm=cast(float | None, attrs.get("norm", attrs.get("density_norm"))),
            state_error=cast(float | None, attrs.get("state_error")),
        )
    if role in {"state_prep_isometry", "purification_access"}:
        if role == "state_prep_isometry" and tuple(widths) != ("target", "work"):
            raise ValidationError("state preparation needs ordered target and work ports")
        mode = cast(str | None, attrs.get("work_mode"))
        if mode is None:
            if role == "purification_access":
                mode = "purification_env"
            elif "clean_work" in attrs:
                mode = "clean_exit" if attrs["clean_work"] else "postselect_zero"
        if mode not in {None, "clean_exit", "postselect_zero", "purification_env"} or (
            (mode == "clean_exit") != (attrs.get("clean_work") is True)
            and role == "state_prep_isometry"
        ):
            raise ValidationError("inconsistent state preparation work mode")
        return StatePrepContract(
            *common,
            work_mode=mode,
            zero_input=cast(bool | None, attrs.get("zero_input")),
            norm=cast(float | None, attrs.get("norm", attrs.get("density_norm"))),
            state_error=cast(float | None, attrs.get("state_error")),
        )
    if role in {
        "database_xor",
        "sparse_location_inplace",
        "sparse_entry_xor",
        "reversible_function",
        "phase_oracle",
    }:
        reads, writes = access_ports(m)
        fmt = None
        if all(k in attrs for k in ("fixed_width", "fixed_fraction", "fixed_signed")):
            fmt = FixedFormat(
                cast(int, attrs["fixed_width"]),
                cast(int, attrs["fixed_fraction"]),
                cast(bool, attrs["fixed_signed"]),
            )
        if "address_order" in attrs and attrs["address_order"] not in {"row_low", "col_low"}:
            raise ValidationError("expected row_low or col_low addressing")
        if "sparsity" in attrs and (
            type(attrs["sparsity"]) is not int or int(attrs["sparsity"]) < 1
        ):
            raise ValidationError("invalid sparsity")
        return ReversibleOracleContract(
            *common,
            reads=reads,
            writes=writes,
            fixed_format=fmt,
            address_order=cast(str | None, attrs.get("address_order")),
            rounding=cast(str | None, attrs.get("rounding")),
            domain=cast(str | None, attrs.get("domain")),
            max_error=cast(float | None, attrs.get("max_error")),
            sparsity=cast(int | None, attrs.get("sparsity")),
        )
    return UnitaryContract(*common)


@dataclass(frozen=True)
class ContractManifest:
    """Derive a sidecar deterministically from a validated program, including dependencies."""

    program_digest: str
    entry: str
    modules: tuple[UnitaryContract, ...]

    @classmethod
    def from_program(cls, program: Program) -> ContractManifest:
        """Fingerprint the exact serialized program and extract all contracts."""
        validate(program)
        caps = capability_table(program)
        return cls(
            hashlib.sha256(dumps(program).encode()).hexdigest(),
            program.entry,
            tuple(
                _contract(m, caps[m.name]) for m in sorted(program.modules, key=lambda m: m.name)
            ),
        )

    def dumps(self) -> str:
        """Return canonical JSON with no loss of ordered port information."""
        return json.dumps(asdict(self), sort_keys=True, allow_nan=False)

    @classmethod
    def verify(cls, program: Program, document: str) -> ContractManifest:
        """Reject stale or altered documents, including changes to evidence labels."""
        expected = cls.from_program(program)
        try:
            canonical = json.dumps(
                json.loads(document, object_pairs_hook=_unique), sort_keys=True, allow_nan=False
            )
        except ValueError as exc:
            raise ValidationError("invalid manifest JSON") from exc
        if canonical != expected.dumps():
            raise ValidationError("manifest disagrees with the program")
        return expected
