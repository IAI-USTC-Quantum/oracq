"""Optional translation validation with an explicitly selected OracqVerify executable."""

from __future__ import annotations

import hashlib
import json
import math
import re
import subprocess
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import TYPE_CHECKING, TypeAlias

from oracq.infrastructure.ir import Program, ValidationError
from oracq.infrastructure.serialization import dumps

if TYPE_CHECKING:
    from oracq.algorithms.common.arithmetic import FixedFormat
    from oracq.infrastructure.mathfunc.graph import MathProgram

RationalInput: TypeAlias = int | str | Fraction
Domain: TypeAlias = Mapping[str, Sequence[RationalInput]]


def _rational(value: RationalInput) -> Fraction:
    if type(value) is int or isinstance(value, Fraction):
        return Fraction(value)
    if (
        isinstance(value, str)
        and len(value) <= 1024
        and re.fullmatch(
            r"[+-]?(?:(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?|[0-9]+/[0-9]+)",
            value,
        )
    ):
        try:
            return Fraction(value)
        except ZeroDivisionError as exc:
            raise ValidationError("a rational denominator cannot be zero") from exc
    raise ValidationError("use an integer, Fraction, or exact decimal or fraction string")


def _pair(value: Fraction) -> list[int]:
    return [value.numerator, value.denominator]


def _budget(value: RationalInput) -> Fraction:
    result = _rational(value)
    if result < 0:
        raise ValidationError("a verification budget cannot be negative")
    return result


def _domain(domain: Domain | None) -> dict[str, list[list[int]]]:
    if domain is None:
        return {}
    if not isinstance(domain, Mapping):
        raise ValidationError("the domain must map input names to inclusive pairs")
    result = {}
    for name, interval in domain.items():
        if (
            not isinstance(name, str)
            or not isinstance(interval, (tuple, list))
            or len(interval) != 2
        ):
            raise ValidationError("expected a pair of inclusive endpoints for each input")
        lo, hi = map(_rational, interval)
        if lo > hi:
            raise ValidationError(f"empty interval for input {name!r}")
        result[name] = [_pair(lo), _pair(hi)]
    return result


def _unique(items: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(items)
    if len(result) != len(items):
        raise ValidationError("duplicate JSON key")
    return result


def _ratio(value: object) -> Fraction:
    if (
        not isinstance(value, list)
        or len(value) != 2
        or any(type(v) is not int for v in value)
        or value[1] <= 0
    ):
        raise ValidationError("invalid rational in verification report")
    return Fraction(value[0], value[1])


def _count(value: object) -> int:
    if type(value) is not int or value < 0:
        raise ValidationError("invalid count in verification report")
    return value


def _wires(program: Program) -> int:
    return sum(r.type.width for r in program.main.registers)


def _check_math_report(
    details: dict[str, object],
    target: Program,
    inputs: int,
    budget: Fraction | None,
    *,
    exported: bool = False,
) -> None:
    if (
        details.get("verified") is not True
        or details.get("mode") != ("math-export" if exported else "math-lowering")
        or details.get("version") != "0.1"
        or details.get("equivalence") != "fixed-point-xor-matrix"
        or details.get("entry") != target.entry
        or _count(details.get("public_wires")) != _wires(target)
        or _count(details.get("input_bits")) != inputs
        or _count(details.get("checked_inputs")) != 1 << inputs
        or _count(details.get("flagged_inputs")) > 1 << inputs
        or not 0 < _count(details.get("definitions")) <= len(target.modules)
        or "accuracy" not in details
    ):
        raise ValidationError("unexpected math lowering report")
    if exported and (
        details.get("workspace") != "zero-extended"
        or _count(details.get("physical_wires")) < _wires(target)
    ):
        raise ValidationError("inconsistent math export verification report")
    _count(details.get("peak_local_wires"))
    accuracy = details["accuracy"]
    if budget is None and accuracy is None:
        return
    if (
        not isinstance(accuracy, dict)
        or accuracy.get("metric") != "grid-max-absolute"
        or _ratio(accuracy.get("budget")) != budget
        or budget is None
        or not 0 <= _ratio(accuracy.get("maximum")) <= budget
        or not 0 < _count(accuracy.get("checked_inputs")) <= 1 << inputs
        or not isinstance(accuracy.get("witness"), list)
    ):
        raise ValidationError("missing or inconsistent numerical verification report")
    for item in accuracy["witness"]:
        _ratio(item)


def _check_grid(
    mir: MathProgram,
    fmt: FixedFormat,
    bounds: dict[str, list[list[int]]],
    details: dict[str, object],
) -> None:
    """Check the reported cardinality and witness against the requested input grid."""
    accuracy = details["accuracy"]
    if not isinstance(accuracy, dict):
        return
    from oracq.infrastructure.mathfunc.graph import Parameter

    parameters = tuple(
        item
        for p in mir.function_map[mir.entry].parameters
        for item in (
            (Parameter(p.name + "_real"), Parameter(p.name + "_imag"))
            if p.kind == "complex"
            else (p,)
        )
    )
    if len(accuracy["witness"]) != len(parameters) or bounds.keys() - {p.name for p in parameters}:
        raise ValidationError("verification report does not match the input domain")
    count = 1
    for p, item in zip(parameters, accuracy["witness"], strict=True):
        if p.kind == "real":
            scale = 1 << fmt.fraction
            limit = 1 << (fmt.width - int(fmt.signed))
            lo, hi = (-limit if fmt.signed else 0), limit - 1
        elif p.kind in {"index", "bool"}:
            scale = 1
            lo, hi = 0, (1 << (p.width or 1)) - 1
        else:
            raise ValidationError("unsupported numerical grid")
        if p.name in bounds:
            low, high = bounds[p.name]
            lo = max(lo, math.ceil(_ratio(low) * scale))
            hi = min(hi, math.floor(_ratio(high) * scale))
        code = _ratio(item) * scale
        if code.denominator != 1 or not lo <= code <= hi:
            raise ValidationError("verification witness outside the requested input grid")
        count *= hi - lo + 1
    if count != accuracy["checked_inputs"] or count + _count(details["flagged_inputs"]) > _count(
        details["checked_inputs"]
    ):
        raise ValidationError("inconsistent verification grid size")


@dataclass(frozen=True)
class VerificationReport:
    """Result of one accepted verifier invocation.

    The SHA-256 digests identify the exact UTF-8 files sent to the checker.
    To establish a result again, rerun the verifier on the artifacts. A saved
    report is a diagnostic record and has no authority to skip verification.
    """

    evidence: dict[str, object]
    sha256: dict[str, str]
    contract: dict[str, object] | None

    @property
    def maximum_error(self) -> Fraction | None:
        """Return the measured grid error, if a numerical claim was requested."""
        accuracy = self.evidence.get("accuracy")
        return _ratio(accuracy["maximum"]) if isinstance(accuracy, dict) else None

    @property
    def operator_bound(self) -> Fraction | None:
        """Return the absolute operator-norm bound for a circuit optimization."""
        if self.evidence.get("metric") == "operator-norm":
            return _ratio(self.evidence.get("bound"))
        return None

    def to_dict(self) -> dict[str, object]:
        """Return the evidence, input hashes and independent contract as JSON data."""
        return {**self.evidence, "sha256": self.sha256, "contract": self.contract}


@dataclass(frozen=True)
class CompilerVerifier:
    """Check individual translations with an external OracqVerify executable.

    Args:
        executable: Explicit path to a trusted, compatible executable. No PATH
            lookup, network access or automatic installation is performed.
        timeout: Maximum number of seconds per invocation.

    The checker must accept the requested translation and produce the matching
    report. Unsupported input, a missing executable, a timeout, malformed output
    and a rejected claim all raise ValidationError.
    """

    executable: str | Path
    timeout: float = 300

    def _invoke(
        self, command: str, files: dict[str, str], contract: dict[str, object] | None = None
    ) -> VerificationReport:
        if not math.isfinite(self.timeout) or self.timeout <= 0:
            raise ValidationError("the verification timeout must be finite and positive")
        exe = Path(self.executable).expanduser().resolve()
        if contract is not None:
            files = {**files, "contract.json": json.dumps(contract, sort_keys=True) + "\n"}
        with tempfile.TemporaryDirectory(prefix="oracq-check-") as directory:
            paths = [Path(directory) / name for name in files]
            hashes = {}
            for path, text in zip(paths, files.values(), strict=True):
                data = text.encode("utf-8")
                hashes[path.name] = hashlib.sha256(data).hexdigest()
                path.write_bytes(data)
            try:
                result = subprocess.run(
                    [exe, command, *paths],
                    stdin=subprocess.DEVNULL,
                    capture_output=True,
                    timeout=self.timeout,
                    check=False,
                )
            except (OSError, subprocess.TimeoutExpired) as exc:
                raise ValidationError(f"cannot complete {command} with {exe}: {exc}") from exc
        if result.returncode != 0:
            reason = result.stderr.decode("utf-8", errors="replace").strip()
            raise ValidationError(
                f"{command} rejected the translation: {reason or result.returncode}"
            )
        try:
            details = json.loads(result.stdout.decode("utf-8"), object_pairs_hook=_unique)
        except ValueError as exc:
            raise ValidationError(f"invalid JSON from {command}") from exc
        if not isinstance(details, dict):
            raise ValidationError(f"expected a JSON object from {command}")
        return VerificationReport(details, hashes, contract)

    def verify_lowering(
        self,
        source: MathProgram | str,
        target: Program,
        *,
        fmt: FixedFormat,
        output_names: Sequence[str] | None = None,
        guard_bits: int = 0,
        max_error: RationalInput | None = None,
        domain: Domain | None = None,
        originir: str | None = None,
    ) -> VerificationReport:
        """Check the fixed-point XOR matrix for every input to a supported MIR graph.

        Args:
            source: Independent MIR object or its original JSON text.
            target: Actual compiled RIR, including the private workspace and calls.
            fmt: Caller-specified fixed-point word and scale.
            output_names: Logical outputs in return order, using compiler defaults if omitted.
            guard_bits: Fractional guard bits used before the final truncation toward zero.
            max_error: Optional absolute error against rational MIR on the input grid.
                Use an exact fraction such as "1/8". Zero requests exact numerical agreement.
            domain: Optional inclusive intervals by parameter, e.g. {"x": (-1, 1)}.
                These restrict only the numerical claim. Every selected row must be
                defined and free of status flags, with exact Boolean outputs.
            originir: If supplied, check this actual export as a third artifact.
                The public action must agree with the MIR and every extra
                physical wire must return to zero.

        Returns:
            VerificationReport: Fixed-point equivalence and optional numerical evidence.
        """
        from oracq.infrastructure.mathfunc.graph import MathProgram

        target.require_static()
        text = source if isinstance(source, str) else source.dumps()
        mir = MathProgram.loads(text) if isinstance(source, str) else source
        graph = mir.function_map[mir.entry]
        count = len(graph.returns)
        if output_names is None:
            output_names = ["out"] if count == 1 else [f"out_{i}" for i in range(count)]
        if isinstance(output_names, str) or len(output_names) != count:
            raise ValidationError("expected one output name per MIR return")
        budget = _budget(max_error) if max_error is not None else None
        bounds = _domain(domain)
        if bounds and budget is None:
            raise ValidationError("a numerical domain requires max_error")
        inputs = sum(
            p.width
            if p.kind == "index"
            else 1
            if p.kind == "bool"
            else (2 if p.kind == "complex" else 1) * fmt.width
            for p in graph.parameters
        )
        if inputs > 12:
            raise ValidationError(
                "fixed-point translation validation supports at most 12 input bits"
            )
        contract = {
            "version": "0.1",
            "width": fmt.width,
            "fraction": fmt.fraction,
            "signed": fmt.signed,
            "outputs": list(output_names),
            "max_error": None if budget is None else _pair(budget),
            "domain": bounds,
        }
        if type(guard_bits) is not int or not 0 <= guard_bits <= 32:
            raise ValidationError("guard_bits must be an integer in 0..32")
        if guard_bits:
            contract["guard_bits"] = guard_bits
        files = {"source.mir.json": text, "target.rir.json": dumps(target, format="json")}
        if originir is not None:
            files["target.originir"] = originir
        command = "check-math-export" if originir is not None else "check-math-lowering"
        report = self._invoke(command, files, contract)
        _check_math_report(report.evidence, target, inputs, budget, exported=originir is not None)
        _check_grid(mir, fmt, bounds, report.evidence)
        return report

    def verify_optimization(
        self,
        source: Program,
        target: Program,
        *,
        max_operator_error: RationalInput = 0,
        phase_cutoff: RationalInput | None = None,
    ) -> VerificationReport:
        """Compare two actual RIR programs through a certified common normal form.

        Args:
            source: Original closed RIR program.
            target: Candidate transformation, checked independently of its producer.
            max_operator_error: Maximum allowed Euclidean operator-norm error.
                The default zero requires exact matrix equality.
            phase_cutoff: Optional hint for the source rewrite in radians. When
                omitted the optimizer computes a uniform cutoff. The checker
                recomputes all charges and enforces the independent budget.
        """
        from oracq.infrastructure.optimization import _allowance

        source.require_static()
        target.require_static()
        budget = _budget(max_operator_error)
        if phase_cutoff is None:
            cutoff = Fraction(0) if source == target else _allowance(source, budget)[0]
        else:
            cutoff = _budget(phase_cutoff)
        contract: dict[str, object] = {
            "version": "0.1",
            "phase_cutoff": _pair(cutoff),
            "max_operator_error": _pair(budget),
        }
        report = self._invoke(
            "check-optimization",
            {
                "source.rir.json": dumps(source, format="json"),
                "target.rir.json": dumps(target, format="json"),
            },
            contract,
        )
        result = report.evidence
        bound = report.operator_bound
        if (
            result.get("verified") is not True
            or result.get("mode") != "optimization"
            or result.get("version") != "0.1"
            or result.get("entry") != source.entry
            or _count(result.get("public_wires")) != _wires(source)
            or _count(result.get("definitions")) != len(source.modules)
            or _ratio(result.get("budget")) != budget
            or _ratio(result.get("phase_cutoff")) != cutoff
            or bound is None
            or not 0 <= bound <= budget
            or result.get("exact") is not (bound == 0)
        ):
            raise ValidationError("inconsistent optimization verification report")
        return report

    def verify_originir(self, source: Program, text: str) -> VerificationReport:
        """Check the actual default OriginIR export of a closed, bank-free program.

        The flat checker compares normalized instruction traces. For private
        registers, the reversible frame checker also requires zero workspace
        on exit and supports at most ten public and twelve physical wires.
        """
        source.require_static()
        if any(module.resources or module.body is None for module in source.modules):
            raise ValidationError("OriginIR validation requires closed, bank-free modules")
        files = {"source.rir.json": dumps(source, format="json"), "target.originir": text}
        workspace = any(module.locals for module in source.modules)
        if workspace:
            files["memory.json"] = "{}\n"
        report = self._invoke("check-originir", files)
        result = report.evidence
        if (
            result.get("verified") is not True
            or result.get("mode") != ("originir-workspace" if workspace else "originir")
            or _count(result.get("public_wires" if workspace else "wires")) != _wires(source)
            or (workspace and _count(result.get("physical_wires")) < _wires(source))
        ):
            raise ValidationError("unexpected OriginIR verification report")
        return report
