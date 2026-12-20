"""Exercise both compiler APIs and rejection paths against a real external checker."""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory

from oracq import (
    Bits,
    Builder,
    CompilerVerifier,
    FixedFormat,
    ValidationError,
    compile_function,
    dumps,
    export_originir,
    optimize,
)
from oracq.algorithms.common.fourier import fourier_add, inverse_qft, qft
from oracq.infrastructure.mathfunc import MathConfig


def reject(fn, reason):
    try:
        fn()
    except ValidationError as exc:
        if reason not in str(exc):
            raise
    else:
        raise AssertionError(f"Expected rejection containing {reason}")


def verify_lowering(v):
    fmt = FixedFormat(4, 2)
    expression = "def f(x, y): return x*y+x"
    a = compile_function(expression, fmt=fmt, config=MathConfig(checkpoint_size=0))
    b = compile_function(expression, fmt=fmt, config=MathConfig(checkpoint_size=1))
    assert a.math_ir == b.math_ir and a.program() != b.program()
    left = a.verify(v)
    right = v.verify_lowering(a.math_ir, b.program(), fmt=fmt)
    assert left.evidence["checked_inputs"] == right.evidence["checked_inputs"] == 256
    assert left.sha256["source.mir.json"] == right.sha256["source.mir.json"]
    assert left.sha256["target.rir.json"] != right.sha256["target.rir.json"]
    deployed = b.verify(v, originir=export_originir(b.program()).text)
    assert deployed.evidence["workspace"] == "zero-extended"
    assert deployed.evidence["physical_wires"] > deployed.evidence["public_wires"]
    half = compile_function("def f(x): return x * 0.5", fmt=fmt)
    wrong = compile_function("def f(x): return x + 0.5", fmt=fmt)
    reject(lambda: v.verify_lowering(half.math_ir, wrong.program(), fmt=fmt), "Wrong XOR")
    reject(lambda: half.verify(v, max_error="1/9"), "Numerical budget")
    square = compile_function("def f(x): return x*x", fmt=fmt)
    report = square.verify(v, max_error="1/16", domain={"x": (-1, 1)})
    assert report.maximum_error == Fraction(1, 16)
    assert report.evidence["accuracy"]["checked_inputs"] == 9
    reject(lambda: square.verify(v, max_error=100), "status 2")
    print("Checked actual MIR inputs, checkpoint schedules, grids and rejections", flush=True)


def verify_pass(v):
    for operation in (qft(6), inverse_qft(5), fourier_add(6)):
        result = optimize(operation.program(), max_operator_error="1/2", verifier=v)
        assert result.verification.operator_bound == result.phase_charge > 0
        assert result.verification.maximum_error is None
    b = Builder("wide", {"q": Bits(1000)})
    b.h(b["q"][0])
    b.h(b["q"][0])
    with b.repeat(10**9), b.control(b["q"][0]):
        b.gate("phase", b["q"][1:], 1e-16)
    p = b.finish().program()
    exact = optimize(p, verifier=v)
    assert exact.verification.operator_bound == 0 and len(exact.program.main.body) == 1
    result = optimize(p, max_operator_error="0.0001", verifier=v)
    assert result.verification.operator_bound == Fraction(999, 10**7)
    assert result.dropped_phases == 999 * 10**9
    assert not result.program.main.body
    reject(
        lambda: v.verify_optimization(p, result.program, phase_cutoff="1e-16"),
        "exceeds",
    )
    print("Checked exact and approximate optimizations, calls, repetition and control", flush=True)


def verify_export(v):
    b = Builder("bell", {"q": Bits(2)})
    b.h(b["q"][0])
    b.xor(b["q"][0], b["q"][1])
    p = b.finish().program()
    text = export_originir(p).text
    report = v.verify_originir(p, text)
    assert report.sha256["target.originir"] == hashlib.sha256(text.encode()).hexdigest()
    altered = text.replace("\nH ", "\nX ")
    assert altered != text
    reject(lambda: v.verify_originir(p, altered), "instruction sequence")
    w = Builder("scoped", {"q": Bits(2)})
    work = w.local("tmp", Bits(1))
    w.xor(w["q"][0], work)
    w.xor(work, w["q"][1])
    w.xor(w["q"][0], work)
    scoped = w.finish().program()
    export = export_originir(scoped).text
    checked = v.verify_originir(scoped, export)
    assert checked.evidence["mode"] == "originir-workspace"
    assert checked.evidence["physical_wires"] == 3
    dirty = replace(scoped.main, body=scoped.main.body[:-1])
    wrong = export_originir(replace(scoped, modules=(dirty,))).text
    reject(lambda: v.verify_originir(scoped, wrong), "workspace")
    print("Checked flat and scoped OriginIR, altered gates and dirty workspace", flush=True)


def verify_cli(executable):
    def run(command, *args, reject=False):
        p = subprocess.run(
            [sys.executable, "-m", "oracq", command, *args, "--verify-with", executable],
            text=True,
            capture_output=True,
            timeout=300,
            check=False,
        )
        if p.returncode != (2 if reject else 0):
            raise RuntimeError((p.args, p.returncode, p.stderr))
        return p

    with TemporaryDirectory() as work:
        path = Path(work)
        py, mir, rir, report = [path / name for name in ("f.py", "f.mir", "f.rir", "result.json")]
        py.write_text("def f(x): return x * 0.5\n")
        common = ["--width", "4", "--fraction", "2"]
        run(
            "compile-function",
            py,
            *common,
            "--max-error",
            "1/8",
            "--mir-output",
            mir,
            "-o",
            rir,
            "--report",
            report,
        )
        saved = json.loads(report.read_text())
        rechecked = run("verify-lowering", rir, *common, "--mir-input", mir, "--max-error", "1/8")
        assert saved == json.loads(rechecked.stdout)
        previous = [file.read_bytes() for file in (rir, mir, report)]
        bad = run(
            "compile-function",
            py,
            *common,
            "--max-error",
            "1/9",
            "--mir-output",
            mir,
            "-o",
            rir,
            "--report",
            report,
            reject=True,
        )
        assert not bad.stdout and "Numerical budget" in bad.stderr
        assert [file.read_bytes() for file in (rir, mir, report)] == previous
        deployed = run("emit", rir, *common, "--mir-input", mir, "--max-error", "1/8")
        data = json.loads(deployed.stderr)
        assert data["mode"] == "math-export" and data["accuracy"]["maximum"] == [1, 8]
        assert (
            data["sha256"]["target.originir"]
            == hashlib.sha256(deployed.stdout.encode()).hexdigest()
        )
        bad_export = run("emit", rir, *common, "--mir-input", mir, "--max-error", "0", reject=True)
        assert not bad_export.stdout and "Numerical budget" in bad_export.stderr
        b = Builder("phase", {"q": Bits(1)})
        b.h(b["q"])
        b.x(b["q"])
        b.x(b["q"])
        b.gate("phase", b["q"], 0.125)
        source = path / "input.yaml"
        source.write_text(dumps(b.finish().program()))
        run(
            "optimize",
            source,
            "-o",
            rir,
            "--max-operator-error",
            "1/8",
            "--format",
            "json",
            "--report",
            report,
        )
        assert json.loads(report.read_text())["bound"] == [1, 8]
        exported = run("emit", rir)
        assert json.loads(exported.stderr)["verified"] is True
        assert "QINIT 1" in exported.stdout
        run("emit", rir, "--basis", "toffoli-u3-cz", reject=True)
    print("Checked command-line verification before output, replay and export", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-with", type=Path, required=True)
    args = parser.parse_args()
    v = CompilerVerifier(args.verify_with)
    verify_lowering(v)
    verify_pass(v)
    verify_export(v)
    verify_cli(args.verify_with)


if __name__ == "__main__":
    main()
