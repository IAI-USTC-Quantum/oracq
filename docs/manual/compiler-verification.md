# Check a compiler translation

**English** · <a href="../zh/manual/compiler-verification.html">简体中文</a>

> **Part of the Verified FTQC Stack:** `CompilerVerifier` bridges OracQ's Python compilers and untrusted/search-generated optimizations to the independent Lean&nbsp;4 proof kernel in [OracqVerify](https://quantum-atlas-ai.github.io/OracqVerify/). See the [Strategic Roadmap](../roadmap.md) for planned extensions to modular equivalence checking, MBU verification, and tail-bound certificates.

A valid [RIR](../reference/rir.md) file can still contain the wrong arithmetic,
a missing control or an incorrect angle. Translation validation checks the
actual output against an independently supplied input and contract. Pick the
claim that matches the compiler stage.

| Stage | Checked claim | Meaning of zero |
| --- | --- | --- |
| [MIR](../reference/math-ir.md) to static RIR | Exact fixed-point XOR matrix, including status and clean private wires | This check always requires equality |
| Optional numerical check on the same translation | Largest absolute error of any real output on the selected input grid | Every checked value equals its rational reference |
| Static RIR optimization | Upper bound on the Euclidean operator norm of the matrix difference | The matrices agree, including global phase |
| Static RIR to default OriginIR | Agreement of the normalized trace or of the reversible workspace action | Only exact export checks are available |

Use {obj}`CompilerVerifier <oracq.infrastructure.verification.CompilerVerifier>` with
an explicit path to a trusted OracqVerify executable. Check that its usage
lists `check-math-lowering`, `check-math-export`, `check-optimization` or `check-originir` as needed.
The Python package does not ship or download the executable. A rejected
claim, unsupported program, missing command, timeout or malformed response
raises `ValidationError`. The [CLI](cli.md) exits with status 2 before writing
the requested artifacts on verification failure.

## Compare arithmetic with its source

```python
from fractions import Fraction
from oracq import CompilerVerifier, FixedFormat, compile_function

verifier = CompilerVerifier("/path/to/oracq-verify")
compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
report = compiled.verify(verifier, max_error="1/8")
assert report.maximum_error == Fraction(1, 8)
```

On this grid the input `1/4` has ideal output `1/8`. Truncating toward zero
gives the encoded output zero. A budget of `1/9` therefore fails, even when
the generated fixed-point circuit is exactly correct. Omitting `max_error`
requests only the fixed-point claim. Supplying `0` requests both claims.

The checker interprets the MIR separately from the target's attributes.
It tests the actual phase-free reversible action on every input word.
A commutation check extends the result from zero destinations to arbitrary
initial output and status words. The resulting matrix statement applies
also to superpositions. The private workspace must start and end at zero.
The proof starts at the MIR graph. It leaves the Python-to-MIR front end
and physical devices outside the claim.

For a saved or independently optimized target, use
`verifier.verify_lowering(mir, target, fmt=fmt, output_names=names)`.
Here `mir` is a MIR object or its separate JSON text, and `target` is a
program. The default names are `out` or `out_0`, `out_1`, and so on.
The ordered input names, output names, types, widths and two status bits
are part of the comparison. Two targets accepted for the same contract
can use different internal calls and checkpoint schedules.

A numerical claim can restrict each parameter to a closed interval.

```python
square = compile_function("def f(x): return x*x", fmt=FixedFormat(4, 2))
report = square.verify(verifier, max_error="1/16", domain={"x": (-1, 1)})
assert report.evidence["checked_inputs"] == 16
assert report.evidence["accuracy"]["checked_inputs"] == 9
```

All 16 rows still participate in the fixed-point check. The numerical check covers the nine
selected rows. An empty grid is rejected. Every selected input must have
defined rational answers, exact Boolean outputs and both status bits clear. Unselected branches
contribute no status to a conditional. A helper merges its argument flags
and all return flags. The ideal and fixed interpretations evaluate their
conditions separately. JSON decimal literals denote exact decimal rationals.
There is no claim about points between grid samples or error in amplitudes.

The supported MIR fragment includes real, Boolean and index inputs, real
and Boolean returns, constants, addition, subtraction, multiplication,
division, negation, absolute value, comparisons, Boolean operations,
selection, acyclic helper calls and constant integer powers through absolute
exponent 128. Fixed-point arithmetic wraps after each operation. Products
and quotients truncate magnitudes toward zero and reserve the sign bit in
their overflow test, including at the negative endpoint. Complex values,
elementary function kernels and general powers are outside this checker.
It accepts at most 12 total input bits. Limits on definition size, rational
growth and expanded work can reject smaller programs too. The target must
admit symbolic cleanup and XOR commutation. This fragment has no static loops.

## Optimize and check an operator bound

{obj}`optimize <oracq.infrastructure.optimization.optimize>` and
`Circuit.optimize` preserve module interfaces. The default budget is zero.
Exact rewrites include adjacent inverse pairs, single-wire H, X and Z
cancellations, and simplification of empty or trivial blocks.

```{testcode}
from fractions import Fraction
from oracq import Bits, QReg, circuit

@circuit(q=Bits(2))
def pulse(q: QReg) -> None:
    q[1].x()
    q[1].x()
    q[0].h()
    with q[0].control():
        q[1].gate("phase", 0.015625)

candidate = pulse.optimize(max_operator_error="1/64")
assert candidate.verification is None
assert candidate.phase_charge == Fraction(1, 64)
print(len(pulse.program().main.body), len(candidate.program.main.body))
```

```{testoutput}
4 1
```

With the verifier available, request the checked translation.

```python
result = pulse.optimize(max_operator_error="1/64", verifier=verifier)
assert result.verification.operator_bound == Fraction(1, 64)
print(result.circuit)
```

The optimizer selects a uniform cutoff for `phase` and `gphase`. Each
dropped angle costs its absolute serialized value in radians, multiplied
by the broadcast width and dynamic execution count. A global phase has
width one. It is charged because coherent control can expose a relative
phase. Composition adds charges, a static loop multiplies by its count,
and adjoint and control preserve the bound. Each use of a shared module
pays its cost. These operations retain the loop and call structure.

The checker reduces the source using the proposed cutoff and the target
using exact rules. It requires a common compact circuit and recomputes the
total bound. A supplied cutoff cannot authorize a larger budget. The bound
can be conservative. An equivalent transformation outside these rules can
be rejected. Use `verifier.verify_optimization(source, target,
max_operator_error=budget, phase_cutoff=cutoff)` for a separate candidate.

This pass handles closed static programs without private registers or
memory. Supported primitives are `h`, `x`, `z`, `ry`, `phase`, `gphase`,
`xor`, `swap` and `add_const`. The checker also limits file and module
sizes and requires nonempty registers. With no verifier, the returned
{obj}`OptimizationResult <oracq.infrastructure.optimization.OptimizationResult>`
contains candidate accounting only.

## Check export and retain evidence

```python
from oracq import export_originir

text = export_originir(result.program).text
export_report = verifier.verify_originir(result.program, text)
```

When the original MIR is available, compose the checks for the actual
RIR and the exported instruction text.

```python
physical = export_originir(compiled.program()).text
deployment = compiled.verify(verifier, max_error="1/8", originir=physical)
assert deployment.evidence["workspace"] == "zero-extended"
```

This path verifies the public XOR matrix against MIR and checks that the
physical program implements it on the zero-padded input subspace. Every
extra wire must return to zero. The checker can handle more work wires
than the standalone export check because it only enumerates input words,
subject to the same 12-bit input bound and a physical width cap of 8,192.

The standalone export checker accepts a subset of closed, bank-free OriginIR.
For private workspace it checks a reversible frame with at most ten public
and twelve physical wires. The strict and Toffoli/U3/CZ exporters and the
native runtime are separate boundaries. Success at one stage does not imply
that the next stage supports its output.

{obj}`VerificationReport <oracq.infrastructure.verification.VerificationReport>`
records the returned evidence, the caller's contract and SHA-256 digests
of the files sent to the checker. RIR is sent as canonical JSON even for
a YAML input. Save the source, target, contract and executable revision for
replay. A report alone cannot re-establish a claim. No RIR attribute grants
verification status.

Run the example and the optional project checks from a checkout.

```bash
uv run python examples/verified_compilation.py --verify-with /path/to/oracq-verify
uv run python tools/check_project.py --docs --verify-with /path/to/oracq-verify
```

To keep a replayable arithmetic example, add `--response`. The function
`1 / (1 + x*x)` takes a three-bit unsigned index. Its 13-bit signed
fixed-point word has six fractional bits. At `x = 2` the ideal value is
`1/5` and the circuit returns `12/64`, giving an error of `1/80`. The
example checks the maximum independently on all eight indices. It saves
the verified files and their report only after matching their digests.

```bash
verifier=/path/to/oracq-verify
uv run python examples/verified_compilation.py --verify-with "$verifier" --response out/response
"$verifier" check-math-export out/response/source.mir.json out/response/target.rir.json \
  out/response/target.originir out/response/contract.json
```
