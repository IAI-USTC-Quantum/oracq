<div align="center">

# OracQ

**An embedded Python language &amp; open register-level IR for verified quantum scientific computing**

[![CI](https://github.com/IAI-USTC-Quantum/oracq/actions/workflows/python-ci.yml/badge.svg)](https://github.com/IAI-USTC-Quantum/oracq/actions/workflows/python-ci.yml)
[![Docs](https://github.com/IAI-USTC-Quantum/oracq/actions/workflows/docs.yml/badge.svg)](https://github.com/IAI-USTC-Quantum/oracq/actions/workflows/docs.yml)
[![PyPI](https://img.shields.io/pypi/v/oracq.svg)](https://pypi.org/project/oracq/)
[![Python](https://img.shields.io/pypi/pyversions/oracq.svg)](https://pypi.org/project/oracq/)
[![OracqVerify](https://img.shields.io/badge/Verifier-OracqVerify%20(Lean%204)-17665b)](https://quantum-atlas-ai.github.io/OracqVerify/)
[![arXiv](https://img.shields.io/badge/arXiv-2610.41431-b31b1b.svg)](https://arxiv.org/abs/2610.41431)
[![License: MIT](https://img.shields.io/badge/License-MIT-informational.svg)](LICENSE)

[**Documentation**](https://iai-ustc-quantum.github.io/oracq/) &middot;
[**Strategic Roadmap**](https://iai-ustc-quantum.github.io/oracq/roadmap.html) &middot;
[**OracqVerify (Lean 4)**](https://quantum-atlas-ai.github.io/OracqVerify/) &middot;
[**Qatlib**](https://github.com/quantum-atlas-ai/qatlib) &middot;
[**Paper (arXiv)**](https://arxiv.org/abs/2610.41431)

**English** &middot; [简体中文](README.zh-CN.md)

</div>

---

**OracQ** (**ORAC**ular **Q**uantum) is built on one core premise: *in fault-tolerant quantum scientific computing, the realization of an oracle or access model is a first-class research variable.*

Rather than flattening algorithms into monolithic gate lists, OracQ compiles modular Python programs into **RIR** (Register-level Intermediate Representation)—a persistent, structure-preserving IR with typed registers, open oracle slots, read-only/writable QRAM resources, scoped clean workspaces, and unexpanded `Call`, `Repeat`, `Control`, and `Adjoint` blocks. The exact same saved open algorithm can be bound to interchangeable **gate networks**, **QRAM snapshots**, or **compiled reversible arithmetic**, compared under compositional resource accounting, and formally audited in Lean&nbsp;4 by [**OracqVerify**](https://quantum-atlas-ai.github.io/OracqVerify/).

## Part of the Three-Layer Verified FTQC Stack

As fault-tolerant circuits scale to millions of gates and automated or LLM-driven search increasingly synthesizes low-level circuit optimizations, **generating circuits is becoming cheap while trusting them is the bottleneck.** OracQ sits at the center of an open, proof-carrying software stack:

```text
┌────────────────────────────────────────────────────────────────────────────┐
│ 1. Qatlib (Lean 4)         Formal quantum mathematics & algorithm theorems │
│    https://github.com/quantum-atlas-ai/qatlib                              │
└────────────────────────────────────┬───────────────────────────────────────┘
                                     │ certified static export
                                     ▼
┌────────────────────────────────────────────────────────────────────────────┐
│ 2. OracQ (Python / RIR)    Persistent open programs, scientific libraries, │
│    https://iai-ustc-quantum.github.io/oracq/                               │
│    typed QRAM, reversible math compiler & compositional resource ledgers   │
└────────────────────────────────────┬───────────────────────────────────────┘
                                     │ late binding & translation validation
                                     ▼
┌────────────────────────────────────────────────────────────────────────────┐
│ 3. OracqVerify (Lean 4)    Zero-trust compositional proof kernel checking  │
│    https://quantum-atlas-ai.github.io/OracqVerify/                         │
│    phase-sensitive linking, clean workspace exit & compiler soundness      │
└────────────────────────────────────────────────────────────────────────────┘
```

### Evidence Grading by Design

Every algorithmic and compilation claim distinguishes three explicit evidence tiers so structural assumptions, empirical witnesses, and formal proofs are never conflated:

| Tier | Label | What It Establishes |
| --- | --- | --- |
| **Tier 1** | **Caller-Declared** | Register widths, block-encoding normalization $\alpha$, spectral promises, and control/adjoint capabilities checked statically by RIR validation and binding. |
| **Tier 2** | **Numerically Witnessed** | Instance-scoped unitarity, uncomputation, bind-invariance, and block-matrix witnesses verified against independent classical references and native backends. |
| **Tier 3** | **Lean-Certified** | Machine-checked Lean&nbsp;4 theorems discharged by [OracqVerify](https://quantum-atlas-ai.github.io/OracqVerify/) over decoded RIR, MIR, and OriginIR artifacts. |

## Quickstart

Install the pure-Python core (Python 3.11+, only runtime dependency is PyYAML):

```bash
pip install oracq
# or from a local checkout with dev + docs tooling:
uv sync --locked --extra dev --extra docs
```

### 1. Write modular register circuits (`@circuit` or `Builder`)

```python
from oracq import Bits, Builder, circuit, export_originir, simulate

@circuit(pair=Bits(2))
def bell_pair(pair):
    pair[0].h()
    pair[0].xor_into(pair[1])

# Equivalent explicit Builder construction:
b = Builder("bell_pair", {"pair": Bits(2)})
b.h(b["pair"][0])
b.xor(b["pair"][0], b["pair"][1])
assert bell_pair.program() == b.finish().program()

print(simulate(bell_pair.program()).amplitudes)
print(export_originir(bell_pair.program()).text)
```

Module calls and `Repeat` blocks survive canonical YAML/JSON serialization untouched; they are never unconditionally expanded during generation.

### 2. Compile reversible math formulas &amp; verify translations in Lean&nbsp;4

```python
from fractions import Fraction
from oracq import CompilerVerifier, FixedFormat, compile_function

# Lower a pure Python formula -> MIR -> reversible fixed-point RIR
compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))

# Optional zero-trust translation validation against a compatible oracq-verify binary
verifier = CompilerVerifier("/path/to/oracq-verify")
report = compiled.verify(verifier, max_error="1/8")
assert report.maximum_error == Fraction(1, 8)
```

Run `oracq gui` to launch the self-contained local **Compiler Studio** for editing pure functions, comparing checkpoint space vs. Toffoli cost at fixed precision, and exporting RIR JSON or strict modular netlists. See the [CLI manual](docs/manual/cli.md#independent-compiler-studio) and [Compiler verification manual](docs/manual/compiler-verification.md).

## Core Architecture at a Glance

| Capability | Summary | Manual / Spec | API |
| --- | --- | --- | --- |
| **RIR 0.1 &amp; 0.2** | Static modular circuits (`0.1`) + entry-level measurement, sampling &amp; classical feedback (`0.2`) | [RIR spec](docs/reference/rir.md) · [Hybrid tutorial](docs/tutorials/hybrid.md) | [ir](docs/api/infrastructure/ir.rst) |
| **Register Objects &amp; Builder** | `@circuit` / `@hybrid_entry` decorators and three-stage `Builder`/`Operation` construction | [Object tutorial](docs/tutorials/circuit-objects.md) · [Concepts](docs/manual/concepts.md) | [circuit](docs/api/infrastructure/circuit.rst) · [builder](docs/api/infrastructure/builder.rst) |
| **Open Oracles &amp; Late Binding** | Persistent unresolved slots, checked partial binding, capability checks &amp; QRAM capture | [Binding tutorial](docs/tutorials/oracle-binding.md) · [Open IR](docs/reference/open-ir.md) | [linking](docs/api/infrastructure/linking.rst) · [contracts](docs/api/algorithms/input_model/contracts.rst) |
| **Typed QRAM (`QMem`)** | Pointer-style coherent `Load`, classical `Store`, multidimensional views &amp; `*.qram.yaml` snapshots | [QMem manual](docs/manual/qmem.md) · [QRAM format](docs/reference/qram-memory.md) | [qmem](docs/api/infrastructure/qmem.rst) · [qram_schema](docs/api/infrastructure/qram_schema.rst) |
| **Reversible Math Compiler** | Python callables &rarr; MIR &rarr; reversible fixed-point circuits with explicit overflow status | [Math functions](docs/manual/math-functions.md) · [Math IR](docs/reference/math-ir.md) | [mathfunc](docs/api/infrastructure/mathfunc.rst) |
| **Compiler Verification &amp; Rewrites** | Certified fixed-point lowering, physical exports &amp; operator-norm compact optimizations | [Compiler verification](docs/manual/compiler-verification.md) | [verification](docs/api/infrastructure/verification.rst) · [optimization](docs/api/infrastructure/optimization.rst) |
| **QRAM-Assisted Compilation** | Optional phase-gradient sharing &amp; explicit 4-word Boolean QRAM pass (`oracq.compile_qram`) | [QRAM memory](docs/reference/qram-memory.md) | [qram_compile](docs/api/infrastructure/qram_compile.rst) |
| **Resource Estimation &amp; Backends** | Compositional Toffoli/Clifford+T/QRAM ledgers; OriginIR-ext, strict netlist, PySparQ, quantikz | [Resource estimation](docs/manual/resource-estimation.md) · [Backends](docs/manual/backends.md) | [estimate](docs/api/infrastructure/estimate.rst) · [originir](docs/api/infrastructure/backends/originir.rst) |

## Scientific Computing &amp; Algorithm Library

[Scientific inputs and verification](docs/manual/scientific-inputs.md) shows how to build a
ten-bit non-periodic grid, use sparse graph operators, preserve contracts across
serialization, and recover physical solution values. For explicit role conversion,
wrap bare reversible circuits in `UnitaryView`. Use `restore_view` on serialized
providers with a declared role.

OracQ organizes reusable scientific algorithms into ten domain subpackages with explicit input contracts, numerical witnesses, and documented applicability limits ([Algorithm index](docs/manual/algorithms/index.md) · [Validation coverage matrix](docs/development/validation-coverage.md)):

- **Linear Algebra &amp; Spectral Transforms**: Block-encoding algebra, qubitization, QSP/QSVT (with replaceable `pyqsp` phase synthesizer), matrix inversion, eigenstate filtering, CKS, VTAA-CKS, and Costa walks ([block-encoding algebra](docs/manual/algorithms/block-encoding-algebra.md), [QSVT inversion](docs/manual/algorithms/qsvt-matrix-inversion.md), [VTAA-CKS](docs/manual/algorithms/vtaa-cks.md)).
- **Differential Equations &amp; Dynamics**: Trotter, Taylor block encoding, LCHS, Schrödingerization, CBMD, Carleman linearization, and Fokker–Planck SDEs ([differential equations](docs/manual/differential-equations.md), [LCHS](docs/manual/algorithms/lchs.md), [Schrödingerization](docs/manual/algorithms/schrodingerization.md)).
- **Scientific Applications**: **QFVM** (quantum finite-volume fluid dynamics with compiled Roe flux formulas — [manual](docs/manual/qfvm.md)) and **QHAM** (quantum homotopy analysis for nonlinear PDEs — [manual](docs/manual/qham.md), [tutorial](docs/tutorials/qham.md)), plus 33 catalog reference workloads ([gallery tutorial](docs/tutorials/gallery.md)).
- **Queries, Walks, Arithmetic &amp; Data Loading**: Deutsch–Jozsa, Simon, Grover, QPE/QAE, Szegedy/MNRS walks, QFT, unsigned/fixed-point arithmetic, Select-Swap QROM, alias state preparation, DQI, QPCA, and repetition codes ([unsigned sum](docs/manual/algorithms/unsigned-sum.md), [Select-Swap QROM](docs/manual/algorithms/select-swap.md)).

> Maturity varies per algorithm family; consult [applicability and validation status](docs/manual/limits.md) and the [validation coverage matrix](docs/development/validation-coverage.md) before extrapolating small-instance witnesses.

## Strategic Roadmap

Our public [**Strategic Roadmap**](docs/roadmap.md) ([web view](https://iai-ustc-quantum.github.io/oracq/roadmap.html)) charts the joint evolution of OracQ and OracqVerify across four pillars:

| Horizon | Focus | Key Milestones |
| --- | --- | --- |
| **Near-Term (0–3 mo)** | **Comparison &amp; Verified Arithmetic** | First-class realization-comparison API &amp; replayable experiment bundles; public graduation of compiler checks; closed-loop LLM/search optimization of reversible scientific arithmetic gated by `oracq-verify`. |
| **Mid-Term (3–9 mo)** | **FTQC 2.0 Verification &amp; Interop** | Module-encapsulated deterministic measurement-based uncomputation (MBU) with symbolic all-$2^M$ $\mathbb{F}_2$ phase tracking; modular semantic-equivalence rewrites beyond the 12-bit flat ceiling; narrow Qualtran, Qrisp &amp; OpenQASM&nbsp;3 adapters. |
| **Long-Term (9–18 mo)** | **Tail-Certified FTQC &amp; Physical Cost** | Good-subspace Stinespring trace-distance linking + Lean float-free Hoeffding/MGF tail checkers; pluggable surface-code spacetime &amp; QRAM physical cost models; end-to-end verified scientific &amp; modular-arithmetic benchmarks. |

## Build, Test &amp; Verify Locally

```bash
uv sync --locked --extra dev --extra docs
uv run python tools/check_project.py --docs      # lint, mypy, core/schema tests, examples, Sphinx HTML & doctests
uv run python tools/build_docs.py --lang all     # standalone strict docs build (warnings as errors)
uv run python examples/algorithm_gallery.py      # 22 runnable RIR & OriginIR-ext reference examples
```

Native backend acceptance requires a separate interpreter with `pysparq` and `uniqc` installed (`uv run python tools/check_project.py --docs --backend-python /path/to/backend/python`). Optional `pyqsp` support installs via `uv sync --extra pyqsp`. See [CONTRIBUTING.md](CONTRIBUTING.md) and [architecture paradigm](docs/development/architecture-paradigm.md).

## Citation

If you use OracQ or OracqVerify in your research, please cite the accompanying papers:

```bibtex
@misc{chen2026oracq,
  title         = {oracq: A Modular Framework for Implementing and Analyzing
                   Quantum Scientific Computing Algorithms},
  author        = {Zhao-Yun Chen and Ming-Yang Tan and Guo-Ping Guo},
  year          = {2026},
  eprint        = {2610.41431},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph},
  url           = {https://arxiv.org/abs/2610.41431}
}

@misc{chen2026verifying,
  title         = {Verifying Quantum Programs Before Oracle Binding},
  author        = {Zhao-Yun Chen and Ming-Yang Tan and Hao Pan and Yu Zhang and Guo-Ping Guo},
  year          = {2026},
  eprint        = {2611.36277},
  archivePrefix = {arXiv},
  primaryClass  = {quant-ph},
  url           = {https://arxiv.org/abs/2611.36277}
}
```

## License

OracQ is released under the [MIT License](LICENSE).
