---
hide-toc: true
---

# OracQ

<div class="oq-hero">
<div class="oq-hero-copy">
<div class="oq-eyebrow-row">
<p class="oq-eyebrow">OracQ &middot; Verified Quantum Scientific Computing</p>
<span class="oq-lang-switch"><strong>English</strong> &middot; <a href="zh/index.html">简体中文</a></span>
</div>
<p class="oq-hero-title">Keep quantum algorithms open until the oracle is proved</p>
<p class="oq-hero-lead">
OracQ is an embedded Python language and register-level intermediate representation (RIR) for fault-tolerant scientific computing. Express algorithms once against typed oracle contracts, swap gate networks, QRAM snapshots, and compiled reversible arithmetic without regenerating the caller, and discharge binding and compiler obligations in Lean&nbsp;4 with <a href="https://quantum-atlas-ai.github.io/OracqVerify/">OracqVerify</a>.
</p>
<div class="oq-cta-row">
<a href="tutorials/first-program.html" class="oq-btn oq-btn-primary">Get Started</a>
<a href="roadmap.html" class="oq-btn oq-btn-secondary">Strategic Roadmap</a>
<a href="https://quantum-atlas-ai.github.io/OracqVerify/" class="oq-btn oq-btn-verify">Verify with OracqVerify &#8599;</a>
</div>
</div>
<figure class="oq-diagram-card" aria-label="OracQ open RIR, late oracle binding, and Lean 4 verification flow">
<div class="oq-diagram-head">
<span class="oq-diagram-title">One Open Caller, Audited Realizations</span>
<span class="oq-diagram-tag">RIR 0.1 / 0.2</span>
</div>
<div class="oq-flow-stage is-open">
<div class="oq-flow-kicker">01 &middot; Persistent Open Artifact</div>
<div class="oq-flow-name">Algorithm Caller + Typed Oracle Slots</div>
<div class="oq-flow-detail">Preserves register views, calls, <code>Repeat</code>, <code>Control</code>, <code>Adjoint</code>, and <code>alpha</code> without flattening</div>
</div>
<div class="oq-flow-arrow">&#8595; checked late binding (swap realizations without regenerating the caller)</div>
<div class="oq-branch-row">
<div class="oq-branch"><strong>Gate Network</strong><span>0 QRAM &middot; Clifford+T</span></div>
<div class="oq-branch"><strong>QRAM Snapshot</strong><span>Typed <code>Load</code> &middot; Bank capture</span></div>
<div class="oq-branch"><strong>Compiled MathFunc</strong><span>Python &rarr; MIR &rarr; Fixed-point</span></div>
</div>
<div class="oq-flow-arrow">&#8595; zero-trust boundary check &amp; compositional resource ledger</div>
<div class="oq-flow-stage is-verified">
<div class="oq-flow-kicker">02 &middot; Evidence-Graded Output</div>
<div class="oq-flow-name">OracqVerify Lean&nbsp;4 Proof + Resource Account</div>
<div class="oq-flow-detail">Phase-sensitive linking, clean workspace exit, fixed-point XOR matrix equivalence &amp; T/QRAM ledger</div>
</div>
<div class="oq-diagram-metrics">
<div><span>0 native deps</span><small>Pure-Python RIR core</small></div>
<div><span>3 evidence tiers</span><small>Declared &middot; Witnessed &middot; Proved</small></div>
<div><span>112+ families</span><small>Bridged via Qatlib &amp; OracqVerify</small></div>
</div>
</figure>
</div>

## The Three-Layer Verified FTQC Stack

OracQ is built as the middle layer of an open, proof-carrying software stack for fault-tolerant quantum computing. Separating mathematical specification, open program structure, and machine-checked verification lets algorithm proofs survive real compilation and oracle replacement.

<div class="oq-stack-grid">
<div class="oq-stack-card">
<div class="oq-stack-step">Layer 01 &middot; Mathematical Theory</div>
<h3>Qatlib</h3>
<p>Formal quantum mathematics and reusable algorithm theorems proved in Lean&nbsp;4 with audited kernel dependencies, exporting typed static circuit families.</p>
<p><a href="https://github.com/quantum-atlas-ai/qatlib">Explore Qatlib on GitHub &#8599;</a></p>
</div>
<div class="oq-stack-card is-current">
<div class="oq-stack-step">Layer 02 &middot; Language &amp; Workbench (Here)</div>
<h3>OracQ &amp; RIR</h3>
<p>Persistent open register-level programs, scientific algorithm libraries (QLSS, QODE, QFVM, QHAM), typed QRAM, reversible math compilation, and compositional resource estimation.</p>
<p><a href="reference/rir.html">Read the RIR specification &#8594;</a></p>
</div>
<div class="oq-stack-card is-verify">
<div class="oq-stack-step">Layer 03 &middot; Zero-Trust Proof Kernel</div>
<h3>OracqVerify</h3>
<p>Independent Lean&nbsp;4 verifier checking late oracle bindings, ordered wire views, QRAM forwarding, clean private workspace, and compiler translations—whether circuits come from human compilers or AI search.</p>
<p><a href="https://quantum-atlas-ai.github.io/OracqVerify/">Visit OracqVerify Docs &#8599;</a></p>
</div>
</div>

## Why OracQ?

<div class="oq-grid-2">
<div class="oq-card">
<h3>Oracle Realization as a Scientific Variable</h3>
<p>In quantum scientific computing, real cost and numerical error live inside the access model. OracQ serializes open programs to canonical YAML/JSON while keeping oracle slots unresolved, so the exact same caller can be bound to gate tables, QRAM banks, or compiled arithmetic and compared apples-to-apples.</p>
<p><a href="tutorials/oracle-binding.html">Oracle binding tutorial &#8594;</a> &middot; <a href="tutorials/algorithm-research.html">Algorithm research workflow &#8594;</a></p>
</div>
<div class="oq-card">
<h3>Structure-Preserving Register IR</h3>
<p>RIR retains named registers (<code>bits</code>, <code>uint</code>, <code>sint</code>, <code>rational</code>), sliced and fused views, shared module definitions, scoped <code>locals</code>, and structured <code>Repeat</code>, <code>Control</code>, and <code>Adjoint</code> blocks all the way to backend lowering—enabling compositional resource counting without exponential circuit expansion.</p>
<p><a href="manual/concepts.html">Core concepts &#8594;</a> &middot; <a href="manual/resource-estimation.html">Resource estimation &#8594;</a></p>
</div>
<div class="oq-card">
<h3>Typed QRAM &amp; Reversible Math Compilation</h3>
<p>Model table-driven and formula-driven oracles interchangeably. <code>QMem</code> exposes pointer-style coherent <code>Load</code> and classical <code>Store</code> views over typed QRAM snapshots, while <code>compile_function</code> lowers pure Python scientific formulas through MIR into reversible fixed-point RIR circuits with explicit overflow status.</p>
<p><a href="manual/math-functions.html">Math-function compiler &#8594;</a> &middot; <a href="manual/qmem.html">QMem manual &#8594;</a></p>
</div>
<div class="oq-card">
<h3>Built for Verifiable Compilation</h3>
<p>Untrusted optimizations and arithmetic lowerings can be checked against independent contracts using <code>CompilerVerifier</code> and a trusted <code>oracq-verify</code> binary—verifying exact fixed-point XOR matrices, grid accuracy bounds, operator-norm rewrite budgets, and zero-workspace physical exports.</p>
<p><a href="manual/compiler-verification.html">Compiler verification manual &#8594;</a> &middot; <a href="https://quantum-atlas-ai.github.io/OracqVerify/verification/">OracqVerify model &#8599;</a></p>
</div>
</div>

## Evidence Grading by Design

Every interface claim and benchmark in the OracQ ecosystem explicitly declares its verification strength so prototypes, numerical witnesses, and formal proofs are never conflated.

<div class="oq-evidence-grid">
<div class="oq-tier">
<span class="oq-tier-badge t1">Tier 1 &middot; Caller-Declared</span>
<h3>Structural &amp; Algorithmic Promises</h3>
<p>Declared register widths, block-encoding scale &alpha;, spectral bounds, and control/adjoint capabilities checked statically by RIR validation and late binding.</p>
</div>
<div class="oq-tier">
<span class="oq-tier-badge t2">Tier 2 &middot; Numerically Witnessed</span>
<h3>Independent Reference Cross-Checks</h3>
<p>Instance-scoped unitarity, clean-uncomputation, bind-invariance, and block-matrix witnesses evaluated against independent classical references and native backends.</p>
</div>
<div class="oq-tier">
<span class="oq-tier-badge t3">Tier 3 &middot; Lean-Certified</span>
<h3>Machine-Checked Proofs in OracqVerify</h3>
<p>Kernel-audited Lean&nbsp;4 theorems proving phase-sensitive late binding, clean private workspace exit, quantitative error bounds, and fixed-point translation soundness.</p>
</div>
</div>

## Expressive Python, Persistent Open IR

Build modular circuits with register objects or the explicit `Builder` API, validate and serialize open programs without expanding loops, and check realizations or compiler translations at the boundary:

```python
from oracq import Bits, FixedFormat, circuit, compile_function, simulate

@circuit(pair=Bits(2))
def bell_pair(pair):
    pair[0].h()
    pair[0].xor_into(pair[1])

# Pure Python scientific formulas lower to reversible fixed-point RIR
compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
print(simulate(bell_pair.program()).amplitudes)
print(compiled.program.entry, compiled.format)
```

<div class="oq-roadmap-banner">
<h3>Strategic Roadmap: Toward Verifiable FTQC 2.0 &amp; AI-Driven Compilation</h3>
<p>As fault-tolerant circuits grow to millions of gates and LLM-driven search increasingly synthesizes low-level arithmetic and QROM optimizations, <strong>generating circuits is becoming cheap while trusting them is the bottleneck</strong>. Our public roadmap charts four strategic pillars across the OracQ &amp; OracqVerify ecosystem: reproducible realization comparison, module-level measurement-based uncomputation (MBU) verification, tail-certified approximate arithmetic, and open interoperability with Qualtran, Qrisp, and OpenQASM&nbsp;3.</p>
<div class="oq-cta-row">
<a href="roadmap.html" class="oq-btn oq-btn-primary">Read the Strategic Roadmap &#8594;</a>
<a href="https://quantum-atlas-ai.github.io/OracqVerify/ecosystem/" class="oq-btn oq-btn-secondary">OracqVerify Ecosystem View &#8599;</a>
</div>
</div>

## Choose Your Path

<div class="oq-reading-grid">
<div class="oq-reading-item">
<h3>Start Building</h3>
<p>Write your first register program, bind interchangeable gate and QRAM oracles, and inspect canonical RIR output.</p>
<p><a href="tutorials/first-program.html">First program tutorial &#8594;</a></p>
</div>
<div class="oq-reading-item">
<h3>Scientific Computing</h3>
<p>Explore QSVT, LCHS, Schr&ouml;dingerization, VTAA-CKS, QFVM fluid solvers, QHAM nonlinear PDEs, and validation coverage.</p>
<p><a href="manual/algorithms/index.html">Algorithm index &#8594;</a> &middot; <a href="development/validation-coverage.html">Validation matrix &#8594;</a></p>
</div>
<div class="oq-reading-item">
<h3>Verify &amp; Compile</h3>
<p>Audit fixed-point lowering, check operator-norm rewrites, explore the local Compiler Studio (<code>oracq gui</code>), and connect to OracqVerify.</p>
<p><a href="manual/compiler-verification.html">Compiler verification &#8594;</a> &middot; <a href="manual/backends.html">Backends &amp; export &#8594;</a></p>
</div>
</div>

```{toctree}
:maxdepth: 1
:caption: Strategy & Vision

roadmap
```

```{toctree}
:maxdepth: 1
:caption: Manuals & Specifications

manual/index
manual/algorithms/index
reference/index
api/index
```

```{toctree}
:maxdepth: 2
:caption: Tutorials

tutorials/index
```

```{toctree}
:maxdepth: 2
:caption: Development

development/index
```
