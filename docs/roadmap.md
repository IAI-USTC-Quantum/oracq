# Strategic Roadmap

**English** · <a href="zh/roadmap.html">简体中文</a>

*Proof-Carrying Quantum Scientific Computing &amp; Verifiable FTQC Compilation*

This roadmap defines the multi-stage architectural direction shared by **OracQ**, [**OracqVerify**](https://quantum-atlas-ai.github.io/OracqVerify/), and [**Qatlib**](https://github.com/quantum-atlas-ai/qatlib). It explicitly separates **shipped capabilities** from **planned milestones** so researchers and external contributors can inspect both what is verified today and where the ecosystem is headed.

---

## North Star: Why This Architecture Matters Now

Quantum algorithm research is undergoing two simultaneous shifts:

1. **Access models dominate real FTQC cost.** In quantum linear algebra, differential-equation solvers, fluid dynamics (QFVM), and cryptanalysis, the outer textbook skeleton is only the starting point. Whether an oracle is realized by gate tables, QRAM, reversible fixed-point arithmetic, or measurement-based uncomputation (MBU) changes qubit counts and T/Toffoli budgets by orders of magnitude.
2. **Circuit synthesis is becoming automated and AI-driven.** Automated program search and LLM-driven compilers can now discover non-obvious cross-stage arithmetic and lookup optimizations—yet they routinely introduce subtle bugs such as missing controlled global phases, uncleaned ancillas, swapped wire orders, or rare register wraparounds.

In this regime, **generating candidate circuits is becoming cheap; trusting them is the real bottleneck.**

The three-layer stack addresses this directly:

- **Qatlib** establishes formal mathematical theorems about abstract quantum algorithms in Lean&nbsp;4.
- **OracQ (RIR)** freezes the algorithm as a persistent, structure-preserving open program with typed oracle slots, QRAM resources, and explicit evidence metadata.
- **OracqVerify** acts as a **zero-trust, deterministic Lean&nbsp;4 proof kernel** that validates bindings, clean workspace restoration, error budgets, and compiler translations—transferring Qatlib's global algorithm theorems onto arbitrary concrete or AI-optimized implementations without flattening loops or trusting the producer.

---

## Four Strategic Pillars

<div class="oq-grid-2">
<div class="oq-card">
<h3>Pillar I &middot; Reproducible Realization Comparison</h3>
<p>Elevate &ldquo;oracle realization as a controlled experimental variable&rdquo; into the primary user workflow of OracQ. Compare gate networks, QRAM snapshots, reversible arithmetic, and alternative numerical kernels against the exact same frozen open program—emitting unified accuracy, success-probability, resource, and evidence-grade bundles.</p>
</div>
<div class="oq-card">
<h3>Pillar II &middot; Modern FTQC 2.0 Verification</h3>
<p>Close the gap between pure unitary uncomputation and practical fault-tolerant compilation. Introduce module-encapsulated deterministic measurement-based uncomputation (MBU) with symbolic all-2<sup>M</sup> F<sub>2</sub> phase tracking, and scale automated translation validation beyond the 10&ndash;12 bit flat-enumeration barrier through modular composition.</p>
</div>
<div class="oq-card">
<h3>Pillar III &middot; Verifiable AI-Driven Compilation &amp; Tail Bounds</h3>
<p>Position OracqVerify as a frozen formal proof oracle for external heuristic and LLM-driven optimizers—starting with OracQ's reversible fixed-point arithmetic compiler—while extending quantitative linking from worst-case operator norms to good-subspace Stinespring trace-distance bounds with float-free rational tail certificates.</p>
</div>
<div class="oq-card">
<h3>Pillar IV &middot; Physical Accountability &amp; Open Interop</h3>
<p>Extend compositional logical ledgers with pluggable surface-code spacetime and QRAM physical cost models, graduate development verifiers regularly into public OracqVerify releases, and build narrow, audited interoperability adapters for Qualtran, Qrisp, and OpenQASM&nbsp;3.</p>
</div>
</div>

---

## Development Timeline

<div class="oq-timeline">
<div class="oq-phase is-shipped">
<div class="oq-phase-head">
<h3>Foundation &middot; Open RIR, Late Binding &amp; Qatlib Bridge</h3>
<span class="oq-status shipped">Shipped</span>
</div>
<ul>
<li><strong>OracQ core (<code>v0.1</code>&ndash;<code>v0.5</code>)</strong>: Persistent RIR 0.1 &amp; 0.2 hybrid entries, register objects (<code>@circuit</code>, <code>@hybrid_entry</code>), typed <code>QMem</code> QRAM resources, <code>compile_function</code> (Python &rarr; MIR &rarr; reversible fixed-point RIR), <code>compile_qram</code>, replaceable <code>pyqsp</code> QSP phase synthesis, compositional Toffoli/Clifford+T/QRAM estimation, and scientific workflows (LCHS, Schr&ouml;dingerization, VTAA-CKS, QFVM, QHAM).</li>
<li><strong>OracqVerify public (<code>v0.1</code> + catalogue)</strong>: Scoped and compact Lean&nbsp;4 late-binding theorems (phase-sensitive under coherent <code>Control</code> and <code>Adjoint</code>), quantitative operator-norm and projected block-encoding linking (Grover, Deutsch&ndash;Jozsa, LCHS), and <strong>112 static Qatlib circuit families</strong> validated across 224 instances.</li>
<li><strong>Compiler validation bridge (<code>feat/compiler-verification</code>)</strong>: <code>CompilerVerifier</code> connecting OracQ to <code>oracq-verify</code> for fixed-point MIR-to-RIR lowering (<code>check-math-lowering</code>), physical zero-workspace OriginIR export (<code>check-math-export</code>), and compact operator-norm rewrite validation (<code>check-optimization</code>).</li>
</ul>
</div>
<div class="oq-phase is-near">
<div class="oq-phase-head">
<h3>Phase 1 &middot; Reproducible Comparison &amp; Verified Arithmetic Optimization</h3>
<span class="oq-status near">Near-Term &middot; 0&ndash;3 Months</span>
</div>
<ul>
<li><strong>First-class realization comparison &amp; replayable experiment bundles</strong>: Package an open RIR program, candidate bindings, QRAM snapshots, readout plans, resource accounts, and verification receipts into one content-addressed, replayable artifact.</li>
<li><strong>Unified physical readout &amp; evidence metadata</strong>: Separate conditional states, unnormalized success amplitudes, physical observables, and sampling statistics; surface <em>Caller-Declared</em>, <em>Numerically Witnessed</em>, and <em>Lean-Certified</em> badges across reports.</li>
<li><strong>Public graduation of compiler checks</strong>: Consolidate compiler translation validation, width-parametric arithmetic proofs, and hybrid RIR 0.2 checks into a public <code>OracqVerify</code> milestone release.</li>
<li><strong>Verified optimization of reversible scientific arithmetic</strong>: Couple an external search/LLM-guided schedule optimizer (outside the verifier TCB) to <code>oracq-verify check-math-lowering</code> / <code>check-math-export</code> as a frozen Tier-2 formal gatekeeper—targeting major qubit and Toffoli reductions on high-width fixed-point scientific kernels such as the 12-bit QFVM Roe pressure formula.</li>
</ul>
</div>
<div class="oq-phase is-mid">
<div class="oq-phase-head">
<h3>Phase 2 &middot; FTQC 2.0 Verification (MBU) &amp; Ecosystem Interop</h3>
<span class="oq-status mid">Mid-Term &middot; 3&ndash;9 Months</span>
</div>
<ul>
<li><strong>Module-encapsulated deterministic MBU in RIR &amp; Lean</strong>: Support clean-target <code>AND</code> and QROM/ANF uncomputation via mid-circuit <code>MX</code> + parity-conditioned Clifford <code>Z</code>/<code>CZ</code> cleanup (including constant-term global sign-flip tracking). Prove in Lean that symbolic F<sub>2</sub> phase cancellation (P(x) = &empty; across all 2<sup>M</sup> measurement histories) guarantees an exact, coherent-control-safe clean unitary exit compatible with <code>ScopedSourceLink</code>.</li>
<li><strong>Modular semantic-equivalence optimization</strong>: Upgrade <code>check-optimization</code> beyond identical-normal-form peepholes so non-trivial arithmetic rewrites (e.g., non-restoring division, sign-extension-free lane addition, adder swaps) can be verified per submodule and composed to thousand-qubit callers via <code>CompactSourceLink</code> without hitting the 12-bit flat enumeration wall.</li>
<li><strong>Narrow, audited ecosystem adapters</strong>: Add well-scoped import/export bridges to <strong>Qualtran</strong> (Bloqs), <strong>Qrisp</strong> (<code>BlockEncoding</code>), and <strong>OpenQASM&nbsp;3</strong> so external FTQC researchers can run <code>OracqVerify</code> and OracQ realization studies without rewriting existing codebases.</li>
</ul>
</div>
<div class="oq-phase is-long">
<div class="oq-phase-head">
<h3>Phase 3 &middot; Tail-Certified Approximate FTQC &amp; Physical Cost Layers</h3>
<span class="oq-status long">Long-Term &middot; 9&ndash;18 Months</span>
</div>
<ul>
<li><strong>Good-subspace Stinespring linking &amp; float-free tail bounds</strong>: Extend quantitative linking from worst-case operator norm to input-distribution-aware trace-distance bounds (&frac12;&#8214;E<sub>D</sub>(&Psi;) &minus; E<sub>D'</sub>(&Psi;)&#8214;<sub>1</sub> &le; &epsilon;<sub>G</sub> + 2&radic;p<sub>bad</sub>), paired with executable Lean float-free rational Hoeffding and fixed-point integer MGF tail checkers for compressed registers and approximate QROM.</li>
<li><strong>Pluggable physical FTQC cost layer</strong>: Complement logical Clifford+T/Toffoli/QRAM accounting with explicit, assumption-transparent physical models covering magic-state factories, 2-qubit Clifford-to-Toffoli routing overhead, lattice-surgery reaction depth, and physical QRAM latency.</li>
<li><strong>End-to-end verified flagship benchmarks</strong>: Deliver machine-checked, reproducible reference studies spanning both quantum scientific computing (PDEs / fluid dynamics / Hamiltonian simulation) and large-scale modular arithmetic (parameterized RNS arithmetic and non-restoring division primitives).</li>
</ul>
</div>
</div>

---

## Strict Verification &amp; Evidence Discipline

As automated search and approximate compilation enter the workflow, the ecosystem enforces four non-negotiable rules:

| Evidence Tier | What It Establishes | Allowed Role in the Stack |
| --- | --- | --- |
| **Tier 1 &middot; Caller-Declared** | Interface promises (register widths, scale $\alpha$, spectral bounds, capabilities) | Checked statically during RIR validation and late binding; never treated as proved semantics. |
| **Tier 2 &middot; Numerically Witnessed / Sampled Screening** | Instance-scoped reference checks, native backend runs, or fast trajectory/kickmix pre-screening | Fast admission filter during search and empirical cross-checks; **never promoted to a Lean certificate**. |
| **Tier 3 &middot; Lean-Certified (`OracqVerify`)** | Kernel-checked theorems over decoded RIR/MIR/OriginIR (zero `sorry`, audited axioms) | Authoritative proof-carrying boundary transferring guarantees into Qatlib algorithm theorems. |

Additionally, **LLM or heuristic search engines always remain outside the trusted computing base (TCB)**. Final compiled artifacts and proof receipts must reproduce deterministically from the released compiler and verifier alone.

---

## Ecosystem Ownership Matrix

| Component | Repository &amp; Docs | Primary Responsibility |
| --- | --- | --- |
| **Qatlib** | [github.com/quantum-atlas-ai/qatlib](https://github.com/quantum-atlas-ai/qatlib) | Formal quantum mathematics, abstract algorithm specifications, and typed static circuit exports in Lean&nbsp;4. |
| **OracQ** | [github.com/IAI-USTC-Quantum/oracq](https://github.com/IAI-USTC-Quantum/oracq) · [Docs](index.md) | RIR specification, Python builder &amp; `@circuit` frontend, scientific algorithm libraries, reversible math compiler, realization comparison, and resource estimation. |
| **OracqVerify** | [github.com/quantum-atlas-ai/OracqVerify](https://github.com/quantum-atlas-ai/OracqVerify) · [Docs &#8599;](https://quantum-atlas-ai.github.io/OracqVerify/) | Independent Lean&nbsp;4 linking and translation verifier, certified generators, 112 Qatlib circuit families, and proof-carrying audit receipts. |

---

## Get Involved

We welcome international collaborators across quantum algorithms, programming languages, formal verification, and fault-tolerant architecture:

- Read the [architecture paradigm](development/architecture-paradigm.md) and [contribution guide](development/contributing.md) for OracQ's layering and RIR stability contracts.
- Inspect verified theorems, reproduction scripts, and the 112-family catalogue on the [OracqVerify documentation site &#8599;](https://quantum-atlas-ai.github.io/OracqVerify/).
- Open an issue or pull request on [IAI-USTC-Quantum/oracq](https://github.com/IAI-USTC-Quantum/oracq/issues) or [quantum-atlas-ai/OracqVerify](https://github.com/quantum-atlas-ai/OracqVerify/issues) to propose new oracle benchmarks, verified arithmetic primitives, or external ecosystem adapters.
