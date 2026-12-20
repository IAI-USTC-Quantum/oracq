# Changelog

## Unreleased

- **Migration** — wrap an untyped reversible operation in `UnitaryView` to
  request a full-register preparation or block encoding. Recover declared
  roles after serialization with `restore_view`. Binding now requires the
  declared role, named port order and all semantic promises.
- Add [scientific input contracts](docs/manual/scientific-inputs.md),
  exact scales, scoped capture plans and bounded QRAM image export.
- Add multidimensional Cartesian stencils, sparse graph meshes, compiled
  fields, signed QRAM initial data and measure-aware PDE readout.
- Add budgeted Taylor, LCHS and segmented QSVT evolution, QSVT inversion,
  linear and Carleman PDE paths and hybrid success measurements.
- Fix indirect addressing, nested adjoint checks, controlled memory cost,
  QSVT and CBMD scaling, density evolution, Newton and Roe queries, and
  status propagation in fixed-point arithmetic.
- Assemble a [Newton correction](docs/manual/algorithms/newton.md) from
  finite differences, a sparse CKS solve and signed coordinate measurements.
  Costa unary preparations now include an explicit zero-width work port.
- Add opt-in guard bits, measurement cleanup, finite ensemble checks and
  portable adapters for small memory-free circuits.

- Add opt-in RIR 0.2 entries with classical words, branches, live measurement,
  optional reset and independent sampler calls. Static programs retain the 0.1 format.
- Add reference history enumeration, conditional output probabilities and seeded
  trajectories. Circuit-only tools reject hybrid programs explicitly.
- Add [executable examples](docs/tutorials/hybrid.md) for correction, voting and bounded retry.

## 0.5.0

- Add optional `compile_qram`: shared phase-gradient variable rotations and explicit four-word read-only Boolean QRAM.
- Preserve full controlled complex phase, clean workspace, public interfaces, and compressed calls/repeats.
- Reject write-bearing/open programs and reserved namespace conflicts; count gradient preparation and cleanup.
- Add interpreter and both native PySparQ adapter equivalence checks; document resource and timing tradeoffs in both languages.
