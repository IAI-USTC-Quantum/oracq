# Changelog

## Unreleased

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
