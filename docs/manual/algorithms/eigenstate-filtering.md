# Eigenstate Filtering

**English** · <a href="../../zh/manual/algorithms/eigenstate-filtering.html">简体中文</a>

> Category C2 · Module [`oracq.algorithms.common.qsvt`](../../api/algorithms/common/qsvt.rst) · Stage V2

## Overview

Eigenstate filtering: construct a "spike" polynomial block encoding from a block encoding of a matrix $A$ — components whose spectral variables fall inside the passband around the filter center are preserved ($|f|$ close to 1), while components outside the passband are suppressed below $1/T_d(r)$. The target is a Lin–Tong-type filter polynomial (the construction basis cited in the source docstring):

$$
f(x) = \frac{T_d\!\bigl(g(x^2)\bigr)}{T_d(r)}, \qquad
g(y) = \frac{2(y - \Delta^2)}{1 - \Delta^2} - 1, \qquad
r = \frac{1 + \Delta^2}{1 - \Delta^2},
$$

where $\Delta$ is the filter width and $d$ the Chebyshev degree. $f$ saturates at $x = 0$ ($|f(0)| = 1$), and $|f(x)| \le 1/T_d(r)$ on $|x| \ge \Delta$, with the suppression rate decaying exponentially in $d \cdot \operatorname{arcosh}(r)$. The phase-synthesis framework is the same as [QSP phase synthesis](qsp-phase-synthesis.md) (Gilyén et al. 2019, [arXiv:1806.01838](https://arxiv.org/abs/1806.01838)).

## Interface and input model

```python
eigenstate_filter(a, gap, degree, *, center=0.0)
```

API entry: {obj}`eigenstate_filter <oracq.algorithms.common.qsvt.eigenstate_filter>`

- `a`: a {obj}`BlockEncoding <oracq.algorithms.input_model.operators.BlockEncoding>`, the block encoding of the filtered matrix (input model BE; the spectral variable is $x = \lambda/\alpha$, which for the Hermitian case is just the normalized eigenvalue).
- `gap`: the filter width $\Delta$, which must lie in $(0, 1)$.
- `degree`: the Chebyshev degree $d$, which must be a positive integer (floats are rejected).
- `center`: the filter center, which must lie in $(-1, 1)$; when nonzero, the spectrum is shifted first (see below).

Returns a `BlockEncoding` whose zero-signal block is suppressed below `suppression` outside the passband. Module attributes:

| Attribute | Meaning |
|---|---|
| `algorithm` | `"eigenstate_filter"` |
| `be_alpha` | normalization of the output BE (the real-part-extraction LCU in equal halves; 1.0) |
| `gap` / `filter_degree` / `center` | echo of the call parameters |
| `qsp_degree` | the synthesized polynomial degree $2d$ |
| `suppression` | the out-of-passband upper bound $1/T_d(r)$ |

## Implementation notes

Both the center $c$ and gap $\Delta$ refer to $\lambda/\alpha$.
The shift encodes $A-c\alpha I$ with normalization $\alpha(1+|c|)$.
Use $x'=(\lambda/\alpha-c)/(1+|c|)$ and $\Delta'=\Delta/(1+|c|)$
in the polynomial above. The output records `normalized_gap`. The
bundled synthesizer accepts degrees $2d\le40$ subject to its self-check.

The imaginary completion tries even powers of the shifted variable. An equal-weight LCU extracts the real part. See [phase synthesis](qsp-phase-synthesis.md).

## Validation approach

Category C2 (approximately continuous semantics; the acceptance criteria are in `../../development/validation-plan.md` §2): the acting operator must approximate the target continuous function within tolerance. Three layers of evidence:

- Structure: `tests/core/test_qsvt.py:TransformWitnessTests.test_transform_input_validation` (negative cases such as an out-of-range gap and a non-positive-integer degree) and `PhaseSynthesisTests.test_input_validation` (the input validation of the underlying synthesis).
- Numerical: `tests/core/test_qsvt.py:TransformWitnessTests.test_eigenstate_filter_isolates_eigenvalue` — a 2×2 diagonal BE (eigenvalues 0.05 and 0.5, $\alpha = 0.5$), gap = 0.2, $d = 8$, center = 0.1: `suppression` < 0.08; the passband eigenvalue after shifting is $\approx -0.083$ ($|x'| < \Delta$) with zero-signal amplitude > 0.7; the stopband eigenvalue after shifting is $\approx 0.667$, with amplitude < 0.1.
- Binding: this algorithm has no independent binding witness (the input already requires a concrete BE).

## Known gaps and planned stages

Consistent with the `qsvt.py` row of the validation coverage matrix: convergence scans are missing (the exponential-decay curve of the suppression rate versus degree is not automated, pending the stage V2 convergence-scan framework); the ill-conditioned negative cases (degree ≳ 16 or too-low precision) are partially covered by the parametrized input_validation, and a separate batch parametrization of "ill-conditioned inputs must raise" is still to be added.

## Related links

- Source: `src/oracq/algorithms/common/qsvt.py`
- API reference: [QSVT standard transforms](../../api/algorithms/common/qsvt.rst)
- Same-family pages: [QSP phase synthesis](qsp-phase-synthesis.md), [QSVT matrix inversion](qsvt-matrix-inversion.md)
- Validation matrix: [Validation coverage matrix](../../development/validation-coverage.md)

## Numerical validation

The independent diagonal-polynomial tests in `tests/verification/verify_hamiltonian.py` include a centered instance with eigenvalues 0.05 and 0.5, $\alpha=0.5$, $c=0.1$ and $\Delta=0.2$. It evaluates the shifted variables $0$ and $9/11$. A second instance has four eigenvalues and zero center.

| Case | Scale | Backend paths | Metric | Value |
|---|---|---|---|---|
| `eigenstate-filter-centered-1q` | $2d = 16$, center=0.1 | reference, rir-pysparq, originir-ext | max_error | 2.05e-6 |
| same | | | passband / stopband amplitude (suppression 0.10525) | 1.0 / −0.08875 |
| `eigenstate-filter-2q` | $2d = 12$, four eigenvalues | reference, rir-pysparq, originir-ext | max_error | 2.17e-10 |
| same as above | — | — | passband minimum / stopband maximum (suppression attribute 0.174) | 0.914 / 0.174 |

The absolute stopband amplitudes in these two instances are within the predicted suppression bounds.

Reproduction command:

```bash
PYTHONPATH=src /path/to/backend/python tests/verification/verify_hamiltonian.py
```

Artifacts: `out/verification/hamiltonian.json`.
