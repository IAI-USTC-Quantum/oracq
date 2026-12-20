# One Newton correction

**English** · <a href="../../zh/manual/algorithms/newton.html">简体中文</a>

> Category C6 · Module [`oracq.algorithms.qnlss.newton`](../../api/algorithms/qnlss/newton.rst) · Stage V1

## Overview

To update a real nonlinear system $F(x)=0$, solve $J_\delta d=-F(x)$ for
a signed correction $d$. The forward difference in column $j$ is
$(F(x+\delta e_j)-F(x))/\delta$. The residual tree and dependency queries
follow the model of [arXiv:2109.08470](https://arxiv.org/abs/2109.08470).
Each call builds a single linear step at a frozen point.

## Interface and input model

```python
newton_linear_step(tree, *, spectrum, max_scale=1.0, epsilon=0.05)
```

Use {obj}`NewtonFunction.declare <oracq.algorithms.qnlss.newton.NewtonFunction.declare>`
to pair each scalar function with its ordered variable indices. The function
source must be available to the arithmetic compiler. The dimension is a power
of two, at least two. Store the point and the forward difference step in a
{obj}`NewtonTree <oracq.algorithms.qnlss.newton.NewtonTree>`. Use a signed
format with exactly representable variables, $\delta$ and $\delta$ times
`max_scale`. The last two quantities must be nonzero.

Supply a positive entry bound `max_scale` and a
{obj}`SpectralPromise <oracq.algorithms.qlss.qlss.SpectralPromise>` for the
unscaled Jacobian represented by the arithmetic. The sparse access model
uses QRAM. {obj}`newton_linear_step <oracq.algorithms.qnlss.newton.newton_linear_step>`
returns a {obj}`NewtonStep <oracq.algorithms.qnlss.newton.NewtonStep>`.

| Member | Meaning |
| --- | --- |
| `solution` | Selected CKS solution and independent norm probe |
| `qrams` | Immutable snapshots for this step |
| `circuit(norm_probe=False)` | Static program with its matching memory |
| `run_reference()` | Signed coordinates from both reference executions |
| `tomography(shots)` | RIR 0.2 counts for two success tests and a real Hadamard test per index |
| `update_from_counts(counts, shots)` | Signed correction estimated from those counts |

Save the following example in a Python file so the compiler can read the functions.

```python
import oracq as oq

def first(x):
    return x

def second(x):
    return -x

model = oq.NewtonFunction.declare([([1], first), ([0], second)])
tree = oq.NewtonTree(model, [1, 0], fmt=oq.FixedFormat(4, 1), delta=0.5, angle_width=4)
step = oq.newton_linear_step(tree, spectrum=oq.SpectralPromise(1, 1))
patch = tree.update(step.run_reference())
assert patch.norm_f < 1e-10
```

## Implementation notes

The location oracle extends each column to a permutation. The entry oracle
evaluates the difference on demand. The high coordinate bit selects the
sector of the symmetric dilation with off-diagonal blocks $J_\delta$ and
$J_\delta^T$, both divided by `max_scale`. The right-hand side occupies
sector zero. The selected solution occupies sector one. Missing entries and
entries with arithmetic status flags yield zero. The raw entry query exposes
the flags for inspection.

With solver success $p$, joint matrix success $q$, and block normalization
$\alpha$, norm recovery uses $\|F(x)\|/(\mathrm{max\_scale}\,\alpha\sqrt{q/p})$.
For a real success amplitude $a_i$, the coordinate circuit measures control
zero with probability $(1+a_i)/2$. Divide the recovered amplitude by
$\sqrt p$ and multiply by the recovered norm. The count program uses
$O(N\,\mathrm{shots})$ controlled solution queries. Only `tree.update(d)`
mutates the host data.

## Validation approach

The C6 checks in [the validation plan](../../development/validation-plan.md)
use small, independently solvable instances. In `tests/core/test_newton.py`,
`NewtonTests.test_sparse_fd_and_status_union` checks sparse addressing and
flags. `test_nonlinear_forward_difference_reference` recovers $(0.5,0.5)$
for two quadratic equations. `test_solve_and_signed_hadamard_readout`
checks a frozen snapshot after a tree update and the RIR measurement
probabilities. In `tests/integration/test_newton_native.py`,
`NewtonNativeTests.test_nonsymmetric_dilation_and_norm_probe` recovers
$(-0.5,0.5)$ with PySparQ to seven decimal places.

## Known gaps and planned stage

The V1 witnesses cover one step. The inverse-polynomial budget excludes
differencing, word and angle quantization, statistical errors and convergence
of repeated updates. Stop at a zero residual. No normalized right-hand side
exists there. Inconsistent probe counts require more samples.

## Related links

- [Newton API](../../api/algorithms/qnlss/newton.rst)
- [Scientific input contracts](../scientific-inputs.md)
- [Validation coverage](../../development/validation-coverage.md)
- [Algorithm catalog](index.md)
