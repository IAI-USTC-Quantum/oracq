# Scientific inputs and verification

**English** · <a href="../zh/manual/scientific-inputs.html">简体中文</a>

Use this page to choose a mesh, retain the meaning of a serialized circuit and
interpret a computed solution. The examples run on the reference executor.

## Choose the data access model

A Cartesian mesh stores axis zero in the least significant position. A
derivative is a sequence of axis and order pairs. The following operator
uses 1,023 physical samples on ten address bits. The fourth-order stencil
acts along the first axis. Padding has a zero block.

```{testcode}
import oracq as oq
grid = oq.CartesianGridND(("x", "y"), (31, 33), (0.1, 0.2),
                          boundary="neumann", accuracy=4)
dx = grid.derivative_encoding((("x", 1),))
assert dx.width == 10 and not dx.operation.module.resources
```

`UniformInput` prepares each active index range without allocating a
padded table. On a field-major grid, physical nodes and components use
separate prefixes. The closed preparation records the physical vector
norm in the contract manifest.

| Input | Data and assumptions | Cost to watch |
| --- | --- | --- |
| `CartesianGridND` | Uniform step per axis, with periodic or interior sampling | Shifted bands, interval controls and reversible remainder for mixed radices |
| `SparseGraphMesh` | Vertices, positive measures, optional cells and assembled real CSR operators | Nonzero words scale with row and column degree. The logical bank address space can be much larger |
| `UnstructuredGrid` | Existing dense cosine-angle tables | Missing cells encode positive scale. Use explicit words for zero values |
| `FieldOracleInput.samples` | Real or complex diagonal fields, gate table or QRAM | Quantization affects angles and phases separately |
| `FieldOracleInput.compiled` | One index input, real or complex fixed-point output | Bitwise linear combination of projected arithmetic outputs. Invalid status gives zero |

`FieldOracleInput.compiled` can also prepare an initial state. Supply
`initial_norm` equal to the Euclidean norm of the **quantized** values
after replacing flagged outputs by zero. Clean exit depends on this
promise. The preparation starts from a uniform prefix, applies the
diagonal, attenuates its success amplitude and uses a fixed number of
Grover iterations. The query cost scales as $\alpha\sqrt{N}/\|f\|_2$.
An independent preparation can instead be supplied via `initial`.
For a differentiated coefficient, `derivative_diagonal` encodes
$\operatorname{diag}(D f)$ with an extra $\sqrt{N}$ in its normalization.
Classical row evaluation alone needs the optional `reference` function.

For mixed boundaries, pass one pair of `Boundary` objects per axis in
`faces`. A Robin face imposes $a u + b \partial_n u = v$ using the outward
normal. Interior samples start one step from the face. The matrix represents
the homogeneous part. `boundary_source(axis, order)` gives the additive
term. `PDEProblem` expands affine field derivatives into forcing terms.
Mixed affine derivatives and outer flux boundaries require explicit data.
The available stencil settings include centered accuracy 2, 4 and 6,
first-order backward and forward differences (`upwind` and `downwind`),
backward flux differences (`flux`) and Fourier differentiation (`spectral`)
on periodic power-of-two axes. Accuracy names describe the interior stencil.
Small grids may have fewer nodes for boundary interpolation.

```{testcode}
key = (("x", 1),)
matrix = oq.CSR((0, 2, 3, 4), (0, 2, 0, 1), (-1., .5, .75, 1.))
mesh = oq.SparseGraphMesh([(0,), (1,), (2,)], [1., 1., 1.], {key: matrix})
block = mesh.derivative_encoding(key)
assert block.alpha == 2
assert mesh.sparse_access(key).sparsity == 2
```

The normalization is the maximum of the row and column degrees times the
largest entry magnitude. A zero matrix uses a positive normalization.
The block uses signed sine angles, with zero as the default word. The
separate sparse entry oracle uses the selected fixed-point format.
Mesh operators must already include any application-specific volume factors.
The library does not infer a finite-element matrix from vertex coordinates.

## Preserve an oracle contract

Pass an explicit `UnitaryView` for a bare reversible operation when all
public bits belong to the target. For a declared block, preparation or XOR
database, use `restore_view`. The manifest records the ordered ports, private
workspace, evidence and normalization of each module. Its JSON is a
companion to RIR, so standard 0.1 readers still see an ordinary static program.

```{testcode}
program = block.operation.program()
document = oq.ContractManifest.from_program(program).dumps()
restored = oq.loads(oq.dumps(program, format="json"))
oq.ContractManifest.verify(restored, document)
assert oq.restore_view(restored).alpha == block.alpha
```

Binding checks the ordered named signature and declared attributes, including
clean work and zero input. A report from `bind_with_report` includes the
scoped capture plan. `result.snapshot_image(memory)` separately exports
bounded dense bank images. For the read-only static fragment,
`verifier_program` decomposes Y, S, T, Rx, Rz and SWAP, preserving relative
phases under control. It distributes controls and adjoints over individual
instructions. The export for `check-source` implements repeats with shared
powers of two. The input program keeps its original loop structure.
A structural check leaves the physics and approximation error of the provider
as separate obligations.
A certified evidence reference still requires the indicated theorem and
artifact digest to be checked independently.

`BlockEncoding.exact_alpha` is a `Fraction`. Product, tensor product,
scaling, adjoint and LCU propagate this value. The LCU selector uses the
low bits and the widest branch determines the shared workspace. The
`signal_layout` spans cover the entire public projection register without
overlap. A missing claim is left unspecified. Composed error bounds are
declared unless separately verified. `ReversibleOracle.contract` exposes
the registered reads, writes, fixed-point format, rounding and addressing
order. Generic providers can supply JSON lists in `read_ports` and
`write_ports`. A purification environment must stay accessible or be
explicitly discarded as part of a channel.

## Select a solver and interpret the output

```{testcode}
problem = oq.ODEProblem(oq.MatrixInput([[-1, 0], [0, -1]]),
                        oq.ArrayInput([1, 0]), final_time=0.1)
instance = oq.qode_solve(problem, epsilon=0.001).prepare()
assert instance.prepared.plan.bound <= 0.001
readout = oq.ReadoutPlan(shots=64).program(instance.prepared.state)
assert readout.version == "0.2"
solution = instance.run_reference().physical_values()
assert abs(solution[0] - 0.904837) < 0.001
comparison = oq.compare_evolution_plans(problem, 0.001)
assert comparison["taylor"]["degree"] == instance.prepared.plan.degree
```

The Taylor plan bounds the exponential remainder for the discrete generator
using its block normalization and time. Reserve known loading, discretization
and synthesis contributions in `ErrorBudget`. The bound excludes unreported
errors and conditioning on success. QSVT evolution requires a declared
skew-Hermitian generator. Its phase check uses a numerical grid. The
segmented circuit allocates a fresh projection space per segment, so monitor
postselection probability. `ReadoutPlan` without shots measures index and
flags jointly. A shot count estimates zero-signal successes. Neither yields
complex amplitudes from counts.

`EvolutionProblem` and `ODEProblem` share the same interface. With
`from_quantum`, the sign of $u'=-Au$ is accounted for when adapting a
`LinearODE`. Supply the physical initial norm if the source omits it.
A shift $G-\mu I$ contributes $\exp(\mu t)$ on readout.

`compare_evolution_plans` prices the generated circuits in logical gates,
before rotation synthesis. It selects applicable methods from the declarations
on the problem. `plan.contributions` gives the error allocation. For LCHS,
`epsilon` selects the square-root exponential kernel, a symmetric trapezoidal
grid and a Taylor degree. A single block-diagonal Hamiltonian handles the
node superposition. QSVT allocates multiplicative segment errors and checks
each phase sequence numerically. A request can fail if the necessary
degree, normalization or numerical precision exceeds the supported range.
For a Schrödingerization plan, `check_window` checks that the characteristic
cone stays away from a periodic copy and the wrong recovery branch.
`for_evolution` constructs a conservative grid given a speed bound, time
and step. This condition alone does not bound Fourier discretization error.
CBMD exposes the normalization of the finite contour sum, including its
omission of auxiliary branches. `ErrorBudget.cks` and `ErrorBudget.vtaa`
allocate inverse-polynomial and marker errors separately from amplification
and conditioning.

For QSVT inversion supply a bound $\sigma_{\min}(A/\alpha)\ge 1/\kappa$.
A loose block normalization can make the required $\kappa$ larger than the
matrix condition number. The inversion reserves part of the relative error
for phase synthesis. The circuit records `truncation_error`, `phase_tolerance`
and an absolute `block_error` of $\epsilon\kappa/\alpha$ under the spectral
promise. The phase check samples the requested band including its endpoints.

For a graph with node measures $m_i$, let $W_{ii}=\sqrt{m_i}$. The input is
$Wu_0$ and each degree-$r$ port becomes $W F_r(W^{-1})^{\otimes r}$.
The default graph adaptation needs initial samples. Pass
`QHAMConfig(measure_weighted=False)` if the caller already supplies the
weighted representation.

`qpde_solve(problem, method="linear", epsilon=0.001)` budgets the
Taylor propagator for the discrete PDE. QHAM and Carleman use the same
option after constructing their finite lifts. Inspect `prepared.plan`
for the resulting order and allocations. An injected `linear_solver`
controls its own budget. Nonzero constant face sources use row masks,
so constructing a forcing field does not require a dense array.

For PDEs choose `linear` for homogeneous linear ports, `carleman` for a
finite tensor lift, or `qham` for a homotopy lift. Uniform grids use the
square root of the cell measure to rescale the initial norm and every
polynomial coefficient. Readout undoes this change. The physical values
describe the generated approximation. Spatial accuracy, convergence of the
lift, contour remainders and validity of a warped recovery channel require
separate checks. See the [PDE tutorial](../tutorials/pde-instances.md) and
[ODE tutorial](../tutorials/ode-instances.md).

For nonlinear algebraic systems, [one Newton correction](algorithms/newton.md)
uses sparse forward differences, a symmetric dilation and CKS. Independent
norm and signed coordinate tests recover the update.

## Measurement cleanup and export

`oracq.infrastructure.cleanup.measurement_cleanup` accepts a memory-free
Boolean computation preserving the data register. It derives algebraic
normal forms for the work bits and generates X-basis measurements, resets
and classically conditioned phase corrections. The resulting hybrid entry
requires zero work input and cannot be used as an adjoint or controlled
unitary. `TailBound` checks a supplied rational ensemble bound. It does not
estimate tail mass. `PhysicalCost` is a serial model with caller-supplied
patch and factory parameters.

Install the optional `portable` extra for Qualtran and Qrisp. The functions
in `oracq.infrastructure.backends.portable` expand small circuits within a
step budget. The two library adapters accept H, X, Z, CNOT and Toffoli.
OpenQASM 3 export also accepts rotations and modular constant additions.
None of these adapters materializes QRAM.

## Reproduce the optional checks

The following tools accept an explicitly provided verifier. Without
extension flags the interoperability check covers named source agreement
for Pauli SELECT and Trotter simulation, plus scoped linking for LCHS.
Use `--compiler`, `--extended-math` or `--cleanup` when the executable
implements the respective contracts. The pressure search compares
candidates against one fixed MIR, using signed 12-bit arithmetic over
64 combinations of density, momentum and energy indices. A full sweep
over three arbitrary 12-bit words is outside this test.

`bind_measurement_cleanup` accepts one unconditional forward call on a
memory-free data register. It returns the ordinary static link and an
executable hybrid circuit. One check certifies the Boolean computation and
its phase polynomials. A separate hybrid check covers the emitted entry.
`StinespringWitness` recomputes the bad mass from the Gram matrices and
overlaps of two tables of real-rational isometry columns. The estimate
concerns a classical ensemble under common postprocessing. Connecting those
columns to physical devices is a separate obligation.

```bash
uv run --locked --extra portable python tools/check_portable.py
uv run --locked python tools/check_scientific_interop.py --verify-with /path/to/oracq-verify
uv run --locked python tools/verify_pressure_search.py --verify-with /path/to/oracq-verify
```
