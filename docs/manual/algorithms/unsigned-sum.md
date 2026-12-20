# Unsigned addition with carry

**English** · <a href="../../zh/manual/algorithms/unsigned-sum.html">简体中文</a>

> Category C1 · Module [`oracq.algorithms.common.unsigned_sum`](../../api/algorithms/common/unsigned_sum.rst) · Stage V1

## Interface and input model

Use {obj}`unsigned_sum <oracq.algorithms.common.unsigned_sum.unsigned_sum>` to
accumulate a full unsigned sum into a pair of existing XOR targets. The only
input parameter is the positive integer width $n$. The static module has four
public ports, in the order below. It needs no memory image or oracle.

| Port | Type | Final value |
|---|---|---|
| `a`, `b` | `UInt(n)` each | unchanged |
| `out` | `UInt(n)` | initial word XOR the low $n$ bits of $a+b$ |
| `carry` | `Bits(1)` | initial bit XOR the overflow bit of $a+b$ |

Only zero targets give the sum directly. Repeating the operation twice
restores arbitrary targets. Each input can also encode an unsigned fixed-point
word with a common binary scale. Interpret the concatenated result at that
scale. Signed overflow and rounding require a separate contract.

```{testcode}
from oracq import simulate, unsigned_sum

op = unsigned_sum(4)
state = simulate(op.program(), initial={"a": 15, "b": 2, "out": 3, "carry": 1})
print(state.amplitudes)
```

```{testoutput}
{(15, 2, 2, 0): (1+0j)}
```

## Carry computation and reuse

The private register has $n+1$ bits. Its low bit is zero. At column $i$ the
XOR of the three pairwise products of $a_i,b_i,c_i$ is their majority,
giving the next carry $c_{i+1}$. Three broadcast XORs copy the low sum and
one bit copy writes the high carry. The adjoint of the carry computation
cleans the private register. This construction favors a simple invariant.
It makes no optimality claim.

The default program keeps the carry definition once and calls it in each
direction. `expanded=True` writes the forward gates, scalar copies and
reversed gates into the entry. Both programs use the same [RIR](../../reference/rir.md)
instruction set and have linear serialized size. The default entry itself
has six top-level instructions for every width.

## Resource accounting

{obj}`UnsignedSumCost <oracq.algorithms.common.unsigned_sum.UnsignedSumCost>`
calculates the following quantities directly from the width for one
standalone invocation. The strict backend maps each CNOT to H, CZ, H.

| Quantity | Count |
|---|---|
| Public bits | $3n+1$ |
| Private bits | $n+1$ |
| Strict QINIT allocation, including the reserved control pool bit | $4n+3$ |
| Executed Toffoli gates | $6n$ |
| Executed CZ and H gates | $3n+1$ and $6n+2$ |
| Strict gate dependency depth in the original order | $4n+8$ |
| Serial upper bound on unit-duration strict gate layers | $15n+3$ |

Each gate occupies one layer and waits for every wire it touches.
The three forward Toffoli gates of column $i$ finish by layer $2i+3$,
starting at column zero. After the low copies, work bit $i$ last appears at
layer $2i+9$ for $i<n$. Cleanup takes two more layers per descending column.
The low bit of the first input finishes at layer $4n+8$.
This schedule keeps the original order on each wire and preserves adjacent H gates.

The current strict exporter reserves one pool bit even though an individual
two-control X uses no scratch. Thus a budget of 1000 strict qubits permits
249-bit inputs in this implementation. A 1000-bit input requires 4003
strict qubits. Neither figure includes routing or error correction.
Controls, other modules and repetitions change the accounting. Estimate
the entire enclosing program in those cases.

```{testcode}
from oracq import UnsignedSumCost, export_strict

cost = UnsignedSumCost(4)
est = op.estimate()
assert est.qubits + est.mcx_ancilla == cost.strict_qubits
print(cost.strict_qubits, cost.toffoli, export_strict(op.program()).counts["toffoli"])
```

```{testoutput}
19 24 12
```

The definition text contains twelve Toffoli gates. Two invocations execute
twenty-four. Counting lines in a shared definition misses this distinction.

## Validation and limits

`tests/core/test_unsigned_sum.py` exhausts all inputs and targets at one
and two bits, checks coherent controls and distinguishes phase and cleanup
mutations. Run `python tools/benchmark_unsigned_sum.py 8 249 250 1000` from
the source checkout. The benchmark checks JSON round trips, four sparse
basis inputs per width and the strict gate order and wiring in both forms.
Depth uses unit-duration gates and orders gates sharing a wire. Use
`--memory` to trace Python allocations and `--output DIR` to save each pair.
These checks do not simulate arbitrary large superpositions.

## Match the fixed-point interface

Use `python tools/benchmark_unsigned_sum.py --fixed 199 200 249 250 1000`
to compare against the existing unsigned zero-fraction
{obj}`fixed_arithmetic <oracq.algorithms.common.arithmetic.fixed_arithmetic>`
adder. The adapter keeps the same three bits registers and two-bit status
port. It writes the carry to `status[1]` and leaves `status[0]` unchanged.
At width 249 this extra public bit raises the strict allocation to 1000,
using 1494 Toffolis. The existing fixed-point implementation uses 1246
qubits and 992 Toffolis. Both paths remain available. The extra flag is
part of the interface and must be counted even when unused.

## Related links

- Tutorial [Write a circuit with register objects](../../tutorials/circuit-objects.md)
- [Registers and views](../concepts.md#registers-and-views)
- [Unsigned sum API](../../api/algorithms/common/unsigned_sum.rst)
