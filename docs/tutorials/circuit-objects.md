# Write a circuit with register objects

**English** · <a href="../zh/tutorials/circuit-objects.html">简体中文</a>

Suppose you want to read a table into an existing register and then reuse
the lookup in a larger circuit. With {obj}`circuit <oracq.infrastructure.circuit.circuit>`
the Python parameters are already bound to the circuit ports. The function
runs once when Python applies the decorator. Calling the result from another
circuit emits a [module call](../reference/rir.md#33-call).

## Bind a table by name

A {obj}`QReg <oracq.infrastructure.circuit.QReg>` denotes wires. A
{obj}`Memory <oracq.infrastructure.circuit.Memory>` denotes a declared bank.
The method name `xor_into` identifies the destination and its update rule.
Changing the bank in the caller only changes the actual argument.

```{testcode}
from oracq import QRAM, Bits, Memory, QReg, UInt, circuit, simulate

@circuit(address=UInt(2), data=UInt(3), table=QRAM(2, 3))
def lookup(address: QReg, data: QReg, *, table: Memory) -> None:
    table.xor_into(address, data)

@circuit(a=UInt(2), d=UInt(3), values=QRAM(2, 3))
def read_cell(a: QReg, d: QReg, values: Memory) -> None:
    d[0].x()
    lookup(address=a, data=d, table=values)

print(read_cell)
p = read_cell.program()
state = read_cell.simulate({"values": [1, 2, 4, 7]}, initial={"a": 2})
assert p.main.body[-1].resources == ("values",)
assert read_cell.estimate().qram_total == 1
print(state.amplitudes)
```

```{testoutput}
Circuit(read_cell, a=UInt(2), d=UInt(3), values=QRAM(2, 3))
{(2, 5): (1+0j)}
```

The address stays at two. The target starts the lookup at one, so the result
is `1 ^ 4 = 5`. Keyword-only ports are useful when several wires or banks have
the same shape. A type check cannot distinguish two interchanged same-type
inputs. Parameter order sets the order within registers and within banks.
In a factory, an explicit first positional name such as
`@circuit(f"lookup_{n}", address=UInt(n), ...)` distinguishes specializations.
The default module name is the Python function name.

## Keep calls and blocks in the program

Use {obj}`Circuit <oracq.infrastructure.circuit.Circuit>` to call an existing
{obj}`Operation <oracq.infrastructure.builder.Operation>` with register objects.
Its positional ports are the public registers followed by the QRAM resources.
The following example uses [unsigned addition with carry](../manual/algorithms/unsigned-sum.md).
The update is its own inverse, so three inverse calls equal one forward call.

```{testcode}
from oracq import Circuit, adjoint, repeat, unsigned_sum

add = Circuit(unsigned_sum(4))

@circuit(flag=Bits(1), a=UInt(4), b=UInt(4), out=UInt(4), carry=Bits(1))
def accumulate(flag, a, b, out, carry):
    with flag.control(), repeat(3), adjoint():
        add(a, b, out=out, carry=carry)

p = accumulate.program()
assert p.main.body[0].body[0].count == 3
print(simulate(p, initial={"flag": 1, "a": 15, "b": 2}).amplitudes)
```

```{testoutput}
{(1, 15, 2, 1, 1): (1+0j)}
```

{obj}`repeat <oracq.infrastructure.circuit.repeat>` retains one block.
{obj}`adjoint <oracq.infrastructure.circuit.adjoint>` reverses the operations
and takes their inverses when that block executes. A Python loop constructs
the body repeatedly at generation time. A coherent `control()` defaults to
the all-ones mask, including on a multi-bit view.

## Make writes and cleanup explicit

Slices and `join` produce [bits views](../manual/concepts.md#registers-and-views)
with the first part least significant. Explicitly reinterpret a view for
numeric updates. Use {obj}`local <oracq.infrastructure.circuit.local>` for a
static module's work bits and return them to zero before the module exits.

```{testcode}
from oracq import local

@circuit(x=UInt(5), flag=Bits(1))
def middle(x, flag):
    aux = local("aux", Bits(1))
    flag.xor_into(aux)
    with aux.control():
        x[1:4].reinterpret("uint").add_const(1)
    flag.xor_into(aux)

print(simulate(middle.program(), initial={"x": 15, "flag": 1}).amplitudes)
```

```{testoutput}
{(1, 1): (1+0j)}
```

The high and low spectator bits stay fixed. The three middle bits wrap from
seven to zero. `x + y`, `x += 1` and augmented assignment to slices are
unsupported. Python can rebind a variable or write back a slice after an
in-place operation. Explicit target methods keep those effects separate.

## Use the live measurement result

A {obj}`hybrid_entry <oracq.infrastructure.circuit.hybrid_entry>` body returns
one {obj}`Word <oracq.infrastructure.circuit.Word>` or a tuple in output order.
The decorator produces a [hybrid program](hybrid.md) directly.

```{testcode}
from oracq import hybrid_entry, simulate_hybrid

@hybrid_entry(q=Bits(2))
def bell_feedback(q):
    q[0].h()
    q[0].xor_into(q[1])
    bit = q[0].measure("record", reset=True)
    with bit.when():
        q[1].x()
    return bit, q.measure("after")

law = simulate_hybrid(bell_feedback).distribution()
print(sorted(law))
```

```{testoutput}
[(0, 0), (1, 0)]
```

A word refers to the current value of its named classical storage.
{obj}`classical <oracq.infrastructure.circuit.classical>` can assign a new value.
Use `when(value)` for a classical condition and `control(value)` for a quantum
condition. A Python `if` cannot read a live wire or word. A sampler uses a fresh
static preparation. The full example in `examples/circuit_objects.py` includes
a sampled vote and a two-term fixed-point inner product.

For the inner product, pack two unsigned components per vector, low component
first. The circuit zero-extends each input word, retains all product bits,
adds the two products, then uncomputes both products. With one fractional
bit, the packed value 15 at width two means two components of 1.5 each.
The expected sum is 4.5, represented by the integer 18 with two fractional
bits. From the source checkout, try the following snippet.

```python
from examples.circuit_objects import dot_pair

op = dot_pair(2)
print(op.simulate(initial={"u": 15, "v": 15}).amplitudes)
for n in (7, 8):
    est = dot_pair(n).estimate()
    print(n, est.qubits + est.mcx_ancilla)
```

The output tuple is `(15, 15, 2, 1)` because the carry has weight 16.
With the current multiplier the last two lines report 814 and 1058 qubits.
The multiplier and its workspace change the budget substantially.

Only use the supplied objects inside their own circuit body. Pass views into
a callee through its ports. Static bodies return `None`. The underlying
{obj}`Builder <oracq.infrastructure.builder.Builder>` still validates the complete
program, including protected wires and classical assignment on every path.
Decorating a function executes ordinary Python, so only run trusted generators.

## Compare the interfaces

From the checkout run `python tools/circuit_study.py --check`. It compares
Builder, named calls and positional calls on the same tasks. Each incorrect
choice must have an execution witness distinguishing it from the correct one.

For a local reading exercise use
`python tools/circuit_study.py --slot 0 --output out/session.jsonl`
with an existing directory and a new filename. Participants enter only menu
numbers and line numbers. Each participant handles a lookup, a controlled
slice and a repeated adjoint call in each of two interfaces. Slots 0 through
47 vary task order, starting interface, variant assignment and argument
style. Balance slots across participants. Pair times and first-attempt
accuracy within each participant and task family, reporting order and
argument style separately. The local log records comprehension accuracy,
attempts to locate and repair the bug, and elapsed time per stage.
This measures reading and selecting repairs. Independent programming needs
its own evaluation.

## Related pages

- [First program](first-program.md)
- [Control a circuit with measured and sampled data](hybrid.md)
- [Registers and modules](../manual/concepts.md)
- [Object API](../api/infrastructure/circuit.rst)
- [RIR specification](../reference/rir.md)
