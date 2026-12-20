# Control a circuit with measured and sampled data

**English** · <a href="../zh/tutorials/hybrid.html">简体中文</a>

Use a measurement when a result must describe the register you are about to
reuse. Use an independent sampler when you need a statistic from a different
preparation while the current register stays coherent. Both decisions can be
stored in [RIR 0.2](../reference/rir.md#hybrid-entry-programs) and replayed
without running the original Python generator.

## Correct a Bell pair

First prepare a [Bell pair](first-program.md). The low bit determines the
high bit. {obj}`Builder.measure <oracq.infrastructure.builder.Builder.measure>`
reads the low bit and resets it. A classical
{obj}`if_equal <oracq.infrastructure.builder.Builder.if_equal>` tests the
recorded value and flips the high bit when needed.

```{testcode}
from oracq import Bits, Builder, dumps, loads, simulate_hybrid

b = Builder("bell_feedback", {"q": Bits(2)})
b.h(b["q"][0])
b.xor(b["q"][0], b["q"][1])
b.measure(b["q"][0], "record", reset=True)
with b.if_equal("record"):
    b.x(b["q"][1])
b.measure(b["q"], "after")
program = b.finish_hybrid("record", "after")
restored = loads(dumps(program, format="json"))
law = simulate_hybrid(restored).distribution()
print({key: round(p, 6) for key, p in law.items()})
```

```{testoutput}
{(0, 0): 0.5, (1, 0): 0.5}
```

{obj}`finish_hybrid <oracq.infrastructure.builder.Builder.finish_hybrid>`
sets the tuple order. The record is random, and both branches end in
`00`. Removing the conditional flip gives `after = 2` when `record = 1`.
The second bit has weight two in the [register layout](../manual/concepts.md#registers-and-views).

## Use a majority decision without measuring the live qubit

The sampler prepares two uniform bits. A hit means the word equals three.
{obj}`Builder.sample <oracq.infrastructure.builder.Builder.sample>` records
the number of hits in three independent preparations.
{obj}`Builder.classical <oracq.infrastructure.builder.Builder.classical>`
computes the threshold before the sample and the decision afterwards.

```{testcode}
from math import isclose
from oracq import sample_hybrid

c = Builder("pair", {"coins": Bits(2)})
c.h(c["coins"])
b = Builder("sampled_vote", {"live": Bits(1)})
b.classical("threshold", "add", 1, 1)
b.h(b["live"])
b.sample(c.finish(), "coins", "hits", shots=3, value=3)
b.classical("majority", "ge", "hits", "threshold")
with b.if_equal("majority"):
    b.z(b["live"])
b.h(b["live"])
b.measure(b["live"], "vote")
b.classical("correct", "eq", "vote", "majority")
vote = b.finish_hybrid("hits", "vote", "correct")
result = simulate_hybrid(vote)
law = result.distribution()
assert all(ok == 1 for _, _, ok in law)
assert isclose(result.probability({"vote": 1}), 5/32)
assert isclose(result.probability({"hits": 3}, given={"vote": 1}), 1/10)
print([round(64 * p) for p in law.values()])
```

```{testoutput}
[27, 27, 9, 1]
```

{obj}`HybridResult.probability <oracq.infrastructure.hybrid.HybridResult.probability>`
sums over omitted outputs. Conditioning on a positive vote, the probability
of three hits is $1/(9+1)=1/10$. A zero-probability condition raises an error.

The probability of one hit in a single preparation is $1/4$. Two or three hits
occur with probability $(9+1)/64=5/32$. The live qubit stays in a superposition
through the sampling step. The conditional Z changes its relative phase,
which the final H turns into the measured vote. This also tests that the
sampler did not dephase the live qubit.

{obj}`simulate_hybrid <oracq.infrastructure.hybrid.simulate_hybrid>` computes
a floating-point distribution. For a finite number of observed trajectories,
use {obj}`sample_hybrid <oracq.infrastructure.hybrid.sample_hybrid>`.
Each of the 100 trajectories below runs all three inner preparations.

```{testcode}
counts = sample_hybrid(vote, 100, seed=7)
assert set(counts) <= set(law)
print(sum(counts.values()))
```

```{testoutput}
100
```

## Condition on a rare count

For 2,048 independent fair bits, zero hits has probability $2^{-2048}$.
This rounds to zero as a Python `float`. The simulator retains the weights
when conditioning. Given fewer than two hits, zero hits has probability
$1/(1+2048)$ because there are 2,048 ways to place a single hit.

```{testcode}
coin = Builder("coin", {"x": Bits(1)})
coin.h(coin["x"])
b = Builder("rare", {"live": Bits(1)})
b.sample(coin.finish(), "x", "hits", shots=2048, value=1)
b.classical("rare_event", "lt", "hits", 2)
rare = simulate_hybrid(b.finish_hybrid("hits", "rare_event"))
assert rare.probability_decimal({"hits": 0}) > 0
assert isclose(rare.probability({"hits": 0}, given={"rare_event": 1}), 1/2049)
```

## Retry with a fixed budget

Initialize the stop flag and counter outside the conditional block. Once a
trial succeeds, later iterations skip preparation, measurement and counting.
The third failure remains an observable result.

```{testcode}
b = Builder("retry", {"flag": Bits(1)})
b.classical("success", "copy", 0)
b.classical("attempts", "copy", 0)
with b.repeat(3):
    with b.if_equal("success", 0):
        b.classical("attempts", "add", "attempts", 1)
        b.h(b["flag"])
        b.measure(b["flag"], "success", reset=True)
retry = b.finish_hybrid("success", "attempts")
print({k: round(p, 6) for k, p in simulate_hybrid(retry).distribution().items()})
```

```{testoutput}
{(0, 3): 0.125, (1, 1): 0.5, (1, 2): 0.25, (1, 3): 0.125}
```

Try `python examples/hybrid.py --output out/hybrid` in the source checkout.
It also exports a measured syndrome example that reuses the static
[repetition encoder](../manual/algorithms/repetition-codes.md).

The exported `teleport.json` teleports one half of a Bell pair while its
reference qubit remains untouched. The two measured sender bits determine
the X and Z corrections. Inverting the Bell preparation on the reference and
receiver checks their joint state. Each message has probability $1/4$ and
the final word must be zero for each message. Dropping the Z correction
makes the check fail on the two messages whose low bit is one.

## Related pages

- [Hybrid grammar and execution boundaries](../reference/rir.md#hybrid-entry-programs)
- [Reference executor](../manual/backends.md#reference-executor)
- [Run a saved program](../manual/cli.md#execution)
- [Hybrid API](../api/infrastructure/hybrid.rst)
