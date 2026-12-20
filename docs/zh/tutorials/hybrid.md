# 用中间测量和独立采样控制线路

<a href="../../tutorials/hybrid.html">English</a> · **简体中文**

如果结果必须反映即将复用的寄存器，就测量当前量子态。如果需要从另一条制备线路获取统计量，
同时保持当前寄存器的相干性，就用独立采样。两种决策都能保存为
[RIR 0.2](../reference/rir.md#混合入口程序)，重放时无须运行原来的 Python 生成器。

## 纠正 Bell 对

先制备一个 [Bell 对](first-program.md)，其中低位决定高位。
{obj}`Builder.measure <oracq.infrastructure.builder.Builder.measure>` 读取低位并将其复位。
经典分支 {obj}`if_equal <oracq.infrastructure.builder.Builder.if_equal>` 检查保存的值，在需要时翻转高位。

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

{obj}`finish_hybrid <oracq.infrastructure.builder.Builder.finish_hybrid>` 决定结果元组的顺序。
测量记录是随机的，两个分支最终都读出 `00`。去掉条件翻转后，`record = 1` 的分支会得到 `after = 2`。
这是因为[寄存器布局](../manual/concepts.md#寄存器与视图)中第二位的权重是二。

## 在保留当前量子态的同时做多数判决

采样模块制备两个均匀随机位，字值为三算命中。
{obj}`Builder.sample <oracq.infrastructure.builder.Builder.sample>` 记录三次独立制备的命中数。
{obj}`Builder.classical <oracq.infrastructure.builder.Builder.classical>` 在采样前计算门槛，采样后完成判决。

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
对未指定的输出求和。已知判决为一时，三次全部命中的概率为 $1/(9+1)=1/10$。
如果条件事件的概率为零，接口会报错。

单次命中概率是 $1/4$，命中两次或三次的概率为 $(9+1)/64=5/32$。
采样期间，当前量子位保持叠加态。条件 Z 门改变相对相位，最后的 H 门把这个相位差转化为读出的判决。
这样也能检查采样是否意外破坏了当前量子位的相干性。

{obj}`simulate_hybrid <oracq.infrastructure.hybrid.simulate_hybrid>` 计算浮点概率分布。
需要有限次运行的实际计数时，用 {obj}`sample_hybrid <oracq.infrastructure.hybrid.sample_hybrid>`。
下面的 100 条轨迹，每条都会执行三次内部制备。

```{testcode}
counts = sample_hybrid(vote, 100, seed=7)
assert set(counts) <= set(law)
print(sum(counts.values()))
```

```{testoutput}
100
```

## 以罕见的计数结果为条件

独立采样 2048 个均匀随机位，零次命中的概率为 $2^{-2048}$。
Python 的 `float` 会把它舍入为零。模拟器在计算条件概率时仍保留这些权重。
一次命中有 2048 种位置，因此在命中不到两次的条件下，零次命中的概率为 $1/(1+2048)$。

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

## 按固定预算重试

在条件块外初始化停止标志和计数器。一次成功后，后续迭代都会跳过制备、测量和计数。
第三次仍然失败的情况作为可观察的输出保留下来。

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

在源码目录运行 `python examples/hybrid.py --output out/hybrid`，
还会导出一个复用静态[重复码编码器](../manual/algorithms/repetition-codes.md)并测量综合征的例子。

导出的 `teleport.json` 会传送 Bell 对的一半，另一半留作参考。
发送方测得的两位决定接收方的 X 和 Z 纠正。最后在参考位和接收位上反向执行 Bell 制备，检查联合态。
四种消息各以 $1/4$ 的概率出现，每种消息下最终读数都应为零。
去掉 Z 纠正，低位为一的两种消息就会使检查失败。

## 相关页面

- [混合语法和执行边界](../reference/rir.md#混合入口程序)
- [参考执行器](../manual/backends.md#参考执行器)
- [执行已保存的程序](../manual/cli.md#执行)
- [混合程序 API](../api/infrastructure/hybrid.rst)
