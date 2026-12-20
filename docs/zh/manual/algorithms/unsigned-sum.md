# 带进位的无符号加法

<a href="../../../manual/algorithms/unsigned-sum.html">English</a> · **简体中文**

> 类别 C1 · 模块 [`oracq.algorithms.common.unsigned_sum`](../../api/algorithms/common/unsigned_sum.rst) · 阶段 V1

## 接口与输入模型

{obj}`unsigned_sum <oracq.algorithms.common.unsigned_sum.unsigned_sum>` 将两个无符号数的完整和异或写入两个已有目标。
唯一的数值参数是正整数位宽 $n$。静态模块按下表顺序接受四个公共端口，无需存储快照或外部预言机。

| 端口 | 类型 | 最终值 |
|---|---|---|
| `a`、`b` | 各为 `UInt(n)` | 不变 |
| `out` | `UInt(n)` | 原值异或 $a+b$ 的低 $n$ 位 |
| `carry` | `Bits(1)` | 原值异或 $a+b$ 的最高进位 |

只有目标初态为零时，结果才直接等于和。连续执行两次会恢复任意初始目标。
两个输入也可以表示小数位数相同的无符号定点数，此时按相同的小数位数解释拼接结果。
有符号溢出和舍入需要单独规定。

```{testcode}
from oracq import simulate, unsigned_sum

op = unsigned_sum(4)
state = simulate(op.program(), initial={"a": 15, "b": 2, "out": 3, "carry": 1})
print(state.amplitudes)
```

```{testoutput}
{(15, 2, 2, 0): (1+0j)}
```

## 进位与复用

私有寄存器有 $n+1$ 位，最低位为零。第 $i$ 列对 $a_i,b_i,c_i$ 的三个两两乘积取异或，
得到多数值，也就是下一个进位 $c_{i+1}$。三次广播异或写入低位和，单独一次异或写入最高进位。
进位计算的伴随负责清零工作位。这种构造便于陈述每一列的不变量，未主张资源最优。

默认形式只保存一份进位定义，在正向和反向各调用一次。
`expanded=True` 将正向门、逐位异或和逆序门都写进入口。
两种程序使用已有的 [RIR](../../reference/rir.md) 指令，序列化大小均随位宽线性增长。
默认形式的入口本身始终只有六条顶层指令。

## 资源统计

{obj}`UnsignedSumCost <oracq.algorithms.common.unsigned_sum.UnsignedSumCost>`
从位宽直接计算一次独立执行的下列资源。严格门集导出把每个 CNOT 分解为 H、CZ、H。

| 指标 | 数量 |
|---|---|
| 公共位 | $3n+1$ |
| 私有位 | $n+1$ |
| 严格门集 QINIT 分配，含控制池的预留位 | $4n+3$ |
| 实际执行的 Toffoli | $6n$ |
| 实际执行的 CZ 和 H | 分别为 $3n+1$ 和 $6n+2$ |
| 原门序的严格门集依赖深度 | $4n+8$ |
| 按每门单位时间计算的串行层数上界 | $15n+3$ |

深度计算假设每个门占一层，且必须等待它所用的每根线空闲。
沿进位方向，第 $i$ 列的三个 Toffoli 最后在第 $2i+3$ 层完成，列号从 0 开始。
写低位和后，第 $i$ 个工作位最后被占用的层为 $2i+9$（$i<n$）。
反向清理时，每下降一列增加两层，最低输入位在第 $4n+8$ 层完成。
没有消去相邻的 H 门，也没有改变门的顺序。

单个双控 X 无须额外工作位，但当前严格门集导出器仍给共享控制池预留一位。
因此在这套实现中，1000 个严格门集线路位最多容纳 249 位输入。1000 位输入则需要 4003 个线路位。
以上均未计入路由或纠错。外层控制、其他模块和重复次数会改变成本，此时请估算完整程序。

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

定义文本中有 12 个 Toffoli 门，调用两次共执行 24 个。仅统计共享定义的文本行数会漏掉一次调用。

## 验证和边界

`tests/core/test_unsigned_sum.py` 穷举一位和两位的全部输入及目标值，检查相干控制，并检验能否发现相位和清理错误。
在源码仓库运行 `python tools/benchmark_unsigned_sum.py 8 249 250 1000` 可核对 JSON 往返、
每种位宽的四个稀疏计算基输入，以及两种表示导出的严格门序和接线。
层数按每门单位时间计算，共用线路的门保持先后次序。`--memory` 跟踪 Python 分配，
`--output DIR` 保存配套文件。这组测试未模拟任意大规模叠加态。

## 匹配定点算术接口

运行 `python tools/benchmark_unsigned_sum.py --fixed 199 200 249 250 1000`，
可以与已有的无符号零小数位 {obj}`fixed_arithmetic <oracq.algorithms.common.arithmetic.fixed_arithmetic>` 加法器对照。
适配程序保留三个 bits 寄存器和两位状态端口，将进位异或写入 `status[1]`，保持 `status[0]` 不变。
当位宽为 249 时，这个额外公共位使严格门集分配达到 1000 位，执行 1494 个 Toffoli 门。
已有定点实现使用 1246 位，执行 992 个 Toffoli 门。两条路径都可以使用。
额外标志虽然不参与运算，仍要计入接口占用。

## 相关链接

- 教程 [用寄存器对象编写线路](../../tutorials/circuit-objects.md)
- [寄存器与视图](../concepts.md#寄存器与视图)
- [无符号加法接口](../../api/algorithms/common/unsigned_sum.rst)
