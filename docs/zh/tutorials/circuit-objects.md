# 用寄存器对象编写线路

<a href="../../tutorials/circuit-objects.html">English</a> · **简体中文**

假设你要把一次查表的结果写入已有寄存器，再把这段逻辑放入更大的线路。
用 {obj}`circuit <oracq.infrastructure.circuit.circuit>` 定义模块时，函数形参就是已经绑定好的端口。
装饰器在定义时执行一次函数体。其他线路调用这个对象时，生成一条[模块调用指令](../reference/rir.md#33-call)。

## 按名称绑定存储资源

{obj}`QReg <oracq.infrastructure.circuit.QReg>` 表示量子寄存器或视图，
{obj}`Memory <oracq.infrastructure.circuit.Memory>` 表示已声明的存储资源。
`xor_into` 的第二个参数指定目标，方法名表明它按位异或写入。
调用者换表时只需更改实参。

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

地址保持为 2。查表前目标为 1，异或写入后得到 `1 ^ 4 = 5`。
多个寄存器或存储资源同型时，建议用关键字限定参数。交换两个同型输入仍然能通过类型检查。
函数的参数顺序决定了寄存器和存储资源各自的声明顺序。
同一工厂生成多个位宽时，可用 `@circuit(f"lookup_{n}", address=UInt(n), ...)` 的第一个位置参数为每个版本指定唯一模块名。
默认名称是 Python 函数名。

## 在程序中保留调用与结构块

用 {obj}`Circuit <oracq.infrastructure.circuit.Circuit>` 包装已有的
{obj}`Operation <oracq.infrastructure.builder.Operation>`，就可以用寄存器对象调用它。
包装后的位置参数依次是公共寄存器和存储资源。下面使用[带进位的无符号加法](../manual/algorithms/unsigned-sum.md)。
这个异或更新是自身的逆，所以连续三次逆操作等价于一次正向操作。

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

{obj}`repeat <oracq.infrastructure.circuit.repeat>` 只保留一个重复块。
{obj}`adjoint <oracq.infrastructure.circuit.adjoint>` 在执行时按相反的次序对每个操作取逆。
Python 循环会在生成时重复构造各条指令。量子控制 `control()` 默认要求控制视图的每一位都为 1。

## 明确写入目标和清理责任

切片和 `join` 会生成 [bits 视图](../manual/concepts.md#寄存器与视图)，第一段位于低位。
数值更新前要明确指定视图的解释方式。静态模块可用
{obj}`local <oracq.infrastructure.circuit.local>` 声明私有工作位，退出模块前要把它们恢复为零。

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

最高位和最低位保持不变，中间三位从 7 回绕到 0。
当前不支持 `x + y`、`x += 1` 或切片增强赋值。Python 对原地操作还可能重绑定变量或写回切片。
显式方法让读者能看清量子更新作用于哪些线路。

## 使用当前量子态的测量结果

{obj}`hybrid_entry <oracq.infrastructure.circuit.hybrid_entry>` 函数体返回一个
{obj}`Word <oracq.infrastructure.circuit.Word>` 或按输出顺序排列的元组。
装饰器直接生成[混合程序](hybrid.md)。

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

经典字引用一块具名存储的当前值。{obj}`classical <oracq.infrastructure.circuit.classical>` 可以重新赋值。
经典条件使用 `when(value)`，量子条件使用 `control(value)`。
Python 的 `if` 不能读取运行时的量子位或经典字。独立采样会从头制备一份新的静态线路状态。
`examples/circuit_objects.py` 还给出了采样表决和两项定点向量内积的完整示例。

每个向量打包两个无符号分量，第一个分量放在低位。线路先把输入零扩展，保留完整乘积，
将两个乘积相加，然后反计算清理两个乘积。每个分量宽两位且有一位小数时，打包值 15 表示两个 1.5。
预期内积为 4.5，按两位小数编码成整数 18。可在源码仓库运行下面的示例。

```python
from examples.circuit_objects import dot_pair

op = dot_pair(2)
print(op.simulate(initial={"u": 15, "v": 15}).amplitudes)
for n in (7, 8):
    est = dot_pair(n).estimate()
    print(n, est.qubits + est.mcx_ancilla)
```

输出元组为 `(15, 15, 2, 1)`，最高进位的权重为 16。
按当前乘法实现，后两行的线路位数分别为 814 和 1058。乘法及其工作位显著改变了总预算。

只在对象所属的函数体里使用它。要把视图交给另一个模块，请将它作为端口传入。
静态函数体返回 `None`。底层的 {obj}`Builder <oracq.infrastructure.builder.Builder>`
仍然校验整个程序，包括控制位保护和各条路径上的经典赋值。装饰函数会执行普通 Python 代码，请仅运行可信的生成器。

## 怎样比较接口

在源码仓库运行 `python tools/circuit_study.py --check`，检查同一个小任务在 Builder、对象关键字调用和对象位置调用下是否生成相同的程序。每个错误选项都必须有一个能区分它与正确选项的执行样例。

本地读码练习可运行 `python tools/circuit_study.py --slot 0 --output out/session.jsonl`，事先创建输出目录并使用新文件名。
程序只接受菜单编号和行号。每位参与者先后用两种接口完成查表、受控切片和重复伴随调用各一次。
编号 0 到 47 对应不同的任务顺序、起始接口、变体和参数传递方式。
在各组间均衡分配编号，分析同一参与者在同一类任务上的时间和首次正确率，并分开报告先后顺序及参数传递方式的影响。
日志按题记录理解是否正确、定位和修改的尝试次数及各阶段的用时，全部保存在本地。
这项练习衡量阅读和选择修正方案的表现，无法替代独立编程实验。

## 相关页面

- [第一个程序](first-program.md)
- [用测量和采样结果控制线路](hybrid.md)
- [寄存器和模块](../manual/concepts.md)
- [对象接口](../api/infrastructure/circuit.rst)
- [RIR 规范](../reference/rir.md)
