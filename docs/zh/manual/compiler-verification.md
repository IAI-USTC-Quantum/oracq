# 验证编译转换

<a href="../../manual/compiler-verification.html">English</a> · **简体中文**

一份通过 [RIR 结构检查](../reference/rir.md)的程序，仍可能算错乘法、漏掉控制条件或用错角度。转换验证把实际产物与单独提供的输入和契约放在一起检查。不同编译阶段的验证结论各有范围。

| 阶段 | 检查的结论 | 零误差的含义 |
| --- | --- | --- |
| [MIR](../reference/math-ir.md) 到静态 RIR | 定点异或操作的完整矩阵、状态位和私有工作位复净 | 这一项始终要求精确相等 |
| 同一次转换的可选数值检查 | 指定输入网格上所有实数输出中的最大绝对误差 | 每个被检查的值都等于有理数参考值 |
| 静态 RIR 优化 | 两个矩阵之差的欧氏算子范数上界 | 包含全局相位在内的矩阵相等 |
| 静态 RIR 到默认 OriginIR | 规范化指令序列一致，或带工作位的可逆操作一致 | 导出检查只接受精确转换 |

创建 {obj}`CompilerVerifier <oracq.infrastructure.verification.CompilerVerifier>` 时，显式指定可信的 OracqVerify 可执行文件路径。按需检查其用法中是否列出了 `check-math-lowering`、`check-math-export`、`check-optimization` 或 `check-originir`。Python 包不附带或自动下载验证器。检查拒绝、程序超出支持范围、缺少命令、超时或响应格式错误都会引发 `ValidationError`。[命令行](cli.md)在验证失败时返回退出码 2，且不会写出本次请求的产物。

## 对照源程序验证算术

```python
from fractions import Fraction
from oracq import CompilerVerifier, FixedFormat, compile_function

verifier = CompilerVerifier("/path/to/oracq-verify")
compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
report = compiled.verify(verifier, max_error="1/8")
assert report.maximum_error == Fraction(1, 8)
```

网格上的输入 `1/4` 对应理想输出 `1/8`。向零截断后，定点输出为零。因此即使生成的定点线路完全正确，预算 `1/9` 仍会验证失败。省略 `max_error` 只检查定点等价性，传入 `0` 同时要求数值精确。

验证器独立解释 MIR，源语义不依赖目标程序的属性。它枚举每个输入字，检查不引入相位的实际可逆操作。利用异或更新的交换性质，可以把目标位初始为零的检查推广到任意初始输出和状态字。所得矩阵结论也适用于叠加态。私有工作位需要从零开始并回到零。证明的起点是 MIR 图，Python 到 MIR 的前端以及实际设备行为在结论范围之外。

对于已保存的目标或另行优化的产物，可调用
`verifier.verify_lowering(mir, target, fmt=fmt, output_names=names)`。
`mir` 为 MIR 对象或独立的 JSON 文本，`target` 为程序。输出名称默认为 `out`，多结果时为 `out_0`、`out_1` 等。检查包含输入和输出的名称、顺序、类型、位宽以及两个状态位。通过同一份契约验证的两个目标可以采用不同的内部调用和检查点调度。

数值检查可以为每个参数指定闭区间。

```python
square = compile_function("def f(x): return x*x", fmt=FixedFormat(4, 2))
report = square.verify(verifier, max_error="1/16", domain={"x": (-1, 1)})
assert report.evidence["checked_inputs"] == 16
assert report.evidence["accuracy"]["checked_inputs"] == 9
```

定点检查仍覆盖全部 16 组输入。数值检查覆盖区间内的 9 组输入，区间没有可表示输入时会拒绝。被选中的每一组都必须有定义良好的有理数结果，布尔输出必须精确，两个状态位都不能置位。条件表达式会屏蔽未选中分支的状态。辅助函数会合并实参和所有返回值的状态。理想语义与定点语义各自判断条件。JSON 十进制常量按精确十进制有理数解释。这个结论不涉及网格点之间的函数值或振幅误差。

支持实数、布尔和索引输入，实数和布尔返回值，常量、加减乘除、取负、绝对值、比较、布尔运算、条件选择、无环辅助函数调用，以及绝对值不超过 128 的常量整数幂。定点运算每步按位宽回绕。乘除法向零截断，幅值溢出检查会预留符号位，恰好达到负端点时也会置溢出位。复数、初等函数核及一般幂函数超出当前检查范围。输入总位数最多为 12 位，定义大小、有理数增长和展开工作量也有上限。目标须能通过符号复净和异或交换性检查，这条路径不接受静态循环。

## 优化线路并验证算子误差界

{obj}`optimize <oracq.infrastructure.optimization.optimize>` 与 `Circuit.optimize` 保留模块接口，默认预算为零。精确改写包括相邻逆操作抵消、相邻同一位上的 H、X、Z 门成对抵消，以及空块和简单循环的化简。

```{testcode}
from fractions import Fraction
from oracq import Bits, QReg, circuit

@circuit(q=Bits(2))
def pulse(q: QReg) -> None:
    q[1].x()
    q[1].x()
    q[0].h()
    with q[0].control():
        q[1].gate("phase", 0.015625)

candidate = pulse.optimize(max_operator_error="1/64")
assert candidate.verification is None
assert candidate.phase_charge == Fraction(1, 64)
print(len(pulse.program().main.body), len(candidate.program.main.body))
```

```{testoutput}
4 1
```

有验证器时，可直接要求检查这次转换。

```python
result = pulse.optimize(max_operator_error="1/64", verifier=verifier)
assert result.verification.operator_bound == Fraction(1, 64)
print(result.circuit)
```

优化器为 `phase` 和 `gphase` 选择统一的角度阈值。每个被删角度的误差上界等于序列化弧度值的绝对值乘以广播位数和实际执行次数。全局相位按一位计入，因为相干控制可能使它变成相对相位。顺序组合时误差相加，静态循环按次数相乘，取伴随与受控操作都保持原上界。共享模块的每次调用都要计入。计算过程保留循环和调用结构。

验证器用建议的角度阈值化简源程序，只用精确规则化简目标程序。两者必须化为同一份紧凑线路，验证器还会独立复算总上界。建议阈值不能放宽调用者的预算。上界可能偏保守，超出规则范围的等价改写也可能被拒绝。要检查单独提供的候选结果，可调用 `verifier.verify_optimization(source, target, max_operator_error=budget, phase_cutoff=cutoff)`。

这一步支持不带私有寄存器或存储资源的闭合静态程序，原语包括 `h`、`x`、`z`、`ry`、`phase`、`gphase`、`xor`、`swap` 和 `add_const`。检查器还限制文件和模块大小，并要求寄存器非空。不传验证器时，返回的 {obj}`OptimizationResult <oracq.infrastructure.optimization.OptimizationResult>` 只含候选程序和优化器的计算结果。

## 验证导出并保存依据

```python
from oracq import export_originir

text = export_originir(result.program).text
export_report = verifier.verify_originir(result.program, text)
```

保留了原始 MIR 时，可以同时检查实际 RIR 和导出的指令文本。

```python
physical = export_originir(compiled.program()).text
deployment = compiled.verify(verifier, max_error="1/8", originir=physical)
assert deployment.evidence["workspace"] == "zero-extended"
```

这条路径对照 MIR 验证公开异或矩阵，并检查物理程序在补零输入子空间上实现同一操作。所有额外线路都必须回到零。因为只枚举输入字，所以这条路径支持更多工作位，输入仍限于 12 位，物理总位数上限为 8,192。

单独的导出检查支持无存储资源的闭合 OriginIR 子集。存在私有工作位时，可逆检查至多接受 10 个公开位和 12 个物理位。严格门集、Toffoli/U3/CZ 导出和原生运行时各有独立的验证边界。某个阶段通过后，下一阶段仍需要检查其输入是否受支持。

{obj}`VerificationReport <oracq.infrastructure.verification.VerificationReport>` 保存验证器返回的依据、调用者契约和实际送检文件的 SHA-256 摘要。即使输入为 YAML，RIR 也会按规范 JSON 送检。复查时请保留源程序、目标程序、契约和验证器版本。单独保存的报告不能重建结论，RIR 属性也不能授予验证状态。

在项目目录中运行示例及可选的联动检查。

```bash
uv run python examples/verified_compilation.py --verify-with /path/to/oracq-verify
uv run python tools/check_project.py --docs --verify-with /path/to/oracq-verify
```

加上 `--response` 可以保存可重放的算术算例。函数 `1 / (1 + x*x)` 的输入是三位无符号索引，使用 13 位有符号定点字，其中六位为小数。`x = 2` 时理想值为 `1/5`，线路给出 `12/64`，误差为 `1/80`。示例独立计算八个索引值上的最大误差，核对摘要后再保存四份送检文件及报告。

```bash
verifier=/path/to/oracq-verify
uv run python examples/verified_compilation.py --verify-with "$verifier" --response out/response
"$verifier" check-math-export out/response/source.mir.json out/response/target.rir.json \
  out/response/target.originir out/response/contract.json
```
