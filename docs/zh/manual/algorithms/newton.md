# 一步牛顿修正

<a href="../../../manual/algorithms/newton.html">English</a> · **简体中文**

> 类别 C6 · 模块 [`oracq.algorithms.qnlss.newton`](../../api/algorithms/qnlss/newton.rst) · 阶段 V1

## 概述

对于实非线性系统 $F(x)=0$，求解 $J_\delta d=-F(x)$ 得到带符号的修正量 $d$。
第 $j$ 列的前向差分为 $(F(x+\delta e_j)-F(x))/\delta$。
残差树和依赖关系查询沿用 [arXiv:2109.08470](https://arxiv.org/abs/2109.08470)
给出的模型。每次调用固定当前点，构造一个线性求解步骤。

## 接口与输入模型

```python
newton_linear_step(tree, *, spectrum, max_scale=1.0, epsilon=0.05)
```

通过 {obj}`NewtonFunction.declare <oracq.algorithms.qnlss.newton.NewtonFunction.declare>`
给出各标量函数和按形参顺序排列的变量索引。编译器需要读取函数源码。
维度至少为 2，且为 2 的幂。用 {obj}`NewtonTree <oracq.algorithms.qnlss.newton.NewtonTree>`
保存当前点和差分步长。所选的有符号格式需要能够精确表示各变量、$\delta$
和 $\delta$ 与 `max_scale` 的乘积，后两项均需非零。

提供正的条目绝对值上界 `max_scale`，并用
{obj}`SpectralPromise <oracq.algorithms.qlss.qlss.SpectralPromise>`
描述定点运算表示的未缩放雅可比矩阵的谱界。稀疏访问使用 QRAM。
{obj}`newton_linear_step <oracq.algorithms.qnlss.newton.newton_linear_step>`
返回 {obj}`NewtonStep <oracq.algorithms.qnlss.newton.NewtonStep>`。

| 成员 | 含义 |
| --- | --- |
| `solution` | 选定物理子空间的 CKS 解态和独立范数探针 |
| `qrams` | 当前步骤的不可变快照 |
| `circuit(norm_probe=False)` | 静态线路与对应的存储器 |
| `run_reference()` | 两次参考执行恢复的带符号分量 |
| `tomography(shots)` | RIR 0.2 计数程序，包含两个成功率测试和每个分量的实部 Hadamard 测试 |
| `update_from_counts(counts, shots)` | 由计数估计的修正量 |

将下例保存在 Python 文件中运行，便于编译器读取函数源码。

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

## 实现要点

位置查询把每列的邻接表扩展为置换，条目查询按需计算差分。坐标最高位选取实对称扩张矩阵的分区，两个非对角块分别为 $J_\delta$ 和 $J_\delta^T$ 除以 `max_scale`。右端项放在分区零，解从分区一读出。缺失条目和有算术错误标志的条目均给出零，原始差分查询保留错误标志供检查。

记求解成功率为 $p$，联合矩阵探针成功率为 $q$，块归一化为 $\alpha$。
用 $\|F(x)\|/(\mathrm{max\_scale}\,\alpha\sqrt{q/p})$ 恢复范数。
若成功分量的实振幅为 $a_i$，第 $i$ 个坐标测试测得控制位为零的概率为 $(1+a_i)/2$。
将恢复的振幅除以 $\sqrt p$，再乘以恢复的范数。计数程序需要
$O(N\,\mathrm{shots})$ 次受控解态查询。调用 `tree.update(d)` 才会改变宿主数据。

## 验证方法

按[验证计划](../../development/validation-plan.md)的 C6 要求使用可独立求解的小实例。
在 `tests/core/test_newton.py` 中，`NewtonTests.test_sparse_fd_and_status_union`
检查稀疏寻址和标志，`test_nonlinear_forward_difference_reference`
对两个二次方程恢复 $(0.5,0.5)$，`test_solve_and_signed_hadamard_readout`
检查更新前快照和混合测量概率。`tests/integration/test_newton_native.py` 中的
`NewtonNativeTests.test_nonsymmetric_dilation_and_norm_probe`
通过 PySparQ 恢复 $(-0.5,0.5)$，核对到小数点后七位。

## 已知缺口与计划阶段

V1 用例验证单次修正。逆多项式预算不包括差分、字长及角度量化、统计误差和多次迭代的收敛保证。
残差为零时应停止，此时不存在归一化右端项。探针计数不一致时应增加采样次数。

## 相关链接

- [牛顿法 API](../../api/algorithms/qnlss/newton.rst)
- [科学计算输入契约](../scientific-inputs.md)
- [验证覆盖矩阵](../../development/validation-coverage.md)
- [算法目录](index.md)
