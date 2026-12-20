# 特征态过滤（Eigenstate Filtering）

<a href="../../../manual/algorithms/eigenstate-filtering.html">English</a> · **简体中文**

> 类别 C2 · 模块 [`oracq.algorithms.common.qsvt`](../../api/algorithms/common/qsvt.rst) · 阶段 V2

## 概述

特征态过滤：对矩阵 $A$ 的块编码构造"尖峰"多项式块编码——谱变量落在过滤中心附近通带内的分量被保留（$|f|$ 接近 1），通带外的分量被压制到 $1/T_d(r)$ 以下。目标为 Lin–Tong 型过滤多项式（源码 docstring 引用的构造依据）：

$$
f(x) = \frac{T_d\!\bigl(g(x^2)\bigr)}{T_d(r)}, \qquad
g(y) = \frac{2(y - \Delta^2)}{1 - \Delta^2} - 1, \qquad
r = \frac{1 + \Delta^2}{1 - \Delta^2},
$$

其中 $\Delta$ 为过滤宽度、$d$ 为 Chebyshev 度数。$f$ 在 $x = 0$ 处饱和（$|f(0)| = 1$），在 $|x| \ge \Delta$ 上 $|f(x)| \le 1/T_d(r)$，压制率随 $d \cdot \operatorname{arcosh}(r)$ 指数下降。相位合成框架同 [QSP 相位合成](qsp-phase-synthesis.md)（Gilyén et al. 2019, [arXiv:1806.01838](https://arxiv.org/abs/1806.01838)）。

## 接口与输入模型

```python
eigenstate_filter(a, gap, degree, *, center=0.0)
```

API 入口：{obj}`eigenstate_filter <oracq.algorithms.common.qsvt.eigenstate_filter>`

- `a`：{obj}`BlockEncoding <oracq.algorithms.input_model.operators.BlockEncoding>`，被过滤矩阵的块编码（input model 为 BE；谱变量 $x = \lambda/\alpha$，厄米情形即归一化本征值）。
- `gap`：过滤宽度 $\Delta$，必须在 $(0, 1)$ 内。
- `degree`：Chebyshev 度数 $d$，必须是正整数（浮点被拒绝）。
- `center`：过滤中心，必须在 $(-1, 1)$ 内；非零时先平移谱（见下）。

返回 `BlockEncoding`，零信号块在通带外被压到 `suppression` 以下。模块属性：

| 属性 | 含义 |
|---|---|
| `algorithm` | `"eigenstate_filter"` |
| `be_alpha` | 输出 BE 的归一化（实部提取 LCU 各半，为 1.0） |
| `gap` / `filter_degree` / `center` | 调用参数回显 |
| `qsp_degree` | 合成的多项式度数 $2d$ |
| `suppression` | 通带外上界 $1/T_d(r)$ |

## 实现要点

中心 $c$ 和半宽 $\Delta$ 都相对于 $\lambda/\alpha$ 定义。平移后的算子为 $A-c\alpha I$，归一化为 $\alpha(1+|c|)$。上式应使用 $x'=(\lambda/\alpha-c)/(1+|c|)$ 与 $\Delta'=\Delta/(1+|c|)$。输出记录 `normalized_gap`。内置合成器要求 $2d\le40$，仍需通过数值自检。

虚部补全依次尝试平移变量的偶数次幂。等权 LCU 提取实部，详见[相位合成](qsp-phase-synthesis.md)。

## 验证方案

类别 C2（近似连续语义，判定准则见 `../../development/validation-plan.md` §2）：作用算子需在容差内逼近目标连续函数。三层证据：

- 结构：`tests/core/test_qsvt.py:TransformWitnessTests.test_transform_input_validation`（gap 越界、度数非正整数等负例）与 `PhaseSynthesisTests.test_input_validation`（底层合成的输入校验）。
- 数值：`tests/core/test_qsvt.py:TransformWitnessTests.test_eigenstate_filter_isolates_eigenvalue`——2×2 对角 BE（本征值 0.05 与 0.5，$\alpha = 0.5$），gap = 0.2、$d = 8$、center = 0.1：`suppression` < 0.08；通带本征值平移后 $\approx -0.083$（$|x'| < \Delta$），零信号幅度 > 0.7；阻带本征值平移后 $\approx 0.667$，幅度 < 0.1。
- 绑定：本算法无独立绑定见证（输入已要求具体 BE）。

## 已知缺口与计划阶段

与验证覆盖矩阵 `qsvt.py` 行一致：收敛性扫描缺失（压制率随度数的指数衰减曲线未自动化，待阶段 V2 的收敛性扫描框架接入）；病态负例（度数 ≳ 16 或精度过低）的参数化测试已通过 input_validation 局部覆盖，单独的"病态输入必须抛错"批量参数化待补。

## 相关链接

- 源码：`src/oracq/algorithms/common/qsvt.py`
- API 参考：[QSVT 标准变换](../../api/algorithms/common/qsvt.rst)
- 同族页面：[QSP 相位合成](qsp-phase-synthesis.md)、[QSVT 矩阵求逆](qsvt-matrix-inversion.md)
- 验证矩阵：[验证覆盖矩阵](../../development/validation-coverage.md)

## 数值验证

`tests/verification/verify_hamiltonian.py` 独立计算对角多项式。平移案例的本征值为 0.05 和 0.5，$\alpha=0.5$、$c=0.1$、$\Delta=0.2$，平移后的谱变量为 $0$ 和 $9/11$。另一案例有四个本征值，中心为零。

| 案例 | 规模 | 后端路径 | 指标 | 数值 |
|---|---|---|---|---|
| `eigenstate-filter-centered-1q` | $2d = 16$，center=0.1 | reference、rir-pysparq、originir-ext | max_error | 2.05e-6 |
| 同上 | | | 通带与阻带幅度（抑制上界 0.10525） | 1.0 / −0.08875 |
| `eigenstate-filter-2q` | $2d = 12$，四本征值 | reference、rir-pysparq、originir-ext | max_error | 2.17e-10 |
| 同上 | — | — | 通带最小 / 阻带最大（suppression 属性 0.174） | 0.914 / 0.174 |

两个实例的阻带幅度绝对值都在相应的抑制上界内。

复现命令：

```bash
PYTHONPATH=src <含 pysparq+uniqc 的解释器> tests/verification/verify_hamiltonian.py
```

产物：`out/verification/hamiltonian.json`。
