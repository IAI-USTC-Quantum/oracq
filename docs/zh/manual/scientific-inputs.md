# 科学计算输入与验证

<a href="../../manual/scientific-inputs.html">English</a> · **简体中文**

本页介绍如何选择网格、保留序列化线路的语义并解读结果。示例使用参考执行器。

## 选择数据访问模型

笛卡尔网格将第零轴放在最低位。导数用轴名和阶数组成的序列表示。下面的算子使用十位地址存放 1,023 个物理采样点，沿第一个轴采用四阶精度的差分模板，补齐区对应零块。

```{testcode}
import oracq as oq
grid = oq.CartesianGridND(("x", "y"), (31, 33), (0.1, 0.2),
                          boundary="neumann", accuracy=4)
dx = grid.derivative_encoding((("x", 1),))
assert dx.width == 10 and not dx.operation.module.resources
```

`UniformInput` 直接制备有效索引区间，无需分配填充后的整表。字段优先布局下，物理节点和分量分别使用有效前缀。闭合制备会在契约清单中记录物理向量范数。

| 输入 | 数据和前提 | 需要关注的成本 |
| --- | --- | --- |
| `CartesianGridND` | 各轴均匀采样，使用周期或内部节点 | 带状移位、区间控制和混合进制的可逆求余 |
| `SparseGraphMesh` | 顶点、正测度、可选单元和已装配的实数 CSR 算子 | 非零字数量随行列度数增长，逻辑地址空间可能更大 |
| `UnstructuredGrid` | 已有的稠密余弦角度表 | 缺省单元表示正的缩放常数，零值必须显式写入 |
| `FieldOracleInput.samples` | 实数或复数对角场，可选门表或 QRAM | 角度和相位分别量化 |
| `FieldOracleInput.compiled` | 一个索引输入和一个实数或复数定点输出 | 对算术输出逐位投影并线性组合，异常状态投影为零 |

`FieldOracleInput.compiled` 也能制备初态。`initial_norm` 应等于**量化后**场值的欧氏范数，带错误标志的输出按零计算。工作区复净依赖这个承诺。线路先制备有效索引的均匀叠加，再调用对角块编码、衰减成功振幅并做固定次数的 Grover 迭代。查询成本随 $\alpha\sqrt{N}/\|f\|_2$ 增长。也可以通过 `initial` 传入独立的制备。对已知系数的导数，`derivative_diagonal` 编码 $\operatorname{diag}(D f)$，归一化增加一个 $\sqrt{N}$ 因子。只有经典逐行计算需要可选的 `reference` 函数。

使用 `faces` 为每个轴指定一对 `Boundary`。Robin 边界使用外法向导数，满足 $a u + b \partial_n u = v$。第一个内部采样点距边界一个步长。矩阵表示齐次部分，`boundary_source(axis, order)` 返回附加项。`PDEProblem` 把场导数中的仿射项展开为源项。混合仿射导数和外层通量边界需要显式给定数据。

可选格式有二、四、六阶中心差分，一阶后向或前向差分（`upwind` 和 `downwind`），后向通量差分（`flux`），以及二次幂周期轴上的傅里叶微分（`spectral`）。精度阶数针对内部模板，小网格边界可用于插值的节点可能不足。

```{testcode}
key = (("x", 1),)
matrix = oq.CSR((0, 2, 3, 4), (0, 2, 0, 1), (-1., .5, .75, 1.))
mesh = oq.SparseGraphMesh([(0,), (1,), (2,)], [1., 1., 1.], {key: matrix})
block = mesh.derivative_encoding(key)
assert block.alpha == 2
assert mesh.sparse_access(key).sparsity == 2
```

归一化为行列最大度数乘以最大元素模。零矩阵单独采用正归一化。块编码使用带符号的正弦角，缺省字表示零。独立的稀疏元素查询使用指定的定点格式。装配时须包含应用所需的体积因子。仅凭顶点坐标无法推断有限元矩阵。

## 保留预言机契约

如果裸可逆操作的全部公开位都是目标，使用显式的 `UnitaryView`。恢复已声明的块编码、态制备或 XOR 数据库时，使用 `restore_view`。清单记录各模块的有序端口、私有工作位、证据和归一化。独立 JSON 清单与 RIR 配套使用，原有 0.1 读取器仍可读取静态程序。

```{testcode}
program = block.operation.program()
document = oq.ContractManifest.from_program(program).dumps()
restored = oq.loads(oq.dumps(program, format="json"))
oq.ContractManifest.verify(restored, document)
assert oq.restore_view(restored).alpha == block.alpha
```

绑定校验具名端口的顺序、类型和声明的属性，包括工作位复净与零输入。`bind_with_report` 的报告包含作用域捕获计划。`result.snapshot_image(memory)` 另行导出限制大小的稠密快照。在只读静态子集上，`verifier_program` 分解 Y、S、T、Rx、Rz 和 SWAP 门，同时保留受控分支的相对相位。它将受控和伴随操作分配到单条指令，供 `check-source` 检查。导出时通过共享的二次幂子模块表示重复块，原始程序保留循环结构。结构检查不证明算子的物理含义和近似误差。认证引用仍需独立核实定理和产物摘要。

`BlockEncoding.exact_alpha` 是 `Fraction`。乘积、张量积、缩放、伴随和 LCU 都传递这一数值。LCU 的选择位放在低位，共享工作区按最宽分支分配。`signal_layout` 逐段覆盖整个公开投影寄存器，各段互不重叠。未给出的承诺保留为空。组合误差在单独核验前按声明处理。`ReversibleOracle.contract` 可读出已登记的读写端口、定点格式、舍入方式和寻址位序。通用实现可以在 `read_ports` 和 `write_ports` 中提供 JSON 列表。纯化环境应保持可访问，或由显式信道丢弃。

## 选择求解器并解读结果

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

Taylor 计划根据离散生成元的块归一化和时间给出指数余项界。可在 `ErrorBudget` 中为已知的数据加载、离散化和合成误差预留预算。界限不含未声明误差及后选择影响。QSVT 演化要求声明反厄米生成元，使用数值网格检查相位。每段使用独立投影空间，需要关注后选择概率。无采样次数的 `ReadoutPlan` 联合测量索引和标志。指定次数时统计信号为零的次数，两者均不能通过计数恢复复振幅。

`EvolutionProblem` 和 `ODEProblem` 使用同一个接口。`from_quantum` 在转换 `LinearODE` 时处理 $u'=-Au$ 的负号。若原始对象没有物理初态范数，需要显式提供。平移 $G-\mu I$ 的读出因子为 $\exp(\mu t)$。

`compare_evolution_plans` 根据问题声明选择适用方法，比较生成线路在旋转合成前的逻辑门成本。`plan.contributions` 给出各项误差分配。LCHS 使用 `epsilon` 选择平方根指数核、对称梯形求积网格及 Taylor 阶数，一套块对角哈密顿量线路处理所有求积节点的叠加。QSVT 按乘法累积关系分配分段误差，并对相位序列做数值自检。所需阶数、归一化或数值精度超出范围时，请求可能失败。Schrödingerization 的 `check_window` 检查特征锥是否越过周期边界或进入错误的恢复分支。`for_evolution` 根据速度上界、时间和步长构造保守网格。此条件本身不给出傅里叶离散误差界。CBMD 读出对应略去辅助分支的有限围道和。`ErrorBudget.cks` 与 `ErrorBudget.vtaa` 分配倒数多项式与标记误差，放大及后选择需另外分析。

QSVT 反演需要给定下界 $\sigma_{\min}(A/\alpha)\ge 1/\kappa$。归一化系数取值偏大时，所需的 $\kappa$ 可能超过矩阵条件数。反演会为相位合成预留部分相对误差，在线路中记录 `truncation_error`、`phase_tolerance` 及该谱假设下的绝对块误差界 `block_error`，其值为 $\epsilon\kappa/\alpha$。相位自检的采样点包含区间端点。

对节点测度为 $m_i$ 的图，取 $W_{ii}=\sqrt{m_i}$。输入变为 $Wu_0$，每个 $r$ 次端口变为 $W F_r(W^{-1})^{\otimes r}$。默认图网格适配需要初态样本。若调用方已提供加权表示，可指定 `QHAMConfig(measure_weighted=False)`。

`qpde_solve(problem, method="linear", epsilon=0.001)` 为离散 PDE 的 Taylor 传播分配预算。QHAM 和 Carleman 在有限提升后使用相同选项。查看 `prepared.plan` 可取得阶数和误差分项。外部 `linear_solver` 自行管理预算。非零常数边界源项使用行投影，无需构造稠密数组。

PDE 的齐次线性端口可选 `linear`，有限张量提升可选 `carleman`，同伦提升可选 `qham`。均匀网格使用单元测度的平方根调整初态范数和各阶多项式系数，读出时还原。物理值对应生成的有限近似。空间精度、提升的收敛性、围道余项和辅助通道的有效性需另行检查。参见 [PDE 教程](../tutorials/pde-instances.md)和 [ODE 教程](../tutorials/ode-instances.md)。

对非线性代数系统，[一步牛顿修正](algorithms/newton.md)使用稀疏前向差分、对称扩张和 CKS 求解，再从独立范数探针与带符号的坐标测试中恢复更新量。

## 测量清理和导出

`oracq.infrastructure.cleanup.measurement_cleanup` 接受保持数据寄存器不变且无存储器访问的布尔计算。它推导工作位的代数正规形，生成 X 基测量、复位和按经典结果控制的相位修正。混合入口要求工作位从零开始，不能作为受控或伴随酉操作。`TailBound` 用有理数检查给定的系综误差界，尾部质量由调用方给出。`PhysicalCost` 采用串行模型，逻辑片区和工厂参数需显式指定。

使用 Qualtran 和 Qrisp 前安装可选的 `portable` 扩展。`oracq.infrastructure.backends.portable` 在步数预算内展开小线路。两个库适配器支持 H、X、Z、CNOT 和 Toffoli，OpenQASM 3 还支持旋转和模常数加法。适配器不展开 QRAM。

## 复现可选检查

以下工具使用显式提供的验证器。默认的互操作检查验证 Pauli SELECT 和 Trotter 模拟的具名源程序与解析结果是否一致，并检查 LCHS 的作用域链接。验证器支持相应契约时，可附加 `--compiler`、`--extended-math` 或 `--cleanup`。压力公式搜索固定一份 MIR，用有符号 12 位定点运算检查密度、动量和能量索引的 64 种组合。它没有遍历三个任意 12 位输入字。

`bind_measurement_cleanup` 仅接受无存储器访问的数据寄存器上的一次无条件前向调用，返回普通静态链接和可执行混合线路。布尔计算与相位多项式使用独立检查，生成的混合入口另行核验。`StinespringWitness` 根据两组实有理等距映射列向量的 Gram 矩阵和重叠重新计算坏样本概率。界限针对共同后处理下的经典输入分布，仍需单独证明列向量与实际设备相符。

```bash
uv run --locked --extra portable python tools/check_portable.py
uv run --locked python tools/check_scientific_interop.py --verify-with /path/to/oracq-verify
uv run --locked python tools/verify_pressure_search.py --verify-with /path/to/oracq-verify
```
