# 导出与执行后端

<a href="../../manual/backends.html">English</a> · **简体中文**

oracq 将导出和执行分开。{obj}`export_originir <oracq.infrastructure.backends.originir.export_originir>` 与 {obj}`export_toffoli_u3_cz <oracq.infrastructure.backends.basis.export_toffoli_u3_cz>` 只生成描述，不需要安装量子模拟器。各后端的 API 参考页：[OriginIR-ext](../api/infrastructure/backends/originir.rst)、[严格门集 basis](../api/infrastructure/backends/basis.rst)、[PySparQ](../api/infrastructure/backends/pysparq.rst)、[参考执行器](../api/infrastructure/execution.rst) 与 [读出](../api/infrastructure/readout.rst)。

## OriginIR-ext

导出器保留 `DEF`、模块调用和 `QRAMDECL`。寄存器操作在导出时降低为具体门；{obj}`Repeat <oracq.infrastructure.ir.Repeat>` 使用可复用的辅助定义表达。QRAM 内存以外部资源形式传入，不嵌入 RIR。

`export_toffoli_u3_cz` 将普通门降低到 Toffoli、U3 和 CZ，QRAM 仍保留为独立资源指令。它没有展开物理 QRAM 的器件网络。

{obj}`run_originir <oracq.infrastructure.backends.originir.run_originir>` 使用 UnifiedQuantum 执行。该后端的解析器会展开 DEF，因此执行前有展开预算；这不改变保存的模块化 RIR。

## PySparQ

{obj}`run_pysparq <oracq.infrastructure.backends.pysparq.run_pysparq>` 按寄存器事件执行模块。{obj}`NativeRegistry <oracq.infrastructure.native.NativeRegistry>` 可以在模块边界调用自定义原生算子，适合大型可逆算术。原生实现与门级主体分别管理：只有原生实现的开放 oracle 可以用于相应模拟，但不会因此获得门级导出能力。

动态算子需要匹配的 PySparQ ABI 和 C++17 编译器。具体接口行为与已审阅的版本见[后端兼容说明](../reference/backend-compatibility.md)。

## 参考执行器

{obj}`simulate <oracq.infrastructure.execution.simulate>` 是只依赖标准库的小型寄存器执行器。它便于检查位序、相位、XOR 语义和辅助位状态。状态数量、步数及小幅度截断都有限制，不能把它的可运行规模视为真实硬件资源估计。

## 读出

静态 RIR 0.1 线路可通过宿主读出适配器处理末端测量和复位。
RIR 0.2 用 {obj}`simulate_hybrid <oracq.infrastructure.hybrid.simulate_hybrid>` 枚举测量历史，
用 {obj}`sample_hybrid <oracq.infrastructure.hybrid.sample_hybrid>` 获取有限次抽样计数。
原生适配器会拒绝混合输入。[混合程序教程](../tutorials/hybrid.md)演示如何在复用寄存器前测量并复位。
静态的[重复码](algorithms/repetition-codes.md)恢复线路会保留综合征，供调用者处理。
