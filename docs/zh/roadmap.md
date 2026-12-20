# 战略路线图

<a href="../roadmap.html">English</a> · **简体中文**

*携带证明的量子科学计算与可验证容错量子编译（Proof-Carrying FTQC Compilation）*

本路线图阐述 **OracQ**、[**OracqVerify**](https://quantum-atlas-ai.github.io/OracqVerify/) 与 [**Qatlib**](https://github.com/quantum-atlas-ai/qatlib) 共享的分阶段演进方向，并严格区分**当前已交付能力**与**规划里程碑**。

---

## 北极星愿景：为什么这套架构在当下尤为关键

量子算法与编译研究正同时经历两场转折：

1. **访问模型决定真实 FTQC 成本。** 在量子线性代数、微分方程求解、流体力学（QFVM）与密码分析中，决定逻辑比特与 Toffoli/T 开销数量级的，往往不是外层算法骨架，而是 Oracle 采用门查表、QRAM、可逆定点算术还是测量反计算（MBU）。
2. **电路综合正在迈向自动化与 AI 驱动。** 自动程序搜索与 LLM 驱动编译器已能发现跨阶段的算术与查表优化，但也极易引入受控全局相位遗漏、辅助位未清零、线序错位或罕见溢出等隐蔽错误。

在这一时代，**生成候选线路正变得廉价，而“信任线路”成为真正瓶颈。**

三层软件栈直面这一问题：
- **Qatlib** 在 Lean&nbsp;4 中证明抽象量子算法的数学定理；
- **OracQ（RIR）** 将算法固化为持久化、保留结构的开放程序，声明强类型 Oracle 槽位、QRAM 资源与证据元数据；
- **OracqVerify** 作为**零信任、确定性的 Lean&nbsp;4 证明内核**，独立校验绑定结构、私有工作区清零、误差界与编译转换，在不展平循环、不信任生成器的前提下把 Qatlib 定理自动迁移到任意具体或 AI 优化实现上。

---

## 四大战略支柱

<div class="oq-grid-2">
<div class="oq-card">
<h3>支柱一 &middot; 可复现实现对比与证据分级</h3>
<p>将“Oracle 实现作为受控实验变量”打造成 OracQ 的一等入口：对同一冻结开放程序对比门网络、QRAM 快照、可逆算术与不同数值核，统一产出误差、成功概率、资源账本与证据等级包。</p>
</div>
<div class="oq-card">
<h3>支柱二 &middot; 现代 FTQC 2.0 验证体系</h3>
<p>跨越纯酉反计算与现代容错编译之间的代差：在 RIR 与 Lean 中引入模块封装的确定性测量反计算（MBU）及全 2<sup>M</sup> 测量历史的 F<sub>2</sub> 符号相位追踪，并通过模块化组合突破 10&ndash;12 比特自动验证上限。</p>
</div>
<div class="oq-card">
<h3>支柱三 &middot; AI 可验证编译与尾界近似理论</h3>
<p>将 OracqVerify 定位为外部启发式与 LLM 优化器的冻结形式化证明后端（率先攻坚 OracQ 可逆定点算术内核），并将定量链接从最坏情况算子范数扩展至好子空间 Stinespring 迹距离与无浮点有理尾界。</p>
</div>
<div class="oq-card">
<h3>支柱四 &middot; 物理成本可比性与开放生态互操作</h3>
<p>在组合式逻辑资源账本之上叠加可插拔的表面码时空代价与 QRAM 物理模型，常态化向公版 OracqVerify 毕业新验证器，并构建面向 Qualtran、Qrisp 与 OpenQASM&nbsp;3 的窄范围互操作适配器。</p>
</div>
</div>

---

## 分阶段发展时间线

<div class="oq-timeline">
<div class="oq-phase is-shipped">
<div class="oq-phase-head">
<h3>已夯实基座 &middot; 开放 RIR、晚绑定与 Qatlib 桥接</h3>
<span class="oq-status shipped">已交付</span>
</div>
<ul>
<li><strong>OracQ 核心（<code>v0.1</code>&ndash;<code>v0.5</code> + 当前主线）</strong>：持久化 RIR 0.1 与 0.2 混合入口、寄存器对象（<code>@circuit</code> / <code>@hybrid_entry</code>）、类型化 <code>QMem</code>、<code>compile_function</code>（Python &rarr; MIR &rarr; 定点可逆 RIR）、<code>compile_qram</code>、可替换 <code>pyqsp</code> QSP 合成、组合式资源估计以及 LCHS / Schr&ouml;dingerization / VTAA-CKS / QFVM / QHAM 科学工作流。</li>
<li><strong>公版 OracqVerify（<code>v0.1</code> + 112 族目录）</strong>：相干控制与伴随下相位敏感的作用域/紧凑 Lean&nbsp;4 晚绑定定理、定量算子范数与投影块编码链接（Grover、Deutsch&ndash;Jozsa、LCHS），以及跨越 224 实例验证的 <strong>112 个静态 Qatlib 电路族</strong>。</li>
<li><strong>编译器翻译验证桥</strong>：<code>CompilerVerifier</code> 连通 OracQ 与 <code>oracq-verify</code>，覆盖定点 MIR-to-RIR 下降（<code>check-math-lowering</code>）、物理零工作区 OriginIR 导出（<code>check-math-export</code>）与紧凑算子范数优化检查（<code>check-optimization</code>）。</li>
</ul>
</div>
<div class="oq-phase is-near">
<div class="oq-phase-head">
<h3>第一阶段 &middot; 可复现对比与可验证算术优化</h3>
<span class="oq-status near">短期 &middot; 0&ndash;3 个月</span>
</div>
<ul>
<li><strong>一等实现对比 API 与可重放实验包</strong>：将开放 RIR、候选绑定、QRAM 快照、读出计划、资源账本与验证回执打包为可哈希校验、可完整重放的实验记录。</li>
<li><strong>统一物理读出与证据元数据</strong>：区分条件态、未归一化成功振幅、物理量与统计估计，并在报告中显式呈现<em>调用方声明 / 数值目击 / Lean 认证</em>三级证据。</li>
<li><strong>编译器验证能力公版毕业</strong>：将定点编译验证、宽度参数化算术证明与 RIR 0.2 混合检查整理发布至公版 <code>OracqVerify</code> 里程碑。</li>
<li><strong>可逆科学算术的闭环可验证优化</strong>：将外部搜索 / LLM 调度优化器（位于验证器 TCB 之外）接入冻结的 <code>oracq-verify check-math-lowering</code> / <code>check-math-export</code>，重点压降 12 位 QFVM Roe 压力公式等高宽度算术核的比特与 Toffoli 开销。</li>
</ul>
</div>
<div class="oq-phase is-mid">
<div class="oq-phase-head">
<h3>第二阶段 &middot; FTQC 2.0 验证（MBU）与生态互操作</h3>
<span class="oq-status mid">中期 &middot; 3&ndash;9 个月</span>
</div>
<ul>
<li><strong>RIR 与 Lean 中的模块级确定性 MBU</strong>：支持面向 clean-target <code>AND</code> 与 QROM/ANF 的中途 <code>MX</code> 测量及条件 Clifford <code>Z</code>/<code>CZ</code> 清理（含常数项全局相位翻转追踪），在 Lean 中证明全 2<sup>M</sup> 测量历史下的符号相位抵消（P(x) = &empty;）保证相干控制安全的干净酉退出，无缝接入 <code>ScopedSourceLink</code>。</li>
<li><strong>模块化语义等价优化检查</strong>：突破 <code>check-optimization</code> 必须归约到同一范式的局限，支持非恢复除法、无符号扩展加法、加法器替换等非平凡重写在子模块级验证后，经 <code>CompactSourceLink</code> 组合到千比特级调用方。</li>
<li><strong>窄范围审计互操作适配器</strong>：提供面向 <strong>Qualtran</strong>（Bloqs）、<strong>Qrisp</strong>（<code>BlockEncoding</code>）与 <strong>OpenQASM&nbsp;3</strong> 的受限导入/导出桥接。</li>
</ul>
</div>
<div class="oq-phase is-long">
<div class="oq-phase-head">
<h3>第三阶段 &middot; 尾界近似 FTQC 认证与物理时空代价</h3>
<span class="oq-status long">长期 &middot; 9&ndash;18 个月</span>
</div>
<ul>
<li><strong>好子空间 Stinespring 链接与无浮点尾界</strong>：将定量链接扩展到输入分布相关的迹距离界（&frac12;&#8214;E<sub>D</sub>(&Psi;) &minus; E<sub>D'</sub>(&Psi;)&#8214;<sub>1</sub> &le; &epsilon;<sub>G</sub> + 2&radic;p<sub>bad</sub>），配套 Lean 无浮点有理 Hoeffding 与定点整数 MGF 尾界检查器，服务压缩寄存器与近似 QROM。</li>
<li><strong>可插拔物理 FTQC 成本层</strong>：在逻辑门与 QRAM 查询计数之上增加假设透明的表面码时空模型，覆盖魔态工厂、2Q Clifford/Toffoli 路由比、晶格手术反应深度与 QRAM 物理延迟。</li>
<li><strong>端到端机器证明标杆案例</strong>：覆盖科学计算（PDE / 流体 / 哈密顿量模拟）与大规模模算术（参数化 RNS 算术与非恢复除法原语）。</li>
</ul>
</div>
</div>

---

## 严格的验证与证据红线

- **调用方声明（Tier 1）** 仅作为静态接口前提，不等同于语义正确性；
- **数值目击与采样预筛（Tier 2）**（包括快速轨迹/kickmix 筛选）只用于搜索期初筛与经验交叉检验，**绝不冒充 Lean 形式化证书**；
- **Lean 机器证明（Tier 3）** 由 [OracqVerify](https://quantum-atlas-ai.github.io/OracqVerify/) 内核审计输出，零 `sorry`、公理清单透明；
- **LLM 或启发式搜索器永远位于 TCB 之外**，最终产物与证明回执必须仅凭确定性编译器与验证器独立复现。

---

## 参与共建

欢迎量子算法、编程语言、形式化验证与容错架构方向的社区成员参与：
- 阅读 [架构范式与接口约定](development/architecture-paradigm.md) 与 [贡献指南](development/contributing.md)；
- 前往 [OracqVerify 文档站 &#8599;](https://quantum-atlas-ai.github.io/OracqVerify/) 查看已证明定理与 112 个算法电路族；
- 在 [IAI-USTC-Quantum/oracq](https://github.com/IAI-USTC-Quantum/oracq/issues) 或 [quantum-atlas-ai/OracqVerify](https://github.com/quantum-atlas-ai/OracqVerify/issues) 提交议题或 PR。
