---
hide-toc: true
---

# OracQ

<div class="oq-hero">
<div class="oq-hero-copy">
<div class="oq-eyebrow-row">
<p class="oq-eyebrow">OracQ &middot; 可验证量子科学计算平台</p>
<span class="oq-lang-switch"><a href="../index.html">English</a> &middot; <strong>简体中文</strong></span>
</div>
<p class="oq-hero-title">先固化开放量子算法，再验证每一份 Oracle 实现</p>
<p class="oq-hero-lead">
OracQ 是面向容错量子科学计算的 Python 嵌入式语言与寄存器级中间表示（RIR）。基于强类型 Oracle 契约一次编写算法，在不重新生成调用方的前提下自由替换门网络、QRAM 快照或编译可逆算术实现，并借助 <a href="https://quantum-atlas-ai.github.io/OracqVerify/">OracqVerify</a> 在 Lean&nbsp;4 中完成绑定与编译翻译的形式化证明。
</p>
<div class="oq-cta-row">
<a href="tutorials/first-program.html" class="oq-btn oq-btn-primary">快速开始</a>
<a href="roadmap.html" class="oq-btn oq-btn-secondary">战略路线图</a>
<a href="https://quantum-atlas-ai.github.io/OracqVerify/" class="oq-btn oq-btn-verify">使用 OracqVerify 验证 &#8599;</a>
</div>
</div>
<figure class="oq-diagram-card" aria-label="OracQ 开放 RIR、延迟绑定与 Lean 4 验证工作流">
<div class="oq-diagram-head">
<span class="oq-diagram-title">同一开放调用方，多方案可信验证</span>
<span class="oq-diagram-tag">RIR 0.1 / 0.2</span>
</div>
<div class="oq-flow-stage is-open">
<div class="oq-flow-kicker">01 &middot; 持久化开放工件</div>
<div class="oq-flow-name">算法调用方 + 强类型 Oracle 槽位</div>
<div class="oq-flow-detail">保留寄存器视图、模块调用、<code>Repeat</code>、<code>Control</code>、<code>Adjoint</code> 与 <code>alpha</code>，不展平线路</div>
</div>
<div class="oq-flow-arrow">&#8595; 受检晚绑定（无需重生成调用方即可切换实现）</div>
<div class="oq-branch-row">
<div class="oq-branch"><strong>门网络实现</strong><span>0 QRAM &middot; Clifford+T</span></div>
<div class="oq-branch"><strong>QRAM 快照</strong><span>类型化 <code>Load</code> &middot; 资源捕获</span></div>
<div class="oq-branch"><strong>编译数学函数</strong><span>Python &rarr; MIR &rarr; 定点可逆</span></div>
</div>
<div class="oq-flow-arrow">&#8595; 零信任边界验证 &amp; 组合式资源账本</div>
<div class="oq-flow-stage is-verified">
<div class="oq-flow-kicker">02 &middot; 证据分级输出</div>
<div class="oq-flow-name">OracqVerify Lean&nbsp;4 证明 + 资源报告</div>
<div class="oq-flow-detail">相位敏感链接、私有工作区清零、定点 XOR 矩阵等价与 T/QRAM 成本账本</div>
</div>
<div class="oq-diagram-metrics">
<div><span>零原生硬依赖</span><small>纯 Python RIR 核心</small></div>
<div><span>三级证据体系</span><small>声明 &middot; 目击 &middot; 机器证明</small></div>
<div><span>112+ 算法族</span><small>连通 Qatlib 与 OracqVerify</small></div>
</div>
</figure>
</div>

## 三层可验证容错量子软件栈

OracQ 位于开源携带证明（Proof-Carrying）容错量子软件栈的中间层。通过将数学理论、开放程序结构与机器证明解耦，算法正确性定理得以跨越真实编译与 Oracle 替换而保持有效。

<div class="oq-stack-grid">
<div class="oq-stack-card">
<div class="oq-stack-step">第 01 层 &middot; 数学理论</div>
<h3>Qatlib</h3>
<p>基于 Lean&nbsp;4 形式化的量子数学与可复用算法定理库，经过严格公理审计，可导出带类型静态电路族。</p>
<p><a href="https://github.com/quantum-atlas-ai/qatlib">访问 Qatlib GitHub &#8599;</a></p>
</div>
<div class="oq-stack-card is-current">
<div class="oq-stack-step">第 02 层 &middot; 语言与实验台（当前站点）</div>
<h3>OracQ 与 RIR</h3>
<p>持久化开放寄存器程序、科学计算算法库（QLSS、QODE、QFVM、QHAM）、类型化 QRAM、可逆数学函数编译与组合式资源估计。</p>
<p><a href="reference/rir.html">阅读 RIR 规范 &#8594;</a></p>
</div>
<div class="oq-stack-card is-verify">
<div class="oq-stack-step">第 03 层 &middot; 零信任证明内核</div>
<h3>OracqVerify</h3>
<p>独立的 Lean&nbsp;4 验证器，对晚绑定结构、有序线视图、QRAM 转发、私有辅助位清零和编译转换做机器检查——无论线路来自人工编译器还是 AI 搜索。</p>
<p><a href="https://quantum-atlas-ai.github.io/OracqVerify/">访问 OracqVerify 文档 &#8599;</a></p>
</div>
</div>

## 核心能力

<div class="oq-grid-2">
<div class="oq-card">
<h3>将 Oracle 实现变为一等科研变量</h3>
<p>量子科学计算的真实开销与数值误差往往集中在访问模型内部。OracQ 将未闭合程序持久化为规范 YAML/JSON，可对同一调用方分别绑定门查表、QRAM 或编译算术并公平对比。</p>
<p><a href="tutorials/oracle-binding.html">Oracle 替换教程 &#8594;</a> &middot; <a href="tutorials/algorithm-research.html">算法研究工作流 &#8594;</a></p>
</div>
<div class="oq-card">
<h3>保留结构的寄存器级 IR</h3>
<p>RIR 完整保留具名寄存器（<code>bits</code>、<code>uint</code>、<code>sint</code>、<code>rational</code>）、切片与拼接视图、共享模块、作用域私有位 <code>locals</code> 以及 <code>Repeat</code>、<code>Control</code>、<code>Adjoint</code>，无需指数展平即可组合估算资源。</p>
<p><a href="manual/concepts.html">核心概念 &#8594;</a> &middot; <a href="manual/resource-estimation.html">资源估计 &#8594;</a></p>
</div>
<div class="oq-card">
<h3>类型化 QRAM 与可逆数学函数编译</h3>
<p>统一表达查表式与公式式 Oracle：<code>QMem</code> 提供指针式相干 <code>Load</code> 与受限经典 <code>Store</code> 视图；<code>compile_function</code> 将纯 Python 公式经 MIR 编译为带溢出状态的可逆定点 RIR 电路。</p>
<p><a href="manual/math-functions.html">数学函数编译 &#8594;</a> &middot; <a href="manual/qmem.html">QMem 手册 &#8594;</a></p>
</div>
<div class="oq-card">
<h3>面向可验证编译设计</h3>
<p>通过 <code>CompilerVerifier</code> 对接可信 <code>oracq-verify</code> 二进制，验证定点下降的精确 XOR 矩阵、网格误差界、算子范数重写预算以及物理零工作区导出。</p>
<p><a href="manual/compiler-verification.html">编译器验证手册 &#8594;</a> &middot; <a href="https://quantum-atlas-ai.github.io/OracqVerify/verification/">OracqVerify 验证模型 &#8599;</a></p>
</div>
</div>

## 三级证据纪律

生态内每一项接口契约与数值结论均明确区分证据等级，绝不混淆结构声明、经验目击与机器证明：

<div class="oq-evidence-grid">
<div class="oq-tier">
<span class="oq-tier-badge t1">Tier 1 &middot; 调用方声明</span>
<h3>结构与算法前提</h3>
<p>寄存器位宽、块编码归一化系数 &alpha;、谱界以及受控/伴随能力，在 RIR 校验与绑定阶段静态检查。</p>
</div>
<div class="oq-tier">
<span class="oq-tier-badge t2">Tier 2 &middot; 数值目击</span>
<h3>独立参考交叉验证</h3>
<p>针对具体实例的幺正性、反计算清零、绑定不变性与块矩阵目击，独立对照经典参考与原生后端。</p>
</div>
<div class="oq-tier">
<span class="oq-tier-badge t3">Tier 3 &middot; Lean 机器认证</span>
<h3>OracqVerify 内核证明</h3>
<p>由 Lean&nbsp;4 内核审计的相位敏感链接、私有工作区干净退出、定量误差界与定点翻译正确性定理。</p>
</div>
</div>

## 简洁的 Python 前端，持久化开放 IR

使用寄存器对象 `@circuit` 或显式 `Builder` 构造模块化程序，保留循环结构并衔接编译验证：

```python
from oracq import Bits, FixedFormat, circuit, compile_function, simulate

@circuit(pair=Bits(2))
def bell_pair(pair):
    pair[0].h()
    pair[0].xor_into(pair[1])

compiled = compile_function("def f(x): return x * 0.5", fmt=FixedFormat(4, 2))
print(simulate(bell_pair.program()).amplitudes)
print(compiled.program.entry, compiled.format)
```

<div class="oq-roadmap-banner">
<h3>战略路线图：迈向可验证 FTQC 2.0 与 AI 驱动量子编译</h3>
<p>随着容错量子电路迈向百万门级、AI 与 LLM 搜索开始接管底层算术与查表优化，<strong>生成电路越来越便宜，信任电路成为真正瓶颈</strong>。查看公开战略路线图，了解 OracQ 与 OracqVerify 在可复现实现对比、模块级测量反计算（MBU）符号相位验证、尾界近似认证及外部生态互操作上的分阶段规划。</p>
<div class="oq-cta-row">
<a href="roadmap.html" class="oq-btn oq-btn-primary">阅读战略路线图 &#8594;</a>
<a href="https://quantum-atlas-ai.github.io/OracqVerify/ecosystem/" class="oq-btn oq-btn-secondary">OracqVerify 生态视角 &#8599;</a>
</div>
</div>

## 按角色开始阅读

<div class="oq-reading-grid">
<div class="oq-reading-item">
<h3>上手入门</h3>
<p>编写第一个寄存器程序，尝试互换门网络与 QRAM Oracle，并检查规范 RIR 文本输出。</p>
<p><a href="tutorials/first-program.html">第一个程序教程 &#8594;</a></p>
</div>
<div class="oq-reading-item">
<h3>科学计算算法</h3>
<p>浏览 QSVT、LCHS、Schr&ouml;dingerization、VTAA-CKS、QFVM 流体求解器、QHAM 非线性 PDE 及验证覆盖矩阵。</p>
<p><a href="manual/algorithms/index.html">算法目录 &#8594;</a> &middot; <a href="development/validation-coverage.html">验证覆盖矩阵 &#8594;</a></p>
</div>
<div class="oq-reading-item">
<h3>编译与验证</h3>
<p>检查定点算术下降、算子范数优化，启动本地 Compiler Studio（<code>oracq gui</code>）并衔接 OracqVerify。</p>
<p><a href="manual/compiler-verification.html">编译器验证 &#8594;</a> &middot; <a href="manual/backends.html">后端与导出 &#8594;</a></p>
</div>
</div>

```{toctree}
:maxdepth: 1
:caption: 战略与路线图

roadmap
```

```{toctree}
:maxdepth: 1
:caption: 完整文档

manual/index
manual/algorithms/index
reference/index
api/index
```

```{toctree}
:maxdepth: 2
:caption: 教程

tutorials/index
```

```{toctree}
:maxdepth: 2
:caption: 项目开发

development/index
```
