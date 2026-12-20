# RIR：模块化寄存器级中间表示

<a href="../../reference/rir.html">English</a> · **简体中文**

本规范定义 RIR 0.1 静态线路和 RIR 0.2 [混合入口程序](#混合入口程序)。开放声明、能力与绑定的详细规则见[开放 IR](open-ir.md)；Python 生成层中寄存器与视图的操作入门见手册[操作、寄存器与生成过程](../manual/concepts.md#寄存器与视图)。

规范更新于 2026-12-19。Python API、序列化器、参考执行器与后端适配器必须遵守本文。JSON Schema 只覆盖对象形状；跨节点约束由 validate 检查。

前五部分定义 RIR 0.1，最后一节规定 0.2 的入口扩展。

- **第 1 部分：设计定位**——RIR 表达什么、不表达什么；
- **第 2 部分：数据模型**——对象模型、存储类型与位序、寄存器引用与视图；
- **第 3 部分：指令集合**——七种指令的逐条语义与约束；
- **第 4 部分：程序级规则**——调用图、文本编码、形式文法、后端降低与私有工作区；
- **第 5 部分：完整案例**——六个可以直接运行的端到端程序，逐字段对照前四部分的规则。

## 第 1 部分：设计定位

### 1.1 设计范围

RIR 表示已经完成编译期参数求值的量子操作。所有寄存器宽度、整数常量和旋转角度均已具体化。RIR 保留模块定义、模块调用、静态重复、控制及伴随块，不要求展开成量子位级线路。

在 0.1 中，未实现模块以开放声明表示。测量、复位和运行时经典反馈需要 0.2 入口。两个版本都不允许不透明的 Python 回调。对固定的外部 QRAM 内容，所有合法指令在完整量子空间上具有下文规定的酉语义；唯一的例外是 Store——QRAM 随机写按经典存储单元建模，它演化内存映射本身而不是量子态（见 3.2 节），因此只能出现在模块体的非控制、非伴随位置。

公开工作区和信号寄存器出现在调用接口中；模块还可以通过 locals 声明私有零输入、零输出工作区。结构验证不提供任意辅助位复净证明。

## 第 2 部分：数据模型

### 2.1 对象模型

静态 Program 具有 entry、modules 和 version 三个字段，version 为字符串 "0.1"。entry 必须引用一个已定义模块。

Module 具有 name、registers、resources、body、attributes 和 locals。registers 是有序量子参数列表，resources 是有序 QRAM 参数列表，body 是有序指令体，或表示开放声明的 null。attributes 是由键和值组成的有序二元组列表。属性值只允许字符串、整数、有限浮点数或布尔值。

模块名在 Program 中唯一。寄存器名和资源名在各自模块内唯一且不能相互冲突。标识符匹配 [A-Za-z_][A-Za-z0-9_]*。模块至少具有一个非空量子接口，寄存器参数本身可以含零宽度项。

属性不改变指令语义。库可以基于属性约定数学解释。例如 be_alpha 与库规定的零投影布局共同定义块编码的尺度，但执行器不根据属性额外缩放量子态。

链接器保留属性 `binding_captures`，其值是逻辑资源名到本模块局部资源名的
JSON 对象字符串。映射必须引用已声明资源，且局部名不重复；validate 检查
这些约束。它使分批绑定可以复用已捕获资源，并按逻辑名规范化新增资源的
参数顺序及全部调用实参。原有显式资源参数顺序保持；该属性不改变执行语义。
没有此属性的历史程序仍可读取。绑定报告和开放成本台账分别保存，不新增 RIR 节点。

变换能力 `supports_controlled`、`supports_adjoint` 和制备承诺 `zero_input`、`clean_work` 必须为布尔值。可选的 `work_mode` 为 `clean_exit`、`postselect_zero` 或 `purification_env`，仅第一种允许 `clean_work=true`。可选的 `cleanup_mode` 为 `unitary` 或 `mbu_phase_tracked`。`error_model` 可取 `worst_case_op`、`block_op` 或 `tail_trace_distance`。被迹出的环境或测量清理不授予相干受控与伴随能力。链接器检查全部已承诺的语义属性，以及公开端口的有序名称和类型。可选的[科学计算契约清单](../manual/scientific-inputs.md)使用规范程序摘要，不增加指令或线类型。

可逆查询用 `read_ports` 和 `write_ports` 两个 JSON 数组字符串列出具名端口。两者必须同时出现，且每个公开寄存器恰好出现一次。标准数据库、邻接、稀疏位置、稀疏条目、幅度旋转和相位接口的完整角色与签名确定读写约定。其他可逆接口导出契约清单时需要显式给出读写布局。捕获映射中的逻辑名称和局部资源名各自唯一。

### 2.2 存储类型与位序

Register 由 name 和 RegType 构成。RegType 由 kind 和 width 构成。width 必须是严格的 Python/JSON/YAML 整数，布尔值不能冒充宽度。

| kind | 位模式解释 |
|---|---|
| bits | 不指定数值意义的位串，对应 PySparQ General。 |
| uint | 无符号整数，范围为 0 到 2^width−1。 |
| sint | 二补码整数，位操作仍作用于原始字。 |
| rational | 无符号字除以 2^width，对应 PySparQ Rational。 |

一个寄存器或视图的宽度是任意非负整数。零宽度表示空接口；原生适配器不为它创建实际寄存器。总量子位数和寄存器数量不以 64 为上限。

寄存器下标零表示最低位。假设入口签名依次声明 r0、r1 等寄存器，那么状态向量导出索引满足：

```text
index = value(r0) + (value(r1) << width(r0)) + ...
```

这个约定只定义向量化和后端物理映射。RIR 本身不保存全局物理位号。

### 2.3 寄存器引用与视图

Ref 由 parts 和 type 构成。parts 是 Span 的有序列表。Span 具有 register、start 和 width，表示当前模块中一个根寄存器的连续范围。

Ref.parts 按低位到高位拼接。各段宽度的和必须等于 Ref.type.width。每个段都必须处于根寄存器范围内。同一 Ref 中的段不能引用重复量子位。

切片、fuse 和 reinterpret 在 Python 生成阶段形成 Ref，不生成量子指令。切片产生 bits 解释；reinterpret 明确改变解释但不改变位宽或量子状态。fuse 可以跨根寄存器，合并后的视图宽度与寄存器宽度一样不受上限限制。

如果 f 是某模块的形式寄存器，调用实参是跨根寄存器的 Ref，那么 f 的局部切片必须映射为该 Ref 相同低位偏移的子视图。映射不能假定实际参数是连续物理量子位。

RIR 引用采用词法名字绑定。它们是声明式的引用，不是对 Python 变量生命周期或对象唯一引用的证明。

## 第 3 部分：指令集合

所有指令均有确定的参数字段。未知指令不是合法扩展点，必须先修订规范并提供后端行为。

### 3.1 Primitive

Primitive 具有 op、operands、angle 和 value。operands 是 Ref 列表。没有使用的 angle 或 value 必须为 null。

| op | 操作数 | 参数 | 语义 |
|---|---|---|---|
| h、x、y、z、s、t | 一个寄存器视图 | 无 | 对视图的每一位按低位到高位广播标准门。 |
| rx、ry、rz | 一个寄存器视图 | angle | 对每位施加 exp(−i angle P/2)。 |
| phase | 一个寄存器视图 | angle | 对每位施加 diag(1, exp(i angle))。 |
| gphase | 无 | angle | 对当前量子状态乘以 exp(i angle)，必须保留受控时的相对相位。 |
| xor | 两个同宽视图 | 无 | 保持第一个输入，第二个输入按位异或第一个输入。 |
| swap | 两个同宽视图 | 无 | 交换两个字的原始位模式。 |
| add_const | 一个 uint 视图 | value | 对该字执行模 2^width 加法。 |

所有角度均为有限实数，以弧度为单位。add_const 的 value 必须为 0..2^width−1 内的整数。二元操作的两个视图必须完全不重叠。

广播门在 IR 中仍然是单条寄存器级操作，不因为内部有多个物理门就变成多个 RIR 节点。零宽度上的广播、异或、交换和加零均为空操作。

### 3.2 Load 与 Store

Load 具有 resource、address 和 data。resource 引用当前模块的 QRAM 形式参数。address 和 data 的宽度必须与声明一致，两个视图不能重叠。

QRAM 类型具有 address_width 与 data_width，两者均为正整数。内存是由地址到无符号数据字的映射 M，未指定的单元为零。内存数据不写入程序序列化文本，而是作为执行输入另行绑定（绑定文件格式见 [QRAM 内存定义](qram-memory.md)）。不含 Store 的程序中 M 固定不变；含 Store 的程序中 M 按指令序演化。

```text
|address>|data>  ↦  |address>|data XOR M[address]>
```

Load 对任意数据目标成立，不要求目标初始为零。Load 自逆，且不修改地址或经典内存。

Store 具有与 Load 相同的 resource、address 和 data 字段及相同的宽度、重叠约束。其语义是随机写：在执行该指令的时刻，地址与数据视图必须处于确定基矢（在完整量子态上取值唯一），随后经典单元被赋值：

```text
M[address] := data
```

Store 不改变任何量子位，也不计入后端门成本。存储单元按经典单元建模；叠加地址或叠加数据下的写没有线性语义，执行器遇到时必须报错。结构上 Store 只能出现在模块体或 Repeat 体内；Control 和 Adjoint 体内禁止出现，含 Store 的模块（含经调用可达者）不具备 supports_adjoint 与 supports_controlled 能力。Store 在 RIR 0.1 中合法。

### 3.3 Call

Call 具有 module、arguments 和 resources。module 引用被调 Module。量子实参和资源实参均按被调模块的签名顺序绑定。

每个量子实参的 kind 和 width 必须与形式参数完全相同。需要改变位解释时，调用方必须显式 reinterpret。所有量子实参之间必须不重叠。

资源实参引用当前模块的资源名字，其 QRAM 类型必须与形式参数完全一致。多个只读资源形式参数允许绑定到同一个实际 QRAM；由于资源绑定指向同一内存映射，经某个形式名执行的 Store 对其他别名可见。资源绑定不绑定量子地址或数据寄存器。

调用语义是将被调模块的所有局部引用替换为实际视图，在同一量子状态上执行主体。该定义不要求存储时内联主体。

### 3.4 Repeat

Repeat 具有 count 和 body。count 为 0..2^63−1 的整数。语义是顺序施加 body 共 count 次。count 为零时是恒等操作。

即使 count 为零，body 也必须结构合法。序列化和生成阶段不得根据 count 无条件复制指令体。

### 3.5 Control

Control 具有 register、value 和 body。register 必须是非空视图，value 必须处于其无符号位模式范围。

当控制视图等于 value 时施加 body，否则施加恒等。控制寄存器作为量子条件参与相干控制，不被测量或转换成 Python 条件。

控制位在整个 body 内受到保护。基元、QRAM 和模块调用的量子实参不能与它们重叠。模块调用采用保守规则，即使被调模块实际上没有修改某个形式参数，也不能将控制位作为该参数传入。Store 不能出现在 Control 体内。

嵌套控制的视图不能相互重叠。不同控制条件按逻辑合取组合。gphase 不具有操作数，因此允许控制覆盖模块全部量子位；这时语义仍然是受控相位。

### 3.6 Adjoint

Adjoint 具有 body。其语义是将 body 的指令顺序反转，并对每条操作取伴随。rx、ry、rz、phase 和 gphase 的角度取负；add_const 转为模减法；Load、xor、swap、h、x、y、z 自逆；s 和 t 采用相应的逆相位。

Call 的伴随指向被调模块的逆操作，Repeat 的伴随重复其逆主体，Control 的伴随保持控制条件并对其主体取逆。双重伴随恢复原操作。Store 是非酉副作用，不能出现在 Adjoint 体内；含 Store 的模块不具备伴随能力。

这些规则是指令的语义，不要求 RIR 在创建 Adjoint 时立即改写或展开其主体。

## 第 4 部分：程序级规则

### 4.1 调用图与模块复用

Program 的调用图必须无环。所有声明的模块都要检查，包括不可达模块。所有调用目标都必须存在。当前实现将模块调用深度和结构块嵌套深度限制为 127。

模块在各个调用点共享定义；调用不会复制签名或主体到 Program.modules。Python 生成器使用同一名字给出两个不同定义时必须报错。

每个调用目标都必须有明确的 Module 记录。该记录可以是开放声明；未定义的名字不等同于未完成的实现。

### 4.2 文本编码（YAML 与 JSON）

RIR 文本默认采用 YAML；{obj}`dumps(program, format="json") <oracq.infrastructure.serialization.dumps>` 输出等价的规范 JSON，{obj}`loads <oracq.infrastructure.serialization.loads>` 同时接受两种格式（YAML 是 JSON 的超集，两种文本解析得到的对象树逐字段一致）。每个数据类使用具有 tag 字段的对象。tag 的取值对应以下记录名：

```text
Program, Module, Register, RegType, Span, Ref, QRAM, Resource,
Primitive, Load, Store, Call, Repeat, Control, Adjoint
```

所有字段都必须写出，包括 null、空列表和空 attributes。解码器拒绝多余字段、缺失字段、未知 tag、重复键、非有限浮点数以及未知版本；YAML 路径另拒绝日期等隐式标量类型，需要按字符串处理时必须加引号。

Python 中的不可变元组编码为数组。反序列化将其恢复为元组，不允许将任意 Python 对象反序列化成可调用代码。

以下示例是一条作用于两位整数寄存器的 H 广播指令：

```yaml
angle: null
op: h
operands:
  - parts:
      - register: address
        start: 0
        tag: Span
        width: 2
    tag: Ref
    type:
      kind: uint
      tag: RegType
      width: 2
tag: Primitive
value: null
```

规范 YAML 输出采用 UTF-8、块风格、两空格缩进、按键排序、嵌套序列相对所属键缩进、末尾一个换行，不使用锚点与别名。规范 JSON 输出采用 UTF-8、两空格缩进、按键排序和末尾一个换行。两种格式的模块定义都按模块名排序，签名参数和指令的列表顺序保留。浮点数采用 Python 的有限浮点表示，禁止 NaN 与 Infinity。

模块 attributes 的顺序也会保留。Builder 按键排序属性；外部直接构造的 IR 应采用相同次序，以获得相同的规范输出。当前规范保证同一 IR 的确定性输出，不要求所有语义等价线路具有相同文本。

Schema 文件见 [rir.schema.json](schemas/rir.schema.json)。它描述 YAML 与 JSON 共同的编码对象结构与局部范围；引用解析、别名、元数、跨节点类型、控制保护及调用图规则仍须运行语义验证器。对象形状的形式产生式汇总见 4.3 节。

### 4.3 形式文法

本节以产生式汇总第 2、3 部分与 4.1、4.2 节定义的对象形状，供独立实现对照。文法只覆盖结构与字段；别名、控制保护、调用图和数值范围等语义规则以正文和语义验证器为准。

词法约定：name 匹配 `[A-Za-z_][A-Za-z0-9_]*`；integer 是严格整数，布尔值不能冒充；float 是有限浮点数；string 是任意字符串标量。`∅` 表示字段缺失（开放声明的空体，或未使用的 angle/value）。`X*` 表示有序不可变元组，允许为空。

```text
program     = Program { entry: name;
                        modules: module*;
                        version: "0.1" } .

module      = Module { name: name;
                       registers: register*;
                       resources: resource*;
                       body: instruction* | ∅;
                       attributes: attribute*;
                       locals: register* } .

register    = Register { name: name; type: regtype } .
regtype     = RegType { kind: "bits" | "uint" | "sint" | "rational";
                        width: integer } .
resource    = Resource { name: name; type: qram } .
qram        = QRAM { address_width: integer; data_width: integer } .
attribute   = name "×" (string | integer | float | boolean) .
span        = Span { register: name; start: integer; width: integer } .
ref         = Ref { parts: span*; type: regtype } .

instruction = primitive | load | store | call | repeat | control | adjoint .

primitive   = Primitive { op: gate-op;
                          operands: ref*;
                          angle: float | ∅;
                          value: integer | ∅ } .
gate-op     = "h" | "x" | "y" | "z" | "s" | "t"
            | "rx" | "ry" | "rz" | "phase" | "gphase"
            | "xor" | "swap" | "add_const" .
load        = Load { resource: name; address: ref; data: ref } .
store       = Store { resource: name; address: ref; data: ref } .
call        = Call { module: name; arguments: ref*; resources: name* } .
repeat      = Repeat { count: integer; body: instruction* } .
control     = Control { register: ref; value: integer; body: instruction* } .
adjoint     = Adjoint { body: instruction* } .
```

angle 与 value 是否出现由 op 决定（见 3.1 节），未使用者序列化为 null。开放模块的 body 为 ∅ 且不得声明 locals（见 4.5 节）。

主要数值范围：RegType.width 为非负整数；QRAM 两个宽度为正整数；Repeat.count 处于 0..2^63−1；Control.value 处于控制视图的无符号范围；add_const 的 value 处于 0..2^width−1；模块调用深度和结构块嵌套深度不超过 127。

文本编码把每条记录映射为携带 "tag" 的对象，字段名与记录字段一致；元组映射为数组，标量与 null 原样传递：

```text
obj(T, f1: v1, …, fn: vn) = { "tag": T, "f1": enc(v1), …, "fn": enc(vn) }
enc((e1, …, ek)) = [ enc(e1), …, enc(ek) ]
enc(∅)           = null
enc(标量)        = 标量
```

解码要求字段集合与 tag 记录完全一致，并拒绝未知 tag、多余或缺失字段、重复键、非有限数和未知版本（见 4.2 节）。规范输出为 UTF-8、按键排序、两空格缩进、末尾一个换行；YAML 采用块风格，JSON 采用花括号对象。

### 4.4 后端降低规则

OriginIR-ext 后端可以将寄存器操作降低为物理位操作，但必须保留模块定义与调用。QRAM 资源按实际绑定进行模块特化。Repeat 可以转换成共享的辅助模块图。Load 降低为以资源名为操作字的 QRAM 查询行；Store 降低为 `QRAMWRITE <资源名> <地址位>, <数据位>` 扩展行，不参与门级计数。下游文本执行器（UnifiedQuantum、PySparQ）暂不接受运行期写，遇到含 Store 的程序必须在执行入口报错；文本导出不受影响。

只有运行具体下游执行器时，才允许按其执行能力遍历或展开模块。下游自身可能展平，但这种处理不能反向改变 RIR 或替代 RIR 的结构序列化。

PySparQ 后端将非空入口寄存器映射到原生命名整数寄存器。对视图执行的临时重排或复制必须恢复其临时空间，不得修改 RIR 的根寄存器解释。

后端可以施加比 IR 更严格的执行预算，例如状态向量位数、QRAM 物化长度和展开次数。遇到限制时必须报错，不能静默截断 Repeat、量子位或内存内容。

### 4.5 模块私有工作寄存器

Module.locals 是有序 Register 数组，不属于公开调用签名。每次调用从零态借入，必须在返回前复净；IR 只检查宽度和引用，复净是实现义务，模拟器提供运行期检查。开放模块不得声明 locals。Adjoint 和 Control 包括完整模块行为，工作区不能跨调用逃逸。OriginIR 导出为模块工作参数，顺序调用复用一段物理工作区；PySparQ 可在模块边界截获 native 实现，跳过其内部工作区与分解。原生注册表不是 IR 的一部分，不能将原生可执行误报为门级闭合。


## 第 5 部分：完整案例

以下六个案例都是可以独立运行的完整程序。每例先给出全部生成代码（含逐行注释），再给出 `dumps()` 的规范 YAML 输出——**逐字节来自真实序列化器**，未经删节——最后按字段对照前四部分的规则讲解。建议先读案例 1 建立整体形状，再按特性跳读。

### 案例 1：最小酉程序（Bell 对）

```python
from oracq import Bits, Builder, dumps

# 声明模块：公开接口是一个名为 pair 的两位 bits 寄存器。
b = Builder("bell_pair", {"pair": Bits(2)})
# 对最低位（下标 0）广播 H 门。
b.h(b["pair"][0])
# 逐位 CNOT：源是 pair[0]，目标 pair[1]，得到 Bell 态。
b.xor(b["pair"][0], b["pair"][1])
# 输出规范 YAML；下文 YAML 即此调用的逐字节结果。
print(dumps(b.finish().program()))
```

```yaml
entry: bell_pair
modules:
  - attributes: []
    body:
      - angle: null
        op: h
        operands:
          - parts:
              - register: pair
                start: 0
                tag: Span
                width: 1
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 1
        tag: Primitive
        value: null
      - angle: null
        op: xor
        operands:
          - parts:
              - register: pair
                start: 0
                tag: Span
                width: 1
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 1
          - parts:
              - register: pair
                start: 1
                tag: Span
                width: 1
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 1
        tag: Primitive
        value: null
    locals: []
    name: bell_pair
    registers:
      - name: pair
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 2
    resources: []
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- {obj}`Program <oracq.infrastructure.ir.Program>` 只有三个字段：`entry` 指向唯一模块；`modules` 按模块名排序输出（4.2 节）；`version` 为 `"0.1"`。
- {obj}`Module <oracq.infrastructure.ir.Module>` 的 `registers` 是公开接口（`pair: bits/2`）；`resources`、`locals`、`attributes` 即使为空也必须写出。
- 第一条 {obj}`Primitive <oracq.infrastructure.ir.Primitive>`：`op=h`，操作数是单个 {obj}`Ref <oracq.infrastructure.ir.Ref>`，其 {obj}`Span(pair, 0, 1) <oracq.infrastructure.ir.Span>` 是根寄存器的最低位。切片产生 bits 解释（2.3 节），因此 `Ref.type.kind` 是 `bits`。
- 第二条 `Primitive`：`op=xor`，两个同宽操作数——源是 `pair` 的第 0 位、目标是第 1 位，语义为目标按位异或源（3.1 节）。
- 两条指令未使用的 `angle` 与 `value` 显式写 `null`：规范输出要求所有字段出现（4.2 节）。

### 案例 2：切片、拼接与类型再解释

```python
from oracq import Bits, Builder, UInt, fuse, dumps

b = Builder("views", {"x": UInt(4), "y": Bits(2)})
# 切片 x[1:3] 产生 bits 视图；add_const 需要 uint，
# 因此显式 reinterpret。加法按 2 位视图模 4 进位，不触及 x 的高两位。
b.add_const(b["x"][1:3].reinterpret("uint"), 3)
# 跨根寄存器拼接：y 占低位、x 的低两位占高位，再解释为 sint。
word = fuse(b["y"], b["x"][:2]).reinterpret("sint")
# 对 4 位视图广播 H。
b.h(word)
print(dumps(b.finish().program()))
```

```yaml
entry: views
modules:
  - attributes: []
    body:
      - angle: null
        op: add_const
        operands:
          - parts:
              - register: x
                start: 1
                tag: Span
                width: 2
            tag: Ref
            type:
              kind: uint
              tag: RegType
              width: 2
        tag: Primitive
        value: 3
      - angle: null
        op: h
        operands:
          - parts:
              - register: y
                start: 0
                tag: Span
                width: 2
              - register: x
                start: 0
                tag: Span
                width: 2
            tag: Ref
            type:
              kind: sint
              tag: RegType
              width: 4
        tag: Primitive
        value: null
    locals: []
    name: views
    registers:
      - name: x
        tag: Register
        type:
          kind: uint
          tag: RegType
          width: 4
      - name: y
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 2
    resources: []
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- `add_const` 的操作数 `Ref` 只有一段 `Span(x, start=1, width=2)`——`x` 的中间两位。`Ref.type.kind` 为 `uint`：切片天然产生 `bits`，`uint` 是显式 `reinterpret` 的结果。加法按 2 位视图模 4 进位，`x` 的高两位不受影响；`value=3` 落在 `0..2^2-1` 内（3.1 节）。
- `h` 的操作数 `Ref` 含两段 `Span`：先是 `y(0..2)`、后是 `x(0..2)`。`parts` 按低位到高位拼接（2.3 节），所以 `y` 占低位、`x` 的低两位占高位，段宽之和 2+2 必须等于 `type.width=4`。
- `kind: sint` 同样来自 `reinterpret`：只改变数值解释，不改变任何量子位或位宽。

### 案例 3：模块调用与 QRAM 资源绑定

```python
from oracq import Bits, Builder, QRAM, dumps

# 被调模块：声明 QRAM 形式资源 table(2,3)，body 是一条 Load。
lookup = Builder("lookup", {"address": Bits(2), "data": Bits(3)},
                 resources={"table": QRAM(2, 3)})
lookup.qram("table", lookup["address"], lookup["data"])
# 调用模块：声明自己的实际资源 mem(2,3)；把地址推入叠加后调用 lookup，
# 形式资源 table 绑定到实际资源 mem。
demo = Builder("demo", {"address": Bits(2), "data": Bits(3)},
               resources={"mem": QRAM(2, 3)})
demo.h(demo["address"])
demo.call(lookup.finish(), address=demo["address"], data=demo["data"],
          resources={"table": "mem"})
print(dumps(demo.finish().program()))
```

```yaml
entry: demo
modules:
  - attributes: []
    body:
      - angle: null
        op: h
        operands:
          - parts:
              - register: address
                start: 0
                tag: Span
                width: 2
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 2
        tag: Primitive
        value: null
      - arguments:
          - parts:
              - register: address
                start: 0
                tag: Span
                width: 2
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 2
          - parts:
              - register: data
                start: 0
                tag: Span
                width: 3
            tag: Ref
            type:
              kind: bits
              tag: RegType
              width: 3
        module: lookup
        resources:
          - mem
        tag: Call
    locals: []
    name: demo
    registers:
      - name: address
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 2
      - name: data
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 3
    resources:
      - name: mem
        tag: Resource
        type:
          address_width: 2
          data_width: 3
          tag: QRAM
    tag: Module
  - attributes: []
    body:
      - address:
          parts:
            - register: address
              start: 0
              tag: Span
              width: 2
          tag: Ref
          type:
            kind: bits
            tag: RegType
            width: 2
        data:
          parts:
            - register: data
              start: 0
              tag: Span
              width: 3
          tag: Ref
          type:
            kind: bits
            tag: RegType
            width: 3
        resource: table
        tag: Load
    locals: []
    name: lookup
    registers:
      - name: address
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 2
      - name: data
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 3
    resources:
      - name: table
        tag: Resource
        type:
          address_width: 2
          data_width: 3
          tag: QRAM
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- `Program` 含两个模块，按名字排序（`demo` 在 `lookup` 前）；{obj}`Call <oracq.infrastructure.ir.Call>` 通过名字引用被调模块，定义不复制进调用点（4.1 节）。
- `lookup` 声明形式资源 `table: QRAM(2,3)`，body 只有一条 {obj}`Load <oracq.infrastructure.ir.Load>`：`|address>|data> ↦ |address>|data XOR M[address]>`（3.2 节）。
- `demo` 声明自己的实际资源 `mem: QRAM(2,3)`。`Call` 节点的 `arguments` 按被调签名顺序（`address`、`data`）逐个绑定实参视图；`resources: ["mem"]` 表示把 `lookup` 的形式资源 `table` 绑到 `demo` 的实际资源 `mem`——两者的 QRAM 类型必须完全一致（3.3 节）。
- `lookup` 内部的 `Load` 引用的是形式名 `table`；名字替换发生在调用点，而数据表本身仍留待执行期另行绑定（3.2 节）。
- 调用不展开：`demo` 的 body 只有广播 `h` 和一条 `Call`；`lookup` 的定义原样留在 `modules` 表中，供多个调用点共享。

### 案例 4：结构化控制与私有工作区

```python
from oracq import Bits, Builder, UInt, dumps

b = Builder("structured", {"word": UInt(4), "flag": Bits(1)})
# 私有工作区：零入零出，不属于公开调用签名。
scratch = b.local("scratch", Bits(2))
b.h(b["word"])
# flag 等于 1 时受控执行"借用-使用-复净"三步 XOR。
with b.control(b["flag"], 1):
    b.xor(b["word"][:2], scratch)   # scratch ^= word 低两位（借用）
    b.xor(scratch, b["word"][2:])   # word 高两位 ^= scratch（使用）
    b.xor(b["word"][:2], scratch)   # scratch ^= word 低两位（复净归零）
# 静态重复 3 次，每次是符号伴随的 rz(0.5)。
with b.repeat(3):
    with b.adjoint():
        b.rz(b["word"][0], 0.5)
print(dumps(b.finish().program()))
```

```yaml
entry: structured
modules:
  - attributes: []
    body:
      - angle: null
        op: h
        operands:
          - parts:
              - register: word
                start: 0
                tag: Span
                width: 4
            tag: Ref
            type:
              kind: uint
              tag: RegType
              width: 4
        tag: Primitive
        value: null
      - body:
          - angle: null
            op: xor
            operands:
              - parts:
                  - register: word
                    start: 0
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
              - parts:
                  - register: scratch
                    start: 0
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
            tag: Primitive
            value: null
          - angle: null
            op: xor
            operands:
              - parts:
                  - register: scratch
                    start: 0
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
              - parts:
                  - register: word
                    start: 2
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
            tag: Primitive
            value: null
          - angle: null
            op: xor
            operands:
              - parts:
                  - register: word
                    start: 0
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
              - parts:
                  - register: scratch
                    start: 0
                    tag: Span
                    width: 2
                tag: Ref
                type:
                  kind: bits
                  tag: RegType
                  width: 2
            tag: Primitive
            value: null
        register:
          parts:
            - register: flag
              start: 0
              tag: Span
              width: 1
          tag: Ref
          type:
            kind: bits
            tag: RegType
            width: 1
        tag: Control
        value: 1
      - body:
          - body:
              - angle: 0.5
                op: rz
                operands:
                  - parts:
                      - register: word
                        start: 0
                        tag: Span
                        width: 1
                    tag: Ref
                    type:
                      kind: bits
                      tag: RegType
                      width: 1
                tag: Primitive
                value: null
            tag: Adjoint
        count: 3
        tag: Repeat
    locals:
      - name: scratch
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 2
    name: structured
    registers:
      - name: word
        tag: Register
        type:
          kind: uint
          tag: RegType
          width: 4
      - name: flag
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 1
    resources: []
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- `locals` 含 `scratch`（`bits/2`）：模块私有工作区，不属于公开签名；每次调用从零态借入、返回前必须复净，执行器在模块返回时检查（4.5 节）。
- {obj}`Control <oracq.infrastructure.ir.Control>` 节点：`register` 是 `flag`（`bits/1`），`value=1`——`flag` 等于 1 时执行 body，否则恒等。控制位在整个 body 内受保护：body 中所有操作数都不与 `flag` 重叠（3.5 节）。
- body 的三条 `xor` 是"借用—使用—复净"模式：`scratch ^= word[:2]`；`word[2:] ^= scratch`；`scratch ^= word[:2]`。第三条执行后 `scratch` 回到零。
- {obj}`Repeat <oracq.infrastructure.ir.Repeat>` 节点 `count=3`，body 只有一个 {obj}`Adjoint <oracq.infrastructure.ir.Adjoint>`，其 body 是一条 `rz(0.5)`。结构块按数据嵌套保存，序列化绝不按 count 复制指令体（3.4 节、4.2 节）；`Adjoint` 的语义等价于 `rz(-0.5)`，但 IR 不改写体（3.6 节）。
- 根寄存器 `word` 是 `uint/4`，但 `xor` 的操作数切片是 `bits`——再次体现"切片产生 bits"的规则。

### 案例 5：开放声明（oracle 槽位）

```python
from oracq import Bits, dumps
from oracq.algorithms.input_model.oracles import declare

# 开放声明：body 为 null 的 oracle 槽位；范式 database_xor，
# 默认声明伴随与受控能力，实现状态 unresolved。
op = declare("BooleanFunction", {"address": Bits(3), "data": Bits(1)},
             paradigm="database_xor")
print(dumps(op.program()))
```

```yaml
entry: BooleanFunction
modules:
  - attributes:
      - - implementation_status
        - unresolved
      - - oracle_paradigm
        - database_xor
      - - supports_adjoint
        - true
      - - supports_controlled
        - true
    body: null
    locals: []
    name: BooleanFunction
    registers:
      - name: address
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 3
      - name: data
        tag: Register
        type:
          kind: bits
          tag: RegType
          width: 1
    resources: []
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- `body` 为 `null`：这是一个开放模块，表示 oracle 槽位而非已实现线路（2.1 节、4.1 节）。
- `attributes` 按键排序：`oracle_paradigm="database_xor"` 声明九种命名范式之一；`supports_adjoint` / `supports_controlled` 是能力声明，{obj}`bind <oracq.infrastructure.linking.bind>` 链接实现时会核对实现方是否真的具备；`implementation_status="unresolved"` 记录实现状态。属性不改变指令语义（2.1 节）；能力与绑定的完整规则见[开放 IR](open-ir.md)。
- 寄存器接口照常声明（`address: bits/3`、`data: bits/1`）：调用方按签名使用这个槽位，即使实现尚不存在。
- 开放模块不得声明 `locals`；本例 `locals` 为空列表（4.5 节）。

### 案例 6：QRAM 随机写与读回（指针式访问）

```python
from oracq import Builder, QRAM, QMem, UInt, dumps, simulate

b = Builder("store_load", {"addr": UInt(2), "val": UInt(4)}, {"ram": QRAM(2, 4)})
mem = QMem(b, "ram")            # 把资源 ram 绑定为数组视图
mem[b["addr"]].store(b["val"])  # 随机写：M[addr] := val
mem[b["addr"]].load(b["val"])   # XOR-Load：val ^= M[addr]
print(dumps(b.finish().program()))
print(simulate(b.finish().program(), {"ram": [0, 0, 0, 0]}, initial={"addr": 2, "val": 13}).amplitudes)
```

地址表达式恰好是单个全宽寄存器且无常量分量时，{obj}`QMem <oracq.infrastructure.qmem.QMem>` 直接以该寄存器为 Load/Store 地址，不引入寻址算术。`dumps()` 输出：

```yaml
entry: store_load
modules:
  - attributes: []
    body:
      - address:
          parts:
            - register: addr
              start: 0
              tag: Span
              width: 2
          tag: Ref
          type:
            kind: uint
            tag: RegType
            width: 2
        data:
          parts:
            - register: val
              start: 0
              tag: Span
              width: 4
          tag: Ref
          type:
            kind: uint
            tag: RegType
            width: 4
        resource: ram
        tag: Store
      - address:
          parts:
            - register: addr
              start: 0
              tag: Span
              width: 2
          tag: Ref
          type:
            kind: uint
            tag: RegType
            width: 2
        data:
          parts:
            - register: val
              start: 0
              tag: Span
              width: 4
          tag: Ref
          type:
            kind: uint
            tag: RegType
            width: 4
        resource: ram
        tag: Load
    locals: []
    name: store_load
    registers:
      - name: addr
        tag: Register
        type:
          kind: uint
          tag: RegType
          width: 2
      - name: val
        tag: Register
        type:
          kind: uint
          tag: RegType
          width: 4
    resources:
      - name: ram
        tag: Resource
        type:
          address_width: 2
          data_width: 4
          tag: QRAM
    tag: Module
tag: Program
version: '0.1'

```

讲解：

- `body` 依次为一条 {obj}`Store <oracq.infrastructure.ir.Store>` 和一条 `Load`：Store 先把经典单元 `M[addr]` 赋值为 `val`（3.2 节），随后的 XOR-Load 读回新值，模拟器输出 `(2, 13)`。
- 两条指令的 `address`/`data` 宽度与 {obj}`QRAM(2, 4) <oracq.infrastructure.ir.QRAM>` 声明逐一相符；Store 位于模块体顶层，满足「不出现在 Control/Adjoint 体内」的结构约束（3.5、3.6 节）。
- 含 Store 的模块不具备 `supports_adjoint`/`supports_controlled` 能力；本例没有被控或伴随调用，验证通过（4.1 节、开放 IR）。
- `QMem` 的指针、偏移与多维视图是 Python 生成阶段的寻址糖衣：地址表达式物化为寄存器算术后，落在 IR 里的仍然只是 Primitive、Load 与 Store（第 1 部分设计定位）。

## 混合入口程序

RIR 0.2 允许在入口模块中使用经典字和中间观测。用
{obj}`Builder.finish_hybrid <oracq.infrastructure.builder.Builder.finish_hybrid>`
指定输出顺序，返回的 {obj}`Program <oracq.infrastructure.ir.Program>` 可以保存、验证、绑定和执行。
[测量与采样教程](../tutorials/hybrid.md)提供可运行的示例。

### 编码与作用域

除下述扩展外，静态规范仍然适用。顶层 `Program` 的 `version` 为 `"0.2"`，
必填的 `outputs` 是非空的经典标识符数组，名称不能重复。0.1 文本不带 `outputs`。
两个版本共用[同一份 JSON Schema](schemas/rir.schema.json)。下列字段在 YAML 和 JSON 中都必须写出，
包括 `reset` 和取空值的 `value`。

```text
hybrid-program = Program { entry: name, modules: module*, version: "0.2", outputs: name+ }
entry-step = primitive | load | call | control | adjoint
           | Repeat { count: integer, body: entry-step* }
           | Classical { target: name, op: operation, arguments: (name | natural)* }
           | Measure { register: ref, target: name, reset: boolean }
           | Sample { module: name, register: ref, target: name,
                      shots: integer, value: natural | null, resources: name* }
           | If { condition: name, value: natural, body: entry-step* }
```

入口必须有实现和非空的公开量子接口，不能声明私有工作区。只有入口及其 `If` 和 `Repeat` 块
可以使用四种新增节点。相干 `Control` 和 `Adjoint` 内仍可放静态线路。
混合入口不能被调用、采样、相干控制或求伴随。静态被调模块可以有需要复净的私有工作区。
整张模块表中的 QRAM 都只读。`Sample` 和调用一样参与环检测、开放槽位发现、绑定与资源转发。

程序从全零量子态和空经典存储开始。经典字名不得与入口寄存器或资源重名。
读取或输出经典字之前，所有路径都必须已为它赋值。`If` 仅在进入块时比较一次。
块内可以更新已有变量，但仅在条件块内新建的变量在块外不可用。
正次数的 `Repeat` 会把块内无条件赋值带到块外。零次的块也要通过结构检查，但不产生赋值。
计数上限沿用 0.1。用标志位控制固定次数循环，可以在成功后停止尝试，并保留预算耗尽的概率。

### 经典运算

{obj}`Classical <oracq.infrastructure.ir.Classical>` 先在写入前的存储中读取全部参数，再更新目标。
值是任意精度的自然数。整数字面量不接受布尔值或浮点数。标识符读取整个字。
指令不执行回调，也不做有符号转换。

| 运算 | 参数 | 结果 |
|---|---|---|
| `copy`、`popcount`、`parity` | `a` | 原值、置位数或置位数模二 |
| `add`、`sub` | `a, b` | 和，或下限为零的差 |
| `and`、`or`、`xor` | `a, b` | 高位补零后按位运算 |
| `eq`、`lt`、`ge` | `a, b` | 相等、小于或大于等于，成立返回一，否则返回零 |
| `select` | `a, b, c` | `a` 非零时返回 `b`，否则返回 `c` |

### 测量与独立采样

{obj}`Measure <oracq.infrastructure.ir.Measure>` 在计算基下测量当前线路的非空视图。
令 $P_v$ 投影到按视图从低到高读取结果为 $v$ 的全部基坐标。对归一化态 $\psi$，
结果 $v$ 的概率为 $p_v=\|P_v\psi\|^2$。每个正概率分支写入 $v$，从 $P_v\psi/\sqrt{p_v}$ 继续。
当 `reset` 为真时，投影后再把测得为一的位翻转到零。其余量子位保留对应的条件态。
相同经典输出按概率相加，不同测量历史的振幅不会发生干涉。

{obj}`Sample <oracq.infrastructure.ir.Sample>` 在独立的全零寄存器上运行静态模块。
非空视图引用采样模块的公开寄存器，资源实参属于调用者。每次试验都使用同一份只读快照重新制备，
当前线路的量子态保持不变。若 `value` 为空，则 `shots` 必须等于一，写入原始结果。
否则 `value` 必须落在被采样视图的取值范围内，`shots` 在 $[1,2^{63}-1]$ 内。
若单次命中概率为 $p$，在 $n$ 次独立试验中写入 $k$ 的概率为
$\binom{n}{k}p^k(1-p)^{n-k}$。两种结果都可以供后续的 {obj}`If <oracq.infrastructure.ir.If>` 使用。

### 执行边界

{obj}`simulate_hybrid <oracq.infrastructure.hybrid.simulate_hybrid>` 用浮点数枚举各条历史，
沿用参考线路执行器 $10^{-15}$ 的振幅截断阈值。计算条件概率时，历史权重保留为十进制浮点数，直到完成相除。
`distribution()`、`probability()` 和命令行输出可能把极小的概率舍入为零。可以用
{obj}`HybridResult.probability_decimal <oracq.infrastructure.hybrid.HybridResult.probability_decimal>`
在更大的指数范围内读取这些概率。量子制备的数值误差仍然存在，已经截断的振幅也无法恢复。
默认上限为 4096 条历史、
每条历史 65536 个稀疏基坐标和总计 1000000 步，每次独立制备都计入步数。
{obj}`sample_hybrid <oracq.infrastructure.hybrid.sample_hybrid>` 逐条执行随机轨迹，每条轨迹单独计步。
两者都要求可达的开放槽位已绑定。执行采用理想程序模型，抽样频率是对分布的估计。

静态模拟、门与 QRAM 资源估计、线路绘图、QRAM 编译和原生导出或执行会拒绝 0.2 程序。
静态子程序仍可单独估计或导出。仅统计线路的成本不包括经典运算、测量、复位以及随分支变化的调用次数。
