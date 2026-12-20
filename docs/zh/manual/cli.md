# 命令行

<a href="../../manual/cli.html">English</a> · **简体中文**

命令行处理已经保存的 RIR，也提供[数学函数编译](math-functions.md#命令行与案例)入口。RIR 输入自动识别 YAML 与 JSON 两种文本（约定扩展名为 `.rir.yaml`）；写出 RIR 文本时以 `--format yaml|json` 选择，默认 `yaml`。

```bash
oracq validate program.rir.yaml
oracq inspect program.rir.yaml
oracq requirements program.rir.yaml
oracq emit program.rir.yaml -o program.originir
oracq emit program.rir.yaml --basis toffoli-u3-cz -o basis.originir
```

{obj}`validate <oracq.infrastructure.validation.validate>` 检查结构并报告开放状态。`inspect` 输出入口的寄存器和资源。对静态线路还会列出能力，对混合入口则列出模块和经典输出。`requirements` 列出入口可达的未实现 oracle 及调用路径。

## 编译器验证

在支持的转换上使用 `--verify-with`，即可要求检查通过后再写出结果。下方最后两条命令使用另一份相位线路，例如[编译器验证](compiler-verification.md)中的 `pulse`。请在 OracQ 项目根目录运行示例。

```bash
printf 'def f(x): return x * 0.5\n' > half.py
verifier=/path/to/oracq-verify
oracq compile-function half.py --width 4 --fraction 2 \
  --format json --mir-output half.mir.json -o half.rir.json \
  --verify-with "$verifier" --max-error 1/8 --report lowering.json
oracq verify-lowering half.rir.json --mir-input half.mir.json \
  --width 4 --fraction 2 --domain '{"x": [-1, 1]}' --max-error 1/8 \
  --verify-with "$verifier"
oracq emit half.rir.json --mir-input half.mir.json --width 4 --fraction 2 \
  --verify-with "$verifier" --max-error 1/8 -o half.originir --report deployment.json
python - <<'EXAMPLE' > pulse.rir.json
from examples.verified_compilation import pulse
from oracq import dumps
print(dumps(pulse.program(), format="json"), end="")
EXAMPLE
oracq optimize pulse.rir.json --max-operator-error 1/64 \
  --verify-with "$verifier" -o reduced.rir.yaml --report optimization.json
oracq emit reduced.rir.yaml --verify-with "$verifier" \
  -o reduced.originir --report export.json
```

`verify-lowering` 将 JSON 报告输出到标准输出。其余命令将验证报告写入 `--report` 指定的文件或标准错误，产物单独输出。各文件请使用不同路径。`optimize` 默认预算为零，省略 `--verify-with` 时只生成未经独立验证的候选结果。`emit` 的验证仅支持默认门集。

## 绑定实现

```bash
oracq bind open.rir.yaml --bindings bindings.json --report binding-report.json -o closed.rir.yaml
```

绑定清单是 JSON 文件，将槽名映射到实现的 RIR 文件与资源名称：

```json
{
  "Function": {
    "program": "lookup.rir.yaml",
    "resources": {"table": "values"}
  }
}
```

`program` 相对于绑定清单所在目录解析，指向的 RIR 文件可为 YAML 或 JSON 文本。实现的布局和 alpha 必须与槽位一致。`--format` 作用于 {obj}`bind <oracq.infrastructure.linking.bind>`、`canonicalize`、`optimize` 与 `compile-function` 写出的 RIR 文本；两种格式解析得到的程序逐字段一致。绑定语义与可运行示例见[教程：替换 oracle](../tutorials/oracle-binding.md)。

## 开放与闭合资源分析

```bash
oracq estimate open.rir.yaml --allow-open -o open-cost.json
oracq estimate closed.rir.yaml -o closed-cost.json
oracq estimate closed.rir.yaml --gate-times times.json   # 追加 wall_time 小节
```

开放报告保留 oracle 调用数与未知工作区；已知成本不能当作最终总成本。
`--gate-times` 用用户提供的时长为计数台账定价——JSON 对象含 `atoms` 表与
可选的 `qram_queries`、`qram_writes`、`rotations` 表；每个被计数的类别都
必须定价，缺键报错而非静默记零（见[资源估计](resource-estimation.md)）。
计数口径与已知差距见[资源估计](resource-estimation.md)。
绑定失败时仍会写出 `--report` 指定的诊断，并以非零状态退出。

## 执行

对 [RIR 0.2](../reference/rir.md#混合入口程序)，参考后端默认输出浮点联合分布。
`--shots` 指定整个程序运行的次数，按声明的输出顺序返回计数。`--seed` 使抽样可以复现。
每条 `Sample` 仍按程序内的次数独立采样。两种计数的区别见[混合程序教程](../tutorials/hybrid.md)。

```bash
python examples/hybrid.py --output out/hybrid
oracq validate out/hybrid/sampled_vote.json
oracq run out/hybrid/sampled_vote.json
oracq run out/hybrid/sampled_vote.json --shots 1000 --seed 7
```

```bash
oracq run closed.rir.yaml --memory memory.qram.yaml
oracq run closed.rir.yaml --memory memory.qram.yaml --backend pysparq
oracq run closed.rir.yaml --memory memory.qram.yaml --backend originir
```

默认使用[参考执行器](backends.md#参考执行器)。内存文件为 qram YAML（格式见规范参考的 [QRAM 内存定义](../reference/qram-memory.md)），按入口资源名列出段，缺省单元为零。执行失败会返回非零退出码，不会静默省略未完成模块。

## 数学函数与 QHAM

### 独立编译工作台

```bash
oracq gui
oracq gui --no-browser --port 8000
```

安装包自带独立本地界面，不需要另取 demo-suite，也不访问外部网页资源。
编辑有界的纯函数，选择定点位宽、小数位、数学核阶数和检查点大小，即可将真实
编译结果与保留全部中间量的基线比较。两套程序使用完全相同的数值配置；检查点
可能减少空间并增加门数，界面同时报告两者。

峰值比特数来自实际严格门集后端布局，包含额外工作比特。可以下载标准压缩
RIR JSON、严格模块化门表、数学 IR 和来源报告，供下游软件消费。这些是旋转
综合、QRAM 时间建模和容错调度之前的逻辑成本；仅完成编译不等于认证数值精度。

每次编译使用独立进程，限时60秒。编辑器支持不含循环、至多128个 AST 节点、
位宽2..16、数学核阶数1..8的示例；下列 CLI 支持更大的源程序及静态循环。
源码由受限编译前端解释，不作为 Python 脚本执行；服务只绑定本机回环地址。

### 函数及 PDE 命令行

```bash
oracq compile-function examples/math_functions.py --function pressure \
  --width 12 --fraction 6 --checkpoint-size 16 \
  --mir-output out/pressure.mir.json -o out/pressure.rir.yaml

python -m oracq.applications.qham --example burgers --order 2 --eta=-0.4
```

QHAM 的旧入口 `python -m oracq.qham` 保留兼容。它和新入口调用同一实现，完整用法见[一般 QHAM 自动生成](qham.md)。
