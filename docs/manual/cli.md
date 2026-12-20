# Command line

**English** · <a href="../zh/manual/cli.html">简体中文</a>

The command line processes already saved RIR and also provides an entry point
for [math function compilation](math-functions.md#command-line-and-cases).
RIR input auto-detects both YAML and JSON text (the conventional extension is
`.rir.yaml`); when writing RIR text, the format is selected with
`--format yaml|json`, defaulting to `yaml`.

```bash
oracq validate program.rir.yaml
oracq inspect program.rir.yaml
oracq requirements program.rir.yaml
oracq emit program.rir.yaml -o program.originir
oracq emit program.rir.yaml --basis toffoli-u3-cz -o basis.originir
```

{obj}`validate <oracq.infrastructure.validation.validate>` checks the
structure and reports the open status. `inspect` prints the registers,
resources, and circuit capabilities for a static program. For a hybrid entry it lists the modules and classical outputs alongside the registers and resources. `requirements` lists the
unimplemented oracles reachable from the entry together with their call paths.

## Compiler verification

Use `--verify-with` on a supported translation to require acceptance before
writing output. The last two commands below take a separate phase circuit
such as `pulse` from [compiler verification](compiler-verification.md).
Run the example from the root of an OracQ checkout.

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

`verify-lowering` prints its JSON report on standard output. The other
commands write verification reports to `--report` or standard error, keeping
the artifact stream separate. Use distinct paths. The default `optimize`
budget is zero. Without `--verify-with`, optimization produces an unchecked
candidate. The `emit` check supports only the default basis.

## Binding implementations

```bash
oracq bind open.rir.yaml --bindings bindings.json --report binding-report.json -o closed.rir.yaml
```

A binding manifest is a JSON file that maps slot names to the implementation's
RIR file and resource names:

```json
{
  "Function": {
    "program": "lookup.rir.yaml",
    "resources": {"table": "values"}
  }
}
```

`program` is resolved relative to the directory containing the binding
manifest, and the RIR file it points to may be YAML or JSON text. The
implementation's layout and alpha must match the slot. `--format` applies to
the RIR text written by {obj}`bind <oracq.infrastructure.linking.bind>`,
`canonicalize`, `optimize` and `compile-function`; the programs parsed from the two
formats are identical field by field. For binding semantics and a runnable
example see [Tutorial: replacing oracles](../tutorials/oracle-binding.md).

## Open and closed resource analysis

```bash
oracq estimate open.rir.yaml --allow-open -o open-cost.json
oracq estimate closed.rir.yaml -o closed-cost.json
oracq estimate closed.rir.yaml --gate-times times.json   # adds a wall_time section
```

The open report keeps oracle call counts and unknown workspaces; known costs
must not be taken as the final total cost. `--gate-times` prices the counted
ledger with user-supplied durations — an `atoms` table plus optional
`qram_queries`, `qram_writes` and `rotations` tables in a JSON object; every
counted category must be priced, and a missing key is an error rather than a
silent zero (see [resource estimation](resource-estimation.md)). For counting
conventions and known
gaps see [Resource estimation](resource-estimation.md). On binding failure the
diagnostics named by `--report` are still written, and the command exits with
a non-zero status.

## Execution

For [RIR 0.2](../reference/rir.md#hybrid-entry-programs) the reference
backend reports the floating-point joint distribution by default.
`--shots` repeats the whole program and returns counts in the declared
output order. `--seed` makes those draws reproducible. Each invocation of
`Sample` still uses the shot count written in the program. The
[hybrid tutorial](../tutorials/hybrid.md) explains both counts.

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

The default is the [reference executor](backends.md#reference-executor). The
memory file is qram YAML (format in the reference's [QRAM memory
definitions](../reference/qram-memory.md)); it lists segments by entry
resource name, and unspecified cells are zero. A failed execution returns a
non-zero exit code; unfinished modules are never silently skipped.

## Math functions and QHAM

### Independent compiler studio

```bash
oracq gui
oracq gui --no-browser --port 8000
```

The installed package contains its own local graphical interface; no separate
demo-suite checkout or external web assets are needed. Edit a bounded pure
function, select fixed-point width, fraction bits, kernel degree and checkpoint
size, then compare the real compiler outputs against retained intermediates.
Both variants use exactly the same numeric configuration. Checkpointing can
reduce workspace while increasing gate counts; the table reports both.

The qubit peak comes from the actual strict backend layout, including its
additional scratch. Download the standard compressed RIR JSON, strict modular
gate netlist, math IR and provenance report for downstream tools. These are
logical costs before rotation synthesis, QRAM timing or fault-tolerant
scheduling; compiling alone does not certify numerical accuracy.

Each browser compilation runs in an isolated worker with a 60-second deadline.
The editor accepts loop-free sources of at most 128 AST nodes, width 2..16 and
kernel degree 1..8. The CLI below handles larger sources and static loops.
Source is interpreted by the restricted compiler frontend, never executed as
a Python script. The studio binds only to the loopback interface.

### Function and PDE command lines

```bash
oracq compile-function examples/math_functions.py --function pressure \
  --width 12 --fraction 6 --checkpoint-size 16 \
  --mir-output out/pressure.mir.json -o out/pressure.rir.yaml

python -m oracq.applications.qham --example burgers --order 2 --eta=-0.4
```

The old QHAM entry point `python -m oracq.qham` is kept for compatibility. It
and the new entry point call the same implementation; full usage is described
in [General QHAM automatic generation](qham.md).
