"""Small exact witnesses for scientific interfaces, binding and numerical layout."""

import json
import math
import unittest
from dataclasses import replace
from types import MappingProxyType

from oracq import (
    QRAM,
    Binding,
    Bits,
    Builder,
    QMem,
    UInt,
    ValidationError,
    bind,
    dumps,
    loads,
    simulate,
)
from oracq.algorithms.common.hamiltonian import (
    PauliHamiltonian,
    hamiltonian_simulation,
    trotter_hamsim,
)
from oracq.algorithms.common.prepare_select import select_pauli
from oracq.algorithms.common.solve import resolve_memory
from oracq.algorithms.input_model.block_encoding import lcu, projector, truncated_shift
from oracq.algorithms.input_model.geometry import Boundary, CartesianGridND
from oracq.algorithms.input_model.graph_mesh import CSR, SparseGraphMesh
from oracq.algorithms.input_model.initial import ArrayInput
from oracq.algorithms.input_model.interfaces import as_block_encoding, as_state_preparation
from oracq.algorithms.input_model.manifest import ContractManifest, restore_view
from oracq.algorithms.input_model.ode import ODELayout
from oracq.algorithms.input_model.operators import identity, zero
from oracq.algorithms.input_model.oracles import (
    abstract_database,
    abstract_state_prep,
    annotate,
    basis_state,
    declare,
    gate_database,
    qram_database,
)
from oracq.algorithms.qode.schrodingerization import exponential_warp
from oracq.infrastructure.builder import Operation
from oracq.infrastructure.ir import Adjoint, Control, Primitive, Repeat
from oracq.infrastructure.linking import bind_with_report
from oracq.infrastructure.verifier import verifier_program


class ScientificTests(unittest.TestCase):
    def test_qmem_full_carry_and_alias(self):
        b = Builder("Strided", {"row": UInt(2), "out": UInt(4)}, {"q": QRAM(4, 4)})
        mem = QMem(b, "q", shape=(4, 3))
        mem[b["row"], 0].load(b["out"])
        state = simulate(b.finish().program(), {"q": list(range(16))}, initial={"row": 3})
        self.assertEqual(state.amplitudes, {(3, 9): 1})
        b = Builder("Alias", {"x": UInt(4)}, {"q": QRAM(4, 4)})
        with self.assertRaisesRegex(ValidationError, "overlap"):
            (QMem(b, "q").ptr(b["x"][:2]) + 1).load(b["x"])

    def test_binding_explicit_roles_and_promises(self):
        slot = abstract_state_prep("Prep", 1, 1).operation
        provider = basis_state(1, work_width=1).operation
        for key in ("clean_work", "zero_input", "oracle_paradigm"):
            attrs = tuple((k, v) for k, v in provider.module.attributes if k != key)
            with self.assertRaises(ValidationError):
                bind(
                    slot,
                    {"Prep": replace(provider, module=replace(provider.module, attributes=attrs))},
                )
        with self.assertRaisesRegex(ValidationError, "name"):
            bind(
                slot,
                {
                    "Prep": replace(
                        provider,
                        module=replace(provider.module, registers=provider.module.registers[::-1]),
                    )
                },
            )
        phase = declare(
            "Phase", {"x": Bits(1)}, paradigm="phase_oracle", attributes={"phase_scale": 2}
        )
        with self.assertRaisesRegex(ValidationError, "phase_scale"):
            bind(
                phase,
                {
                    "Phase": annotate(
                        Builder("Wrong", {"x": Bits(1)}).finish(), "phase_oracle", phase_scale=1
                    )
                },
            )
        b = Builder("Outer", {"x": Bits(1)})
        with self.assertRaisesRegex(ValidationError, "supports_adjoint"):
            with b.adjoint(), b.adjoint():
                b.call(declare("Forward", {"x": Bits(1)}, supports_adjoint=False), x=b["x"])
            b.finish().program()

    def test_topological_binding_and_export(self):
        inner = abstract_database("A", 1, 1)
        outer = abstract_database("Z", 1, 1)

        def caller(name, op):
            b = Builder(name, {"address": Bits(1), "data": Bits(1)})
            b.call(op, address=b["address"], data=b["data"])
            return annotate(b.finish(), "database_xor")

        main = caller("Top", outer.operation)
        bindings = {
            "A": Binding(qram_database(1, 1).operation, {"table": "bank"}),
            "Z": caller("Middle", inner.operation),
        }
        result = bind_with_report(main, bindings)
        self.assertEqual(result.require(), bind(main, dict(reversed(list(bindings.items())))))
        self.assertEqual(result.snapshot_image({"bank": {1: 1}}), {"bank": [0, 1]})
        self.assertEqual(result.report.scoped_capture_plan["Top"]["Z"][0]["name"], "bank")
        self.assertEqual(
            simulate(result.require(), {"bank": {1: 1}}, initial={"address": 1}).amplitudes,
            {(1, 1): 1},
        )

    def test_manifest_and_view_round_trip(self):
        be = lcu([(2, identity(1)), (-3, zero(1))])
        dirty = annotate(
            basis_state(1, work_width=1).operation, "state_prep_isometry", clean_work=False
        )
        for op in (be.operation, dirty, gate_database(1, 2, MappingProxyType({1: 3})).operation):
            p = op.program()
            for fmt in ("json", "yaml"):
                restored = loads(dumps(p, format=fmt))
                self.assertEqual(restore_view(restored).operation.program(), p)
                manifest = ContractManifest.from_program(p)
                self.assertEqual(ContractManifest.verify(restored, manifest.dumps()), manifest)
                with self.assertRaises(ValidationError):
                    ContractManifest.verify(restored, json.dumps({}))
        self.assertEqual(
            as_block_encoding(Operation.from_program(loads(dumps(be.operation.program())))).alpha, 5
        )
        self.assertFalse(
            dict(as_state_preparation(dirty).operation.module.attributes)["clean_work"]
        )
        self.assertEqual(simulate(op.program(), initial={"address": 1}).amplitudes, {(1, 3): 1})

    def test_reversible_ports_are_explicit_or_standard(self):
        raw = Builder("Lookup", {"index": Bits(1), "out": Bits(1)}).finish()
        missing = annotate(raw, "reversible_function")
        with self.assertRaisesRegex(ValidationError, "read_ports"):
            restore_view(missing)
        complete = annotate(
            missing, "reversible_function", read_ports='["index"]', write_ports='["out"]'
        )
        view = restore_view(loads(dumps(complete.program())))
        self.assertEqual((view.contract.reads, view.contract.writes), (("index",), ("out",)))
        for attrs in (
            {"read_ports": '["index"]'},
            {"read_ports": '["index"]', "write_ports": '["index"]'},
            {"read_ports": '["index"]', "write_ports": '["unknown"]'},
        ):
            with self.assertRaises(ValidationError):
                annotate(raw, "reversible_function", **attrs).program()
        with self.assertRaisesRegex(ValidationError, "contradict"):
            annotate(
                qram_database(1, 1).operation,
                "database_xor",
                read_ports='["data"]',
                write_ports='["address"]',
            ).program()

    def test_capture_map_rejects_repeated_logical_names(self):
        with self.assertRaisesRegex(ValidationError, "binding_captures"):
            annotate(
                qram_database(1, 1).operation,
                "database_xor",
                binding_captures='{"bank":"missing","bank":"table"}',
            ).program()

    def test_verifier_controlled_phase(self):
        b = Builder("Lower", {"q": Bits(3)})
        b.h(b["q"])
        with b.control(b["q"][0]):
            for gate in ("y", "s", "t", "rx", "rz"):
                b.gate(gate, b["q"][1:], 0.45 if gate.startswith("r") else None)
        p = b.finish().program()
        self.assert_state_close(simulate(p), simulate(verifier_program(p)))

    def test_verifier_source_preserves_every_column(self):
        h = PauliHamiltonian(((0.3, "YX"), (0.15, "ZZ"), (0.55, "IZ")))
        b = Builder("Inverse", {"target": Bits(3)})
        b.h(b["target"])
        with b.adjoint(), b.control(b["target"][0], 0), b.repeat(5):
            b.gate("rx", b["target"][1:], 0.25)
            b.swap(b["target"][1], b["target"][2])
            b.ry(b["target"][1], 0.75)
        for op in (
            b.finish(),
            select_pauli(h),
            trotter_hamsim(h.terms, 0.75, steps=3),
            hamiltonian_simulation(h, 0.75, steps=3).operation,
        ):
            original = op.program()
            lowered = loads(dumps(verifier_program(original), format="json"))
            self.assertEqual(verifier_program(lowered), lowered)
            for module in lowered.modules:
                for node in module.body or ():
                    while isinstance(node, (Control, Adjoint)):
                        self.assertEqual(len(node.body), 1)
                        node = node.body[0]
                    self.assertNotIsInstance(node, Repeat)
                    if isinstance(node, Primitive) and node.op == "phase":
                        self.assertEqual(node.operands[0].width, 1)
            for word in range(1 << sum(r.type.width for r in original.main.registers)):
                initial = {}
                for reg in original.main.registers:
                    initial[reg.name] = word % (1 << reg.type.width)
                    word >>= reg.type.width
                self.assert_state_close(
                    simulate(original, initial=initial), simulate(lowered, initial=initial)
                )

    def test_verifier_shares_repeat_frame_and_rejects_writes(self):
        b = Builder("Frame", {"addr": Bits(1), "out": Bits(1)}, {"table": QRAM(1, 1)})
        scratch = b.local("tmp", Bits(1))
        b.qram("table", b["addr"], scratch)
        with b.repeat(7):
            b.xor(scratch, b["out"])
        b.qram("table", b["addr"], scratch)
        p = b.finish().program()
        for candidate in (p, verifier_program(p)):
            state = simulate(candidate, {"table": {0: 1}})
            self.assertEqual(state.amplitudes, {(0, 1): 1})
        b = Builder("Large", {"q": Bits(1)})
        with b.repeat(2**40 + 1):
            b.x(b["q"])
        p = b.finish().program()
        self.assertIsInstance(p.main.body[0], Repeat)
        self.assertLessEqual(len(verifier_program(p).modules), 42)
        b = Builder("Store", {"addr": Bits(1), "word": Bits(1)}, {"table": QRAM(1, 1)})
        b.store("table", b["addr"], b["word"])
        with self.assertRaisesRegex(ValidationError, "read-only"):
            verifier_program(b.finish().program())

    def assert_state_close(self, left, right):
        for k in left.amplitudes.keys() | right.amplitudes.keys():
            self.assertAlmostEqual(left.amplitudes.get(k, 0), right.amplitudes.get(k, 0))

    def test_interval_growth(self):
        for width in (5, 12, 32, 64, 96):
            for op in (
                projector(width, range(3, (1 << width) - 3)),
                truncated_shift(width, 2**width // 3),
            ):
                self.assertLessEqual(op.operation.estimate().gate_total, 40 * width)

    def test_warp_and_complex_tree(self):
        warp, norm = exponential_warp(4, 8)
        result = simulate(warp.operation.program())
        for i in range(16):
            self.assertAlmostEqual(
                result.amplitudes.get((i, 0), 0) * norm, math.exp(-min(i, 16 - i) / 2)
            )
        data = ArrayInput([1, -1, 1j, -1j], encoding="qram").prepare_initial(ODELayout(4))
        p = data.preparation.operation.program()
        result = simulate(p, resolve_memory(p, data.qrams))
        for i, v in enumerate((1, -1, 1j, -1j)):
            self.assertAlmostEqual(result.amplitudes[(i, 0)] * data.norm, v)

    def check_grid(self, grid, key):
        be = grid.derivative_encoding(key)
        p = be.operation.program()
        memory = resolve_memory(p, grid.qrams)
        for j in range(1 << be.width):
            state = simulate(p, memory, initial={"target": j})
            for i in range(1 << be.width):
                self.assertAlmostEqual(
                    be.alpha * state.amplitudes.get((i, 0), 0),
                    dict(grid.derivative_row(key, i)).get(j, 0),
                    delta=2e-4,
                    msg=str((grid, key, i, j)),
                )

    def test_cartesian_columns(self):
        for boundary in ("periodic", "neumann", "dirichlet_zero"):
            grid = CartesianGridND(("x", "y"), (3, 2), (0.5, 1.0), boundary)
            for axis in grid.axes:
                self.check_grid(grid, ((axis, 2),))
        grid = CartesianGridND(("x",), (4,), (1.0,), scheme="spectral")
        for order in (1, 2):
            self.check_grid(grid, (("x", order),))
        for n in (32, 33):
            grid = CartesianGridND(("x", "y"), (n, n), (1.0, 1.0), "neumann")
            self.assertGreaterEqual(grid.derivative_encoding((("y", 2),)).width, 10)

    def test_boundary_source(self):
        faces = ((Boundary("dirichlet", 2), Boundary("robin", 2, a=1, b=1)),)
        grid = CartesianGridND(("x",), (8,), (0.1,), faces=faces, accuracy=4)
        for row, source in enumerate(grid.boundary_source("x", 2)):
            self.assertAlmostEqual(
                source + 2 * sum(w for _, w in grid.derivative_row((("x", 2),), row)), 0
            )
        self.check_grid(grid, (("x", 2),))

    def test_graph_asymmetric_and_negative(self):
        key = (("x", 1),)
        grid = SparseGraphMesh(
            [(0,), (1,), (2,)],
            [1] * 3,
            {key: CSR((0, 2, 3, 4), (0, 2, 0, 1), (-1.0, 0.5, 0.75, 1.0))},
        )
        self.assertEqual(grid.derivative_encoding(key).alpha, 2)
        self.assertTrue(all(word for bank in grid.qrams for _, word in bank.cells))
        self.check_grid(grid, key)

    def test_explicit_reversible_port_map(self):
        from oracq.algorithms.input_model.sparse import reversible_lookup

        op = reversible_lookup({"hi": 1, "lo": 1}, {"dest": 2}, gate_database(2, 2, [0, 2, 3, 1]))
        view = restore_view(loads(dumps(op.program(), format="json")))
        self.assertEqual(view.operation.program(), op.program())
        self.assertEqual(view.contract.reads, ("hi", "lo"))
        self.assertEqual(view.contract.writes, ("dest",))

    def test_purification_cannot_acquire_clean_work(self):
        from oracq import StatePreparation
        from oracq.algorithms.input_model.density import maximally_mixed_purification
        from oracq.infrastructure.linking import capabilities

        op = maximally_mixed_purification(1).operation
        with self.assertRaises(ValidationError):
            StatePreparation.from_unitary(op)
        b = Builder("Environment", {"x": Bits(1)}, attributes={"work_mode": "purification_env"})
        env = b.finish()
        self.assertFalse(any(capabilities(env.program()).values()))
        b = Builder("Caller", {"x": Bits(1)})
        with self.assertRaisesRegex(ValidationError, "supports_adjoint"):
            with b.adjoint(), b.adjoint():
                b.call(env, x=b["x"])
            b.finish()

    def test_warp_cost_linear(self):
        for bits in (10, 20, 40):
            warp, _ = exponential_warp(bits, 8.0)
            self.assertLessEqual(warp.operation.estimate().gate_total, 4 * bits)

    def test_annotation_does_not_grant_clean_work(self):
        from oracq import StatePreparation
        from oracq.algorithms.common.state_preparation import extend_initial

        b = Builder("Provided", {"target": Bits(1), "work": Bits(1)})
        b.x(b["work"])
        op = annotate(b.finish(), "state_prep_isometry")
        attrs = dict(op.module.attributes)
        self.assertNotIn("zero_input", attrs)
        self.assertNotIn("clean_work", attrs)
        view = StatePreparation(op)
        self.assertIsNone(ContractManifest.from_program(op.program()).modules[0].work_mode)
        with self.assertRaises(ValidationError):
            bind(abstract_state_prep("Prep", 1, 1).operation, {"Prep": op})
        with self.assertRaises(ValidationError):
            extend_initial(view, 1)
        dirty = annotate(op, "state_prep_isometry", clean_work=False)
        with self.assertRaises(ValidationError):
            annotate(dirty, "state_prep_isometry", clean_work=True)

    def test_nested_bind_rebases_only_foreign_captures(self):
        a = abstract_database("First", 1, 1)
        b = abstract_database("Second", 1, 1)
        caller = Builder("Inner", {"address": Bits(1), "data": Bits(1)})
        for slot in (a, b):
            caller.call(slot.operation, address=caller["address"], data=caller["data"])
        op = annotate(caller.finish(), "database_xor")
        lookup = Binding(qram_database(1, 1).operation, {"table": "shared"})
        partial = Operation.from_program(bind(op, {"First": lookup}))
        outer = abstract_database("Outer", 1, 1)
        imported = bind(outer.operation, {"Outer": Binding(partial, {"shared": "other"})})
        closed = bind(loads(dumps(imported)), {"Second": lookup})
        self.assertEqual({r.name for r in closed.main.resources}, {"shared", "other"})
        result = simulate(closed, {"shared": {1: 1}, "other": {}}, initial={"address": 1})
        self.assertEqual(result.amplitudes, {(1, 1): 1})

    def test_double_adjoint_rejects_store(self):
        b = Builder("Write", {"address": Bits(1), "data": Bits(1)}, {"memory": QRAM(1, 1)})
        with self.assertRaisesRegex(ValidationError, "[Ss]tore"):
            with b.adjoint(), b.adjoint():
                b.store("memory", b["address"], b["data"])
            b.finish().program()

    def test_manifest_order_and_duplicate_fields(self):
        p = lcu(((1, identity(1)), (2, zero(1)))).operation.program()
        manifest = ContractManifest.from_program(replace(p, modules=p.modules[::-1]))
        self.assertEqual(ContractManifest.verify(loads(dumps(p)), manifest.dumps()), manifest)
        with self.assertRaises(ValidationError):
            ContractManifest.verify(p, '{"entry":"wrong",' + manifest.dumps()[1:])

    def test_uniform_prefix_ignores_dense_budgets_and_keeps_the_norm(self):
        from oracq import InitialLayout, UniformInput

        size = (1 << 20) - 1
        prepared = UniformInput().prepare_initial(ODELayout(size, max_words=1))
        self.assertLess(prepared.preparation.operation.estimate().gate_total, 50000)
        self.assertEqual(prepared.norm, math.sqrt(size))
        layout = InitialLayout(CartesianGridND(("x",), (3,), (1.0,)), ("a", "b", "c"), max_words=1)
        small = UniformInput(-2j).prepare_initial(layout)
        p = loads(dumps(small.preparation.operation.program()))
        manifest = ContractManifest.from_program(p)
        self.assertEqual(next(m.norm for m in manifest.modules if m.name == p.entry), 6.0)
        amplitudes = simulate(p).amplitudes
        for i in range(16):
            expected = -2j if i % 4 < 3 and i // 4 < 3 else 0.0
            self.assertAlmostEqual(amplitudes.get((i, 0), 0) * small.norm, expected)

    def test_constant_shifts_and_clean_carries(self):
        from oracq.algorithms.input_model.block_encoding import shift_by

        for value in (0, 1, -1, 2, -2, 13, 19, 24, 28, 40):
            b = Builder("Translate", {"q": Bits(5)})
            shift_by(b, b["q"], value)
            p = b.finish().program()
            for address in range(32):
                s = simulate(p, initial={"q": address})
                self.assertEqual(s.amplitudes, {((address + value) % 32,): 1.0})
