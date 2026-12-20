"Hand-computed counts and cross-validation for resource estimation and the strict netlist."

import math
import unittest
from collections import Counter

from oracq import (
    QRAM,
    Bits,
    Builder,
    UInt,
    ValidationError,
    estimate_resources,
    export_strict,
)


def _strict_atom_counts(artifact):
    "Count the expanded strict netlist (a single flattened DEF program) line by line."
    counts, qram = Counter(), Counter()
    for line in artifact.text.splitlines():
        keyword = line.split(" ", 1)[0]
        if keyword.startswith("ram_"):
            qram[keyword] += 1
        elif keyword in {"TOFFOLI", "CZ", "H", "S", "SDG", "T", "TDG", "X", "Y", "Z", "RZ", "RY"}:
            counts[keyword.lower()] += 1
    return counts, qram


class HandCountTests(unittest.TestCase):
    def test_single_atoms(self):
        b = Builder("atoms", {"q": Bits(4)})
        b.x(b["q"][0])
        b.gate("t", b["q"][1])
        b.h(b["q"][2])
        b.rz(b["q"][3], 0.37)
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.atoms, Counter({"x": 3, "t": 1, "h": 1}))
        # rz(0.37) global-phase anchoring adds 2 phase atoms and 2 X
        self.assertEqual(len(estimate.rotations), 3)
        self.assertEqual(estimate.rotations[0][0], "rz")
        self.assertEqual(estimate.qubits, 4)
        self.assertEqual(estimate.qram_total, 0)
        self.assertEqual(
            estimate.t_total(1e-10), 1 + 3 * estimate.synthesis_t_per_rotation(1e-10 / 3)
        )

    def test_add_const_staircase(self):
        b = Builder("add", {"w": UInt(3)})
        b.add_const(b["w"], 1)
        estimate = estimate_resources(b.finish().program())
        # Staircase: i=2 needs two carry controls (Toffoli), i=1 one CNOT, and the last bit one X
        self.assertEqual(estimate.atoms, Counter({"toffoli": 1, "h": 2, "cz": 1, "x": 1}))
        b = Builder("add7", {"w": UInt(3)})
        b.add_const(b["w"], 7)
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.atoms, Counter({"toffoli": 1, "h": 4, "cz": 2, "x": 3}))

    def test_controlled_high_bit_and_load(self):
        for value in range(8):
            b = Builder("HighAdd", {"w": UInt(3), "controls": Bits(3)})
            with b.control(b["controls"]):
                b.add_const(b["w"], value)
            program = b.finish().program()
            count = estimate_resources(program)
            self.assertEqual(export_strict(program).text.splitlines()[0], f"QINIT {count.qubits}")
        b = Builder(
            "ConditionalMemory", {"c": Bits(3), "a": UInt(1), "d": UInt(2)}, {"mem": QRAM(1, 2)}
        )
        with b.control(b["c"], 1):
            b.qram("mem", b["a"], b["d"])
        count = b.finish().estimate()
        self.assertEqual(count.qram_total, 1)
        self.assertEqual(count.atoms, Counter(x=4))

    def test_total_error_allocation(self):
        b = Builder("RepeatedAngle", {"q": Bits(1)})
        with b.repeat(2**12):
            b.ry(b["q"], 0.37)
        cost = b.finish().estimate()
        self.assertEqual(cost.t_synthesis(0.125), 2**12 * 3 * 15)
        self.assertEqual(cost.synthesis_t_per_rotation(5e-324), 3 * 1074)
        with self.assertRaises(ValidationError):
            cost.t_synthesis(0)

    def test_controlled_gate_uses_controlled_u3_recipe(self):
        b = Builder("ch", {"q": Bits(2)})
        with b.control(b["q"][1], 1):
            b.h(b["q"][0])
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.toffoli, 0)
        self.assertEqual(len(estimate.rotations), 0)
        self.assertEqual(estimate.atoms["cz"], 2)
        self.assertEqual(estimate.t_exact, 2)  # ry(±π/4) contributes one T/TDG each
        self.assertEqual(estimate.mcx_ancilla, 0)

    def test_multi_control_toffoli_ladder(self):
        b = Builder("ccx", {"c": Bits(3), "t": Bits(1)})
        with b.control(b["c"], 7):
            b.x(b["t"])
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.toffoli, 2 * 3 - 3)
        self.assertEqual(estimate.mcx_ancilla, 2)

    def test_zero_control_flip_cost(self):
        b = Builder("zc", {"c": Bits(2), "t": Bits(1)})
        with b.control(
            b["c"], 1
        ):  # 01: one zero bit; the emitted row group flips once on each side
            b.x(b["t"])
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.atoms, Counter({"x": 2, "toffoli": 1}))

    def test_symbolic_repeat_multiplies(self):
        b = Builder("rep", {"w": UInt(2)})
        with b.repeat(2**40):
            b.add_const(b["w"], 1)
        estimate = estimate_resources(b.finish().program())
        base = Counter({"h": 2, "cz": 1, "x": 1})
        self.assertEqual(estimate.atoms, Counter({k: v * 2**40 for k, v in base.items()}))
        self.assertEqual(estimate.gate_total, 4 * 2**40)

    def test_qram_query_count(self):
        b = Builder("qram", {"a": UInt(2), "d": UInt(3)}, {"mem": QRAM(2, 3)})
        b.qram("mem", b["a"], b["d"])
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.qram_queries, Counter({"mem": 1}))
        self.assertEqual(estimate.gate_total, 0)
        b2 = Builder("qram2", {"a": UInt(2), "d": UInt(3)}, {"mem": QRAM(2, 3)})
        with b2.repeat(17):
            b2.qram("mem", b2["a"], b2["d"])
        estimate = estimate_resources(b2.finish().program())
        self.assertEqual(estimate.qram_total, 17)

    def test_gphase_classification(self):
        b = Builder("gp", {"q": Bits(1)})
        b.global_phase(math.pi / 4)
        estimate = estimate_resources(b.finish().program())
        self.assertEqual(estimate.t_exact, 2)
        self.assertEqual(estimate.atoms["x"], 2)
        self.assertEqual(len(estimate.rotations), 0)

    def test_open_module_rejected(self):
        from oracq import ValidationError
        from oracq.algorithms.input_model.oracles import abstract_database

        oracle = abstract_database("open_db", 2, 2)
        open_main = Builder("main", {"q": Bits(4)})
        open_main.call(oracle.operation, address=open_main["q"][:2], data=open_main["q"][2:])
        with self.assertRaises(ValidationError):
            estimate_resources(open_main.finish().program())

    def test_operation_method_and_to_dict(self):
        b = Builder("meth", {"w": UInt(2)})
        b.h(b["w"])
        op = b.finish()
        estimate = op.estimate()
        self.assertEqual(estimate.atoms["h"], 2)
        payload = estimate.to_dict()
        self.assertEqual(payload["qubits"], 2)
        self.assertEqual(payload["clifford"], 2)
        self.assertGreaterEqual(payload["t_total"], payload["t_exact"])


class StrictNetlistCrossTests(unittest.TestCase):
    def compare(self, program):
        estimate = estimate_resources(program)
        artifact = export_strict(program)
        counts, qram = _strict_atom_counts(artifact)
        strict_rotations = counts.pop("rz", 0) + counts.pop("ry", 0)
        estimate_atoms = {k: v for k, v in estimate.atoms.items() if v}
        self.assertEqual(estimate_atoms, {k: v for k, v in counts.items() if v})
        self.assertEqual(len(estimate.rotations), strict_rotations)
        self.assertEqual(estimate.qram_total, sum(qram.values()))

    def test_flat_gates_and_rotations(self):
        b = Builder("flat", {"q": Bits(3)})
        b.h(b["q"][0])
        b.gate("t", b["q"][1])
        b.ry(b["q"][2], 0.61)
        b.gate("phase", b["q"][0], math.pi / 2)
        self.compare(b.finish().program())

    def test_flat_add_const_controlled(self):
        b = Builder("flatadd", {"w": UInt(3), "c": Bits(2)})
        with b.control(b["c"], 3):
            b.add_const(b["w"], 5)
        program = b.finish().program()
        self.compare(program)
        estimate = estimate_resources(program)
        qinit = next(
            int(line.split()[1])
            for line in export_strict(program).text.splitlines()
            if line.startswith("QINIT ")
        )
        self.assertEqual(estimate.qubits, qinit)

    def test_fredkin_workspace(self):
        for controls in range(1, 6):
            b = Builder("Fredkin", {"a": UInt(1), "b": UInt(1), "c": Bits(controls)})
            with b.control(b["c"], 0):
                b.swap(b["a"], b["b"])
            p = b.finish().program()
            self.compare(p)
            self.assertEqual(
                export_strict(p).text.splitlines()[0], f"QINIT {estimate_resources(p).qubits}"
            )

    def test_flat_xor_swap(self):
        b = Builder("flatxs", {"a": UInt(2), "b": UInt(2), "c": Bits(1)})
        with b.control(b["c"], 1):
            b.xor(b["a"], b["b"])
            b.swap(b["a"], b["b"])
        self.compare(b.finish().program())

    def test_flat_qram_and_gphase(self):
        b = Builder("flatq", {"a": UInt(2), "d": UInt(2)}, {"mem": QRAM(2, 2)})
        b.h(b["a"])
        b.qram("mem", b["a"], b["d"])
        b.global_phase(0.23)
        self.compare(b.finish().program())

    def test_controlled_rotation_counts(self):
        b = Builder("cr", {"c": Bits(1), "q": Bits(1)})
        with b.control(b["c"], 1):
            b.rz(b["q"], math.pi / 3)
        program = b.finish().program()
        estimate = estimate_resources(program)
        self.compare(program)
        # Under the (θ,φ,λ)=(0,0,λ) parametrization of RZ, the controlled form needs only two rz rotation atoms
        self.assertEqual(len(estimate.rotations), 2)
        self.assertEqual(estimate.atoms, Counter({"h": 4, "cz": 2}))


class WallTimeTests(unittest.TestCase):
    def test_per_gate_and_per_application_seconds(self):
        b = Builder("timed", {"a": UInt(4), "v": Bits(3)}, {"bank": QRAM(4, 3), "log": QRAM(4, 3)})
        b.add_const(b["a"], 3)
        b.qram("bank", b["a"], b["v"])
        b.rz(b["v"][0], 0.37)
        ledger = estimate_resources(b.finish().program())
        per_atom = {"toffoli": 1e-6, "x": 2e-9, "h": 5e-9, "cz": 7e-9, "t": 1.1e-7, "tdg": 1.1e-7}
        atom_times = {atom: per_atom[atom] for atom in ledger.atoms}
        axes = dict(ledger.rotation_axes)
        result = ledger.wall_time(
            atom_times,
            qram_query_times={"bank": 4e-7},
            rotation_times={"rz": 3e-8},
        )
        self.assertEqual(result["atoms"]["toffoli"], ledger.toffoli * 1e-6)
        self.assertEqual(result["qram_queries"], {"bank": 4e-7})
        self.assertEqual(result["rotations"], {"rz": axes["rz"] * 3e-8})
        expected = (
            sum(count * per_atom[atom] for atom, count in ledger.atoms.items())
            + 4e-7
            + axes["rz"] * 3e-8
        )
        self.assertAlmostEqual(result["total_s"], expected)

    def test_unpriced_counted_cost_is_rejected(self):
        b = Builder("unpriced", {"q": Bits(2)})
        b.x(b["q"][0])
        b.h(b["q"][1])
        ledger = estimate_resources(b.finish().program())
        with self.assertRaisesRegex(ValidationError, "gate atom 'h'"):
            ledger.wall_time({"x": 1e-9})
        with self.assertRaisesRegex(ValidationError, "nonnegative number of seconds"):
            ledger.wall_time({"x": -1, "h": 1})
        with self.assertRaisesRegex(ValidationError, "nonnegative number of seconds"):
            ledger.wall_time({"x": True, "h": 1})

    def test_qram_application_missing_time_is_rejected(self):
        b = Builder("banked", {"a": UInt(3), "v": Bits(2)}, {"bank": QRAM(3, 2)})
        b.qram("bank", b["a"], b["v"])
        ledger = estimate_resources(b.finish().program())
        with self.assertRaisesRegex(ValidationError, "QRAM query resource 'bank'"):
            ledger.wall_time({})


if __name__ == "__main__":
    unittest.main()
