"""Check the separate RIR 0.1 and 0.2 object shapes in both documentation trees."""

import copy
import json
import unittest
from pathlib import Path

import yaml
from jsonschema import Draft202012Validator

from oracq import Bits, Builder, ValidationError, dumps, loads

ROOT = Path(__file__).resolve().parents[2]


class HybridSchemaTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.validators = []
        for base in ("docs", "docs/zh"):
            path = ROOT / base / "reference/schemas/rir.schema.json"
            schema = json.loads(path.read_text(encoding="utf-8"))
            Draft202012Validator.check_schema(schema)
            cls.validators.append(Draft202012Validator(schema))

    def setUp(self):
        b = Builder("main", {"q": Bits(1)})
        sampler = Builder("source", {"s": Bits(1)})
        sampler.h(sampler["s"])
        b.classical("flag", "copy", 0)
        with b.repeat(2):
            with b.if_equal("flag", 0):
                b.sample(sampler.finish(), "s", "n", value=1, shots=3)
                b.classical("flag", "ge", "n", 2)
        with b.if_equal("flag"):
            b.x(b["q"])
        b.measure(b["q"], "output", reset=True)
        self.program = b.finish_hybrid("flag", "output")
        self.raw = json.loads(dumps(self.program, format="json"))

    def test_formats_and_legacy_shape(self):
        self.assertEqual(yaml.safe_load(dumps(self.program)), self.raw)
        self.assertEqual(loads(json.dumps(self.raw)), self.program)
        static = json.loads(
            dumps(Builder("test", {"q": Bits(1)}).finish().program(), format="json")
        )
        for validator in self.validators:
            validator.validate(self.raw)
            validator.validate(static)
            self.assertFalse(validator.is_valid({**static, "version": "0.2"}))
            self.assertFalse(validator.is_valid({**static, "outputs": ["x"]}))
            legacy = {**self.raw, "version": "0.1"}
            del legacy["outputs"]
            self.assertFalse(validator.is_valid(legacy))

    def test_rejects_bad_shapes_and_local_ranges(self):
        for field, changes in (
            ("program", {"version": "0.1"}),
            ("program", {"outputs": []}),
            ("program", {"outputs": ["flag", "flag"]}),
            ("compute", {"arguments": [-1]}),
            ("compute", {"arguments": [False]}),
            ("compute", {"arguments": [1, 2]}),
            ("compute", {"op": "python"}),
            ("measure", {"reset": 1}),
            ("measure", {"unknown": False}),
            ("branch", {"value": True}),
            ("branch", {"condition": "0bad"}),
            ("sample", {"value": None}),
            ("sample", {"shots": 0}),
            ("sample", {"shots": True}),
            ("sample", {"shots": 2**63}),
        ):
            with self.subTest(field=field, changes=changes):
                raw = copy.deepcopy(self.raw)
                body = raw["modules"][0]["body"]
                nodes = {
                    "program": raw,
                    "compute": body[0],
                    "measure": body[-1],
                    "branch": body[2],
                    "sample": body[1]["body"][0]["body"][0],
                }
                nodes[field].update(changes)
                for validator in self.validators:
                    self.assertFalse(validator.is_valid(raw))
                with self.assertRaises(ValidationError):
                    loads(json.dumps(raw))

    def test_shape_validation_does_not_prove_assignment(self):
        self.raw["outputs"] = ["n"]
        for validator in self.validators:
            validator.validate(self.raw)
        with self.assertRaisesRegex(ValidationError, "unassigned classical output"):
            loads(json.dumps(self.raw))
