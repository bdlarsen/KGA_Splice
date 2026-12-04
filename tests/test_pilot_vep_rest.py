#!/usr/bin/env python3
"""Offline tests for the public-example VEP pilot."""

import importlib.util
import unittest
from pathlib import Path

script = Path(__file__).resolve().parents[1] / "scripts" / "pilot_vep_rest.py"
spec = importlib.util.spec_from_file_location("pilot_vep_rest", script)
assert spec is not None and spec.loader is not None
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)


class PilotTest(unittest.TestCase):
    def setUp(self):
        self.responses = {
            pilot.ENDPOINTS["rest"]: {"release": "15.0"},
            pilot.ENDPOINTS["data"]: {"releases": [116]},
            pilot.ENDPOINTS["assembly"]: {
                "default_coord_system_version": "GRCh38",
                "assembly_name": "GRCh38.p14",
            },
            pilot.ENDPOINTS["vep"]: [{
                "input": pilot.PUBLIC_ID,
                "assembly_name": "GRCh38",
                "transcript_consequences": [{"transcript_id": "ENST_TEST"}],
            }],
        }

    def test_public_example_and_versions(self):
        result = pilot.collect_pilot(self.responses.__getitem__)
        self.assertEqual(result["public_example_id"], "rs56116432")
        self.assertEqual(result["ensembl_data_info"]["releases"], [116])
        self.assertEqual(result["vep_response"][0]["transcript_consequences"][0]["transcript_id"], "ENST_TEST")

    def test_rejects_wrong_assembly(self):
        self.responses[pilot.ENDPOINTS["assembly"]]["default_coord_system_version"] = "GRCh37"
        with self.assertRaisesRegex(ValueError, "default assembly"):
            pilot.collect_pilot(self.responses.__getitem__)

    def test_rejects_mismatched_response(self):
        self.responses[pilot.ENDPOINTS["vep"]][0]["input"] = "other"
        with self.assertRaisesRegex(ValueError, "requested public identifier"):
            pilot.collect_pilot(self.responses.__getitem__)

    def test_rejects_empty_response(self):
        self.responses[pilot.ENDPOINTS["vep"]] = []
        with self.assertRaisesRegex(ValueError, "no results"):
            pilot.collect_pilot(self.responses.__getitem__)


if __name__ == "__main__":
    unittest.main()
