#!/usr/bin/env python3
"""Offline tests for the one-variant online VEP integration client."""

import gzip
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


script = Path(__file__).resolve().parents[1] / "scripts" / "vep_online_lookup.py"
spec = importlib.util.spec_from_file_location("vep_online_lookup", script)
assert spec is not None and spec.loader is not None
lookup = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lookup)


class OnlineLookupTest(unittest.TestCase):
    def setUp(self):
        self.variant = {"chrom": "9", "pos": 133256042, "ref": "C", "alt": "A"}
        self.request_record = "9 133256042 . C A . . ."
        raw = json.dumps([{
            "input": self.request_record,
            "assembly_name": "GRCh38",
            "seq_region_name": "9",
            "start": 133256042,
            "end": 133256042,
            "allele_string": "C/A",
            "most_severe_consequence": "splice_donor_variant",
            "transcript_consequences": [{
                "transcript_id": "NM_123.2",
                "gene_symbol": "GENE",
                "gene_id": "123",
                "consequence_terms": ["splice_donor_variant"],
                "impact": "HIGH",
                "hgvsc": "NM_123.2:c.10+1C>A",
            }],
        }]).encode()
        self.data = {
            "vep": json.loads(raw),
            "vep_raw": raw,
            "headers": {},
            "request_record": self.request_record,
            "data_info": {"releases": [116]},
            "rest_info": {"release": "15.10"},
        }

    def test_parse_text_and_vcf_variants(self):
        self.assertEqual(lookup.parse_variant("chr9-133256042-C-A"), self.variant)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "input.vcf.gz"
            with gzip.open(path, "wt", encoding="utf-8") as handle:
                handle.write(
                    "##fileformat=VCFv4.2\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
                    "chr9\t133256042\t.\tC\tA\t.\t.\t.\tGT\t0/1\n"
                )
            self.assertEqual(lookup.parse_variant(str(path)), self.variant)

    def test_fetch_uses_refseq_and_only_variant_record(self):
        calls = []

        def request(url, payload=None, timeout=30, max_retries=3):
            calls.append((url, payload))
            if "vep/human/region" in url:
                return self.data["vep"], self.data["vep_raw"], {}
            if "/info/data" in url:
                return self.data["data_info"], b"{}", {}
            return self.data["rest_info"], b"{}", {}

        result = lookup.fetch_lookup(self.variant, request=request)
        self.assertEqual(calls[0][0], lookup.VEP_ENDPOINT)
        self.assertEqual(
            calls[0][1], {"variants": ["9 133256042 . C A . . ."]}
        )
        self.assertEqual(result["request_record"], self.request_record)
        self.assertNotIn("SAMPLE", json.dumps(calls))

    def test_validate_and_write_selected_transcript(self):
        rows = lookup.validate_response(
            self.data, self.variant, "GENE", "NM_123.2"
        )
        self.assertEqual(rows[0]["status"], "annotation_present")
        self.assertEqual(rows[0]["Consequence"], "splice_donor_variant")
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "VEP_Online"
            lookup.write_outputs(
                output, self.variant, "GENE", "NM_123.2", self.data
            )
            self.assertTrue((output / "response.json").is_file())
            self.assertTrue((output / "annotations.tsv").is_file())
            provenance = json.loads(
                (output / "provenance.json").read_text(encoding="utf-8")
            )
            self.assertEqual(provenance["assembly"], "GRCh38")
            self.assertTrue(provenance["refseq_requested"])

    def test_selected_transcript_can_be_absent(self):
        rows = lookup.validate_response(
            self.data, self.variant, "GENE", "NM_OTHER.1"
        )
        self.assertEqual(rows[0]["status"], "selected_transcript_not_annotated")

    def test_rejects_wrong_assembly_and_input(self):
        data = dict(self.data)
        data["vep"] = [dict(self.data["vep"][0])]
        data["vep"][0]["assembly_name"] = "GRCh37"
        with self.assertRaisesRegex(RuntimeError, "GRCh38"):
            lookup.validate_response(data, self.variant, "GENE", "NM_123.2")
        data["vep"][0]["assembly_name"] = "GRCh38"
        data["vep"][0]["input"] = "other"
        with self.assertRaisesRegex(RuntimeError, "requested variant"):
            lookup.validate_response(data, self.variant, "GENE", "NM_123.2")


if __name__ == "__main__":
    unittest.main()
