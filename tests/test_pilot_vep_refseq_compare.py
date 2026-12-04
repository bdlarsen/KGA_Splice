#!/usr/bin/env python3
"""Offline tests for the fixed public-variant VEP comparison."""

import importlib.util
import tempfile
import unittest
from pathlib import Path

script = Path(__file__).resolve().parents[1] / "scripts" / "pilot_vep_refseq_compare.py"
spec = importlib.util.spec_from_file_location("pilot_vep_refseq_compare", script)
assert spec is not None and spec.loader is not None
pilot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pilot)


class ComparisonTest(unittest.TestCase):
    def setUp(self):
        self.online = [{
            "assembly_name": "GRCh38",
            "seq_region_name": "9",
            "start": 133256042,
            "end": 133256042,
            "allele_string": "C/A",
            "transcript_consequences": [{
                "transcript_id": "NM_123.2",
                "variant_allele": "A",
                "consequence_terms": ["splice_region_variant", "intron_variant"],
            }],
        }]

    def test_compare_versions_and_consequences(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "offline.vcf"
            path.write_text(
                '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|Feature">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "chr9\t133256042\t.\tC\tA\t.\t.\tCSQ=A|splice_region_variant&intron_variant|NM_123.1\n",
                encoding="utf-8",
            )
            result = pilot.compare_sets(pilot.online_annotations(self.online), pilot.offline_annotations(path))
            self.assertEqual(len(result["shared_exact"]), 0)
            self.assertEqual(len(result["shared_unversioned"]), 2)
            self.assertEqual(len(result["online_only_exact"]), 2)

    def test_rejects_mismatched_online_allele(self):
        self.online[0]["allele_string"] = "C/T"
        with self.assertRaisesRegex(ValueError, "does not match"):
            pilot.online_annotations(self.online)

    def test_rejects_ensembl_transcripts(self):
        self.online[0]["transcript_consequences"][0]["transcript_id"] = "ENST123"
        with self.assertRaisesRegex(ValueError, "non-RefSeq"):
            pilot.online_annotations(self.online)

    def test_rejects_mismatched_offline_variant(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "offline.vcf"
            path.write_text(
                '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|Feature">\n'
                "chr9\t133256042\t.\tC\tT\t.\t.\tCSQ=T|intron_variant|NM_123.1\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "does not match"):
                pilot.offline_annotations(path)


if __name__ == "__main__":
    unittest.main()
