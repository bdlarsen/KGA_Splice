#!/usr/bin/env python3
"""Compare one public biallelic example against an offline VEP VCF."""

import argparse
import datetime
import json
import re
import sys
import urllib.error
import urllib.request
from pathlib import Path

SERVER = "https://rest.ensembl.org"
VARIANT = {"chrom": "9", "pos": 133256042, "ref": "C", "alt": "A"}
ENDPOINTS = {
    "rest": "/info/rest?content-type=application/json",
    "release": "/info/data?content-type=application/json",
    "vep": "/vep/human/region/9:133256042-133256042:1/A?refseq=1;content-type=application/json",
}


def fetch_json(path):
    request = urllib.request.Request(SERVER + path, headers={"Accept": "application/json"})
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def online_annotations(result):
    if not isinstance(result, list) or len(result) != 1 or not isinstance(result[0], dict):
        raise ValueError("Expected one online VEP result")
    row = result[0]
    if (row.get("assembly_name") != "GRCh38" or row.get("seq_region_name") != "9"
            or row.get("start") != VARIANT["pos"] or row.get("end") != VARIANT["pos"]
            or row.get("allele_string") != "C/A"):
        raise ValueError("Online VEP response does not match the public GRCh38 variant")
    consequences = row.get("transcript_consequences")
    if not isinstance(consequences, list) or not consequences:
        raise ValueError("No online transcript consequences")
    result_set = set()
    for item in consequences:
        transcript = item.get("transcript_id")
        terms = item.get("consequence_terms")
        if not isinstance(transcript, str) or not re.match(r"^(NM|NR)_", transcript):
            raise ValueError("Online result contains a missing or non-RefSeq transcript ID")
        if item.get("variant_allele") != "A" or not isinstance(terms, list) or not terms:
            raise ValueError("Invalid online allele or consequence terms")
        for term in terms:
            if not isinstance(term, str) or not term:
                raise ValueError("Invalid online consequence")
            result_set.add((transcript, term))
    return result_set


def offline_annotations(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    headers = [line for line in lines if line.startswith("##INFO=<ID=CSQ,")]
    if len(headers) != 1:
        raise ValueError("Offline VCF must contain exactly one CSQ header")
    match = re.search(r"Format: ([^\"]+)", headers[0])
    if not match:
        raise ValueError("Cannot parse offline VCF CSQ field format")
    names = match.group(1).split("|")
    if any(field not in names for field in ("Allele", "Consequence", "Feature")):
        raise ValueError("Offline VCF lacks expected CSQ fields")
    records = [line.split("\t") for line in lines if line and not line.startswith("#")]
    if len(records) != 1 or len(records[0]) < 8:
        raise ValueError("Offline VCF must contain one variant")
    record = records[0]
    if (record[0].removeprefix("chr") != "9" or record[1] != str(VARIANT["pos"])
            or record[3:5] != ["C", "A"]):
        raise ValueError("Offline VCF does not match the public example")
    csq = [part[4:] for part in record[7].split(";") if part.startswith("CSQ=")]
    if len(csq) != 1 or not csq[0] or csq[0] == ".":
        raise ValueError("Offline VCF has no CSQ annotations")
    result_set = set()
    for entry in csq[0].split(","):
        values = entry.split("|")
        if len(values) != len(names):
            raise ValueError("Offline CSQ entry does not match its header")
        fields = dict(zip(names, values))
        if fields["Allele"] != "A":
            raise ValueError("Unexpected offline CSQ allele")
        if not re.match(r"^(NM|NR)_", fields["Feature"]):
            continue
        if not fields["Consequence"]:
            raise ValueError("Offline transcript has no consequence")
        for term in fields["Consequence"].split("&"):
            result_set.add((fields["Feature"], term))
    if not result_set:
        raise ValueError("Offline VCF has no RefSeq transcript consequences")
    return result_set


def serialise_pairs(pairs):
    return [{"transcript": transcript, "consequence": term} for transcript, term in sorted(pairs)]


def compare_sets(online, offline):
    def unversioned(pairs):
        return {(transcript.split(".")[0], term) for transcript, term in pairs}
    online_base, offline_base = unversioned(online), unversioned(offline)
    return {
        "online_only_exact": serialise_pairs(online - offline),
        "offline_only_exact": serialise_pairs(offline - online),
        "shared_exact": serialise_pairs(online & offline),
        "online_only_unversioned": serialise_pairs(online_base - offline_base),
        "offline_only_unversioned": serialise_pairs(offline_base - online_base),
        "shared_unversioned": serialise_pairs(online_base & offline_base),
    }


def main():
    parser = argparse.ArgumentParser(description="Compare only a fixed public Ensembl example; no patient input.")
    parser.add_argument("--offline-vcf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink() or not args.output.parent.is_dir():
        parser.error("output must be a new file under an existing directory")
    try:
        offline = offline_annotations(args.offline_vcf)
        responses = {name: fetch_json(path) for name, path in ENDPOINTS.items()}
        if not isinstance(responses["rest"], dict) or not responses["rest"].get("release"):
            raise ValueError("Missing REST version")
        if not isinstance(responses["release"], dict) or not responses["release"].get("releases"):
            raise ValueError("Missing Ensembl release")
        online = online_annotations(responses["vep"])
        report = {
            "status": "exploratory public-example comparison; not clinically validated",
            "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "public_variant": VARIANT,
            "server": SERVER,
            "rest_info": responses["rest"],
            "ensembl_data_info": responses["release"],
            "offline_vcf": str(args.offline_vcf),
            "online_response": responses["vep"],
            "comparison": compare_sets(online, offline),
        }
        with args.output.open("x", encoding="utf-8") as handle:
            json.dump(report, handle, indent=2, allow_nan=False)
            handle.write("\n")
    except (OSError, ValueError, urllib.error.URLError) as exc:
        print(f"Pilot failed: {exc}", file=sys.stderr)
        return 1
    for key, values in report["comparison"].items():
        print(f"{key}: {len(values)}")
    print(f"Comparison saved to {args.output}. One example does not validate equivalence.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
