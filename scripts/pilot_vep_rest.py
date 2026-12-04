#!/usr/bin/env python3
"""Query a public Ensembl example; never submit patient variants."""

import argparse
import datetime
import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

SERVER = "https://rest.ensembl.org"
PUBLIC_ID = "rs56116432"
ENDPOINTS = {
    "rest": "/info/rest",
    "data": "/info/data",
    "assembly": "/info/assembly/homo_sapiens",
    "vep": "/vep/human/id/" + PUBLIC_ID,
}


def fetch_json(path):
    request = urllib.request.Request(
        SERVER + path + "?content-type=application/json",
        headers={"Accept": "application/json"},
    )
    with urllib.request.urlopen(request, timeout=60) as response:
        return json.load(response)


def collect_pilot(fetch=fetch_json):
    data = {name: fetch(path) for name, path in ENDPOINTS.items()}
    if not isinstance(data["rest"], dict) or not data["rest"].get("release"):
        raise ValueError("REST version missing from response")
    if not isinstance(data["data"], dict) or not data["data"].get("releases"):
        raise ValueError("Ensembl release missing from response")
    assembly = data["assembly"]
    if not isinstance(assembly, dict) or assembly.get("default_coord_system_version") != "GRCh38":
        raise ValueError("The service does not report GRCh38 as its default assembly")
    results = data["vep"]
    if not isinstance(results, list) or not results:
        raise ValueError("VEP returned no results")
    for result in results:
        if not isinstance(result, dict) or result.get("assembly_name") != "GRCh38":
            raise ValueError("VEP result does not report GRCh38")
        if result.get("input") != PUBLIC_ID:
            raise ValueError("VEP result does not match the requested public identifier")
        if not isinstance(result.get("transcript_consequences"), list):
            raise ValueError("VEP transcript consequences are missing")
    return {
        "status": "research pilot, not clinically validated",
        "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "server": SERVER,
        "public_example_id": PUBLIC_ID,
        "rest_info": data["rest"],
        "ensembl_data_info": data["data"],
        "assembly": {
            "assembly_name": assembly.get("assembly_name"),
            "default_coord_system_version": assembly["default_coord_system_version"],
        },
        "vep_response": results,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Online VEP pilot using only Ensembl's fixed public example. No patient input is accepted."
    )
    parser.add_argument("--output", required=True, type=Path, help="New output JSON file; never overwritten")
    args = parser.parse_args()
    if args.output.exists() or args.output.is_symlink():
        parser.error("output already exists")
    if not args.output.parent.is_dir():
        parser.error("output parent directory does not exist")
    print("Contacting Ensembl using a fixed public example; no patient data is sent.", flush=True)
    try:
        result = collect_pilot()
        with args.output.open("x", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2, allow_nan=False)
            handle.write("\n")
    except (OSError, ValueError, urllib.error.URLError) as exc:
        print(f"Online VEP pilot failed: {exc}", file=sys.stderr)
        return 1
    print(f"Saved public-example response: {args.output}")
    print("API output is not equivalent to the offline RefSeq VCF and is not clinically validated.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
