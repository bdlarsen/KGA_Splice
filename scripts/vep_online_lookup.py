#!/usr/bin/env python3
"""Look up one GRCh38 variant with the Ensembl REST VEP RefSeq service."""

import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path


SERVER = "https://rest.ensembl.org"
VEP_ENDPOINT = SERVER + "/vep/human/region?refseq=1"
DATA_ENDPOINT = SERVER + "/info/data?content-type=application/json"
REST_ENDPOINT = SERVER + "/info/rest?content-type=application/json"
DNA_RE = re.compile(r"^[ACGT]+$")
CHROM_RE = re.compile(r"^(?:chr)?([0-9]+|X|Y|M|MT)$", re.IGNORECASE)
COLUMNS = (
    "status",
    "Feature",
    "Consequence",
    "IMPACT",
    "HGVSc",
    "HGVSp",
    "EXON",
    "INTRON",
    "gene_symbol",
    "gene_id",
    "biotype",
    "canonical",
    "strand",
    "protein_start",
    "protein_end",
    "amino_acids",
    "codons",
    "existing_variation",
    "clinical_significance",
    "most_severe_consequence",
)


def validate_variant(chrom, position, ref, alt):
    match = CHROM_RE.fullmatch(str(chrom))
    try:
        position = int(position)
    except (TypeError, ValueError) as exc:
        raise ValueError("Invalid variant position") from exc
    if not match or position < 1:
        raise ValueError("Invalid variant chromosome or position")
    ref = str(ref).upper()
    alt = str(alt).upper()
    if not DNA_RE.fullmatch(ref) or not DNA_RE.fullmatch(alt):
        raise ValueError("Online VEP supports DNA REF and ALT alleles only")
    if ref == alt:
        raise ValueError("REF and ALT must differ")
    chrom = match.group(1).upper()
    if chrom == "M":
        chrom = "MT"
    return {"chrom": chrom, "pos": position, "ref": ref, "alt": alt}


def parse_text_variant(value):
    fields = value.split("-")
    if len(fields) != 4:
        raise ValueError("Variant must be CHR-POS-REF-ALT or a .vcf/.vcf.gz path")
    return validate_variant(fields[0], fields[1], fields[2], fields[3])


def parse_vcf(path):
    opener = gzip.open if str(path).lower().endswith(".vcf.gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        header_seen = False
        records = []
        for line in handle:
            if line.startswith("#CHROM\t"):
                header_seen = True
            elif line.startswith("#") or not line.strip():
                continue
            else:
                records.append(line.rstrip("\r\n"))
    if not header_seen:
        raise ValueError(f"VCF must contain a #CHROM header: {path}")
    if len(records) != 1:
        raise ValueError(f"VCF must contain exactly one variant record: {path}")
    fields = records[0].split("\t")
    if len(fields) < 5:
        raise ValueError(f"Invalid VCF record: {path}")
    if "," in fields[4]:
        raise ValueError("Online VEP supports exactly one biallelic variant")
    return validate_variant(fields[0], fields[1], fields[3], fields[4])


def parse_variant(value):
    path = Path(value)
    if str(value).lower().endswith((".vcf", ".vcf.gz")):
        if not path.is_file():
            raise ValueError(f"VCF file not found: {value}")
        return parse_vcf(path)
    return parse_text_variant(value)


def request_json(url, payload=None, timeout=30, max_retries=3):
    body = None if payload is None else json.dumps(payload).encode("utf-8")
    request = urllib.request.Request(
        url,
        data=body,
        headers={"Accept": "application/json", "Content-Type": "application/json",
                 "User-Agent": "KGA-Splice-Pipeline-research"},
        method="POST" if body is not None else "GET",
    )
    for attempt in range(max_retries):
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                raw = response.read()
                return json.loads(raw), raw, dict(response.headers.items())
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt + 1 == max_retries:
                detail = exc.read(1000).decode("utf-8", errors="replace").strip()
                raise RuntimeError(f"Ensembl VEP HTTP {exc.code}: {detail}") from exc
            retry_after = exc.headers.get("Retry-After")
            delay = float(retry_after) if retry_after and retry_after.replace(".", "", 1).isdigit() else attempt + 1
            time.sleep(min(delay, 10))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt + 1 == max_retries:
                raise RuntimeError(f"Ensembl VEP request failed: {exc}") from exc
            time.sleep(attempt + 1)
    raise RuntimeError("Ensembl VEP request failed")


def fetch_lookup(variant, timeout=30, max_retries=3, request=request_json):
    vcf_record = (
        f"{variant['chrom']} {variant['pos']} . "
        f"{variant['ref']} {variant['alt']} . . ."
    )
    vep, raw, headers = request(
        VEP_ENDPOINT, {"variants": [vcf_record]}, timeout, max_retries
    )
    data_info = request(DATA_ENDPOINT, None, timeout, max_retries)[0]
    rest_info = request(REST_ENDPOINT, None, timeout, max_retries)[0]
    if not isinstance(data_info, dict) or not data_info.get("releases"):
        raise RuntimeError("Ensembl data release is missing")
    if not isinstance(rest_info, dict) or not rest_info.get("release"):
        raise RuntimeError("Ensembl REST release is missing")
    return {
        "vep": vep,
        "vep_raw": raw,
        "headers": headers,
        "request_record": vcf_record,
        "data_info": data_info,
        "rest_info": rest_info,
    }


def text_value(consequence, key):
    item = consequence.get(key)
    if item is None:
        return "not provided"
    if isinstance(item, list):
        return "&".join(str(part) for part in item) or "not provided"
    if isinstance(item, bool):
        return "yes" if item else "no"
    return str(item) if str(item) else "not provided"


def existing_variation(result):
    variants = result.get("colocated_variants")
    if variants is None:
        return "not provided"
    if not isinstance(variants, list):
        raise RuntimeError("Ensembl VEP colocated variants are invalid")
    identifiers = []
    for item in variants:
        if not isinstance(item, dict) or not isinstance(item.get("id"), str) or not item["id"]:
            raise RuntimeError("Ensembl VEP colocated variant is invalid")
        identifiers.append(item["id"])
    return "&".join(identifiers) or "not provided"


def validate_response(data, variant, gene, transcript):
    results = data["vep"]
    if not isinstance(results, list) or len(results) != 1 or not isinstance(results[0], dict):
        raise RuntimeError("Ensembl VEP returned an unexpected response shape")
    result = results[0]
    if result.get("assembly_name") != "GRCh38":
        raise RuntimeError("Ensembl VEP response is not GRCh38")
    if result.get("input") != data["request_record"]:
        raise RuntimeError("Ensembl VEP response does not match the requested variant")
    consequences = result.get("transcript_consequences") or []
    if not isinstance(consequences, list):
        raise RuntimeError("Ensembl VEP transcript consequences are invalid")
    selected = []
    for consequence in consequences:
        if not isinstance(consequence, dict):
            raise RuntimeError("Ensembl VEP transcript consequence is invalid")
        transcript_id = consequence.get("transcript_id")
        terms = consequence.get("consequence_terms")
        if not isinstance(transcript_id, str) or not isinstance(terms, list) or not terms or \
                any(not isinstance(term, str) or not term for term in terms):
            raise RuntimeError("Ensembl VEP transcript consequence fields are invalid")
        if transcript_id == transcript and consequence.get("gene_symbol") == gene:
            selected.append(consequence)
    rows = []
    for consequence in selected:
        row = {column: "not provided" for column in COLUMNS}
        row.update({
            "status": "annotation_present",
            "Feature": transcript,
            "Consequence": "&".join(consequence["consequence_terms"]),
            "IMPACT": text_value(consequence, "impact"),
            "HGVSc": text_value(consequence, "hgvsc"),
            "HGVSp": text_value(consequence, "hgvsp"),
            "EXON": text_value(consequence, "exon"),
            "INTRON": text_value(consequence, "intron"),
            "gene_symbol": gene,
            "gene_id": text_value(consequence, "gene_id"),
            "biotype": text_value(consequence, "biotype"),
            "canonical": text_value(consequence, "canonical"),
            "strand": text_value(consequence, "strand"),
            "protein_start": text_value(consequence, "protein_start"),
            "protein_end": text_value(consequence, "protein_end"),
            "amino_acids": text_value(consequence, "amino_acids"),
            "codons": text_value(consequence, "codons"),
            "existing_variation": existing_variation(result),
            "clinical_significance": text_value(consequence, "clin_sig"),
            "most_severe_consequence": text_value(result, "most_severe_consequence"),
        })
        rows.append(row)
    if rows:
        return rows
    return [{
        "status": "selected_transcript_not_annotated",
        **{column: "not provided" for column in COLUMNS if column != "status"},
    }]


def write_outputs(output_dir, variant, gene, transcript, lookup):
    if output_dir.exists() or output_dir.is_symlink():
        raise ValueError(f"output directory already exists: {output_dir}")
    if not output_dir.parent.is_dir():
        raise ValueError(f"output parent directory does not exist: {output_dir.parent}")
    rows = validate_response(lookup, variant, gene, transcript)
    output_dir.mkdir()
    temporary = output_dir / ".response.json.tmp"
    raw = lookup["vep_raw"]
    temporary.write_bytes(raw + (b"" if raw.endswith(b"\n") else b"\n"))
    os.replace(temporary, output_dir / "response.json")
    with (output_dir / "annotations.tsv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(
            handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    provenance = {
        "status": "online Ensembl VEP research annotation, not clinically validated",
        "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "server": SERVER,
        "endpoint": VEP_ENDPOINT,
        "assembly": "GRCh38",
        "refseq_requested": True,
        "gene": gene,
        "transcript": transcript,
        "query_variant": (
            f"{variant['chrom']}-{variant['pos']}-{variant['ref']}-{variant['alt']}"
        ),
        "response_sha256": hashlib.sha256(raw).hexdigest(),
        "rest_info": lookup["rest_info"],
        "ensembl_data_info": lookup["data_info"],
        "data_sent": "normalized genomic variant only; gene and transcript used locally for filtering",
    }
    with (output_dir / "provenance.json").open("x", encoding="utf-8") as handle:
        json.dump(provenance, handle, indent=2, allow_nan=False)
        handle.write("\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--variant", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--transcript", required=True)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--max-retries", type=int, default=3)
    args = parser.parse_args()
    if args.timeout <= 0 or args.max_retries < 1:
        parser.error("--timeout must be positive and --max-retries at least 1")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", args.gene) or \
            not re.fullmatch(r"[A-Za-z0-9_.-]+", args.transcript):
        parser.error("invalid gene or transcript")
    try:
        variant = parse_variant(args.variant)
        lookup = fetch_lookup(variant, args.timeout, args.max_retries)
        write_outputs(args.output_dir, variant, args.gene, args.transcript, lookup)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Online VEP lookup failed: {exc}", file=sys.stderr)
        return 1
    print(f"Online VEP result saved: {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
