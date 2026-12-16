#!/usr/bin/env python
"""Fetch PTM data for a UniProt accession from the Scop3P REST API (v1) for Galaxy."""

import argparse
import datetime
import json
import sys
import urllib.parse
import urllib.request

__version__ = "2.0.0"  # Must match @TOOL_VERSION@

API_BASE_URL = "https://iomics.ugent.be/scop3p/api/v1/proteins"
API_PROTEIN_URL = "https://iomics.ugent.be/scop3p/api/v1/proteins/accession"
REQUEST_TIMEOUT = 60
NULL_VALUE = "None"

PROTEIN_FIELDS = (
    "accession",
    "uniprot_id",
    "protein_name",
    "length",
    "organism_name",
    "taxon_id",
)

MODIFICATIONS_COLUMNS = (
    "uniprot_position",
    "modification_name",
    "modified_residue",
    "uniprot_residue_annotation",
    "evidence_code",
    "evidence_terms",
    "source",
    "pubmed",
    "singly_phosphorylated",
    "best_probability",
    "number_of_projects",
    "best_project",
    "best_peptide",
    "usi",
)
MODIFICATIONS_SORT_KEY = (
    "uniprot_position",
    "modification_name",
    "modified_residue",
)

PEPTIDES_COLUMNS = (
    "peptide_sequence",
    "peptide_start",
    "peptide_end",
    "peptide_modification_position",
    "uniprot_position",
    "score",
    "modifications_str",
    "site_probabilities",
    "singly_phosphorylated",
    "project_id",
    "project_title",
    "disease",
    "usi",
)
PEPTIDES_SORT_KEY = (
    "peptide_sequence",
    "peptide_start",
    "peptide_end",
    "peptide_modification_position",
    "uniprot_position",
    "score",
    "project_id",
    "usi",
)

STRUCTURE_FIELDS = (
    "pdb_id",
    "resolution",
    "method",
    "preferred_assembly_name",
    "preferred_assembly_form",
    "pdb_observed_ptm_residues",
)
STRUCTURE_MODIFICATION_FIELDS = (
    "uniprot_position",
    "residue",
    "secondary_structure",
    "chain_id",
    "pdb_position",
    "accessible_surface_area",
    "relative_solvant_accessibility",
)
STRUCTURES_COLUMNS = STRUCTURE_FIELDS + STRUCTURE_MODIFICATION_FIELDS
STRUCTURES_SORT_KEY = ("pdb_id", "chain_id", "uniprot_position", "pdb_position")

MUTATIONS_COLUMNS = (
    "mutation_position",
    "wild_type",
    "mutated_type",
    "clinical_significance_type",
    "clinical_significance_source",
    "consequence_type",
    "evidence_code",
    "evidence_terms",
    "pubmed",
)
MUTATIONS_SORT_KEY = (
    "mutation_position",
    "wild_type",
    "mutated_type",
    "clinical_significance_type",
    "consequence_type",
)


def fetch_json(url):
    """Return the decoded JSON response of a Scop3P API endpoint."""
    request = urllib.request.Request(url, headers={"Accept": "application/json"})
    try:
        with urllib.request.urlopen(request, timeout=REQUEST_TIMEOUT) as response:
            return json.load(response)
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", "replace").strip()
        raise RuntimeError(f"{url} returned HTTP {exc.code}: {detail}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"cannot reach {url}: {exc.reason}") from exc
    except json.JSONDecodeError as exc:
        raise RuntimeError(f"{url} did not return JSON: {exc}") from exc


def select_columns(rows, columns):
    """Keep the requested columns of every record."""
    return [{column: row.get(column) for column in columns} for row in rows]


def flatten_structures(payload):
    """Flatten structures with their mapped residues into one row per residue."""
    rows = []
    for entry in payload:
        structure = entry.get("structure") or {}
        for modification in entry.get("modifications") or []:
            row = {field: structure.get(field) for field in STRUCTURE_FIELDS}
            row.update({field: modification.get(field) for field in STRUCTURE_MODIFICATION_FIELDS})
            rows.append(row)
    return rows


def sort_value(value):
    """Build a sort key that orders None first and is stable across types."""
    if value is None:
        return (0, 0)
    if isinstance(value, bool):
        return (1, int(value))
    if isinstance(value, (int, float)):
        return (2, value)
    return (3, str(value))


def sort_rows(rows, sort_key):
    """Sort rows deterministically by the given columns."""
    return sorted(rows, key=lambda row: tuple(sort_value(row.get(column)) for column in sort_key))


def tsv_value(value):
    """Render a value for a tab-separated cell, keeping one row per line."""
    if value is None:
        return NULL_VALUE
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value).replace("\t", " ").replace("\r", " ").replace("\n", " ")


def write_tsv(rows, columns, path):
    """Write rows without a header row, matching the previous wrapper output."""
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for row in rows:
            handle.write("\t".join(tsv_value(row.get(column)) for column in columns))
            handle.write("\n")


def write_dataset(accession, dataset, columns, sort_key, output_path, log):
    """Fetch one dataset, write its table and record it in the provenance log."""
    url = f"{API_BASE_URL}/{urllib.parse.quote(accession, safe='')}/{dataset}"
    payload = fetch_json(url)
    if dataset == "structures-modifications":
        rows = flatten_structures(payload)
    else:
        rows = select_columns(payload, columns)
    rows = sort_rows(rows, sort_key)
    write_tsv(rows, columns, output_path)
    log["datasets"][dataset] = {"url": url, "rows": len(rows), "tsv": output_path}


def parse_args(argv=None):
    """Parse the command line arguments."""
    parser = argparse.ArgumentParser(
        description="Fetch PTM sites, peptides, structures and mutations from the Scop3P REST API."
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("--accession", required=True, help="UniProtKB accession number")
    parser.add_argument("--modifications", required=True, help="Output table of PTM sites")
    parser.add_argument("--peptides", help="Output table of phospho-peptides")
    parser.add_argument("--structures", help="Output table of structure-mapped residues")
    parser.add_argument("--mutations", help="Output table of sequence variants")
    parser.add_argument("--log-file", help="Output JSON log file")
    return parser.parse_args(argv)


def main(argv=None):
    """Fetch the requested datasets and write them as tab-separated tables."""
    args = parse_args(argv)
    accession = args.accession.strip()
    if not accession or "/" in accession:
        print(f"Invalid UniProtKB accession: {args.accession}", file=sys.stderr)
        return 1

    log = {
        "record_type": "scop3p_log",
        "created_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "accession": accession,
        "api_base_url": API_BASE_URL,
        "datasets": {},
    }
    try:
        protein = fetch_json(f"{API_PROTEIN_URL}/{urllib.parse.quote(accession, safe='')}")
        log["protein"] = {field: protein.get(field) for field in PROTEIN_FIELDS}
        write_dataset(
            accession,
            "modifications",
            MODIFICATIONS_COLUMNS,
            MODIFICATIONS_SORT_KEY,
            args.modifications,
            log,
        )
        if args.peptides:
            write_dataset(
                accession,
                "peptides",
                PEPTIDES_COLUMNS,
                PEPTIDES_SORT_KEY,
                args.peptides,
                log,
            )
        if args.structures:
            write_dataset(
                accession,
                "structures-modifications",
                STRUCTURES_COLUMNS,
                STRUCTURES_SORT_KEY,
                args.structures,
                log,
            )
        if args.mutations:
            write_dataset(
                accession,
                "mutations",
                MUTATIONS_COLUMNS,
                MUTATIONS_SORT_KEY,
                args.mutations,
                log,
            )
    except Exception as exc:
        print(f"Error fetching data: {exc}", file=sys.stderr)
        return 1

    if args.log_file:
        log["outputs"] = {dataset: entry["tsv"] for dataset, entry in log["datasets"].items()}
        log["log_file"] = args.log_file
        with open(args.log_file, "w", encoding="utf-8") as handle:
            json.dump(log, handle, indent=2, sort_keys=True)
            handle.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
