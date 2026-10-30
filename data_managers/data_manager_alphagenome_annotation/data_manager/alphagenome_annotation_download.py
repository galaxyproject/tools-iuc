#!/usr/bin/env python
"""Download AlphaGenome annotation data and register it in a data table.

To run the model locally, alphagenome_research needs GENCODE gene, splice-site
and polyadenylation annotations and variant score calibration, preprocessed
into the formats it reads. Its default_organism_settings() fetches these from
Google DeepMind's public bucket. This data manager mirrors the files for one
organism, keeping the bucket's directory layout, so the AlphaGenome tools can
derive local paths from those same defaults.

The genome itself is not downloaded: the tools use Galaxy's own indexed hg38
or mm10 (fasta_indexes), whose primary chromosomes match DeepMind's GENCODE
FASTA.

Model weights are not downloaded here. The AlphaGenome model terms do not allow
them to be shared, so each user uploads their own.
"""

import argparse
import base64
import hashlib
import json
import os
import sys
from urllib.request import urlopen

BASE_URL = "https://storage.googleapis.com/alphagenome/"

# Files per organism, relative to the bucket root, with the md5 the bucket
# reports for them (x-goog-hash, base64). Pinning the checksums means a changed
# upstream file fails the install instead of landing under an existing value.
REFERENCES = {
    "hg38_gencode_v46": {
        "dbkey": "hg38",
        "name": "Human (hg38, GENCODE v46)",
        "organism": "human",
        "files": {
            "reference/gencode/hg38/gencode.v46.annotation.gtf.gz.feather": "JQZ/Vl9+1uJJtCR+mOzGjw==",
            "reference/gencode/hg38/gencode.v46.splice_sites_starts.feather": "sG2rKm2NxB9ZnGl6QK9Odg==",
            "reference/gencode/hg38/gencode.v46.splice_sites_ends.feather": "6DKlD+3T37OQ6gnyaDlCsQ==",
            "reference/exon/hg38/polyadb_human_v3_exon3_contiguous_gtfv46.feather": "dx97WD4dKs0+vUsB+r9Y2Q==",
            "data/hg38/calibration_scores.pb": "2xx5heJmb54UB623BxXW0Q==",
        },
    },
    "mm10_gencode_vM23": {
        "dbkey": "mm10",
        "name": "Mouse (mm10, GENCODE vM23)",
        "organism": "mouse",
        "files": {
            "reference/gencode/mm10/gencode.vM23.annotation.gtf.gz.feather": "cYsf6PaPrQAMDGsEudNoYA==",
            "reference/gencode/mm10/gencode.vM23.splice_sites_starts.feather": "2OO1Ea26NZFWBbr+KQc7sQ==",
            "reference/gencode/mm10/gencode.vM23.splice_sites_ends.feather": "m8yk9wx+hQlvBWAblRJ3/w==",
        },
    },
}

# The smallest real file, so tests exercise download, checksum and
# registration without fetching the 300 MB gene annotation.
TEST_FILE = "reference/exon/hg38/polyadb_human_v3_exon3_contiguous_gtfv46.feather"
CHUNK = 2 ** 20
ATTEMPTS = 3
TIMEOUT = 60


def fetch(url, dest):
    """Stream url to dest and return the base64 md5 of what was written."""
    md5 = hashlib.md5()
    with urlopen(url, timeout=TIMEOUT) as src, open(dest, "wb") as dst:
        while True:
            chunk = src.read(CHUNK)
            if not chunk:
                break
            md5.update(chunk)
            dst.write(chunk)
    return base64.b64encode(md5.digest()).decode()


def download(relpath, expected_md5, target_directory):
    dest = os.path.join(target_directory, relpath)
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    # A download of a few hundred MB can drop mid-stream, either with a
    # connection error or by ending early, which only the checksum catches,
    # so retry both before giving up.
    for attempt in range(1, ATTEMPTS + 1):
        try:
            actual = fetch(BASE_URL + relpath, dest)
        except OSError as e:
            sys.stderr.write(f"Download of {relpath} failed (attempt {attempt}/{ATTEMPTS}): {e}\n")
            continue
        if actual == expected_md5:
            sys.stderr.write(f"Downloaded {relpath}\n")
            return
        sys.stderr.write(f"Checksum mismatch for {relpath} (attempt {attempt}/{ATTEMPTS}): "
                         f"expected md5 {expected_md5}, got {actual}\n")
    sys.exit(f"Could not download {relpath} intact after {ATTEMPTS} attempts")


def main(reference, test, out_file):
    ref = REFERENCES[reference]
    with open(out_file) as fh:
        params = json.load(fh)
    target_directory = params["output_data"][0]["extra_files_path"]
    os.makedirs(target_directory)

    files = ref["files"]
    if test:
        files = {TEST_FILE: REFERENCES["hg38_gencode_v46"]["files"][TEST_FILE]}
    for relpath, expected_md5 in files.items():
        download(relpath, expected_md5, target_directory)

    entry = {
        "value": reference,
        "dbkey": ref["dbkey"],
        "name": ref["name"],
        "organism": ref["organism"],
        "path": target_directory,
    }
    with open(out_file, "w") as fh:
        json.dump({"data_tables": {"alphagenome_annotation": [entry]}}, fh, sort_keys=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True, choices=sorted(REFERENCES))
    parser.add_argument("--out_file", required=True, help="JSON output file")
    parser.add_argument("--test", action="store_true", help="download only one small file for testing")
    args = parser.parse_args()
    main(args.reference, args.test, args.out_file)
