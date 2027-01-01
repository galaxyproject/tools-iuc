#!/usr/bin/env python
"""Download a decoupler prior knowledge network and register it in Galaxy."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import decoupler as dc

DATA_TABLE = "decoupler_networks"
DIGEST_LENGTH = 12
REQUIRED_COLUMNS = ["source", "target", "weight"]
NETWORKS = {
    "progeny": ("PROGENy", dc.op.progeny),
    "collectri": ("CollecTRI", dc.op.collectri),
}


def fetch_network(network, organism):
    """Return the network as a table with a reproducible row order."""
    _, download = NETWORKS[network]
    net = download(organism=organism)

    missing = [col for col in REQUIRED_COLUMNS if col not in net.columns]
    if missing:
        raise ValueError(f"{network} ({organism}) has no column(s) {missing}")
    if net.empty:
        raise ValueError(f"{network} ({organism}) is empty")
    return net.sort_values(["source", "target"]).reset_index(drop=True)


def build_entry(network, organism, content):
    """Describe the network; the identifier depends only on its content.

    The sources have no common release number (OmniPath and the HCOP orthologs
    are updated in place), so a changed network has to get a new identifier.
    """
    digest = hashlib.sha256(content).hexdigest()[:DIGEST_LENGTH]
    value = f"{network}_{organism}_{digest}"
    return {
        "value": value,
        "name": f"{NETWORKS[network][0]} {organism} ({digest})",
        "network": network,
        "organism": organism,
        "path": f"{value}.tsv",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--network", required=True, choices=sorted(NETWORKS))
    parser.add_argument("--organism", required=True, choices=["human", "mouse", "rat"])
    parser.add_argument("--out", required=True, help="Data manager JSON file")
    args = parser.parse_args()

    with open(args.out) as handle:
        params = json.load(handle)
    target_directory = Path(params["output_data"][0]["extra_files_path"])
    target_directory.mkdir(parents=True, exist_ok=True)

    net = fetch_network(args.network, args.organism)
    content = net.to_csv(sep="\t", index=False, lineterminator="\n").encode()
    entry = build_entry(args.network, args.organism, content)
    (target_directory / entry["path"]).write_bytes(content)
    print(f"{entry['name']}: {len(net)} interactions", file=sys.stderr)

    with open(args.out, "w") as handle:
        json.dump({"data_tables": {DATA_TABLE: [entry]}}, handle, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
