#!/usr/bin/env python
"""Write the busco_database data manager JSON for a downloaded set of BUSCO datasets.

BUSCO names a dataset after the lineage and the OrthoDB release that it was
built from (``<lineage>_odb<X>``), but that name is not immutable: BUSCO
re-releases datasets under the same name and only bumps ``creation_date``
(and ``dataset_version``) in the dataset's ``dataset.cfg``.  That is exactly
the field BUSCO's own download manager compares against ``file_versions.tsv``
to decide whether an installed copy is up to date, and it keeps the previous
copy as ``<dataset>.old``.  The data table value therefore has to carry the
revision:

    <scope>_odb<X>_<released>_<digest>

``<released>`` is the ``creation_date`` of the installed datasets -- a single
date, or ``<first>_<last>`` when the set spans several releases -- and
``<digest>`` hashes the name and revision fields of every installed dataset, so
that two installs of identical upstream data share one value and every
re-release gets a new one.  The local download date is deliberately not part
of the value.
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import sys

# lineage parameter value -> (scope in the data table value, label in the name)
SCOPES = {
    "": ("all", "All lineages"),
    "prokaryota_": ("prokaryota", "Prokaryota"),
    "eukaryota_": ("eukaryota", "Eukaryota"),
    "virus": ("virus", "Virus"),
}

# <lineage>_odb<X>, the name of a lineage dataset directory
ODB_VERSION_RE = re.compile(r"_odb(\d+(?:\.\d+)*)$")
# <kind>.<domain>_odb<X>.<date>.<ext>, the name BUSCO gives a downloaded placement file
PLACEMENT_VERSION_RE = re.compile(r"_odb(\d+(?:\.\d+)?)\.\d{4}-\d{2}-\d{2}\.")


def prune(path, datasets_version):
    """Remove the downloaded datasets and placement files of other OrthoDB groups.

    BUSCO selects the files of a set with a substring test, so
    'all_prokaryota_odb12' also downloads the odb12.2 lineages and placement
    files. They are not part of the requested set and must not enter its
    identity.
    """
    lineages_dir = os.path.join(path, "lineages")
    if os.path.isdir(lineages_dir):
        for entry in os.listdir(lineages_dir):
            match = ODB_VERSION_RE.search(entry)
            entry_path = os.path.join(lineages_dir, entry)
            if os.path.isdir(entry_path) and (not match or "odb" + match.group(1) != datasets_version):
                shutil.rmtree(entry_path)
    placement_dir = os.path.join(path, "placement_files")
    if os.path.isdir(placement_dir):
        for name in os.listdir(placement_dir):
            match = PLACEMENT_VERSION_RE.search(name)
            if match and "odb" + match.group(1) != datasets_version:
                os.remove(os.path.join(placement_dir, name))


def read_dataset_cfg(path):
    """Return the key/value pairs of a BUSCO dataset.cfg file."""
    meta = {}
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            meta[key.strip()] = value.strip()
    return meta


def collect(lineages_dir):
    """Return the revision records of the datasets in a BUSCO lineages directory.

    Each record is (dataset name, creation date, OrthoDB version, dataset
    version); unknown fields are '-'.
    """
    if not os.path.isdir(lineages_dir):
        return []
    datasets = []
    for entry in sorted(os.listdir(lineages_dir)):
        cfg_path = os.path.join(lineages_dir, entry, "dataset.cfg")
        if not os.path.isfile(cfg_path):
            continue
        meta = read_dataset_cfg(cfg_path)
        datasets.append(
            (
                entry,
                meta.get("creation_date", "-"),
                meta.get("OrthoDB_version", "-"),
                meta.get("dataset_version", "-"),
            )
        )
    return datasets


def placement_file_digests(path):
    """Return the content digests of the placement files of a download directory.

    BUSCO ships the files needed for ``--auto-lineage`` (taxonomy mappings,
    trees, supermatrices) separately from the lineage datasets, in their own
    release cycle, so they carry their own dates and are not covered by the
    dataset metadata. They are small, so hash their contents. The
    ``information/`` lists (read by ``busco --list-datasets`` only) are not
    part of the identity.
    """
    placement_dir = os.path.join(path, "placement_files")
    if not os.path.isdir(placement_dir):
        return []
    digests = []
    for name in sorted(os.listdir(placement_dir)):
        placement_file = os.path.join(placement_dir, name)
        if not os.path.isfile(placement_file):
            continue
        file_digest = hashlib.sha256()
        with open(placement_file, "rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                file_digest.update(chunk)
        digests.append(file_digest.hexdigest())
    return digests


def revision_digest(datasets, path):
    """Return a short digest over the revision of everything that was installed."""
    digest = hashlib.sha256()
    for record in sorted(datasets):
        digest.update("\t".join(record).encode("utf-8"))
        digest.update(b"\n")
    digest.update(b"placement_files\n")
    for placement_digest in placement_file_digests(path):
        digest.update(placement_digest.encode("ascii"))
        digest.update(b"\n")
    return digest.hexdigest()[:8]


def main():
    parser = argparse.ArgumentParser(description="Write the busco_database data manager JSON")
    parser.add_argument("--path", required=True, help="BUSCO download directory (extra_files_path)")
    parser.add_argument("--scope", required=True, help="value of the lineage parameter")
    parser.add_argument(
        "--datasets-version", required=True, help="OrthoDB group of the requested set, e.g. odb12.2"
    )
    parser.add_argument("--version", required=True, help="BUSCO version (data table 'version' column)")
    parser.add_argument("--json", required=True, help="output file for the data manager JSON")
    args = parser.parse_args()

    try:
        scope, label = SCOPES[args.scope]
    except KeyError:
        sys.exit("Unknown lineage selection '%s'" % args.scope)

    prune(args.path, args.datasets_version)
    lineages_dir = os.path.join(args.path, "lineages")
    datasets = collect(lineages_dir)
    if not datasets:
        sys.exit("No %s BUSCO dataset with a dataset.cfg found in %s" % (args.datasets_version, lineages_dir))

    odb_part = args.datasets_version
    odb_label = "OrthoDB %s" % args.datasets_version[len("odb"):]

    dates = sorted({record[1] for record in datasets if record[1] != "-"})
    undated = [record[0] for record in datasets if record[1] == "-"]
    if undated:
        print(
            "WARNING: %d of %d dataset.cfg files have no creation_date, they are "
            "hashed but do not extend the release date: %s%s"
            % (
                len(undated),
                len(datasets),
                ", ".join(undated[:5]),
                " ..." if len(undated) > 5 else "",
            ),
            file=sys.stderr,
        )
    identity = [scope, odb_part]
    if len(dates) == 1:
        identity.append(dates[0])
        name = "%s, %s (released %s)" % (label, odb_label, dates[0])
    elif dates:
        identity.extend([dates[0], dates[-1]])
        name = "%s, %s (released %s to %s)" % (label, odb_label, dates[0], dates[-1])
    else:
        name = "%s, %s" % (label, odb_label)
    digest = revision_digest(datasets, args.path)
    identity.append(digest)
    value = "_".join(identity)
    # the release dates only describe the oldest and the newest dataset, so a
    # dataset revised in between keeps the same dates but changes the digest;
    # repeat the digest in the name to keep two such rows distinguishable
    name = "%s [%s]" % (name, digest)

    payload = {
        "data_tables": {
            "busco_database": [
                {
                    "value": value,
                    "name": name,
                    "version": args.version,
                    "path": args.path,
                }
            ]
        }
    }
    with open(args.json, "w") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("%d datasets in %s -> %s (%s)" % (len(datasets), args.path, value, name))


if __name__ == "__main__":
    main()
