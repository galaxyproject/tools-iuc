#!/usr/bin/env python
"""Download a pre-clustered GROOT ARG database.

groot 1.1.2 (the latest release) builds its download URL from the
``master`` branch of will-rowe/groot.  Upstream renamed the default branch
to ``main``, so ``groot get`` now downloads GitHub's HTML 404 page and
aborts with ``md5sum for downloaded tarball did not match record``.

Download the database tarballs directly from an immutable commit of the
groot repository instead, verify their SHA-256 checksums, and unpack them
into the directory layout expected by the data manager.
"""

import argparse
import hashlib
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request

# Last commit touching db/clustered-ARG-databases/1.1 in will-rowe/groot.
GROOT_COMMIT = "1fe7173d554fdc0346d3da357658aeefa8e44e37"
BASE_URL = (
    "https://raw.githubusercontent.com/will-rowe/groot/"
    + GROOT_COMMIT
    + "/db/clustered-ARG-databases/1.1/"
)

CHECKSUMS = {
    ("arg-annot", "90"): (
        "52141cd91a9cfd5d703954e7a304e49fac06a177fdc978803486211d88002201"
    ),
    ("resfinder", "90"): (
        "679619bbcd02e63f7903259d36f63b438e8697de9cadd621dd496af6ff821881"
    ),
    ("card", "90"): (
        "0ec853d6661793bf5aa3ad2f98f6c80d4c035144284f69d0e1cc326f6799ae80"
    ),
    ("groot-db", "90"): (
        "293896437f5780a1359a397b60d9001821914553ff55c85ebf043a0d53f20642"
    ),
    ("groot-core-db", "90"): (
        "9b82db2eee89d2889bdf6e2cb2f59809fd6043cb26802c5aa72695b9327a7f6a"
    ),
}


def download(url, destination, expected_sha256):
    print("downloading %s" % url, file=sys.stderr)
    digest = hashlib.sha256()
    with urllib.request.urlopen(url, timeout=120) as response, open(
        destination, "wb"
    ) as out_file:
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            out_file.write(chunk)
            digest.update(chunk)
    actual = digest.hexdigest()
    if actual != expected_sha256:
        raise ValueError(
            "checksum mismatch for %s: expected %s, got %s"
            % (url, expected_sha256, actual)
        )


def extract_tarball(tarball, destination, expected_top):
    prefix = expected_top + "/"
    with tarfile.open(tarball, "r:") as archive:
        for member in archive.getmembers():
            name = member.name
            if os.path.isabs(name) or ".." in name.split("/"):
                raise ValueError("unsafe path in tarball: %s" % name)
            if name != expected_top and not name.startswith(prefix):
                raise ValueError(
                    "unexpected top-level entry %s (expected %s)" % (name, expected_top)
                )
            if member.issym() or member.islnk() or member.isdev():
                raise ValueError("unsupported entry type in tarball: %s" % name)
        archive.extractall(destination, filter="data")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--database", required=True)
    parser.add_argument("--identity", required=True)
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()

    checksum = CHECKSUMS.get((args.database, args.identity))
    if checksum is None:
        sys.exit(
            "unsupported database/identity combination: %s/%s"
            % (args.database, args.identity)
        )

    db_name = "%s.%s" % (args.database, args.identity)
    filename = db_name + ".tar"
    url = BASE_URL + filename
    target = os.path.join(args.outdir, db_name)

    with tempfile.TemporaryDirectory(dir=args.outdir) as tmpdir:
        tarball = os.path.join(tmpdir, filename)
        download(url, tarball, checksum)
        print("unpacking...", file=sys.stderr)
        extract_tarball(tarball, tmpdir, db_name)
        shutil.move(os.path.join(tmpdir, db_name), target)

    print("database saved to: %s" % target)


if __name__ == "__main__":
    main()
