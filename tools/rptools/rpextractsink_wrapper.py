#!/usr/bin/env python
"""Run rpextractsink against an immutable, verified rr_cache download.

rr_cache 2.0.1, which comes with rptools 5.13.1, downloads its cache files
from https://gitlab.com/breakthewall/rrCache-data/-/raw/master/<file>.json.gz
and verifies nothing after the download. Upstream moved the data into
versioned sub-directories (cache/mnx_3.1/, cache/mnx_4.4/) and regenerated
it, so the packaged URLs now return an HTML 404 page and loading the cache
dies with

    gzip.BadGzipFile: Not a gzipped file (b'<')

The URL is baked into rr_cache's packaged data/cache.json, with no command
line or environment override. Point it at an immutable commit instead of a
branch: `master` is mutable, and its last change silently broke this tool.

Pin the "relocate" commit, the last state of rrCache-data before the
2025-07-30 "update caches" regeneration. The files there are byte-identical
to what rr_cache 2.0.1 packaged, so the packaged file names and fingerprints
stay valid and the sink output is unchanged from 5.13.1+galaxy0. (Later
commits serve a regenerated file whose InChI strings differ for four
compounds; that is why the commit, and not the branch, is referenced.)

A fingerprint alone would not be enough: rr_cache 2.0.1 uses it only to
decide whether a file already in the cache directory can be reused, and it
never checks a file right after downloading it -- it then parses whatever
came back. So replace the download step with one that, after the regular
download, rejects any file whose sha512 does not match the packaged
fingerprint before rr_cache parses it.

Only `cid_strc` is pinned because rpextractsink requests only that attribute
(rrCache(attrs=['cid_strc'])). If a future rptools asks for more, extend this
list or - better - move the wrapper to rptools >= 6, whose rr_cache >= 3.1
already downloads from the versioned directories, and delete this shim.
"""

import hashlib
import os.path
import sys

from rptools.rpextractsink.__main__ import _cli
from rr_cache.rr_cache import rrCache

# "relocate" commit of rrCache-data, before the caches were regenerated
CACHE_URL = (
    "https://gitlab.com/breakthewall/rrCache-data/-/raw/"
    "ee440d7dfe0e50e3bd24671e9d7c074cf62ad0af/cache/mnx_3.1/"
)

# attributes rpextractsink requests and whose download is pinned + verified
PINNED_ATTRS = ["cid_strc"]

# name-mangled class attribute holding the parsed data/cache.json
CACHE = rrCache.__dict__["_rrCache__cache"]

# static method doing the unverified downloads; called as
# rrCache._check_or_download_cache_to_disk(cache_dir, attrs, logger)
# by rrCache.load(). __func__ because a staticmethod object is not
# callable before Python 3.10
_CHECK_OR_DOWNLOAD = rrCache.__dict__["_check_or_download_cache_to_disk"].__func__


def pin_cache_source():
    """Redirect the pinned attributes to the immutable commit.

    The packaged file names and fingerprints are kept: the files at the
    pinned commit are the ones they were computed from.
    """
    for attr in PINNED_ATTRS:
        CACHE[attr]["file"]["url"] = CACHE_URL
    print(
        "rr_cache: using pinned {} for {}".format(
            CACHE_URL,
            ", ".join(CACHE[attr]["file"]["name"] for attr in PINNED_ATTRS),
        ),
        file=sys.stderr,
    )


def check_download(cache_dir, attributes_list, logger=None):
    """Run the regular download step, then verify what is on disk.

    rr_cache 2.0.1 checks the fingerprint only against a pre-existing file,
    to decide whether to re-download, never against a fresh download. Verify
    the sha512 of every pinned attribute's file here and abort before
    rr_cache parses a corrupt or tampered file.
    """
    _CHECK_OR_DOWNLOAD(cache_dir, attributes_list, logger)
    for attr in attributes_list:
        if attr not in PINNED_ATTRS:
            continue
        file_spec = CACHE[attr]["file"]
        path = os.path.join(cache_dir, file_spec["name"])
        digest = hashlib.sha512()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                digest.update(chunk)
        downloaded = digest.hexdigest()
        if downloaded != file_spec["fingerprint"]:
            sys.exit(
                "rr_cache: {} does not match the pinned fingerprint.\n"
                "expected: {}\ngot:      {}\nurl:      {}".format(
                    path,
                    file_spec["fingerprint"],
                    downloaded,
                    file_spec["url"] + file_spec["name"],
                )
            )


def main():
    pin_cache_source()
    rrCache._check_or_download_cache_to_disk = check_download
    _cli()


if __name__ == "__main__":
    main()
