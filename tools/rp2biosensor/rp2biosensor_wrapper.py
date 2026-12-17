#!/usr/bin/env python
"""Run rp2biosensor against an immutable, verified rr_cache download.

rp2biosensor 3.2.1 pulls in rr_cache 2.0.0, whose packaged cache.json
downloads every cache file from

    https://gitlab.com/breakthewall/rrCache-data/-/raw/master/<file>.json.gz

and verifies nothing after downloading.  Upstream moved the data into
versioned sub-directories (cache/mnx_3.1/, cache/mnx_4.4/) and regenerated
it, so the packaged URLs now return an HTML 404 page and loading the cache
dies with

    gzip.BadGzipFile: Not a gzipped file (b'<')

The URL is baked into rr_cache's packaged data/cache.json, with no command
line or environment override.  Point it at an immutable commit instead of
a branch: ``master`` is mutable, and its last change silently broke this
tool.

Pin the "relocate" commit, the last state of rrCache-data before the
2025-07-30 "update caches" regeneration.  The files there are byte-identical
to what rr_cache 2.0.0 packaged, so the packaged file names and
fingerprints stay valid and the output is unchanged.

A fingerprint alone would not be enough: rr_cache 2.0.0 uses it only to
decide whether a file already in the cache directory can be reused, and it
never checks a file right after downloading it -- it then parses whatever
came back.  So replace the download step with one that, after the regular
download, rejects any file whose sha512 does not match the packaged
fingerprint before rr_cache parses it.
"""

import hashlib
import os.path
import sys

from rr_cache.rr_cache import rrCache
from rp2biosensor.RP2Objects import Transformation
from rp2biosensor.__main__ import main

# "relocate" commit of rrCache-data, before the caches were regenerated
CACHE_URL = (
    "https://gitlab.com/breakthewall/rrCache-data/-/raw/"
    "ee440d7dfe0e50e3bd24671e9d7c074cf62ad0af/cache/mnx_3.1/"
)

# Attributes rp2biosensor and rxn_rebuild actually request from rr_cache.
# rr_cache(cache_dir=...) otherwise downloads all eleven packaged cache
# files, which is unnecessary and trips GitLab's unauthenticated raw-file
# rate limit.
PINNED_ATTRS = ["rr_reactions", "template_reactions", "cid_strc"]

# name-mangled class attribute holding the parsed data/cache.json
CACHE = rrCache.__dict__["_rrCache__cache"]

# static method doing the unverified downloads; called as
# rrCache._check_or_download_cache_to_disk(cache_dir, attrs, logger)
# by rrCache.load(). __func__ because a staticmethod object is not
# callable before Python 3.10
_CHECK_OR_DOWNLOAD = rrCache.__dict__["_check_or_download_cache_to_disk"].__func__


def pin_cache_source():
    """Redirect the requested cache files to the immutable commit."""
    for attr in PINNED_ATTRS:
        CACHE[attr]["file"]["url"] = CACHE_URL
    print(
        "rr_cache: using pinned %s for %s"
        % (CACHE_URL, ", ".join(PINNED_ATTRS)),
        file=sys.stderr,
    )


def check_download(cache_dir, attributes_list, logger=None):
    """Run the regular download step, then verify what is on disk.

    rr_cache 2.0.0 checks the fingerprint only against a pre-existing file,
    to decide whether to re-download, never against a fresh download. Verify
    the sha512 of every cache file here and abort before rr_cache parses a
    corrupt or tampered file.
    """
    _CHECK_OR_DOWNLOAD(cache_dir, attributes_list, logger)
    for attr in attributes_list:
        if attr not in PINNED_ATTRS:
            sys.exit("rr_cache: unpinned cache attribute requested: %s" % attr)
        file_spec = CACHE[attr]["file"]
        path = os.path.join(cache_dir, file_spec["name"])
        digest = hashlib.sha512()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                digest.update(chunk)
        downloaded = digest.hexdigest()
        if downloaded != file_spec["fingerprint"]:
            sys.exit(
                "rr_cache: %s does not match the pinned fingerprint.\n"
                "expected: %s\ngot:      %s\nurl:      %s"
                % (
                    path,
                    file_spec["fingerprint"],
                    downloaded,
                    file_spec["url"] + file_spec["name"],
                )
            )


def restrict_cache_attrs():
    """Only load the cache files rp2biosensor and rxn_rebuild use."""

    def set_cache(cls, cache_dir):
        cls.cache = rrCache(attrs=PINNED_ATTRS, cache_dir=cache_dir)

    Transformation.set_cache = classmethod(set_cache)


def main_wrapper():
    pin_cache_source()
    rrCache._check_or_download_cache_to_disk = check_download
    restrict_cache_attrs()
    main()


if __name__ == "__main__":
    main_wrapper()
