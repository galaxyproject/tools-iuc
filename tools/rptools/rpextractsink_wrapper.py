#!/usr/bin/env python
"""Run rpextractsink against a pinned, integrity-checked rr_cache download.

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
The fingerprint is updated to the sha512 of the file at that commit, so
rr_cache's own check rejects anything else instead of parsing it.

Only `cid_strc` is listed because rpextractsink requests only that attribute
(rrCache(attrs=['cid_strc'])). If a future rptools asks for more, extend this
map or - better - move the wrapper to rptools >= 6, whose rr_cache >= 3.1
already downloads from the versioned directories, and delete this shim.
"""

import sys

CACHE_URL = "https://gitlab.com/breakthewall/rrCache-data/-/raw/dacc0bd8af0e3bd16f17348de27519bdbc20caa7/cache/mnx_3.1/"
# attribute -> (file name, sha512 at that commit)
CACHE_FILES = {
    "cid_strc": (
        "cid_strc.json.gz",
        "ecd2111d08694cc64702991774722ecb110f82cb310969ae5c4844fd8d2a3934"
        "0084eeca7d6e409b718594ec998d19f63c2129657bb8299a2799d321750dfc91",
    ),
}


def pin_cache_source():
    from rr_cache.rr_cache import rrCache

    # name-mangled class attribute holding the parsed data/cache.json
    cache = rrCache.__dict__["_rrCache__cache"]
    for attr, (name, fingerprint) in CACHE_FILES.items():
        file_spec = cache[attr]["file"]
        file_spec["url"] = CACHE_URL
        file_spec["name"] = name
        file_spec["fingerprint"] = fingerprint
    print(
        "rr_cache: using pinned {} for {}".format(
            CACHE_URL, ", ".join(name for name, _ in CACHE_FILES.values())
        ),
        file=sys.stderr,
    )


def main():
    pin_cache_source()
    from rptools.rpextractsink.__main__ import _cli

    _cli()


if __name__ == "__main__":
    main()
