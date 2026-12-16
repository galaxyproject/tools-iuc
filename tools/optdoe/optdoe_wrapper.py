#!/usr/bin/env python
"""Run doebase with a local SBOL source and safe SynBioHub fallbacks.

doebase 2.0.2 has two problems that make jobs depend on external services
and fail when those services change:

* ``PartShop.pull()`` is called for every part in the reference parts file.
  SynBioHub now requires authentication for public IGEM parts, so the pull
  raises and doebase builds a fallback: a ``ComponentDefinition`` with the
  right identity that is *not* added to the document.  The later construct
  assembly then looks up the part URI and crashes with ``Object ... not
  found``.
* The ``--sbol_file`` SBOL source is only read inside the gene definition
  pass, but its part components are useful as a local, offline source of
  the reference parts as well.

This wrapper addresses both without modifying the installed package: pulls
that are already satisfied by the ``--sbol_file`` document are skipped
(doebase copies that document into the output later), and a failed remote
pull falls back to a placeholder component with the requested identity
instead of an unadded component.  It also restores the ``pd.isnan`` alias
that doebase uses to read an optional ``Sequence`` column, since pandas
1.x only provides ``pd.isna``.
"""

import sys

import pandas as pd
from sbol2 import ComponentDefinition, Document, PartShop, SBOLError, SBOLErrorCode

_ORIGINAL_PULL = PartShop.pull


def _sbol_file_from_argv(argv):
    try:
        index = argv.index("--sbol_file")
    except ValueError:
        return None
    if index + 1 >= len(argv):
        return None
    return argv[index + 1]


def _placeholder_component(uri, doc):
    display_id = uri.rstrip("/").rsplit("/", 1)[-1] or "part"
    component = ComponentDefinition(display_id)
    component.identity = uri
    doc.addComponentDefinition(component)
    return component


def _install_pull(local_doc):
    def pull(self, uris, doc, recursive=True):
        if isinstance(uris, str):
            uri_list = [uris]
        else:
            uri_list = uris
        for uri in uri_list:
            if uri in doc.componentDefinitions:
                continue
            if local_doc is not None and uri in local_doc.componentDefinitions:
                # doebase copies the local SBOL document into the output
                # document while defining the genes, so nothing to fetch.
                continue
            try:
                _ORIGINAL_PULL(self, uri, doc, recursive)
            except Exception:
                if isinstance(uri, str) and uri.startswith(
                    ("http://", "https://")
                ):
                    _placeholder_component(uri, doc)
                else:
                    raise SBOLError(
                        SBOLErrorCode.SBOL_ERROR_NOT_FOUND,
                        "Could not retrieve %s from SynBioHub" % (uri,),
                    )

    PartShop.pull = pull


def main():
    sbol_file = _sbol_file_from_argv(sys.argv)
    local_doc = None
    if sbol_file:
        local_doc = Document()
        local_doc.read(sbol_file)
        print(
            "optdoe wrapper: using local SBOL %s for parts and genes"
            % sbol_file,
            file=sys.stderr,
        )

    if not hasattr(pd, "isnan"):
        pd.isnan = pd.isna

    _install_pull(local_doc)

    from doebase.__main__ import entry_point

    entry_point()


if __name__ == "__main__":
    main()
