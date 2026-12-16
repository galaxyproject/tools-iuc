#!/usr/bin/env python
"""Run DiffDock inference after clamping its hard-coded RLIMIT_NOFILE raise.

DiffDock's inference.py calls resource.setrlimit(RLIMIT_NOFILE, (64000, hard))
before parsing arguments.  In containers whose hard open-file limit is lower
than 64000 (e.g. Galaxy/Apptainer jobs), that raises ValueError before any work
starts.  Clamp the requested soft limit to the process's hard limit so the same
inference entry point can run inside the container, then forward the CLI args.
"""

import os
import resource
import sys

sys.path.insert(0, os.getcwd())

_real_setrlimit = resource.setrlimit


def _safe_setrlimit(resource_id, limits):
    soft, hard = limits
    _current_soft, current_hard = resource.getrlimit(resource_id)
    if hard == resource.RLIM_INFINITY or hard > current_hard:
        hard = current_hard
    if soft == resource.RLIM_INFINITY or soft > hard:
        soft = hard
    return _real_setrlimit(resource_id, (soft, hard))


resource.setrlimit = _safe_setrlimit

from inference import get_parser, main  # noqa: E402

args = get_parser().parse_args()
main(args)
