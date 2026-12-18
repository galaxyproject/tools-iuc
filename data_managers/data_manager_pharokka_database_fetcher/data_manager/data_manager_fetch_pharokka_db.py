#!/usr/bin/env python

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime, timezone


def run(command_args):
    proc = subprocess.Popen(args=command_args, shell=False)
    return_code = proc.wait()
    if return_code:
        print("Error downloading Pharokka database.", file=sys.stderr)
        sys.exit(return_code)


def main():
    # Parse Command Line
    parser = argparse.ArgumentParser(description="Create data manager JSON.")
    parser.add_argument("--out", dest="output", action="store", help="JSON filename")
    parser.add_argument("--version", dest="version", action="store", help="Version of the DB, e.g. 1.8.0")
    parser.add_argument(
        "--test",
        action="store_true",
        help="option to test the script with an lighted database",
    )

    args = parser.parse_args()
    version = args.version.lstrip("v")

    # the output file of a DM is a json containing args that can be used by the DM
    # most tools mainly use these args to find the extra_files_path for the DM, which can be used
    # to store the DB data
    with open(args.output) as fh:
        params = json.load(fh)

    workdir = params["output_data"][0]["extra_files_path"]
    os.mkdir(workdir)

    time = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H%M%SZ")
    db_value = "db_from_{0}".format(time)
    db_path = os.path.join(workdir, db_value)

    # create DB
    if args.test:  # the test only checks that pharokka is available and copies the test DB
        run(["pharokka", "install", "-h"])
        test_db_path = os.path.join(os.path.dirname(os.path.realpath(__file__)), "subset_pharokka_db")
        run(["cp", "-r", test_db_path, db_path])
    else:
        # `pharokka install` (formerly install_databases.py) downloads the DB from Zenodo,
        # checks its MD5 sum and extracts it
        run(["pharokka", "install", "-o", db_path])
        # pharokka ships a marker file named after the DB version, e.g. VERSION_1_8_0
        marker = os.path.join(db_path, "VERSION_" + version.replace(".", "_"))
        if not os.path.isfile(marker):
            print(f"Pharokka database is incomplete: {marker} is missing.", file=sys.stderr)
            sys.exit(1)

    # Update Data Manager JSON and write to file
    data_manager_entry = {
        "data_tables": {
            "pharokka_db_versioned": [
                {
                    "value": db_value,
                    "dbkey": db_value,
                    "version": f"v{version}",
                    "name": f"Pharokka DB version v{version} downloaded at {datetime.now()}",
                    "path": db_path,
                }
            ]
        }
    }

    with open(os.path.join(args.output), "w+") as fh:
        json.dump(data_manager_entry, fh, sort_keys=True)


if __name__ == "__main__":
    main()
