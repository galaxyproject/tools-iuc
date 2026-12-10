"""Resolve a user-supplied samples CSV for BeeGees.

The user provides a CSV with columns ID, forward, [reverse] and the taxonomy
columns, where forward/reverse are bare filenames (not full paths). This
script maps those filenames to the selected Galaxy datasets, links each
dataset under a fixed name built from the validated sample ID (reads/<ID>_R1.fastq.gz,
references/<ID>_protein.fasta), then writes the resolved CSV that BeeGees expects.
No name taken from the CSV or a dataset reaches a path, because BeeGees puts
paths into shell commands unquoted. All other columns are passed through unchanged.

Usage:
    python build_samples_csv.py --inputs beegees_inputs.json

The inputs JSON is written by the Galaxy tool (a configfile). It holds the
samples CSV, the read datasets as {"name", "path"} pairs, the sequence references
CSV and protein references, and the optional reference filter settings.

The optional filter references are DNA FASTAs for the reference-based filter
(fasta_cleaner step 4). They are linked as reference_filter/<ID>_reference.fasta,
the name BeeGees looks for in its reference_dir.
"""

import argparse
import csv
import json
import os
import re
import sys

REQUIRED_COLS = {
    'ID': ['ID'],
    'forward': ['forward'],
}
OPTIONAL_READ_COL = {
    'reverse': ['reverse'],
}
TAX_COLS = ['phylum', 'class', 'order', 'family', 'genus', 'species']
# Sample IDs become Snakemake wildcards, file names and shell text. No underscores:
# BeeGees splits file names on '_'.
SAMPLE_ID = re.compile(r'[A-Za-z0-9.-]+')
# File names in the CSVs, and so the names of the datasets they refer to. Galaxy rewrites
# characters such as ' in the names of directly selected datasets (to __sq__), but not in
# collection element names; it keeps these characters as they are in both.
FILE_NAME = re.compile(r'[A-Za-z0-9._-]+')


def err(stage, msg):
    print(f'[build_samples_csv] ERROR ({stage}): {msg}', file=sys.stderr)
    sys.exit(1)


def check_file_names(names, stage):
    """Stop if a file name given in a CSV (without any directory part) is not plain."""
    bad = sorted({base_name(n) for n in names if n and n.strip() and not FILE_NAME.fullmatch(base_name(n))})
    if bad:
        err(stage,
            'File names may only contain letters, digits, dots, hyphens and underscores '
            '(no spaces or other characters). Rename these datasets in Galaxy and in the CSV: '
            f'{", ".join(repr(n) for n in bad)}')


def resolve_col(fieldnames, aliases):
    for a in aliases:
        if a in fieldnames:
            return a
    return None


def is_gzipped(path):
    with open(path, 'rb') as f:
        return f.read(2) == b'\x1f\x8b'


def link_dataset(target, link_dir, stem, ext):
    """Symlink a Galaxy dataset (.dat) as <link_dir>/<stem><ext>[.gz].

    stem is built from a validated sample ID, so the link name is safe in a shell
    command. The .gz suffix follows the file content, so tools can detect gzip by
    extension.
    """
    name = stem + ext + ('.gz' if is_gzipped(target) else '')
    link = os.path.abspath(os.path.join(link_dir, name))
    if os.path.lexists(link):
        err('file resolution', f'Two inputs map to the same name: {name}')
    os.symlink(os.path.abspath(target), link)
    return link


FASTQ_EXTS = ('.fastqsanger', '.fastq', '.fq')
FASTA_EXTS = ('.fasta', '.fas', '.faa', '.fa')
# Columns only gene-fetch writes, which the summary plots (multiqc_plots.R) read and fail
# without: matched_rank (rank of the matched reference) and ncbi_taxonomy (its NCBI lineage,
# for grouping by phylum and order). Missing ones are added empty.
GENE_FETCH_PLOT_COLS = ['matched_rank', 'ncbi_taxonomy']


def strip_ext(name, exts):
    if name.endswith('.gz'):
        name = name[:-3]
    for ext in exts:
        if name.endswith(ext):
            return name[:-len(ext)]
    return name


def build_path_map(names, paths, exts):
    """Map dataset names, and their extension-less stems, to dataset paths."""
    exact = dict(zip(names, paths))
    stems = {}
    for name, path in exact.items():
        stems.setdefault(strip_ext(name, exts), []).append(path)
    return exact, stems


def base_name(path):
    """File name without any directory part, for '/' and '\\' separators alike.

    Users name files, not paths: Galaxy decides where datasets live. A path written
    by another tool on the user's own machine (e.g. gene-fetch's protein_reference_path)
    is reduced to its file name and looked up among the datasets like any other name.
    """
    return re.split(r'[\\/]', path.strip())[-1]


def resolve_file(filename, label, path_map, stem_map, exts, collection, link_dir, link_stem, link_ext):
    """Find filename among the datasets and return a symlink to it, named <link_stem><link_ext>, under link_dir."""
    filename = base_name(filename)
    if filename in path_map:
        return link_dataset(path_map[filename], link_dir, link_stem, link_ext)
    # Galaxy dataset and collection element names often drop extensions (test_R1 vs test_R1.fastq.gz)
    candidates = stem_map.get(strip_ext(filename, exts), [])
    if len(candidates) == 1:
        return link_dataset(candidates[0], link_dir, link_stem, link_ext)
    if len(candidates) > 1:
        err('file resolution',
            f'{label}: "{filename}" matches more than one of the {collection} datasets; '
            'give the datasets unique names.')
    err('file resolution',
        f'{label}: "{filename}" not found among the {collection} datasets.\n'
        f'  Available: {", ".join(sorted(path_map))}')


def read_reference_csv(csv_path, names, paths, path_col, sample_ids, stage, what, missing_hint=''):
    """Read a per-sample references CSV (ID, <path_col>, ...) and its datasets.

    Every sample needs a row with a non-empty path_col. Returns the CSV's field
    names, its rows keyed by ID, and the datasets' name and stem maps.
    """
    if len(names) != len(paths):
        err(stage, f'{what} datasets: {len(names)} names but {len(paths)} paths')
    path_map, stem_map = build_path_map(names, paths, FASTA_EXTS)

    if not os.path.isfile(csv_path):
        err(stage, f'File not found: {csv_path}')
    with open(csv_path, newline='') as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []
        missing = [c for c in ('ID', path_col) if c not in fieldnames]
        if missing:
            err(stage, f'Missing column(s) in {what} CSV: {", ".join(missing)}'
                f'\n  Found: {", ".join(fieldnames)}')
        rows = {r['ID']: r for r in reader}

    no_ref = [i for i in sample_ids if not (rows.get(i, {}).get(path_col) or '').strip()]
    if no_ref:
        err(stage, f'No {path_col} given for sample(s): {", ".join(no_ref)}' + missing_hint)
    check_file_names([rows[i][path_col] for i in sample_ids], stage)
    return fieldnames, rows, path_map, stem_map


def resolve_references(args, sample_ids):
    """Write a sequence references CSV whose protein_reference_path points to the selected datasets."""
    fieldnames, rows, path_map, stem_map = read_reference_csv(
        args.refs_csv, args.ref_names, args.ref_paths, 'protein_reference_path',
        sample_ids, 'references', 'sequence references')
    absent = [c for c in GENE_FETCH_PLOT_COLS if c not in fieldnames]
    if absent:
        fieldnames = fieldnames + absent
        for r in rows.values():
            for c in absent:
                r[c] = ''
        print(f'[build_samples_csv] references CSV has no {", ".join(absent)} column(s), added empty: '
              'the summary plots will lack reference rank and phylum/order grouping')

    os.makedirs(args.refs_dir, exist_ok=True)
    out_rows = []
    for sid in sample_ids:
        r = dict(rows[sid])
        r['protein_reference_path'] = resolve_file(
            r['protein_reference_path'], f'sample {sid} protein reference',
            path_map, stem_map, FASTA_EXTS, 'protein reference',
            args.refs_dir, f'{sid}_protein', '.fasta')
        out_rows.append(r)

    try:
        with open(args.refs_output, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator='\n')
            w.writeheader()
            w.writerows(out_rows)
    except OSError as e:
        err('references', f'Could not write {args.refs_output}: {e}')

    print(f'[build_samples_csv] resolved {len(out_rows)} protein reference(s) to {args.refs_output}')


def resolve_filter_references(args, sample_ids):
    """Link each sample's filter reference as <filter_refs_dir>/<ID>_reference.fasta.

    When the filter is on, BeeGees passes on only the samples it could filter, so
    a sample without a reference would get no barcode: every sample needs one.
    """
    _, rows, path_map, stem_map = read_reference_csv(
        args.filter_refs_csv, args.filter_ref_names, args.filter_ref_paths, 'filter_reference_path',
        sample_ids, 'filter references', 'filter references',
        missing_hint='. When the filter is on, BeeGees drops samples without a filter reference, '
                     'so they would get no barcode. Give them a reference (with "Remove similar", '
                     'a shared contaminant file is fine for all samples), or run them in a '
                     'separate job with the filter off.')

    os.makedirs(args.filter_refs_dir, exist_ok=True)
    for sid in sample_ids:
        link = resolve_file(
            rows[sid]['filter_reference_path'], f'sample {sid} filter reference',
            path_map, stem_map, FASTA_EXTS, 'filter reference',
            args.filter_refs_dir, f'{sid}_reference', '.fasta')
        # BeeGees looks for exactly <ID>_reference.fasta, so the file must not be gzipped
        if link.endswith('.gz'):
            err('filter references', f'sample {sid}: the filter reference must be an uncompressed FASTA')

    print(f'[build_samples_csv] resolved {len(sample_ids)} filter reference(s) into {args.filter_refs_dir}/')


def load_inputs(path):
    """Read the inputs JSON written by the Galaxy tool."""
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError) as e:
        err('inputs', f'Could not read {path}: {e}')


def names_and_paths(datasets, what):
    """Split [{"name": ..., "path": ...}, ...] into a list of names and a list of paths."""
    if not isinstance(datasets, list) or not all(
            isinstance(d, dict) and isinstance(d.get('name'), str) and isinstance(d.get('path'), str)
            for d in datasets):
        err('inputs', f'{what}: expected a list of {{"name", "path"}} entries')
    return [d['name'] for d in datasets], [d['path'] for d in datasets]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--inputs', required=True, help='inputs JSON written by the Galaxy tool')
    parser.add_argument('--output', default='samples.csv')
    parser.add_argument('--reads-dir', default='reads')
    parser.add_argument('--refs-output', default='sequence_references.csv')
    parser.add_argument('--refs-dir', default='references')
    parser.add_argument('--filter-refs-dir', default='reference_filter')
    args = parser.parse_args()

    inputs = load_inputs(args.inputs)
    args.samples_csv = inputs['samples_csv']
    args.collection_names, args.collection_paths = names_and_paths(inputs['reads'], 'reads')
    args.refs_csv = inputs['sequence_references_csv']
    args.ref_names, args.ref_paths = names_and_paths(inputs['protein_references'], 'protein references')
    reference_filter = inputs['fasta_cleaner'].get('reference_filter')
    args.filter_refs_csv = None
    if reference_filter:
        args.filter_refs_csv = reference_filter['references_csv']
        args.filter_ref_names, args.filter_ref_paths = names_and_paths(
            reference_filter['references'], 'filter references')

    # ── Stage 1: input file exists ──
    if not os.path.isfile(args.samples_csv):
        err('samples CSV', f'File not found: {args.samples_csv}')

    # ── Stage 2: read datasets ──
    path_map, stem_map = build_path_map(args.collection_names, args.collection_paths, FASTQ_EXTS)

    # ── Stage 3: parse and validate CSV columns ──
    with open(args.samples_csv, newline='') as f:
        reader = csv.DictReader(f)
        fieldnames = reader.fieldnames or []

        col = {}
        missing = []
        for key, aliases in REQUIRED_COLS.items():
            found = resolve_col(fieldnames, aliases)
            if not found:
                missing.append(f'{key} (accepted: {", ".join(aliases)})')
            else:
                col[key] = found
        if missing:
            err('columns', 'Missing required column(s):\n  ' + '\n  '.join(missing)
                + f'\n  Found: {", ".join(fieldnames)}')

        rev_col = None
        for aliases in OPTIONAL_READ_COL.values():
            found = resolve_col(fieldnames, aliases)
            if found:
                rev_col = found
                break

        tax_missing = [c for c in TAX_COLS if c not in fieldnames]
        if tax_missing:
            err('columns', 'Missing taxonomy column(s) (used as expected taxonomy): '
                f'{", ".join(tax_missing)}\n  Found: {", ".join(fieldnames)}')
        rows = list(reader)

    # csv.DictReader stores surplus fields under the key None
    long_rows = [r[col['ID']] for r in rows if None in r]
    if long_rows:
        err('columns', f'Row(s) with more fields than the header: {", ".join(long_rows)}')

    # ── Stage 4: sample ID validation ──
    ids = [r[col['ID']] for r in rows]
    bad_ids = [i for i in ids if not SAMPLE_ID.fullmatch(i)]
    if bad_ids:
        err('sample IDs',
            'Sample IDs may only contain letters, digits, hyphens and dots '
            '(no underscores, spaces or other characters). '
            f'Offending: {", ".join(repr(i) for i in bad_ids)}')
    dupes = [i for i in ids if ids.count(i) > 1]
    if dupes:
        err('sample IDs', f'Duplicate IDs: {", ".join(set(dupes))}')

    # ── Stage 5: resolve filenames to symlinks of the read datasets ──
    check_file_names([r[col['forward']] for r in rows] + ([r.get(rev_col, '') for r in rows] if rev_col else []),
                     'file names')
    os.makedirs(args.reads_dir, exist_ok=True)

    def resolve(filename, sid, read):
        if not filename:
            return ''
        return resolve_file(filename, f'sample {sid} {read}', path_map, stem_map, FASTQ_EXTS, 'FASTQ',
                            args.reads_dir, f'{sid}_{read}', '.fastq')

    # Keep every uploaded column (e.g. taxid); only the read paths are rewritten
    out_rows = []
    for r in rows:
        out = dict(r)
        sid = r[col['ID']]
        out[col['forward']] = resolve(r[col['forward']], sid, 'R1')
        if rev_col:
            out[rev_col] = resolve(r.get(rev_col, ''), sid, 'R2')
        out_rows.append(out)

    # ── Stage 6: write output ──
    try:
        with open(args.output, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator='\n')
            w.writeheader()
            w.writerows(out_rows)
    except OSError as e:
        err('output', f'Could not write {args.output}: {e}')

    print(f'[build_samples_csv] resolved {len(out_rows)} sample(s) to {args.output}')

    if args.refs_csv:
        resolve_references(args, ids)
    if args.filter_refs_csv:
        resolve_filter_references(args, ids)


if __name__ == '__main__':
    main()
