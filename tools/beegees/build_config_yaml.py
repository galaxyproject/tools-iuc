"""Build config.yaml and a Snakemake profile for BeeGees from the Galaxy tool form.

Called by the Galaxy wrapper before `beegees run`. The form values come from the
inputs JSON written by the tool (a configfile), so no user value passes through
the shell. The job's CPU and memory budget come from GALAXY_SLOTS and
GALAXY_MEMORY_MB. The per-rule resources come from the config.yaml bundled with
BeeGees, so they always match the installed version's rules.

Usage:
    python build_config_yaml.py --inputs beegees_inputs.json
"""

import argparse
import glob
import importlib.resources
import json
import os
import re
import sys

import yaml


IUPAC_NUCLEOTIDES = re.compile(r'[ACGTURYSWKMBDHVN]+', re.IGNORECASE)


def err(stage, msg):
    print(f'[build_config_yaml] ERROR ({stage}): {msg}', file=sys.stderr)
    sys.exit(1)


def stage_blast_prefix(prefix, stage_dir='blast_db'):
    """Link a pre-built BLAST database, given as a name prefix, into stage_dir and return a path that exists."""
    files = glob.glob(glob.escape(prefix) + '.*')
    if not files:
        err('taxonomic validation', f'BLAST database not found: no files match {prefix}.*')
    os.makedirs(stage_dir, exist_ok=True)
    for f in files:
        link = os.path.join(stage_dir, os.path.basename(f))
        if not os.path.lexists(link):
            os.symlink(f, link)
    # The pipeline checks os.path.exists(blast_db); BLAST itself ignores this file and reads <name>.n*
    placeholder = os.path.join(stage_dir, os.path.basename(prefix))
    open(placeholder, 'a').close()
    print(f'[build_config_yaml] linked {len(files)} BLAST database file(s) from {prefix} into {stage_dir}/')
    return placeholder


def stage_blast_fasta(fasta, stage_dir='blast_db'):
    """Link an uploaded BLAST database FASTA as <stage_dir>/blast_db.fasta.

    tv_local_blast.py only runs makeblastdb for .fasta/.fa/.fas files, and writes
    the index next to the file, so the dataset is linked under a .fasta name.
    """
    os.makedirs(stage_dir, exist_ok=True)
    link = os.path.join(stage_dir, 'blast_db.fasta')
    if os.path.lexists(link):
        os.remove(link)
    os.symlink(os.path.abspath(fasta), link)
    return link


def validate(args):
    # ── Stage 1: samples file ──
    if not os.path.isfile(args.samples_file):
        err('samples file', f'File not found: {args.samples_file}')

    # ── Stage 2: references (Galaxy runs always use user-provided references) ──
    if not os.path.isfile(args.sequence_reference_file):
        err('reference', f'Sequence reference file not found: {args.sequence_reference_file}')

    # ── Stage 3: fastp adapters — both or neither, nucleotide codes only ──
    if bool(args.fastp_adapter_r1) != bool(args.fastp_adapter_r2):
        err('fastp', 'Provide both adapter sequences (R1 and R2), or neither')
    # The form validates this too; checked again because BeeGees puts adapters in a shell command unquoted
    for name, seq in (('R1', args.fastp_adapter_r1), ('R2', args.fastp_adapter_r2)):
        if seq and not IUPAC_NUCLEOTIDES.fullmatch(seq):
            err('fastp', f'{name} adapter may only contain IUPAC nucleotide codes (ACGTURYSWKMBDHVN)')

    # ── Stage 4: barcode recovery ──
    if not args.br_r:
        err('barcode recovery', 'Select at least one r value')
    if not args.br_s:
        err('barcode recovery', 'Select at least one s value')
    if not 0.0 <= args.br_t <= 1.0:
        err('barcode recovery', f'The consensus threshold t must be between 0 and 1, got {args.br_t}')

    # ── Stage 5: fasta_cleaner ──
    # The reference-based filter needs a directory of <ID>_reference.fasta files
    if args.fc_reference_dir:
        if not os.path.isdir(args.fc_reference_dir):
            err('fasta_cleaner', f'Reference filter directory not found: {args.fc_reference_dir}')
        args.fc_reference_dir = os.path.abspath(args.fc_reference_dir)

    # ── Stage 6: taxonomic validation ──
    if args.tv_blast_db_source == 'history':
        if not os.path.isfile(args.tv_blast_db):
            err('taxonomic validation', f'BLAST database FASTA not found: {args.tv_blast_db}')
        args.tv_blast_db = stage_blast_fasta(args.tv_blast_db)
    else:
        # Pre-installed databases (blastdb data table) are a name prefix, not a file
        args.tv_blast_db = stage_blast_prefix(args.tv_blast_db)
    if not os.path.isfile(args.tv_db_taxonomy):
        err('taxonomic validation', f'Taxonomy TSV not found: {args.tv_db_taxonomy}')
    if not 0 <= args.tv_min_pident <= 100:
        err('taxonomic validation', f'The minimum percent identity must be 0-100, got {args.tv_min_pident}')


def load_bundled_config():
    """Read the config.yaml shipped with BeeGees.

    Its rules section gives every rule's resources: the Snakefile looks each one
    up without a default, so the list must match the installed version's rules
    exactly. Its setting names are checked against the ones this wrapper writes.
    """
    path = 'beegees/config/config.yaml'
    try:
        path = importlib.resources.files('beegees') / 'config' / 'config.yaml'
        with path.open() as f:
            cfg = yaml.safe_load(f)
    except (ImportError, OSError, yaml.YAMLError) as e:
        err('bundled config', f'Could not read the config.yaml bundled with BeeGees ({path}): {e}')
    if not isinstance(cfg, dict) or not isinstance(cfg.get('rules'), dict):
        err('bundled config', f'The config.yaml bundled with BeeGees ({path}) has no rules section')
    print(f'[build_config_yaml] rule resources from the config bundled with BeeGees: {path}')
    return cfg


# Settings this wrapper writes that the bundled config.yaml only mentions in a comment
NOT_IN_BUNDLED_CONFIG = {'taxdump_dir'}


def unknown_settings(cfg, bundled, prefix=''):
    """Return the setting names in cfg that the bundled config does not have.

    BeeGees ignores settings it does not read, so after an upstream rename a form
    value would be dropped without an error (e.g. the reference filter switched off).
    """
    unknown = []
    for key, value in cfg.items():
        name = prefix + key
        if name in NOT_IN_BUNDLED_CONFIG:
            continue
        if key not in bundled:
            unknown.append(name)
        elif isinstance(value, dict) and isinstance(bundled[key], dict):
            unknown.extend(unknown_settings(value, bundled[key], name + '.'))
    return unknown


def env_int(name, default):
    """Integer from a Galaxy job environment variable, or default when unset or invalid."""
    try:
        return int(os.environ.get(name, ''))
    except ValueError:
        return default


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', required=True, help='inputs JSON written by the Galaxy tool')
    p.add_argument('--output', default='config.yaml')
    p.add_argument('--samples-file', default='samples.csv')
    p.add_argument('--sequence-reference-file', default='sequence_references.csv',
                   help='references CSV written by build_samples_csv.py')
    p.add_argument('--reference-filter-dir', default='reference_filter',
                   help='directory of <ID>_reference.fasta links written by build_samples_csv.py')
    p.add_argument('--output-dir', default='beegees_output')
    p.add_argument('--profile-dir', default='galaxy_profile',
                   help='write a Snakemake profile (config.yaml) sized to the Galaxy job here')
    args = p.parse_args()

    try:
        with open(args.inputs) as f:
            inputs = json.load(f)
    except (OSError, ValueError) as e:
        err('inputs', f'Could not read {args.inputs}: {e}')

    fastp = inputs['fastp']
    args.fastp_adapter_r1 = fastp['adapter_r1']
    args.fastp_adapter_r2 = fastp['adapter_r2']

    downsampling = inputs['downsampling']
    args.downsampling_enabled = bool(downsampling['enabled'])
    args.downsampling_max_reads = int(downsampling['max_reads'])

    br = inputs['barcode_recovery']
    args.br_r = [float(v) for v in br['r']]
    args.br_s = [int(v) for v in br['s']]
    args.br_n = int(br['n'])
    args.br_C = int(br['C'])
    args.br_t = float(br['t'])

    fc = inputs['fasta_cleaner']
    args.fc_consensus_threshold = float(fc['consensus_threshold'])
    args.fc_at_difference = float(fc['at_difference'])
    args.fc_at_mode = fc['at_mode']
    args.fc_outlier_percentile = float(fc['outlier_percentile'])
    reference_filter = fc.get('reference_filter')
    args.fc_reference_dir = args.reference_filter_dir if reference_filter else None
    args.fc_reference_filter_mode = reference_filter['mode'] if reference_filter else 'remove_similar'
    if args.fc_reference_filter_mode not in ('remove_similar', 'keep_similar'):
        err('fasta_cleaner', f'Unknown reference filter mode: {args.fc_reference_filter_mode}')

    sv = inputs['structural_validation']
    args.sv_target = sv['target']
    args.sv_verbose = bool(sv['verbose'])

    tv = inputs['taxonomic_validation']
    args.tv_blast_db_source = tv['blast_db']['source']
    args.tv_blast_db = tv['blast_db']['path']
    args.tv_db_taxonomy = tv['db_taxonomy']
    args.tv_taxval_rank = tv['taxval_rank']
    args.tv_verbose = bool(tv['verbose'])
    args.tv_min_pident = int(tv['min_pident'])
    args.tv_min_length = int(tv['min_length'])

    args.taxdump_dir = inputs.get('taxdump_dir') or ''

    # CPU and memory budget of the Galaxy job
    args.cores = env_int('GALAXY_SLOTS', 1)
    args.mem_mb = env_int('GALAXY_MEMORY_MB', 0)
    return args


def build_config(args, rules):
    # Pipeline scripts join relative output paths onto their output dir, so paths must be absolute
    samples_file = os.path.abspath(args.samples_file)
    cfg = {
        'run_name': 'galaxy_run',
        'samples_file': samples_file,
        'output_dir': os.path.abspath(args.output_dir),
        'sequence_reference_file': os.path.abspath(args.sequence_reference_file),
        'run_gene_fetch': False,
        'fastp': {
            'adapter_r1': args.fastp_adapter_r1,
            'adapter_r2': args.fastp_adapter_r2,
            # Not offered in Galaxy: BeeGees pastes it into the shell command as is
            'extra_fastp_args': '',
        },
        'downsampling': {
            'enabled': args.downsampling_enabled,
            'max_reads': args.downsampling_max_reads,
        },
        'barcode_recovery': {
            'r': args.br_r,
            's': args.br_s,
            'n': args.br_n,
            'C': args.br_C,
            't': args.br_t,
        },
        'fasta_cleaner': {
            'consensus_threshold': args.fc_consensus_threshold,
            # null = use the human mitogenome packaged with BeeGees
            'human_reference': None,
            'at_difference': args.fc_at_difference,
            'at_mode': args.fc_at_mode,
            'outlier_percentile': args.fc_outlier_percentile,
            # null switches the reference-based filter (step 4) off
            'reference_dir': args.fc_reference_dir,
            'reference_filter_mode': args.fc_reference_filter_mode,
        },
        'structural_validation': {
            'target': args.sv_target,
            'verbose': args.sv_verbose,
        },
        'taxonomic_validation': {
            'blast_db': os.path.abspath(args.tv_blast_db),
            'db_taxonomy': os.path.abspath(args.tv_db_taxonomy),
            'taxval_rank': args.tv_taxval_rank,
            'expected_taxonomy': samples_file,
            'verbose': args.tv_verbose,
            'min_pident': args.tv_min_pident,
            'min_length': args.tv_min_length,
        },
        'rules': rules,
    }

    taxdump_dir = resolve_taxdump_dir(args.taxdump_dir)
    if taxdump_dir:
        cfg['taxdump_dir'] = taxdump_dir

    return cfg


TAXDUMP_FILES = ('nodes.dmp', 'names.dmp')


def resolve_taxdump_dir(taxdump_dir):
    """Return the pre-installed NCBI taxdump directory, or None to let the pipeline download it.

    The download_taxdump rule lists nodes.dmp and names.dmp as outputs, so Snakemake skips it
    (and writes nothing) when both already exist in taxdump_dir.
    """
    if not taxdump_dir:
        print('[build_config_yaml] NCBI taxonomy: none selected, '
              'the pipeline will download taxdump from NCBI during the run')
        return None
    missing = [f for f in TAXDUMP_FILES if not os.path.isfile(os.path.join(taxdump_dir, f))]
    if missing:
        print(f"[build_config_yaml] WARNING: NCBI taxonomy at {taxdump_dir} lacks {', '.join(missing)}, "
              'the pipeline will download taxdump from NCBI during the run', file=sys.stderr)
        return None
    taxdump_dir = os.path.abspath(taxdump_dir)
    print(f'[build_config_yaml] NCBI taxonomy: using pre-installed taxdump in {taxdump_dir}')
    return taxdump_dir


# Memory ceiling when Galaxy does not report one (GALAXY_MEMORY_MB unset). Snakemake
# uses it to decide how many rules run at once, so a low value avoids oversubscribing
# a small job; admins should set GALAXY_MEMORY_MB for this tool.
DEFAULT_MEM_MB = 8192


def build_profile(args):
    """Snakemake profile mirroring the bundled "local" one, but sized to the Galaxy job.

    Snakemake clamps each rule's threads to --cores and each rule's mem_mb to the
    global mem_mb, so the bundled per-rule values can stay as they are. Their
    partitions only set slurm_partition, which local runs ignore.
    """
    mem_mb = args.mem_mb if args.mem_mb > 0 else DEFAULT_MEM_MB
    return {
        'cores': max(args.cores, 1),
        'resources': [f'mem_mb={mem_mb}'],
        'latency-wait': 60,
        'rerun-incomplete': True,
        'restart-times': 3,
    }


def write_yaml(path, data, what):
    try:
        with open(path, 'w') as f:
            yaml.dump(data, f, default_flow_style=False, sort_keys=False)
    except OSError as e:
        err(what, f'Could not write {path}: {e}')


def main():
    args = parse_args()
    validate(args)
    bundled = load_bundled_config()
    cfg = build_config(args, bundled['rules'])
    unknown = unknown_settings(cfg, bundled)
    if unknown:
        err('config', f'This BeeGees version has no setting {", ".join(unknown)}: '
            'the Galaxy wrapper needs updating for it')
    write_yaml(args.output, cfg, 'output')
    print(f'[build_config_yaml] wrote config to {args.output}')
    if args.profile_dir:
        os.makedirs(args.profile_dir, exist_ok=True)
        profile = build_profile(args)
        write_yaml(os.path.join(args.profile_dir, 'config.yaml'), profile, 'profile')
        print(f"[build_config_yaml] wrote Snakemake profile to {args.profile_dir} "
              f"(cores={profile['cores']}, {profile['resources'][0]})")


if __name__ == '__main__':
    main()
