"""Build config.yaml for BeeGees from Galaxy tool form parameters.

Called by the Galaxy wrapper before `beegees run`. All arguments are passed
by the Cheetah command block as resolved strings/paths.

Usage:
    python build_config_yaml.py --output config.yaml [options]
"""

import argparse
import glob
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


def validate(args):
    # ── Stage 1: samples file ──
    if not os.path.isfile(args.samples_file):
        err('samples file', f'File not found: {args.samples_file}')

    # ── Stage 2: references (Galaxy runs always use user-provided references) ──
    if not os.path.isfile(args.sequence_reference_file):
        err('reference', f'Sequence reference file not found: {args.sequence_reference_file}')

    # ── Stage 3: fastp adapters — both or neither, nucleotide codes only ──
    if bool(args.fastp_adapter_r1) != bool(args.fastp_adapter_r2):
        err('fastp', 'Provide both --fastp-adapter-r1 and --fastp-adapter-r2, or neither')
    # The form validates this too; checked again because BeeGees puts adapters in a shell command unquoted
    for name, seq in (('R1', args.fastp_adapter_r1), ('R2', args.fastp_adapter_r2)):
        if seq and not IUPAC_NUCLEOTIDES.fullmatch(seq):
            err('fastp', f'{name} adapter may only contain IUPAC nucleotide codes (ACGTURYSWKMBDHVN)')

    # ── Stage 4: barcode recovery ──
    if not args.br_r:
        err('barcode recovery', '--br-r must contain at least one value')
    if not args.br_s:
        err('barcode recovery', '--br-s must contain at least one value')
    if not 0.0 <= args.br_t <= 1.0:
        err('barcode recovery', f'--br-t must be between 0 and 1, got {args.br_t}')

    # ── Stage 5: fasta_cleaner ──
    # The reference-based filter needs a directory of <ID>_reference.fasta files
    if args.fc_reference_dir:
        if not os.path.isdir(args.fc_reference_dir):
            err('fasta_cleaner', f'Reference filter directory not found: {args.fc_reference_dir}')
        args.fc_reference_dir = os.path.abspath(args.fc_reference_dir)

    # ── Stage 6: taxonomic validation ──
    if not os.path.exists(args.tv_blast_db):
        # Pre-installed databases (blastdb data table) are a name prefix, not a file
        args.tv_blast_db = stage_blast_prefix(args.tv_blast_db)
    if not os.path.isfile(args.tv_db_taxonomy):
        err('taxonomic validation', f'Taxonomy TSV not found: {args.tv_db_taxonomy}')
    if not 0 <= args.tv_min_pident <= 100:
        err('taxonomic validation', f'--tv-min-pident must be 0-100, got {args.tv_min_pident}')


# Rule resource defaults — not exposed in the Galaxy form.
RULE_DEFAULTS = {
    # gene-fetch never runs in Galaxy, but the Snakefile reads this entry's partition regardless
    'gene_fetch': {'mem_mb': 8192, 'threads': 4, 'partition': 'long'},
    'fastp_qc': {'mem_mb': 16384, 'threads': 4},
    'clean_headers_merge': {'mem_mb': 8192, 'threads': 1},
    'fastq_concat': {'mem_mb': 8192, 'threads': 1},
    'quality_trim': {'mem_mb': 8192, 'threads': 4},
    'downsample': {'mem_mb': 8192, 'threads': 4},
    'MitoGeneExtractor': {'mem_mb': 32768, 'threads': 1, 'partition': 'himem'},
    'rename_and_combine_cons': {'mem_mb': 8192, 'threads': 4},
    'gzip_merged_clean': {'mem_mb': 8192, 'threads': 4},
    'human_mitogenome_filter': {'mem_mb': 8192, 'threads': 4},
    'at_content_filter': {'mem_mb': 16384, 'threads': 4},
    'statistical_outlier_filter': {'mem_mb': 16384, 'threads': 4},
    'reference_filter': {'mem_mb': 4096, 'threads': 1},
    'consensus_generation': {'mem_mb': 8192, 'threads': 4},
    'extract_stats_to_csv': {'mem_mb': 8192, 'threads': 1},
    'structural_validation': {'mem_mb': 32768, 'threads': 1, 'partition': 'himem'},
    'taxonomic_validation': {'mem_mb': 32768, 'threads': 16, 'partition': 'himem'},
    'blast2taxonomy': {'mem_mb': 16384, 'threads': 4},
    'download_taxdump': {'mem_mb': 4096, 'threads': 1},
    'multiqc_plots': {'mem_mb': 8192, 'threads': 2},
    'multiqc': {'mem_mb': 8192, 'threads': 1},
}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True, metavar='PATH')

    # Core
    p.add_argument('--samples-file', default='./samples.csv')
    p.add_argument('--output-dir', default='./beegees_output')

    # References: always user-provided in Galaxy (gene-fetch needs an NCBI API key)
    p.add_argument('--sequence-reference-file', required=True)

    # fastp
    p.add_argument('--fastp-adapter-r1', default='')
    p.add_argument('--fastp-adapter-r2', default='')

    # Downsampling
    p.add_argument('--downsampling-enabled', action='store_true')
    p.add_argument('--downsampling-max-reads', type=int, default=0)

    # Barcode recovery
    p.add_argument('--br-r', nargs='+', type=float, default=[1, 1.3, 1.5])
    p.add_argument('--br-s', nargs='+', type=int, default=[50, 100])
    p.add_argument('--br-n', type=int, default=0)
    p.add_argument('--br-C', type=int, default=5)
    p.add_argument('--br-t', type=float, default=0.5)

    # fasta_cleaner
    p.add_argument('--fc-consensus-threshold', type=float, default=0.5)
    p.add_argument('--fc-at-difference', type=float, default=0.1)
    p.add_argument('--fc-at-mode', default='absolute')
    p.add_argument('--fc-outlier-percentile', type=float, default=90.0)
    p.add_argument('--fc-reference-dir', default=None)
    p.add_argument('--fc-reference-filter-mode', default='remove_similar', choices=['remove_similar', 'keep_similar'])

    # Structural validation
    p.add_argument('--sv-target', default='cox1')
    p.add_argument('--sv-verbose', action='store_true')

    # Taxonomic validation
    p.add_argument('--tv-blast-db', required=True)
    p.add_argument('--tv-db-taxonomy', required=True)
    p.add_argument('--tv-taxval-rank', default='family')
    p.add_argument('--tv-verbose', action='store_true')
    p.add_argument('--tv-min-pident', type=int, default=80)
    p.add_argument('--tv-min-length', type=int, default=100)

    # Reporting
    p.add_argument('--taxdump-dir', default='',
                   help='Directory with NCBI nodes.dmp and names.dmp; empty = download during the run')

    # Snakemake profile sized to the Galaxy job allocation
    p.add_argument('--profile-dir', default='',
                   help='Write a Snakemake profile here (config.yaml) using --cores and --mem-mb')
    p.add_argument('--cores', type=int, default=1,
                   help='CPU budget for the whole run, normally $GALAXY_SLOTS')
    p.add_argument('--mem-mb', type=int, default=0,
                   help='Memory budget in MB, normally $GALAXY_MEMORY_MB; 0 = not set by Galaxy')

    return p.parse_args()


def build_config(args):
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
        'rules': RULE_DEFAULTS,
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
    global mem_mb, so the per-rule defaults above can stay as they are.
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
    write_yaml(args.output, build_config(args), 'output')
    print(f'[build_config_yaml] wrote config to {args.output}')
    if args.profile_dir:
        os.makedirs(args.profile_dir, exist_ok=True)
        profile = build_profile(args)
        write_yaml(os.path.join(args.profile_dir, 'config.yaml'), profile, 'profile')
        print(f"[build_config_yaml] wrote Snakemake profile to {args.profile_dir} "
              f"(cores={profile['cores']}, {profile['resources'][0]})")


if __name__ == '__main__':
    main()
