#!/usr/bin/env bash
# Regenerate the fixtures in test-data/ that are used by the MetaPhlAn wrapper tests.
#
# Needs a conda environment providing metaphlan, bowtie2 and minimap2, for example:
#   mamba create -n metaphlan -c conda-forge -c bioconda metaphlan=4.3
#
# Run from the tool directory, and review the `git diff test-data` before committing:
#   bash generate_test_data.sh
#
# Note that MetaPhlAn writes the command line into the header of its profiles, so a
# regeneration always changes those header lines; only the data lines are expected to
# be stable, and Bowtie2 record order in the SAM and mapout files may vary.

set -euo pipefail

cd "$(dirname "$0")"

db=test-data/test-db
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# 1. Bowtie2 index and marker metadata of the custom test database.
#    The wrapper indexes custom databases with --large-index, so the test database
#    uses the large index (*.bt2l) as well, and keeps the uncompressed FASTA because
#    that is what the Minimap2 index of the long-read tests is built from.
cp test-data/test-db.fasta "$db/test-db.fna"
bowtie2-build --large-index "$db/test-db.fna" "$db/test-db"
python customizemetadata.py transform_json_to_pkl \
    --json test-data/test-db.json \
    --pkl "$db/test-db.pkl"

# 2. Minimap2 index for the long-read tests, built with the default presets.
metaphlan --install --long_reads --index test-db --db_dir "$db"

# 3. Long-read test input: one marker sequence per read, one read per clade.
python - <<'PY'
records = []
header = None
sequence = []
with open('test-data/test-db.fasta') as handle:
    for line in handle:
        line = line.rstrip('\n')
        if line.startswith('>'):
            if header:
                records.append((header, ''.join(sequence)))
            header = line[1:]
            sequence = []
        else:
            sequence.append(line)
if header:
    records.append((header, ''.join(sequence)))

seen = set()
picked = []
for header, sequence in records:
    taxon = header.split(';')[1]
    if taxon in seen:
        continue
    seen.add(taxon)
    picked.append(sequence)
    if len(picked) == 8:
        break

with open('test-data/long_reads.fasta', 'w') as handle:
    for i, sequence in enumerate(picked, start=1):
        handle.write('>long_read_%d\n%s\n' % (i, sequence))
print('long_reads.fasta: %d reads, %d bp' % (len(picked), sum(map(len, picked))))
PY

# 4. Minimap2 SAM of those reads, used by the long-read SAM test. That test passes the
#    number of bases of the file (8307) with --nbases; update it if the input changes.
metaphlan test-data/long_reads.fasta \
    --input_type fasta --read_min_len 70 --long_reads --max_gcsd 0.1 --min_mapq_val 50 \
    --db_dir test-data/test-db --index test-db -t rel_ab --tax_lev s \
    --stat avg_g --stat_q 0.2 --perc_nonzero 0.33 --avoid_disqm --offline \
    -o "$tmp/profile.tabular" --mapout "$tmp/mapout" -s test-data/long_reads.sam

# 5. Short-read profile, its mapping output and SAM file, plus the input of the
#    merge_metaphlan_tables test (the same profile under a second name).
metaphlan test-data/SRS014464-Anterior_nares.fasta.gz \
    --input_type fasta --read_min_len 70 --bt2_ps sensitive --min_mapq_val 5 \
    --db_dir test-data/test-db --index test-db -t rel_ab --tax_lev a \
    --stat avg_g --stat_q 0.2 --perc_nonzero 0.33 --avoid_disqm --offline \
    --sample_id_key SampleID --sample_id Metaphlan_Analysis \
    -o test-data/SRS014464-Anterior_nares-abundances.tabular \
    --force --mapout test-data/SRS014464-Anterior_nares-mapout.tabular \
    -s test-data/SRS014464-Anterior_nares.sam
cp test-data/SRS014464-Anterior_nares-abundances.tabular \
    test-data/SRS014464-Anterior_nares-abundances-samefiledifferentname.tabular
