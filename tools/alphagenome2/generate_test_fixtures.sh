#!/usr/bin/env bash
set -euo pipefail

# Regenerate fixture JSON files from a real GRCh38 locus VCF (e.g. RBFOX2 / YWHAH on chr22:31.9-36.0 Mb).
# Note: test-data/test_chr22_40kb.fa is a compact 40-kb synthetic FASTA kept < 1 MB for offline tools-iuc CI;
# pass INPUT_VCF pointing to real GRCh38 coordinates (outside telomeric N-gaps) when hitting the live API.
# Usage:
#   export ALPHAGENOME_API_KEY=<your-key>
#   INPUT_VCF=my_grch38_candidates.vcf bash tools/alphagenome2/generate_test_fixtures.sh

if [[ -z "${ALPHAGENOME_API_KEY:-}" ]]; then
    echo "ERROR: ALPHAGENOME_API_KEY is not set" >&2
    exit 1
fi

if [[ -z "${INPUT_VCF:-}" ]]; then
    echo "ERROR: Set INPUT_VCF to a real GRCh38 VCF (test_v2_candidates.vcf uses synthetic chr22:20001 CI coordinates)" >&2
    exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

TMPDIR=$(mktemp -d)
trap 'rm -rf "$TMPDIR"' EXIT

tsv_to_fixture() {
    local tsv_file="$1"
    local json_file="$2"
    local tidy_file="${3:-}"
    python3 -c '
import csv, json, math, sys

def parse_tsv(path, max_rows=30):
    with open(path, encoding="utf-8") as f:
        reader = csv.reader(f, delimiter="\t")
        columns = next(reader)
        rows = []
        for row in reader:
            if len(rows) >= max_rows:
                break
            typed = []
            for val in row:
                if val in ("", "NA", "NaN", "nan"):
                    typed.append(None)
                    continue
                if val in ("True", "False"):
                    typed.append(val == "True")
                    continue
                try:
                    typed.append(int(val))
                except ValueError:
                    try:
                        fv = float(val)
                        typed.append(fv if math.isfinite(fv) else None)
                    except ValueError:
                        typed.append(val)
            rows.append(typed)
    return {"columns": columns, "rows": rows}

payload = parse_tsv(sys.argv[1], max_rows=30)
if len(sys.argv) > 3 and sys.argv[3]:
    payload["tidy"] = parse_tsv(sys.argv[3], max_rows=60)

with open(sys.argv[2], "w", encoding="utf-8") as f:
    json.dump(payload, f, indent=2, allow_nan=False)
    f.write("\n")
' "$tsv_file" "$json_file" "$tidy_file"
}

python3 alphagenome_atlas_avi.py \
    --input "$INPUT_VCF" \
    --output "$TMPDIR/atlas_avi.tsv" \
    --input-window-check NONE
tsv_to_fixture "$TMPDIR/atlas_avi.tsv" "test-data/fixture_atlas_avi.json"

python3 alphagenome2_variant_scorer.py \
    --input "$INPUT_VCF" \
    --output "$TMPDIR/v2_scorer_ref.tsv" \
    --output-tidy "$TMPDIR/v2_scorer_ref_tidy.tsv" \
    --condition EFO:0002784 \
    --sequence-length 16KB
tsv_to_fixture "$TMPDIR/v2_scorer_ref.tsv" "test-data/fixture_v2_variant_scorer_ref.json" "$TMPDIR/v2_scorer_ref_tidy.tsv"

python3 alphagenome2_variant_scorer.py \
    --input "$INPUT_VCF" \
    --output "$TMPDIR/v2_scorer_h5ad.tsv" \
    --output-tidy "$TMPDIR/v2_scorer_h5ad_tidy.tsv" \
    --cell-h5ad test-data/test_cells_valid.h5ad \
    --cell-condition-name gm12878_lcl \
    --n-cells 10 \
    --sequence-length 16KB
tsv_to_fixture "$TMPDIR/v2_scorer_h5ad.tsv" "test-data/fixture_v2_variant_scorer_h5ad.json" "$TMPDIR/v2_scorer_h5ad_tidy.tsv"

python3 alphagenome2_enhancer_gradients.py \
    --input "$INPUT_VCF" \
    --output "$TMPDIR/v2_gradients.tsv" \
    --condition EFO:0002784 \
    --sequence-length 1MB
tsv_to_fixture "$TMPDIR/v2_gradients.tsv" "test-data/fixture_v2_enhancer_gradients.json"

python3 alphagenome2_enhancer_gradients.py \
    --input "$INPUT_VCF" \
    --output "$TMPDIR/v2_gradients_h5ad.tsv" \
    --cell-h5ad test-data/test_cells_valid.h5ad \
    --cell-condition-name gm12878_lcl \
    --n-cells 10 \
    --sequence-length 1MB
tsv_to_fixture "$TMPDIR/v2_gradients_h5ad.tsv" "test-data/fixture_v2_enhancer_gradients_h5ad.json"
