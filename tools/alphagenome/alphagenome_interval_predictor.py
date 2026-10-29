#!/usr/bin/env python
"""
AlphaGenome Interval Predictor for Galaxy

Predicts regulatory tracks for genomic intervals — no variants, just baseline
characterization of the chromatin/expression landscape.
"""

import argparse
import csv
import logging
import os
import sys

import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v1 import dna_client

__version__ = "0.10.0"

OUTPUT_TYPE_MAP = {
    "RNA_SEQ": dna_client.OutputType.RNA_SEQ,
    "ATAC": dna_client.OutputType.ATAC,
    "CAGE": dna_client.OutputType.CAGE,
    "DNASE": dna_client.OutputType.DNASE,
    "CHIP_HISTONE": dna_client.OutputType.CHIP_HISTONE,
    "CHIP_TF": dna_client.OutputType.CHIP_TF,
    "SPLICE_SITES": dna_client.OutputType.SPLICE_SITES,
    "PROCAP": dna_client.OutputType.PROCAP,
}

ORGANISM_MAP = {
    "human": dna_client.Organism.HOMO_SAPIENS,
    "mouse": dna_client.Organism.MUS_MUSCULUS,
}

SEQUENCE_LENGTH_MAP = {
    "16KB": 16_384,
    "128KB": 131_072,
    "512KB": 524_288,
    "1MB": 1_048_576,
}


def create_model(api_key, local_model=False, model_version="ALL_FOLDS"):
    if local_model:
        from alphagenome_research.model import dna_model
        return dna_model.create_from_huggingface(model_version.lower())
    return dna_client.create(api_key, model_version=dna_client.ModelVersion[model_version])


def parse_bed(bed_path, max_intervals):
    intervals = []
    with open(bed_path) as f:
        for line_num, line in enumerate(f):
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                logging.warning("Skipping malformed BED line %d: %s", line_num + 1, line)
                continue
            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            name = fields[3] if len(fields) > 3 else f"{chrom}:{start}-{end}"
            if len(intervals) >= max_intervals:
                logging.warning("Reached max intervals (%d), skipping remaining", max_intervals)
                break
            intervals.append((chrom, start, end, name))
    return intervals


def extract_region_slice(values, interval_start, region_start, region_end):
    """Slice prediction array to the original BED region within the resized interval."""
    offset_start = region_start - interval_start
    offset_end = region_end - interval_start
    # Clamp to valid bounds
    offset_start = max(0, offset_start)
    offset_end = min(values.shape[0], offset_end)
    return values[offset_start:offset_end]


def metadata_column(metadata, column, size):
    if metadata is not None and column in metadata.columns:
        values = metadata[column].astype(str).to_numpy()
        if len(values) >= size:
            return values[:size]
        padded = np.full(size, "", dtype=object)
        padded[:len(values)] = values
        return padded
    return np.full(size, "", dtype=object)


def as_2d(values):
    values = np.asarray(values)
    if values.ndim == 1:
        return values.reshape(-1, 1)
    return values


def binned_means(values, bin_size):
    starts = np.arange(0, values.shape[0], bin_size)
    ends = np.minimum(starts + bin_size, values.shape[0])
    sums = np.add.reduceat(values, starts, axis=0)
    return starts, ends, sums / (ends - starts)[:, None]


def write_interval_output(outfile, chrom, start, end, name, otype, values, metadata,
                          output_mode, bin_size):
    values = as_2d(values)
    num_tracks = values.shape[1]
    track_names = metadata_column(metadata, "track_name", num_tracks)
    ontology_curies = metadata_column(metadata, "ontology_curie", num_tracks)

    if output_mode == "summary":
        df = pd.DataFrame({
            "chrom": np.repeat(chrom, num_tracks),
            "start": np.repeat(start, num_tracks),
            "end": np.repeat(end, num_tracks),
            "name": np.repeat(name, num_tracks),
            "output_type": np.repeat(otype, num_tracks),
            "track_name": track_names,
            "ontology_curie": ontology_curies,
            "mean_signal": np.mean(values, axis=0),
            "max_signal": np.max(values, axis=0),
        })
    else:
        if values.shape[0] == 0:
            return 0
        bin_starts, bin_ends, means = binned_means(values, bin_size)
        num_bins = len(bin_starts)
        df = pd.DataFrame({
            "chrom": np.repeat(chrom, num_tracks * num_bins),
            "bin_start": start + np.tile(bin_starts, num_tracks),
            "bin_end": start + np.tile(bin_ends, num_tracks),
            "region_name": np.repeat(name, num_tracks * num_bins),
            "output_type": np.repeat(otype, num_tracks * num_bins),
            "track_name": np.repeat(track_names, num_bins),
            "ontology_curie": np.repeat(ontology_curies, num_bins),
            "mean_signal": means.T.ravel(),
        })

    df.to_csv(outfile, sep="\t", header=False, index=False,
              float_format="%.6f", lineterminator="\r\n")
    return len(df)


def run(args):
    logging.info("AlphaGenome Interval Predictor v%s", __version__)
    logging.info("Input: %s", args.input)
    logging.info("Output types: %s", ", ".join(args.output_types))
    logging.info("Output mode: %s", args.output_mode)
    logging.info("Organism: %s", args.organism)
    logging.info("Sequence length: %s", args.sequence_length)
    logging.info("Max intervals: %d", args.max_intervals)

    if args.test_fixture:
        import json
        with open(args.test_fixture) as f:
            fixture_data = json.load(f)
        with open(args.output, "w", newline="") as outfile:
            writer = csv.writer(outfile, delimiter="\t")
            writer.writerow(fixture_data["columns"])
            for row in fixture_data["rows"]:
                writer.writerow(row)
        logging.info("Fixture mode: wrote %d rows to %s", len(fixture_data["rows"]), args.output)
        return

    api_key = args.api_key or os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key and not args.local_model:
        logging.error("No API key provided. Set ALPHAGENOME_API_KEY or use --api-key")
        sys.exit(1)

    organism = ORGANISM_MAP[args.organism]
    seq_length = SEQUENCE_LENGTH_MAP[args.sequence_length]
    requested_outputs = [OUTPUT_TYPE_MAP[t] for t in args.output_types]
    ontology_terms = []
    if args.ontology_terms:
        ontology_terms = [t.strip() for t in args.ontology_terms.split(",") if t.strip()]

    intervals = parse_bed(args.input, args.max_intervals)
    if not intervals:
        logging.error("No valid intervals found in input BED file")
        sys.exit(1)
    logging.info("Loaded %d intervals", len(intervals))

    logging.info("Connecting to AlphaGenome...")
    model = create_model(api_key, local_model=args.local_model,
                         model_version=args.model_version)
    logging.info("Model ready.")

    stats = {"total": 0, "predicted": 0, "errors": 0}

    with open(args.output, "w", newline="") as outfile:
        writer = csv.writer(outfile, delimiter="\t")

        if args.output_mode == "summary":
            writer.writerow([
                "chrom", "start", "end", "name", "output_type",
                "track_name", "ontology_curie", "mean_signal", "max_signal",
            ])
        else:
            writer.writerow([
                "chrom", "bin_start", "bin_end", "region_name", "output_type",
                "track_name", "ontology_curie", "mean_signal",
            ])

        for interval_num, (chrom, start, end, name) in enumerate(intervals):
            stats["total"] += 1

            if interval_num > 0 and interval_num % 10 == 0:
                logging.info(
                    "Progress: %d/%d intervals (%d predicted, %d errors)",
                    interval_num, len(intervals), stats["predicted"], stats["errors"],
                )

            try:
                interval = genome.Interval(chrom, start, end).resize(seq_length)

                output = model.predict_interval(
                    interval, organism=organism,
                    requested_outputs=requested_outputs,
                    ontology_terms=ontology_terms,
                )

                for otype in args.output_types:
                    attr_name = otype.lower()
                    track_data = getattr(output, attr_name, None)
                    if track_data is None:
                        logging.warning("No %s data for %s", otype, name)
                        continue

                    values = track_data.values  # (seq_length, num_tracks)
                    metadata = track_data.metadata  # DataFrame with track info

                    region_values = extract_region_slice(
                        values, interval.start, start, end,
                    )

                    write_interval_output(
                        outfile, chrom, start, end, name, otype, region_values,
                        metadata, args.output_mode, args.bin_size,
                    )

                stats["predicted"] += 1

            except Exception as e:
                logging.error("Error predicting %s (%s:%d-%d): %s", name, chrom, start, end, e)
                stats["errors"] += 1

    logging.info("=" * 50)
    logging.info("DONE — %d total, %d predicted, %d errors",
                 stats["total"], stats["predicted"], stats["errors"])
    logging.info("Output: %s", args.output)

    if stats["errors"] > 0 and stats["predicted"] == 0:
        logging.error("All intervals failed. Check API key and network connectivity.")
        sys.exit(1)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Predict regulatory tracks for genomic intervals using AlphaGenome",
    )
    parser.add_argument("--input", required=True, help="Input BED file")
    parser.add_argument("--output", required=True, help="Output TSV file")
    parser.add_argument("--api-key", default=None, help="AlphaGenome API key (or set ALPHAGENOME_API_KEY)")
    parser.add_argument("--model-version", default="ALL_FOLDS",
                        choices=["ALL_FOLDS", "FOLD_0", "FOLD_1", "FOLD_2", "FOLD_3"],
                        help="Model version; FOLD_N held that part of the genome out of training")
    parser.add_argument(
        "--organism", choices=["human", "mouse"], default="human",
    )
    parser.add_argument(
        "--output-types", nargs="+", choices=list(OUTPUT_TYPE_MAP.keys()),
        default=["RNA_SEQ"],
    )
    parser.add_argument("--ontology-terms", default=None)
    parser.add_argument(
        "--sequence-length", choices=list(SEQUENCE_LENGTH_MAP.keys()), default="1MB",
    )
    parser.add_argument("--max-intervals", type=int, default=50)
    parser.add_argument(
        "--output-mode", choices=["summary", "binned"], default="summary",
    )
    parser.add_argument("--bin-size", type=int, default=128)
    parser.add_argument("--local-model", action="store_true")
    parser.add_argument("--test-fixture", default=None,
                        help="Test fixture JSON for CI testing (bypasses API)")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    return parser.parse_args()


def main():
    args = parse_arguments()

    level = logging.DEBUG if args.verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s - %(levelname)s - %(message)s",
        handlers=[logging.StreamHandler(sys.stderr)],
    )

    try:
        run(args)
    except KeyboardInterrupt:
        logging.error("Interrupted")
        sys.exit(130)
    except Exception as e:
        logging.error("Fatal error: %s", e)
        if args.verbose:
            logging.exception("Details:")
        sys.exit(1)


if __name__ == "__main__":
    main()
