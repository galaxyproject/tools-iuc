#!/usr/bin/env python
"""
AlphaGenome Sequence Predictor for Galaxy

Predicts regulatory tracks from raw DNA sequence — no genomic coordinates needed.
For synthetic biology (designed sequences) and non-reference assemblies.
"""

import argparse
import csv
import logging
import os
import sys

import numpy as np
import pandas as pd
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


def parse_fasta(fasta_path, max_sequences):
    sequences = []
    current_id = None
    current_seq = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    sequences.append((current_id, "".join(current_seq)))
                    if len(sequences) >= max_sequences:
                        logging.warning("Reached max sequences (%d), skipping remaining", max_sequences)
                        current_id = None
                        break
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_id is not None:
        sequences.append((current_id, "".join(current_seq)))

    return sequences


def prepare_sequence(seq, target_length):
    """Pad (N-centered) or center-trim to target_length. Returns (seq, content_start, content_end)."""
    seq = seq.upper()
    if len(seq) == target_length:
        return seq, 0, len(seq)
    elif len(seq) < target_length:
        pad_total = target_length - len(seq)
        pad_left = pad_total // 2
        prepared = "N" * pad_left + seq + "N" * (pad_total - pad_left)
        return prepared, pad_left, pad_left + len(seq)
    else:
        trim_start = (len(seq) - target_length) // 2
        prepared = seq[trim_start:trim_start + target_length]
        return prepared, 0, target_length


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


def write_sequence_output(outfile, seq_id, orig_length, otype, values, metadata,
                          output_mode, bin_size):
    values = as_2d(values)
    num_tracks = values.shape[1]
    track_names = metadata_column(metadata, "track_name", num_tracks)
    ontology_curies = metadata_column(metadata, "ontology_curie", num_tracks)

    if output_mode == "summary":
        df = pd.DataFrame({
            "sequence_id": np.repeat(seq_id, num_tracks),
            "sequence_length": np.repeat(orig_length, num_tracks),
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
            "sequence_id": np.repeat(seq_id, num_tracks * num_bins),
            "bin_start": np.tile(bin_starts, num_tracks),
            "bin_end": np.tile(bin_ends, num_tracks),
            "output_type": np.repeat(otype, num_tracks * num_bins),
            "track_name": np.repeat(track_names, num_bins),
            "ontology_curie": np.repeat(ontology_curies, num_bins),
            "mean_signal": means.T.ravel(),
        })

    df.to_csv(outfile, sep="\t", header=False, index=False,
              float_format="%.6f", lineterminator="\r\n")
    return len(df)


def run(args):
    logging.info("AlphaGenome Sequence Predictor v%s", __version__)
    logging.info("Input: %s", args.input)
    logging.info("Output types: %s", ", ".join(args.output_types))
    logging.info("Output mode: %s", args.output_mode)
    logging.info("Organism: %s", args.organism)
    logging.info("Sequence length: %s", args.sequence_length)
    logging.info("Max sequences: %d", args.max_sequences)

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
    target_length = SEQUENCE_LENGTH_MAP[args.sequence_length]
    requested_outputs = [OUTPUT_TYPE_MAP[t] for t in args.output_types]
    ontology_terms = []
    if args.ontology_terms:
        ontology_terms = [t.strip() for t in args.ontology_terms.split(",") if t.strip()]

    sequences = parse_fasta(args.input, args.max_sequences)
    if not sequences:
        logging.error("No valid sequences found in input FASTA file")
        sys.exit(1)
    logging.info("Loaded %d sequences", len(sequences))

    logging.info("Connecting to AlphaGenome...")
    model = create_model(api_key, local_model=args.local_model,
                         model_version=args.model_version)
    logging.info("Model ready.")

    stats = {"total": 0, "predicted": 0, "errors": 0}

    with open(args.output, "w", newline="") as outfile:
        writer = csv.writer(outfile, delimiter="\t")

        if args.output_mode == "summary":
            writer.writerow([
                "sequence_id", "sequence_length", "output_type",
                "track_name", "ontology_curie", "mean_signal", "max_signal",
            ])
        else:
            writer.writerow([
                "sequence_id", "bin_start", "bin_end", "output_type",
                "track_name", "ontology_curie", "mean_signal",
            ])

        for seq_num, (seq_id, raw_seq) in enumerate(sequences):
            stats["total"] += 1
            orig_length = len(raw_seq)

            if seq_num > 0 and seq_num % 5 == 0:
                logging.info(
                    "Progress: %d/%d sequences (%d predicted, %d errors)",
                    seq_num, len(sequences), stats["predicted"], stats["errors"],
                )

            logging.info("Sequence %d/%d: %s (%dbp)", seq_num + 1, len(sequences), seq_id, orig_length)

            try:
                prepared_seq, content_start, content_end = prepare_sequence(raw_seq, target_length)

                if orig_length != target_length:
                    if orig_length < target_length:
                        logging.info("  N-padded %dbp -> %dbp", orig_length, target_length)
                    else:
                        logging.info("  Center-trimmed %dbp -> %dbp", orig_length, target_length)

                output = model.predict_sequence(
                    prepared_seq, organism=organism,
                    requested_outputs=requested_outputs,
                    ontology_terms=ontology_terms,
                )

                for otype in args.output_types:
                    attr_name = otype.lower()
                    track_data = getattr(output, attr_name, None)
                    if track_data is None:
                        logging.warning("No %s data for %s", otype, seq_id)
                        continue

                    values = track_data.values
                    metadata = track_data.metadata

                    # Slice to the actual content region (non-N portion)
                    content_values = values[content_start:content_end]

                    write_sequence_output(
                        outfile, seq_id, orig_length, otype, content_values,
                        metadata, args.output_mode, args.bin_size,
                    )

                stats["predicted"] += 1

            except Exception as e:
                logging.error("Error predicting %s: %s", seq_id, e)
                stats["errors"] += 1

    logging.info("=" * 50)
    logging.info("DONE — %d total, %d predicted, %d errors",
                 stats["total"], stats["predicted"], stats["errors"])
    logging.info("Output: %s", args.output)

    if stats["errors"] > 0 and stats["predicted"] == 0:
        logging.error("All sequences failed. Check API key and network connectivity.")
        sys.exit(1)


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Predict regulatory tracks from DNA sequence using AlphaGenome",
    )
    parser.add_argument("--input", required=True, help="Input FASTA file")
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
        "--sequence-length", choices=list(SEQUENCE_LENGTH_MAP.keys()), default="16KB",
    )
    parser.add_argument("--max-sequences", type=int, default=20)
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
