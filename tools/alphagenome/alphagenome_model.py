"""
Model setup shared by the AlphaGenome Galaxy tools.

Two backends: DeepMind's hosted API (personal API key), or a local model built
with alphagenome_research from weights the user downloaded under the AlphaGenome
model terms and uploaded to Galaxy themselves. Weights are never bundled or
cached by Galaxy for that reason.
"""

import logging
import os
import sys
import tarfile

# conda-forge's grpcio aborts on import if jaxlib has already set up absl
# logging, so make sure it's loaded before the local backend imports jax.
import grpc  # noqa: F401
from alphagenome.models.v1 import dna_client

MODEL_VERSIONS = ["ALL_FOLDS", "FOLD_0", "FOLD_1", "FOLD_2", "FOLD_3"]

ORGANISMS = {
    "human": dna_client.Organism.HOMO_SAPIENS,
    "mouse": dna_client.Organism.MUS_MUSCULUS,
}

# alphagenome_research's default_organism_settings() reads annotation data from
# DeepMind's public bucket. A Galaxy annotation directory mirrors that bucket's
# layout, so local paths are derived from the defaults. The data manager pins
# the file list for alphagenome_research 0.3.0, so a version bump that changes
# the defaults needs a matching data manager update.
ANNOTATION_URL_PREFIXES = (
    "https://storage.googleapis.com/alphagenome/",
    "gs:///alphagenome/",
)

ANNOTATION_FIELDS = (
    "gtf_feather_path",
    "pas_feather_path",
    "splice_site_starts_feather_path",
    "splice_site_ends_feather_path",
    "calibration_path",
)

# The genome comes from Galaxy's own hg38/mm10 rather than DeepMind's GENCODE
# FASTA; primary chromosomes are identical between the two, but a genome from
# the wrong build would silently give wrong predictions, so check chr1's length.
CHR1_LENGTH = {
    "human": 248_956_422,
    "mouse": 195_471_971,
}

CHECKPOINT_MARKER = "_CHECKPOINT_METADATA"

# tarfile's data filter doesn't limit sizes, so cap what an archive may unpack
# into the job directory. A real checkpoint is a few GB in a few hundred files.
MAX_CHECKPOINT_BYTES = 20 * 1024**3
MAX_CHECKPOINT_MEMBERS = 10_000


def add_model_arguments(parser):
    parser.add_argument("--api-key", default=None, help="AlphaGenome API key (or set ALPHAGENOME_API_KEY)")
    parser.add_argument("--model-version", default="ALL_FOLDS", choices=MODEL_VERSIONS,
                        help="API model version; FOLD_N held that part of the genome out of training")
    parser.add_argument("--checkpoint", default=None,
                        help="tar archive of AlphaGenome model weights; runs the model locally instead of via the API")
    parser.add_argument("--genome-fasta", default=None,
                        help="Indexed hg38 or mm10 FASTA for local runs (.fai alongside)")
    parser.add_argument("--annotation-dir", default=None,
                        help="AlphaGenome annotation directory for local runs (mirrors the alphagenome bucket layout)")


def get_api_key(args):
    """Return the API key, or exit if the API backend was requested without one."""
    api_key = args.api_key or os.environ.get("ALPHAGENOME_API_KEY")
    if not api_key and not args.checkpoint:
        logging.error("No API key provided. Set ALPHAGENOME_API_KEY or use --api-key")
        sys.exit(1)
    return api_key


def parse_ontology_terms(text):
    """Split a comma-separated ontology filter; None (every track) when it's blank."""
    # An empty list would select no tracks at all on the local backend.
    terms = [t.strip() for t in (text or "").split(",") if t.strip()]
    return terms or None


def is_local(model):
    return not isinstance(model, dna_client.DnaClient)


def create_model(args, api_key, checkpoint_dir):
    if checkpoint_dir:
        return create_local_model(checkpoint_dir, args.genome_fasta, args.annotation_dir, args.organism)
    return dna_client.create(api_key, model_version=dna_client.ModelVersion[args.model_version])


def limited_data_filter():
    """tarfile's "data" filter, plus the size and file-count caps."""
    seen = {"bytes": 0, "members": 0}

    def check(member, path):
        member = tarfile.data_filter(member, path)
        seen["members"] += 1
        seen["bytes"] += member.size
        if seen["members"] > MAX_CHECKPOINT_MEMBERS:
            raise ValueError(f"The model weights archive holds more than {MAX_CHECKPOINT_MEMBERS:,} files")
        if seen["bytes"] > MAX_CHECKPOINT_BYTES:
            raise ValueError(f"The model weights archive unpacks to more than {MAX_CHECKPOINT_BYTES:,} bytes")
        return member

    return check


def extract_checkpoint(archive, dest):
    """Unpack a weights archive and return the directory holding the checkpoint.

    Kaggle and Hugging Face downloads differ in whether the checkpoint sits at
    the archive root or one directory down, so search for the Orbax marker.
    """
    if not tarfile.is_tarfile(archive):
        raise ValueError("Model weights must be a .tar or .tar.gz archive of an AlphaGenome checkpoint")
    with tarfile.open(archive, "r:*") as tar:
        try:
            tar.extractall(dest, filter=limited_data_filter())
        except (tarfile.LinkOutsideDestinationError, tarfile.AbsoluteLinkError) as e:
            raise ValueError(
                f"{e}. A Hugging Face download keeps its files behind symlinks; "
                "pack it with tar's -h option so the archive holds the files themselves."
            ) from e
    roots = [dirpath for dirpath, _, files in os.walk(dest) if CHECKPOINT_MARKER in files]
    if len(roots) != 1:
        raise ValueError(
            f"Expected exactly one AlphaGenome checkpoint (a directory containing {CHECKPOINT_MARKER}) "
            f"in the model weights archive, found {len(roots)}"
        )
    return os.path.abspath(roots[0])


def check_genome(genome_fasta, organism_name):
    # pyfaidx is opened with build_index=False, and reference storage is
    # usually read-only anyway, so the index has to exist already.
    fai = genome_fasta + ".fai"
    if not os.path.exists(fai):
        raise FileNotFoundError(f"FASTA index not found: {fai}")
    lengths = {}
    with open(fai) as fh:
        for line in fh:
            if line.strip():
                name, length = line.split("\t")[:2]
                lengths[name] = int(length)
    expected = CHR1_LENGTH[organism_name]
    if lengths.get("chr1") != expected:
        raise ValueError(
            f"The selected reference genome does not look like {'hg38' if organism_name == 'human' else 'mm10'} "
            f"(chr1 should be {expected:,} bp, found {lengths.get('chr1')}). Pick the genome that matches the organism."
        )


def prepare_local_inputs(args):
    """Check the local-run inputs and unpack the weights; returns the checkpoint directory.

    Returns None for API runs. Scripts call this before their fixture branch, so
    CI covers it without a real model and bad inputs fail before any parsing.
    """
    if not args.checkpoint:
        return None
    if args.genome_fasta:
        check_genome(args.genome_fasta, args.organism)
    return extract_checkpoint(args.checkpoint, os.path.abspath("alphagenome_checkpoint"))


def local_organism_settings(genome_fasta, annotation_dir, organism_name):
    # Imported here so API and fixture runs don't pay for loading JAX.
    from alphagenome_research.model import dna_model

    # Either may be None: predict_sequence needs neither, interval and variant
    # methods need the genome, and variant scorers need the annotations.
    organism = ORGANISMS[organism_name]
    defaults = dna_model.default_organism_settings()[organism]
    paths = {"fasta_path": genome_fasta or None}
    for field in ANNOTATION_FIELDS:
        url = getattr(defaults, field)
        if url is None or not annotation_dir:
            paths[field] = None
            continue
        prefix = next((p for p in ANNOTATION_URL_PREFIXES if url.startswith(p)), None)
        if prefix is None:
            raise ValueError(f"Unrecognised default annotation location for {field}: {url}")
        path = os.path.join(annotation_dir, url[len(prefix):])
        if not os.path.exists(path):
            raise FileNotFoundError(
                f"Annotation file for {field} not found: {path}. The AlphaGenome annotation data "
                "for this organism is incomplete; ask your Galaxy administrator to reinstall it "
                "with the AlphaGenome annotation data manager."
            )
        paths[field] = path
    # The model's heads index per-organism arrays by a fixed organism index
    # (human 0, mouse 1), so both organisms have to be present, in that order.
    # Empty settings only load the bundled track metadata.
    settings = {o: dna_model.OrganismSettings() for o in ORGANISMS.values()}
    settings[organism] = dna_model.OrganismSettings(**paths)
    return settings


def create_local_model(checkpoint_dir, genome_fasta, annotation_dir, organism_name):
    # Imported here so API and fixture runs don't pay for loading JAX.
    import jax
    from alphagenome_research.model import dna_model

    organism_settings = local_organism_settings(genome_fasta, annotation_dir, organism_name)

    devices = jax.devices()
    logging.info("JAX devices: %s", ", ".join(str(d) for d in devices))
    # alphagenome_research refuses to fall back to CPU unless it's handed the
    # device explicitly; leave GPU/TPU selection to its own default.
    device = None
    if all(d.platform == "cpu" for d in devices):
        logging.warning("No GPU visible to JAX; local AlphaGenome inference will be very slow")
        device = devices[0]

    logging.info("Loading local AlphaGenome checkpoint from %s", checkpoint_dir)
    return dna_model.create(
        checkpoint_dir,
        organism_settings=organism_settings,
        device=device,
    )
