# Build a dominoSignal object from expression data, TF activity (pySCENIC or
# any activity matrix with a regulon network) and a CellPhoneDB database.
# Parameters are read from the JSON file written by
# Galaxy (<inputs data_style="paths"/>). Results are written to the working
# directory: domino.rds, linkages.tsv and signaling.tsv.

suppressPackageStartupMessages({
    library(dominoSignal)
    library(jsonlite)
    library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
    stop("Usage: build_domino.R <params.json>")
}
params <- fromJSON(args[1], simplifyVector = FALSE)

set.seed(42)

sniff_sep <- function(path) {
    first <- readLines(path, n = 1, warn = FALSE)
    if (grepl("\t", first, fixed = TRUE)) "\t" else ","
}

read_table_auto <- function(path, ...) {
    utils::read.table(
        path,
        sep = sniff_sep(path), header = TRUE, quote = "\"",
        check.names = FALSE, stringsAsFactors = FALSE, comment.char = "", ...
    )
}

# ---------------------------------------------------------------- expression
load_expression <- function(expr) {
    type <- expr$input_type
    if (type == "sce") {
        suppressPackageStartupMessages(library(SingleCellExperiment))
        obj <- readRDS(expr$sce_input)
        if (!is(obj, "SingleCellExperiment")) {
            stop("The input RDS file does not contain a SingleCellExperiment object.")
        }
        for (a in c(expr$counts_assay, expr$norm_assay)) {
            if (!a %in% assayNames(obj)) {
                stop(
                    "Assay '", a, "' not found. Available assays: ",
                    paste(assayNames(obj), collapse = ", ")
                )
            }
        }
        if (!expr$cluster_column %in% colnames(colData(obj))) {
            stop(
                "Column '", expr$cluster_column, "' not found in colData. Available columns: ",
                paste(colnames(colData(obj)), collapse = ", ")
            )
        }
        counts <- assay(obj, expr$counts_assay)
        norm <- assay(obj, expr$norm_assay)
        clusters <- colData(obj)[[expr$cluster_column]]
        names(clusters) <- colnames(obj)
        is_z <- FALSE
    } else if (type == "seurat") {
        suppressPackageStartupMessages(library(SeuratObject))
        obj <- readRDS(expr$seurat_input)
        if (!is(obj, "Seurat")) {
            stop("The input RDS file does not contain a Seurat object.")
        }
        assay_name <- if (!is.null(expr$assay) && nzchar(expr$assay)) expr$assay else DefaultAssay(obj)
        if (!assay_name %in% Assays(obj)) {
            stop(
                "Assay '", assay_name, "' not found. Available assays: ",
                paste(Assays(obj), collapse = ", ")
            )
        }
        if (is(obj[[assay_name]], "Assay5") && length(Layers(obj[[assay_name]], search = "counts")) > 1) {
            obj[[assay_name]] <- JoinLayers(obj[[assay_name]])
        }
        counts <- LayerData(obj, assay = assay_name, layer = "counts")
        norm <- LayerData(obj, assay = assay_name, layer = "data")
        if (!expr$cluster_column %in% colnames(obj[[]])) {
            stop(
                "Column '", expr$cluster_column, "' not found in the cell metadata. Available columns: ",
                paste(colnames(obj[[]]), collapse = ", ")
            )
        }
        clusters <- obj[[]][[expr$cluster_column]]
        names(clusters) <- colnames(obj)
        is_z <- FALSE
    } else if (type == "tabular") {
        counts <- as.matrix(read_table_auto(expr$counts_input, row.names = 1))
        norm <- as.matrix(read_table_auto(expr$norm_input, row.names = 1))
        cl <- read_table_auto(expr$clusters_input)
        if (ncol(cl) < 2) {
            stop("The cluster table needs at least two columns: cell barcode and cluster.")
        }
        clusters <- as.character(cl[[2]])
        names(clusters) <- as.character(cl[[1]])
        is_z <- expr$norm_type == "zscore"
    } else {
        stop("Unknown expression input type: ", type)
    }
    clusters <- clusters[!is.na(clusters)]
    clusters <- stats::setNames(factor(as.character(clusters)), names(clusters))
    list(counts = counts, norm = norm, clusters = clusters, is_z = is_z)
}

# -------------------------------------------------------------- TF activity
read_regulons <- function(path) {
    raw <- utils::read.table(
        path,
        sep = sniff_sep(path), header = FALSE, quote = "\"",
        check.names = FALSE, stringsAsFactors = FALSE, comment.char = "",
        colClasses = "character", fill = TRUE
    )
    if (nrow(raw) >= 3 && raw[1, 1] == "" && raw[3, 1] == "TF") {
        # pySCENIC ctx output: three header lines from a pandas MultiIndex
        header <- c(raw[3, 1:2], raw[2, -(1:2)])
        raw <- raw[-(1:3), , drop = FALSE]
    } else {
        header <- raw[1, ]
        raw <- raw[-1, , drop = FALSE]
    }
    colnames(raw) <- unlist(header)
    missing <- setdiff(c("TF", "TargetGenes"), colnames(raw))
    if (length(missing) > 0) {
        stop(
            "The regulon table lacks the column(s): ", paste(missing, collapse = ", "),
            ". Expected the pySCENIC 'ctx' output (regulons/motifs CSV)."
        )
    }
    raw
}

clean_regulon_names <- function(x) {
    sub("(\\(\\+\\)|\\.\\.\\.)$", "", x)
}

# TF activity matrix with TFs as rows and cells as columns. Either orientation
# is accepted: pySCENIC and decoupler both write cells as rows.
read_activity <- function(path, cells, clean_names) {
    act <- as.matrix(read_table_auto(path, row.names = 1))
    if (!is.numeric(act)) {
        stop("The TF activity matrix contains non-numeric values.")
    }
    if (sum(rownames(act) %in% cells) > sum(colnames(act) %in% cells)) {
        act <- t(act)
    }
    if (clean_names) {
        rownames(act) <- clean_regulon_names(rownames(act))
    }
    dups <- unique(rownames(act)[duplicated(rownames(act))])
    if (length(dups) > 0) {
        stop(
            "Transcription factor names are duplicated in the activity matrix",
            if (clean_names) " after removing the '(+)' suffix" else "",
            ": ", paste(head(dups, 10), collapse = ", ")
        )
    }
    act
}

# Long-format regulon network (one row per TF-target pair), e.g. CollecTRI or
# DoRothEA as used by decoupler.
read_network <- function(path, source_col, target_col) {
    net <- read_table_auto(path, colClasses = "character", na.strings = character(0))
    missing <- setdiff(c(source_col, target_col), colnames(net))
    if (length(missing) > 0) {
        stop(
            "The regulon network lacks the column(s): ", paste(missing, collapse = ", "),
            ". Available columns: ", paste(colnames(net), collapse = ", ")
        )
    }
    net <- net[nzchar(net[[source_col]]) & nzchar(net[[target_col]]), , drop = FALSE]
    lapply(split(net[[target_col]], net[[source_col]]), unique)
}

# ----------------------------------------------------------------- CellPhoneDB
# Read every column as text and keep empty cells as "": otherwise columns that
# are entirely empty (e.g. uniprot_3) become NA and leak into complex members.
read_csv_db <- function(path) {
    if (is.null(path)) {
        return(NULL)
    }
    read_table_auto(path, colClasses = "character", na.strings = character(0))
}

db <- params$database
rl_map <- create_rl_map_cellphonedb(
    genes = read_csv_db(db$genes),
    proteins = read_csv_db(db$proteins),
    interactions = read_csv_db(db$interactions),
    complexes = read_csv_db(db$complexes),
    database_name = db$database_name
)
message("Receptor-ligand map: ", nrow(rl_map), " interactions")

# ----------------------------------------------------------------- assemble
expr <- load_expression(params$expression)
counts <- expr$counts
norm <- expr$norm
clusters <- expr$clusters

tf_in <- params$tf$tf_source
all_cells <- union(colnames(norm), names(clusters))
if (tf_in$tf_source_type == "pyscenic") {
    auc <- read_activity(tf_in$auc, all_cells, clean_names = TRUE)
    regulons <- read_regulons(tf_in$regulons)
    regulons$TF <- clean_regulon_names(regulons$TF)
    tf_targets <- create_regulon_list_scenic(regulons = regulons)
} else if (tf_in$tf_source_type == "generic") {
    auc <- read_activity(tf_in$activity, all_cells, clean_names = FALSE)
    tf_targets <- read_network(tf_in$network, tf_in$source_column, tf_in$target_column)
} else {
    stop("Unknown TF activity source: ", tf_in$tf_source_type)
}
no_targets <- setdiff(rownames(auc), names(tf_targets))
if (length(no_targets) == nrow(auc)) {
    stop(
        "None of the transcription factors in the activity matrix have targets in the ",
        "regulon table. Check that TF names match."
    )
}
if (length(no_targets) > 0) {
    message(
        length(no_targets), " TF(s) in the activity matrix have no targets in the regulon table: ",
        paste(head(no_targets, 10), collapse = ", ")
    )
}

cells <- Reduce(intersect, list(colnames(counts), colnames(norm), names(clusters), colnames(auc)))
if (length(cells) == 0) {
    stop(
        "No cell barcodes are shared between the expression data, the cluster ",
        "assignments and the TF activity matrix."
    )
}
n_all <- length(union(colnames(norm), colnames(auc)))
if (length(cells) < n_all) {
    message(
        "Using ", length(cells), " cells shared by all inputs (", n_all - length(cells),
        " cells dropped)."
    )
}

if (params$advanced$restrict_genes) {
    db_genes <- unique(unlist(strsplit(c(rl_map$gene_A, rl_map$gene_B), ",")))
    keep <- intersect(rownames(norm), db_genes)
    if (length(keep) == 0) {
        stop(
            "None of the receptor or ligand genes in the database were found in the ",
            "expression data. Check that gene symbols match (e.g. human vs. mouse)."
        )
    }
    message("Keeping ", length(keep), " of ", nrow(norm), " genes found in the database")
    norm <- norm[keep, , drop = FALSE]
    counts <- counts[intersect(rownames(counts), keep), , drop = FALSE]
}

counts <- counts[, cells, drop = FALSE]
if (!is(counts, "dgCMatrix")) {
    counts <- methods::as(methods::as(methods::as(as.matrix(counts), "dMatrix"), "generalMatrix"), "CsparseMatrix")
}
norm <- as.matrix(norm[, cells, drop = FALSE])
clusters <- droplevels(clusters[cells])
auc <- auc[, cells, drop = FALSE]

if (expr$is_z) {
    z_scores <- norm
} else {
    # genes without variance give NaN after scaling and are dropped
    z_scores <- t(scale(t(norm)))
    z_scores <- z_scores[stats::complete.cases(z_scores), , drop = FALSE]
}

cr <- params$create
dom <- create_domino(
    rl_map = rl_map,
    features = auc,
    counts = counts,
    z_scores = z_scores,
    clusters = clusters,
    use_clusters = TRUE,
    tf_targets = tf_targets,
    verbose = TRUE,
    use_complexes = cr$use_complexes,
    rec_min_thresh = cr$rec_min_thresh,
    remove_rec_dropout = cr$remove_rec_dropout,
    tf_selection_method = "clusters"
)

unlimited <- function(x) if (x == 0) Inf else x
bd <- params$build
dom <- build_domino(
    dom = dom,
    max_tf_per_clust = unlimited(bd$max_tf_per_clust),
    min_tf_pval = bd$min_tf_pval,
    max_rec_per_tf = unlimited(bd$max_rec_per_tf),
    rec_tf_cor_threshold = bd$rec_tf_cor_threshold,
    min_rec_percentage = bd$min_rec_percentage
)

saveRDS(dom, "domino.rds")

# ------------------------------------------------------------------ tables
# One row per cluster / transcription factor / receptor / incoming ligand.
# dom_linkages(by_cluster = TRUE) returns clust_tf for "tf-receptor" in
# dominoSignal 1.4.1, so read the cluster-specific TF-receptor list directly.
link <- dom@linkages$clust_tf_rec
tf_p <- dom_de(dom)
rows <- list()
for (cl in names(link)) {
    for (tf in names(link[[cl]])) {
        for (rec in link[[cl]][[tf]]) {
            ligs <- dom@linkages$rec_lig[[rec]]
            inc <- dom@linkages$clust_incoming_lig[[cl]]
            ligs <- if (is.null(ligs)) character(0) else intersect(ligs, inc)
            if (length(ligs) == 0) {
                ligs <- NA_character_
            }
            rows[[length(rows) + 1]] <- data.frame(
                cluster = cl, tf = tf, tf_pvalue = signif(tf_p[tf, cl], 6),
                receptor = rec, ligand = ligs,
                stringsAsFactors = FALSE
            )
        }
    }
}
linkages <- if (length(rows) > 0) {
    do.call(rbind, rows)
} else {
    data.frame(
        cluster = character(0), tf = character(0), tf_pvalue = numeric(0),
        receptor = character(0), ligand = character(0)
    )
}
utils::write.table(linkages, "linkages.tsv",
    sep = "\t", quote = FALSE,
    row.names = FALSE, na = ""
)

# Summed cluster-to-cluster signaling (rows: receiving, columns: sending).
sig <- as.matrix(dom_signaling(dom))
if (length(sig) == 0) {
    # nothing passed the thresholds: report zero signaling between all clusters
    cl_names <- levels(dom@clusters)
    sig <- matrix(0,
        nrow = length(cl_names), ncol = length(cl_names),
        dimnames = list(paste0("R_", cl_names), paste0("L_", cl_names))
    )
}
rownames(sig) <- sub("^R_", "", rownames(sig))
colnames(sig) <- sub("^L_", "", colnames(sig))
sig_df <- data.frame(receiving_cluster = rownames(sig), signif(sig, 6), check.names = FALSE)
utils::write.table(sig_df, "signaling.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

message("Built domino object with ", nrow(linkages), " cluster/TF/receptor/ligand linkages")
