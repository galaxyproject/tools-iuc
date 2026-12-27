# Plot a dominoSignal object. Parameters are read from the JSON file written
# by Galaxy (<inputs data_style="paths"/>). The figure is written to
# 'plot_output' in the working directory.

suppressPackageStartupMessages({
    library(dominoSignal)
    library(jsonlite)
    library(ComplexHeatmap)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) {
    stop("Usage: plot_domino.R <params.json>")
}
params <- fromJSON(args[1], simplifyVector = FALSE)
set.seed(42)

dom <- readRDS(params$domino)
if (!is(dom, "domino")) {
    stop("The input RDS file does not contain a domino object.")
}
if (!isTRUE(dom@misc$build)) {
    stop("The domino object has not been built. Run 'dominoSignal build' first.")
}

split_list <- function(x) {
    if (!has_text(x)) {
        return(NULL)
    }
    v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
    v[nzchar(v)]
}

has_text <- function(x) {
    !is.null(x) && nzchar(trimws(x))
}

as_flag <- function(x) {
    isTRUE(x) || identical(x, "true")
}

as_threshold <- function(x, default) {
    if (is.null(x)) default else x
}

clusters <- levels(dom@clusters)
check_clusters <- function(x, what) {
    bad <- setdiff(x, clusters)
    if (length(bad) > 0) {
        stop(
            "Unknown ", what, ": ", paste(bad, collapse = ", "),
            ". Available clusters: ", paste(clusters, collapse = ", ")
        )
    }
}

p <- params$plot
type <- p$plot_type

# For heatmaps, a filter that removes every row breaks ComplexHeatmap: fail
# with a readable message instead.
check_signaling <- function(mat) {
    if (is.null(mat) || length(mat) == 0 || all(mat == 0)) {
        stop(
            "No signaling to plot with the chosen settings. Try less strict ",
            "thresholds when building the domino object."
        )
    }
}

fmt <- params$output_format
out <- "plot_output"
width <- params$width
height <- params$height
if (fmt == "pdf") {
    grDevices::pdf(out, width = width, height = height)
} else if (fmt == "png") {
    grDevices::png(out, width = width, height = height, units = "in", res = params$dpi)
} else if (fmt == "svg") {
    grDevices::svg(out, width = width, height = height)
} else {
    stop("Unknown output format: ", fmt)
}

res <- switch(type,
    feat_heatmap = feat_heatmap(
        dom,
        feats = split_list(p$feats),
        bool = as_flag(p$bool$bool),
        bool_thresh = as_threshold(p$bool$bool_thresh, 0.2),
        norm = p$norm,
        use_raster = FALSE
    ),
    cor_heatmap = cor_heatmap(
        dom,
        bool = as_flag(p$bool$bool),
        bool_thresh = as_threshold(p$bool$bool_thresh, 0.15),
        feats = split_list(p$feats),
        recs = split_list(p$recs),
        mark_connections = p$mark_connections,
        use_raster = FALSE
    ),
    signaling_heatmap = {
        check_signaling(dom_signaling(dom))
        clusts <- split_list(p$clusts)
        check_clusters(clusts, "cluster(s)")
        signaling_heatmap(
            dom,
            clusts = clusts,
            min_thresh = as_threshold(p$min_thresh, -Inf),
            max_thresh = as_threshold(p$max_thresh, Inf),
            scale = p$scale,
            normalize = p$normalize,
            use_raster = FALSE
        )
    },
    incoming_signaling_heatmap = {
        check_clusters(p$rec_clust, "receiving cluster")
        check_signaling(dom@cl_signaling_matrices[[p$rec_clust]])
        clusts <- split_list(p$clusts)
        check_clusters(clusts, "cluster(s)")
        incoming_signaling_heatmap(
            dom,
            rec_clust = p$rec_clust,
            clusts = clusts,
            min_thresh = as_threshold(p$min_thresh, -Inf),
            max_thresh = as_threshold(p$max_thresh, Inf),
            scale = p$scale,
            normalize = p$normalize,
            use_raster = FALSE
        )
    },
    signaling_network = {
        check_signaling(dom_signaling(dom))
        out_cl <- split_list(p$outgoing_clusts)
        in_cl <- split_list(p$incoming_clusts)
        check_clusters(c(out_cl, in_cl), "cluster(s)")
        signaling_network(
            dom,
            edge_weight = p$edge_weight,
            showOutgoingSignalingClusts = out_cl,
            showIncomingSignalingClusts = in_cl,
            min_thresh = as_threshold(p$min_thresh, -Inf),
            max_thresh = as_threshold(p$max_thresh, Inf),
            normalize = p$normalize,
            scale = p$scale,
            layout = p$layout,
            scale_by = p$scale_by,
            vert_scale = p$vert_scale
        )
    },
    gene_network = {
        check_clusters(p$clust, "receiving cluster")
        out_cl <- if (has_text(p$outgoing_clust)) trimws(p$outgoing_clust) else NULL
        check_clusters(out_cl, "sending cluster")
        check_signaling(dom@cl_signaling_matrices[[p$clust]])
        gene_network(dom, clust = p$clust, OutgoingSignalingClust = out_cl, layout = p$layout)
    },
    circos_ligand_receptor = {
        if (!p$receptor %in% names(dom@linkages$rec_lig)) {
            stop(
                "Receptor '", p$receptor, "' is not in the domino object. Receptors are ",
                "named as in the database (e.g. complex names such as IL7_receptor)."
            )
        }
        circos_ligand_receptor(
            dom,
            receptor = p$receptor,
            ligand_expression_threshold = p$ligand_expression_threshold
        )
    },
    cor_scatter = {
        if (!p$tf %in% rownames(dom_tf_activation(dom))) {
            stop("Transcription factor '", p$tf, "' is not in the domino object.")
        }
        if (!p$rec %in% rownames(dom_zscores(dom))) {
            stop("Receptor gene '", p$rec, "' is not in the expression data of the domino object.")
        }
        cor_scatter(dom, tf = p$tf, rec = p$rec, remove_rec_dropout = p$remove_rec_dropout)
    },
    stop("Unknown plot type: ", type)
)

if (is(res, "Heatmap") || is(res, "HeatmapList")) {
    ComplexHeatmap::draw(res)
} else if (is(res, "ggplot")) {
    print(res)
}
invisible(grDevices::dev.off())
