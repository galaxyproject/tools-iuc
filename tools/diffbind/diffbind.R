suppressPackageStartupMessages(library(DiffBind))
options(useFancyQuotes = FALSE)

args <- commandArgs(trailingOnly = TRUE)
opt <- rjson::fromJSON(file = args[1])
cores <- as.integer(args[2])
method <- switch(opt$method,
    DBA_DESEQ2 = DBA_DESEQ2,
    DBA_EDGER = DBA_EDGER
)

fail <- function(...) stop(..., call. = FALSE)

groups <- opt$groups
conditions <- vapply(groups, function(group) group$name, character(1))
if (anyDuplicated(conditions)) {
    fail("Group names must be unique.")
}

has_controls <- any(lengths(lapply(groups, `[[`, "controls")) > 0)
has_blocks <- any(vapply(groups, function(group) nzchar(group$blocks), logical(1)))
if (opt$greylist && !has_controls) {
    fail("Greylist generation requires control BAMs for every sample.")
}
control_subtraction <- opt$control_subtraction
if (is.null(control_subtraction)) {
    control_subtraction <- "auto"
}
if (!is.character(control_subtraction) || length(control_subtraction) != 1L ||
    !control_subtraction %in% c("auto", "never", "always")) {
    fail("Invalid control subtraction mode.")
}
if (control_subtraction == "always" && !has_controls) {
    fail("Control subtraction mode 'always' requires control BAMs for every sample.")
}

group_samples <- lapply(seq_along(groups), function(i) {
    group <- groups[[i]]
    n <- length(group$peaks)
    if (n < 2 || length(group$reads) != n) {
        fail("Group ", i, " must have at least two samples and one read BAM per peak file.")
    }
    if (has_controls && length(group$controls) != n) {
        fail("Group ", i, " must have one control BAM per sample when using controls.")
    }
    samples <- data.frame(
        SampleID = unlist(group$samples), Condition = group$name,
        Peaks = unlist(group$peaks), bamReads = unlist(group$reads)
    )
    if (has_controls) {
        samples$bamControl <- unlist(group$controls)
    }
    if (has_blocks) {
        blocks <- trimws(strsplit(group$blocks, ",", fixed = TRUE)[[1]])
        if (length(blocks) != n || any(!nzchar(blocks))) {
            fail("Group ", i, " must have one block label per sample when blocking.")
        }
        samples$Block <- blocks
    }
    samples
})
sample_table <- do.call(rbind, group_samples)
# Keep the peak identifiers as labels, but ensure a unique ID even if names collide.
sample_table$SampleID <- make.unique(sample_table$SampleID, sep = "_")

design <- "~ Condition"
if (has_blocks) {
    # DiffBind imports Replicate as an integer. Map the same label to the same
    # integer across all conditions; DiffBind treats the resulting values as levels.
    sample_table$Replicate <- match(sample_table$Block, unique(sample_table$Block))
    if (length(unique(sample_table$Replicate)) < 2) {
        fail("Blocking requires at least two different block labels.")
    }
    design <- "~ Replicate + Condition"
    model <- model.matrix(as.formula(design), data = transform(sample_table, Replicate = factor(Replicate)))
    if (qr(model)$rank < ncol(model) || nrow(model) <= ncol(model)) {
        fail("Blocking design is confounded or has no residual degrees of freedom. Check the block labels across groups.")
    }
}

if (opt$mode == "single") {
    if (length(groups) != 2) {
        fail("Use ordered comparisons to analyze more than two groups.")
    }
    comparisons <- list(c(1L, 2L))
} else {
    comparisons <- opt$comparisons
}
labels <- vapply(comparisons, function(pair) {
    pair <- unlist(pair)
    if (any(pair < 1 | pair > length(groups)) || pair[1] == pair[2]) {
        fail("Each comparison must specify two different, existing group numbers.")
    }
    paste(conditions[pair], collapse = "_vs_")
}, character(1))
if (anyDuplicated(vapply(comparisons, function(pair) paste(unlist(pair), collapse = ":"), character(1)))) {
    fail("An ordered comparison may only be specified once.")
}
labels <- make.unique(labels, sep = "_")

overlap <- opt$minoverlap
if (overlap <= 0 || overlap > nrow(sample_table) || (overlap > 1 && overlap != floor(overlap))) {
    fail("Minimum peakset overlap must be a fraction in (0, 1) or a whole number up to the total number of samples.")
}

# DiffBind 3.20 reads peak files with read.table and uses their starts directly
# in GRanges. Convert BED starts to 1-based before counting or masking peaks.
# R's readLines detects gzip by its contents, including BGZF-compressed BED.
prepare_peaks <- function(path, id) {
    lines <- readLines(path, warn = FALSE)
    lines <- lines[!grepl("^\\s*(#|$|(track|browser)(\\s|$))", lines, perl = TRUE)]
    dest <- paste0("dba_", path)
    if (!length(lines)) {
        file.create(dest)
        return(dest)
    }
    peaks <- read.table(text = lines, sep = "\t", quote = "", comment.char = "", colClasses = "character")
    if (ncol(peaks) < 3L || any(!grepl("^[0-9]+$", c(peaks[[2]], peaks[[3]])))) {
        fail("Invalid BED coordinates for sample ", id, ". Expected three BED columns with integer coordinates.")
    }
    start <- suppressWarnings(as.integer(peaks[[2]]))
    end <- suppressWarnings(as.integer(peaks[[3]]))
    if (anyNA(start) || anyNA(end) || any(start < 0L | end <= start)) {
        fail("Invalid BED coordinates for sample ", id, ". Expected 0 <= start < end.")
    }
    score <- if (opt$scorecol == 0L || ncol(peaks) == 3L) {
        rep(1, length(start))
    } else {
        if (opt$scorecol > ncol(peaks)) {
            fail("Peak score column is missing for sample ", id, ". Choose the correct column or 0 for unscored peaks.")
        }
        suppressWarnings(as.numeric(peaks[[opt$scorecol]]))
    }
    if (any(!is.finite(score))) {
        fail("Peak scores must be numeric for sample ", id, ".")
    }
    # DiffBind divides by the maximum score, which is zero for all-zero peaksets.
    if (all(score == 0)) {
        warning("All peak scores are zero for sample ", id, "; using equal weights for this peakset.", call. = FALSE)
        score[] <- 1
    }
    peaks <- data.frame(chrom = peaks[[1]], start = start + 1L, end = end, score = score)
    # The upstream BED sorter loses chromosome names on a one-row peakset.
    if (nrow(peaks) == 1L) {
        peaks <- peaks[c(1L, 1L), ]
    }
    write.table(peaks, dest, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
    dest
}
sample_table$Peaks <- mapply(prepare_peaks, sample_table$Peaks, sample_table$SampleID, USE.NAMES = FALSE)

# prepare_peaks() creates 1-based closed intervals. DiffBind's mergePeaks only
# merges when the next start is strictly below the current end, so mergeOverlap
# 0 makes one-base overlaps merge after that coordinate conversion.
sample <- dba(
    sampleSheet = sample_table, peakFormat = "bed", scoreCol = 4L,
    bLowerScoreBetter = opt$lowerbetter, minOverlap = overlap,
    config = list(
        AnalysisMethod = method, cores = cores, RunParallel = cores > 1,
        mergeOverlap = 0
    )
)

if (opt$blacklist || opt$greylist) {
    set.seed(1)
    sample <- dba.blacklist(sample, blacklist = opt$blacklist, greylist = opt$greylist, cores = cores)
    if (opt$greylist && is.null(sample$greylist)) {
        fail("Could not generate a greylist. Check that the control BAM headers identify a supported assembly.")
    }
    if (opt$blacklist && is.null(sample$blacklist)) {
        warning("No ENCODE blacklist could be applied. Check the BAM headers and reference assembly.", call. = FALSE)
    }
}

summits <- if (!nzchar(opt$summits) || opt$summits == "None") 200L else as.integer(opt$summits)
subtract_controls <- switch(control_subtraction,
    auto = has_controls && is.null(sample$greylist),
    never = FALSE,
    always = TRUE
)
sample_count <- dba.count(sample,
    minOverlap = overlap, summits = if (summits == -1L) FALSE else summits,
    bSubControl = subtract_controls
)
if (subtract_controls && summits > 0L && !isTRUE(sample_count$bSubControl)) {
    # In 3.20, the internal re-count after summit centering drops bSubControl.
    # Recount the resulting windows explicitly using the intended setting.
    centered <- dba.peakset(sample_count, bRetrieve = TRUE)
    sample_count <- dba.count(sample, peaks = centered, summits = FALSE, bSubControl = TRUE)
}
# dba.count() drops this field from its result, so dba.normalize() would
# otherwise fall back to the greylist-only default and ignore the selected mode.
sample_count$bSubControl <- subtract_controls

sample_normalized <- switch(opt$normalization,
    full = dba.normalize(sample_count, method = method, normalize = DBA_NORM_LIB, library = DBA_LIBSIZE_FULL),
    background = dba.normalize(sample_count, method = method, normalize = DBA_NORM_NATIVE, background = TRUE),
    peaks = dba.normalize(sample_count, method = method, normalize = DBA_NORM_NATIVE, library = DBA_LIBSIZE_PEAKREADS)
)
sample_contrast <- sample_normalized
for (pair in comparisons) {
    sample_contrast <- dba.contrast(sample_contrast, design = design, contrast = c("Condition", conditions[unlist(pair)]))
}
sample_analyze <- dba.analyze(sample_contrast, method = method, bBlacklist = FALSE, bGreylist = FALSE)

write_tsv <- function(x, path, header = TRUE) {
    write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = header)
}

write_report <- function(report, path) {
    n <- nrow(report)
    result <- data.frame(
        Chrom = report[[1]], Start = report[[2]] - 1L, End = report[[3]],
        Name = rep("DiffBind", n), Score = rep(0L, n), Strand = rep(".", n)
    )
    stats <- report[, -(1:3), drop = FALSE]
    if (opt$format == "interval") {
        result$Comment <- if (n) {
            do.call(paste, c(list(result$End - result$Start), stats, sep = "|"))
        } else {
            character()
        }
        names(result)[1] <- "#Chrom"
    } else if (opt$format == "tabular") {
        names(stats)[names(stats) == "p-value"] <- "p.value"
        result <- cbind(result, stats)
    }
    write_tsv(result, path, header = opt$format != "bed")
}

plot_report <- function(i, label, n) {
    args <- list(DBA = sample_analyze, contrast = i, method = method, th = opt$th)
    # MA and volcano use all tested sites even if none passes the FDR cut-off.
    do.call(dba.plotMA, c(args, list(bSmooth = FALSE, bLoess = FALSE)))
    do.call(dba.plotVolcano, args)
    if (n >= 2) {
        do.call(dba.plotHeatmap, c(args, list(correlations = FALSE, cexCol = 0.8)))
        do.call(dba.plotPCA, c(args, list(label = DBA_ID, labelSize = 0.5)))
        do.call(dba.plotBox, c(args, list(notch = FALSE)))
    } else {
        plot.new()
        title(main = label)
        text(0.5, 0.5, sprintf("%d sites pass the FDR threshold.\nHeatmap, PCA and boxplot require at least two sites.", n))
    }
}

if (length(comparisons) > 1L) {
    dir.create("contrasts")
}
if (opt$plots) {
    pdf("plots.pdf")
}
for (i in seq_along(comparisons)) {
    # An empty thresholded report is NULL in DiffBind. Get its schema at th=1
    # and retain zero rows, rather than failing or dropping the output dataset.
    report <- dba.report(sample_analyze,
        contrast = i, method = method, th = 1,
        precision = 0, DataType = DBA_DATA_FRAME
    )
    if (is.null(report)) {
        fail("DiffBind returned no tested sites for ", labels[i], ".")
    }
    report <- report[which(report$FDR <= opt$th), , drop = FALSE]
    report <- report[order(report$FDR, report[["p-value"]]), , drop = FALSE]
    path <- if (length(comparisons) == 1L) {
        "sites"
    } else {
        file.path("contrasts", sprintf("%010d_%s.%s", i, labels[i], opt$format))
    }
    write_report(report, path)
    if (opt$plots) {
        plot_report(i, labels[i], nrow(report))
    }
}
if (opt$plots) {
    invisible(dev.off())
}

if (opt$bmatrix) {
    bmat <- dba.peakset(sample_normalized, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)
    names(bmat)[1:3] <- c("Chrom", "Start", "End")
    bmat$Start <- bmat$Start - 1L
    write_tsv(bmat, "bmatrix.tab")
}

if (opt$rdata) {
    save(sample_table, sample_count, sample_analyze, opt, file = "DiffBind_analysis.RData")
}

if (opt$info) {
    capture.output(
        {
            cat("dba.count Info\n\n")
            print(sample_count)
            cat("\ndba.analyze Info\n\n")
            print(sample_analyze)
            cat("\nNormalization\n\n")
            print(dba.normalize(sample_analyze, method = method, bRetrieve = TRUE))
            if (has_blocks) {
                cat("\nBlock labels (Replicate encodes the blocking factor)\n\n")
                print(sample_table[, c("SampleID", "Condition", "Block", "Replicate")], row.names = FALSE)
            }
            cat("\nSessionInfo\n\n")
            print(sessionInfo())
        },
        file = "DiffBind_analysis_info.txt"
    )
}

if (opt$frip) {
    frip <- dba.show(sample_count, attributes = c(DBA_ID, DBA_CONDITION, DBA_FRIP))
    if (!"FRiP" %in% names(frip)) {
        frip$FRiP <- NA_real_
    }
    write_tsv(frip, "frip.tsv")
}
