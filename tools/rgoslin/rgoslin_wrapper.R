#!/usr/bin/env Rscript

# Load rgoslin
suppressPackageStartupMessages({
    library(rgoslin)
})

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

input <- args[1]
column <- as.integer(args[2])
has_header <- as.logical(args[3])
grammar <- args[4]
full_output <- as.logical(args[5])
output_full <- args[6]
output_summary <- args[7]

# Read input data: keep every value as text, do not treat quotes
# specially and only treat empty cells as missing
df <- read.delim(
    input,
    header = has_header,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    colClasses = "character",
    na.strings = ""
)

# Resolve target column
if (is.na(column) || column < 1 || column > ncol(df)) {
    stop("Invalid lipid name column selection.", call. = FALSE)
}

lipid_names <- df[[column]]
lipid_names[is.na(lipid_names)] <- ""

# Parse with all grammars (default) or with the selected grammar only
if (grammar == "auto") {
    parsed_results <- parseLipidNames(lipidNames = lipid_names)
} else {
    parsed_results <- parseLipidNames(lipidNames = lipid_names, grammar = grammar)
}

empty_idx <- trimws(lipid_names) == ""
parsed_results$Message[empty_idx] <- "No lipid name provided."

# Avoid duplicate column names: rgoslin columns whose name already
# exists in the input table get the prefix "rgoslin."
add_results <- function(input_df, results) {
    clash <- names(results) %in% names(input_df)
    names(results)[clash] <- paste0("rgoslin.", names(results)[clash])
    cbind(input_df, results)
}

write_tsv <- function(x, file) {
    write.table(
        x,
        file = file,
        sep = "\t",
        quote = FALSE,
        row.names = FALSE,
        na = ""
    )
}

# Full output with all generated columns
if (full_output) {
    write_tsv(add_results(df, parsed_results), output_full)
}

# Summary output with selected columns
summary_cols <- c(
    "Normalized.Name", "Grammar", "Message",
    "Lipid.Maps.Category", "Lipid.Maps.Main.Class",
    "Species.Name", "Molecular.Species.Name",
    "Level", "Total.C", "Total.DB", "Mass", "Sum.Formula"
)

write_tsv(
    add_results(df, parsed_results[, summary_cols, drop = FALSE]),
    output_summary
)
