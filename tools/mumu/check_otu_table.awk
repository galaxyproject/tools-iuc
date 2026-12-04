# Check an OTU table before mumu reads it, and write a clean copy to stdout.
#
# mumu reads every column after the first as an integer and does not warn
# when it cannot: 1e+05 is read as 1, 0.9 as 0 and text as 0. This script:
#   - removes Windows line endings and skips empty lines;
#   - rewrites integers in scientific notation (1e+05), with a zero decimal
#     part (12.0) or with a plus sign (+12) as plain integers;
#   - stops with an error for decimals, negative numbers, empty cells, missing
#     values (NA), quoted values, other text, empty OTU names, lines that end
#     with a tab, and lines with a different number of columns from the first
#     line (with a hint when the first line lacks a name for the OTU column, as
#     R's write.table writes it).
# Duplicated OTU names are left to mumu, which stops with an error.
# Use: awk -f check_otu_table.awk otu_table.tsv > clean_table.tsv

BEGIN {
    FS = "\t"
    OFS = "\t"
    converted = 0
}

function fail(message) {
    printf "Error in the OTU or ASV table, line %d: %s\n", FNR, message > "/dev/stderr"
    failed = 1
    exit 1
}

function quoted_message() {
    return "the names are in quotes, as R's write.table writes them by default. Export the table again without quotes (in R, write.table(..., quote = FALSE, sep = \"\\t\")), so that the OTU or ASV names match those in the match list."
}

function column_name(i) {
    return "column " i " (" header[i] ")"
}

{ sub(/\r$/, "") }

/^[ \t]*$/ { next }

!seen_header {
    seen_header = 1
    columns = NF
    if (columns < 2) {
        fail("the first line has only one column. The table must be tab-separated, with OTU or ASV names in the first column and one column per sample.")
    }
    if ($NF == "") {
        fail("the first line ends with a tab, which adds a column with no name. Remove the tab at the end of each line.")
    }
    if ($0 ~ /(^|\t)"[^\t]*"(\t|$)/) {
        fail(quoted_message())
    }
    for (i = 1; i <= NF; i++) {
        header[i] = $i
    }
    print
    next
}

{
    if (NF != columns) {
        if (NF == columns + 1 && $NF == "") {
            fail("this line ends with a tab, which adds an empty column. Remove the tab at the end of each line.")
        }
        if (rows == 0 && NF == columns + 1) {
            fail(sprintf("this line has %d columns, but the first line has %d. The first line probably has no name for the column of OTU or ASV names, as R's write.table writes it: add one, such as OTU, at the start of the first line.", NF, columns))
        }
        fail(sprintf("this line has %d columns, but the first line has %d. Check that the file is tab-separated and that every line has a value for every sample.", NF, columns))
    }
    name = $1
    gsub(/^ +| +$/, "", name)
    if (name == "") {
        fail("column 1 is empty. Every line needs an OTU or ASV name.")
    }
    if (name ~ /^".*"$/) {
        fail(quoted_message())
    }
    for (i = 2; i <= NF; i++) {
        value = $i
        gsub(/^ +| +$/, "", value)
        if (value ~ /^[0-9]+$/) {
            $i = value
        } else if (value ~ /^[+]?[0-9]+(\.0*)?$/) {
            sub(/^[+]/, "", value)
            sub(/\..*/, "", value)
            $i = value
            converted++
        } else if (value ~ /^[+]?([0-9]+\.?[0-9]*|\.[0-9]+)[eE][+-]?[0-9]+$/) {
            number = value + 0
            if (number != int(number)) {
                fail(sprintf("%s holds %s, which is not an integer. mumu needs read counts, not proportions or decimals.", column_name(i), value))
            }
            if (number > 9007199254740992) {
                fail(sprintf("%s holds %s, which is too large to read exactly.", column_name(i), value))
            }
            $i = sprintf("%.0f", number)
            converted++
        } else if (value ~ /^-/) {
            fail(sprintf("%s holds %s. Read counts cannot be negative.", column_name(i), value))
        } else if (value ~ /^[+]?([0-9]+\.[0-9]*|\.[0-9]+)$/) {
            fail(sprintf("%s holds %s, which is not an integer. mumu needs read counts, not proportions or decimals.", column_name(i), value))
        } else if (value == "") {
            fail(sprintf("%s is empty. Every sample needs a read count (0 if absent).", column_name(i)))
        } else if (tolower(value) ~ /^(na|nan|n\/a|null)$/) {
            fail(sprintf("%s holds %s, a missing value. mumu would read it as 0 without warning. Give 0 where the OTU or ASV had no reads, or remove the sample.", column_name(i), value))
        } else if (value ~ /^[0-9][0-9.,]*$/ && value ~ /,/) {
            fail(sprintf("%s holds %s, with a comma. Write read counts as plain integers, without commas.", column_name(i), value))
        } else if (value ~ /^["'].*["']$/) {
            fail(sprintf("%s holds %s, in quotes. Export the table again without quotes (in R, write.table(..., quote = FALSE, sep = \"\\t\")).", column_name(i), value))
        } else {
            fail(sprintf("%s holds the text '%s'. All columns after the first must hold read counts, so remove sequence or taxonomy columns first (for example with the Cut tool).", column_name(i), substr(value, 1, 40)))
        }
    }
    rows++
    print
}

END {
    if (failed) {
        exit 1
    }
    if (!seen_header) {
        printf "Error in the OTU or ASV table: the file is empty.\n" > "/dev/stderr"
        exit 1
    }
    if (rows == 0) {
        printf "Error in the OTU or ASV table: there is a header line but no OTUs or ASVs.\n" > "/dev/stderr"
        exit 1
    }
    if (converted > 0) {
        printf "OTU or ASV table: %d values written in scientific notation, with a decimal point or with a plus sign (for example 1e+05, 12.0 or +12) were changed to integers.\n", converted > "/dev/stderr"
    }
}
