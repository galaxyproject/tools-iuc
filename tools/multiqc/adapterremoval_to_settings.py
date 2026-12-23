#!/usr/bin/env python3
"""Convert an AdapterRemoval v3 JSON report into an AdapterRemoval v2 settings file.

MultiQC's AdapterRemoval module reads the `*.settings` text report of
AdapterRemoval v2. AdapterRemoval v3 writes JSON instead, so this script turns
the JSON report into the v2 section layout that carries the same run statistics
and read length distributions. AdapterRemoval v2 settings files are copied
unchanged.
"""

import json
import re
import sys

READ_TYPES = ("read1", "read2", "merged", "singleton", "discarded")


def clean_version(version):
    match = re.search(r"\d+\.\d+\.\d+(?:-alpha\d+)?", str(version))
    return match.group(0) if match else str(version)


def block_lengths(block):
    if not block:
        return []
    return [int(value) for value in (block.get("lengths") or [])]


def block_input_reads(block):
    if not block:
        return 0
    if block.get("input_reads") is not None:
        return int(block["input_reads"])
    return sum(block_lengths(block))


def block_output_reads(block):
    if not block:
        return 0
    if block.get("output_reads") is not None:
        return int(block["output_reads"])
    return sum(block_lengths(block))


def row_lengths(blocks):
    return max([len(block_lengths(block)) for block in blocks if block] or [0])


def value_at(values, index):
    return values[index] if index < len(values) else 0


def is_v3_report(report):
    if not isinstance(report, dict):
        return False
    schema = str(report.get("$schema", ""))
    if "adapterremoval/schemas/" in schema:
        return True
    return all(key in report for key in ("meta", "summary", "output"))


def convert_v3_report(report):
    output = report.get("output") or {}
    blocks = {key: output.get(key) for key in READ_TYPES}
    version = clean_version((report.get("meta") or {}).get("version", "unknown"))

    adapters_reads = 0
    for step in report.get("processing") or []:
        if step.get("step") == "adapters":
            adapters_reads = int(step.get("reads", 0))

    total_input_reads = sum(block_input_reads(blocks[key]) for key in READ_TYPES)
    if total_input_reads == 0:
        total_input_reads = int(((report.get("summary") or {}).get("input") or {}).get("reads", 0))

    paired = blocks["read2"] is not None
    collapsed = paired and blocks["merged"] is not None

    # v3 ``input_reads`` counts input reads (a failed collapsed pair counts
    # twice), while ``lengths`` is the distribution of output reads (a failed
    # collapsed pair counts once). AdapterRemoval v2 has the same split: it
    # increments both discarded-mate counters for a failed collapsed pair but
    # adds only one entry to the Discarded length column. Keep ``input_reads``
    # for the summary count so it matches v2/MultiQC semantics.
    discarded_reads = block_input_reads(blocks["discarded"])
    singleton_reads = block_input_reads(blocks["singleton"])
    merged_input_reads = block_input_reads(blocks["merged"])
    retained_reads = sum(block_output_reads(blocks[key]) for key in ("read1", "read2", "merged", "singleton"))

    def length_row(values):
        return "\t".join(str(value) for value in values)

    if not paired:
        read1_lengths = block_lengths(blocks["read1"])
        discarded_lengths = block_lengths(blocks["discarded"])
        max_length = row_lengths((blocks["read1"], blocks["discarded"]))
        lines = [
            f"AdapterRemoval ver. {version}",
            "Trimming statistics converted from AdapterRemoval JSON report",
            "",
            "[Trimming statistics]",
            f"Total number of reads: {total_input_reads}",
            f"Number of unaligned reads: {max(0, total_input_reads - adapters_reads)}",
            f"Number of well aligned reads: {adapters_reads}",
            f"Number of discarded mate 1 reads: {discarded_reads}",
            f"Number of singleton mate 1 reads: {block_input_reads(blocks['read1'])}",
            f"Number of reads with adapters[1]: {adapters_reads}",
            f"Number of retained reads: {retained_reads}",
            "",
            "[Length distribution]",
            "Length\tMate1\tDiscarded\tAll",
        ]
        for length in range(max_length):
            mate1 = value_at(read1_lengths, length)
            discarded = value_at(discarded_lengths, length)
            lines.append(length_row([length, mate1, discarded, mate1 + discarded]))
        return "\n".join(lines) + "\n"

    # AdapterRemoval v2 reports paired-end input as read pairs while v3 reports
    # both mates as input reads.
    total_pairs = max(1, int(round(total_input_reads / 2.0)))
    aligned_pairs = max(0, int(round(adapters_reads / 2.0)))
    merged_pairs = max(0, int(round(merged_input_reads / 2.0)))

    # v3 reports discarded reads and singletons without mate assignment. Put
    # them in the first mate column so that totals and percentages are kept.
    discarded_m1 = discarded_reads
    singleton_m1 = singleton_reads
    if not collapsed:
        mate1 = block_lengths(blocks["read1"])
        mate2 = block_lengths(blocks["read2"])
        singleton = block_lengths(blocks["singleton"])
        discarded = block_lengths(blocks["discarded"])
        max_length = row_lengths((blocks["read1"], blocks["read2"], blocks["singleton"], blocks["discarded"]))
        lines = [
            f"AdapterRemoval ver. {version}",
            "Trimming statistics converted from AdapterRemoval JSON report",
            "",
            "[Trimming statistics]",
            f"Total number of read pairs: {total_pairs}",
            f"Number of unaligned read pairs: {max(0, total_pairs - aligned_pairs)}",
            f"Number of well aligned read pairs: {aligned_pairs}",
            f"Number of discarded mate 1 reads: {discarded_m1}",
            f"Number of singleton mate 1 reads: {singleton_m1}",
            "Number of discarded mate 2 reads: 0",
            "Number of singleton mate 2 reads: 0",
            f"Number of reads with adapters[1]: {aligned_pairs}",
            f"Number of retained reads: {retained_reads}",
            "",
            "[Length distribution]",
            "Length\tMate1\tMate2\tSingleton\tDiscarded\tAll",
        ]
        for length in range(max_length):
            m1 = value_at(mate1, length)
            m2 = value_at(mate2, length)
            sg = value_at(singleton, length)
            ds = value_at(discarded, length)
            lines.append(length_row([length, m1, m2, sg, ds, m1 + m2 + sg + ds]))
        return "\n".join(lines) + "\n"

    mate1 = block_lengths(blocks["read1"])
    mate2 = block_lengths(blocks["read2"])
    singleton = block_lengths(blocks["singleton"])
    merged = block_lengths(blocks["merged"])
    discarded = block_lengths(blocks["discarded"])
    max_length = row_lengths((blocks["read1"], blocks["read2"], blocks["singleton"], blocks["merged"], blocks["discarded"]))
    lines = [
        f"AdapterRemoval ver. {version}",
        "Trimming statistics converted from AdapterRemoval JSON report",
        "",
        "[Trimming statistics]",
        f"Total number of read pairs: {total_pairs}",
        f"Number of unaligned read pairs: {max(0, total_pairs - aligned_pairs)}",
        f"Number of well aligned read pairs: {aligned_pairs}",
        f"Number of discarded mate 1 reads: {discarded_m1}",
        f"Number of singleton mate 1 reads: {singleton_m1}",
        "Number of discarded mate 2 reads: 0",
        "Number of singleton mate 2 reads: 0",
        f"Number of reads with adapters[1]: {aligned_pairs}",
        f"Number of full-length collapsed pairs: {merged_pairs}",
        "Number of truncated collapsed pairs: 0",
        f"Number of retained reads: {retained_reads}",
        "",
        "[Length distribution]",
        "Length\tMate1\tMate2\tSingleton\tCollapsed\tCollapsedTruncated\tDiscarded\tAll",
    ]
    for length in range(max_length):
        m1 = value_at(mate1, length)
        m2 = value_at(mate2, length)
        sg = value_at(singleton, length)
        cp = value_at(merged, length)
        ds = value_at(discarded, length)
        lines.append(length_row([length, m1, m2, sg, cp, 0, ds, m1 + m2 + sg + cp + ds]))
    return "\n".join(lines) + "\n"


def main():
    if len(sys.argv) != 3:
        raise SystemExit("usage: adapterremoval_to_settings.py INPUT OUTPUT")
    input_path, output_path = sys.argv[1], sys.argv[2]
    with open(input_path, encoding="utf-8") as handle:
        text = handle.read()

    report = None
    try:
        report = json.loads(text)
    except ValueError:
        pass

    if is_v3_report(report):
        content = convert_v3_report(report)
    else:
        content = text
        if content and not content.endswith("\n"):
            content += "\n"

    with open(output_path, "w", encoding="utf-8") as handle:
        handle.write(content)


if __name__ == "__main__":
    main()
