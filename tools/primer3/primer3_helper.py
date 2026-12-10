#!/usr/bin/env python3
"""Helper for the Galaxy primer3 wrapper.

fasta2boulder : convert a FASTA file plus global parameters into primer3
                Boulder-IO input (one record per FASTA sequence).
boulder2tab   : convert primer3 Boulder-IO output into a tabular
                summary (one row per primer pair); optionally add primers
                from a second run without probe for sequences without a pair.
diagnose      : one row per input sequence: length, N content, longest
                N-free stretch, number of pairs and the main reason when
                no pair was found.
retag         : copy a Boulder-IO file and change the value of given tags.
"""
import argparse
import os
import re
import sys


def read_fasta(path):
    name, chunks = None, []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0] if line[1:].strip() else "unnamed"
                chunks = []
            else:
                chunks.append(line.upper())
    if name is not None:
        yield name, "".join(chunks)


def longest_n_free(seq):
    runs = [len(x) for x in re.split("N+", seq) if x]
    return max(runs) if runs else 0


def fasta2boulder(args):
    globals_ = []
    for item in args.tag or []:
        if "=" not in item:
            sys.exit("Invalid tag (expected KEY=VALUE): %s" % item)
        key, value = item.split("=", 1)
        key, value = key.strip(), value.strip()
        if value == "":
            continue
        if not key.replace("_", "").isalnum():
            sys.exit("Invalid tag name: %s" % key)
        globals_.append("%s=%s" % (key, value))
    n = 0
    skipped = []
    with open(args.output, "w", encoding="utf-8") as out:
        for name, seq in read_fasta(args.fasta):
            n += 1
            out.write("SEQUENCE_ID=%s\n" % name)
            out.write("SEQUENCE_TEMPLATE=%s\n" % seq)
            for line in globals_:
                out.write(line + "\n")
            if args.min_n_free and longest_n_free(seq) < args.min_n_free:
                # keep the record (so the order stays the same) but exclude the whole sequence
                out.write("SEQUENCE_EXCLUDED_REGION=0,%d\n" % len(seq))
                skipped.append((n - 1, longest_n_free(seq)))
            out.write("=\n")
    if args.skipped_out:
        with open(args.skipped_out, "w", encoding="utf-8") as sk:
            for idx, longest in skipped:
                sk.write("%d\t%d\t%d\n" % (idx, longest, args.min_n_free))
    if n == 0:
        sys.exit("No sequences found in the input FASTA file")


def records(path):
    rec = {}
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line == "=":
                yield rec
                rec = {}
            elif "=" in line:
                key, value = line.split("=", 1)
                rec[key] = value
    if rec:
        yield rec


COLUMNS = [
    "sequence_id", "pair_rank", "left_sequence", "right_sequence",
    "left_start", "left_end", "right_start", "right_end",
    "left_length", "right_length",
    "left_tm", "right_tm", "left_gc_percent", "right_gc_percent",
    "product_size", "pair_penalty", "internal_sequence", "internal_tm",
    "design_mode",
]


def n_pairs(rec):
    try:
        return int(rec.get("PRIMER_PAIR_NUM_RETURNED", "0"))
    except ValueError:
        return 0


def pair_rows(rec, mode):
    """Rows (lists of strings) for all primer pairs of one primer3 record."""
    sid = rec.get("SEQUENCE_ID", "")
    rows = []
    for i in range(n_pairs(rec)):
        p = "PRIMER_%s_" + str(i)
        left = rec.get(p % "LEFT", ",").split(",")
        right = rec.get(p % "RIGHT", ",").split(",")
        # primer3 reports LEFT as start,length (start = 5' base).
        # RIGHT is end,length where end is the rightmost base on the
        # forward strand, i.e. the 5' base of the reverse primer.
        # Convert both to 0-based inclusive forward-strand intervals.
        l_start, l_len = int(left[0]), int(left[-1])
        r_end, r_len = int(right[0]), int(right[-1])
        rows.append([
            sid, str(i),
            rec.get((p % "LEFT") + "_SEQUENCE", ""),
            rec.get((p % "RIGHT") + "_SEQUENCE", ""),
            str(l_start), str(l_start + l_len - 1),
            str(r_end - r_len + 1), str(r_end),
            str(l_len), str(r_len),
            rec.get((p % "LEFT") + "_TM", ""),
            rec.get((p % "RIGHT") + "_TM", ""),
            rec.get((p % "LEFT") + "_GC_PERCENT", ""),
            rec.get((p % "RIGHT") + "_GC_PERCENT", ""),
            rec.get("PRIMER_PAIR_%d_PRODUCT_SIZE" % i, ""),
            rec.get("PRIMER_PAIR_%d_PENALTY" % i, ""),
            rec.get((p % "INTERNAL") + "_SEQUENCE", ""),
            rec.get((p % "INTERNAL") + "_TM", ""),
            mode,
        ])
    return rows


def keyed(recs):
    """Key every record by (SEQUENCE_ID, n-th occurrence of that id), so that
    two runs over the same FASTA can be paired by name, also with duplicate names."""
    seen = {}
    keys = []
    for rec in recs:
        sid = rec.get("SEQUENCE_ID", "")
        seen[sid] = seen.get(sid, 0) + 1
        keys.append((sid, seen[sid]))
    return keys


def boulder2tab(args):
    main_recs = list(records(args.input))
    fallback_recs = list(records(args.fallback)) if args.fallback else []
    fallback_by_key = dict(zip(keyed(fallback_recs), fallback_recs))
    main_mode = "primers_and_probe" if args.probe else "primers_only"
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("#" + "\t".join(COLUMNS) + "\n")
        for key, rec in zip(keyed(main_recs), main_recs):
            if rec.get("PRIMER_ERROR"):
                sys.stderr.write("primer3 error for %s: %s\n" % (key[0], rec["PRIMER_ERROR"]))
            rows = pair_rows(rec, main_mode)
            if not rows and key in fallback_by_key:
                rows = pair_rows(fallback_by_key[key], "fallback_primers_only")
            for row in rows:
                out.write("\t".join(row) + "\n")


# ---------------------------------------------------------------- diagnosis

DIAG_COLUMNS = [
    "sequence_id", "length", "n_count", "n_percent", "gc_percent",
    "longest_n_free", "pairs_found", "pairs_found_without_probe",
    "main_reason", "primer_explain", "pair_explain",
]


def parse_explain(text):
    """'considered 754, too many Ns 685, ok 3' -> {'considered': 754, 'too many Ns': 685, 'ok': 3}"""
    counts = {}
    for part in (text or "").split(","):
        m = re.match(r"\s*(.+?)\s+(\d+)\s*$", part)
        if m:
            counts[m.group(1)] = counts.get(m.group(1), 0) + int(m.group(2))
    return counts


REASON_LABELS = [
    ("too many Ns", "most primer candidates overlap N bases"),
    ("GC content failed", "primer GC content outside the limits"),
    ("low tm", "primer Tm too low"),
    ("high tm", "primer Tm too high"),
    ("long poly-x seq", "poly-nucleotide runs"),
    ("high any compl", "self-complementarity too high"),
    ("high end compl", "3' self-complementarity too high"),
]


def explain_reason(rec, longest_n_free):
    if rec.get("PRIMER_ERROR"):
        return "primer3 error: " + rec["PRIMER_ERROR"]
    left = parse_explain(rec.get("PRIMER_LEFT_EXPLAIN", ""))
    right = parse_explain(rec.get("PRIMER_RIGHT_EXPLAIN", ""))
    pair = parse_explain(rec.get("PRIMER_PAIR_EXPLAIN", ""))
    total = {}
    for d in (left, right):
        for k, v in d.items():
            if k not in ("considered", "ok"):
                total[k] = total.get(k, 0) + v
    considered = left.get("considered", 0) + right.get("considered", 0)
    parts = []
    top = None
    for key, label in REASON_LABELS:
        if total.get(key, 0) and (top is None or total[key] > total[top[0]]):
            top = (key, label)
    if top:
        parts.append("primers rejected mostly because %s (%d of %d candidates)" % (top[1], total[top[0]], considered))
    if pair.get("unacceptable product size", 0) and pair.get("unacceptable product size", 0) >= 0.5 * max(pair.get("considered", 1), 1):
        parts.append("primer combinations do not fit the product size range")
    if pair.get("no internal oligo", 0):
        parts.append("a probe could not be placed for %d primer pairs" % pair["no internal oligo"])
    if longest_n_free is not None:
        parts.append("longest N-free stretch %d nt" % longest_n_free)
    return "; ".join(parts) if parts else "no reason reported by primer3"


def diagnose(args):
    seqs = list(read_fasta(args.fasta))
    main_recs = list(records(args.input))
    fb_recs = list(records(args.fallback)) if args.fallback else []
    main_by_key = dict(zip(keyed(main_recs), main_recs))
    fb_by_key = dict(zip(keyed(fb_recs), fb_recs))
    seq_keys = keyed([{"SEQUENCE_ID": name} for name, _ in seqs])
    skipped = {}
    if args.skipped and os.path.exists(args.skipped):
        with open(args.skipped, encoding="utf-8") as handle:
            for line in handle:
                idx, longest, minimum = line.split()
                skipped[int(idx)] = (int(longest), int(minimum))
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("#" + "\t".join(DIAG_COLUMNS) + "\n")
        for idx, (name, seq) in enumerate(seqs):
            rec = main_by_key.get(seq_keys[idx], {})
            n = seq.count("N")
            acgt = len(seq) - n
            gc = (100.0 * (seq.count("G") + seq.count("C")) / acgt) if acgt else 0.0
            longest = longest_n_free(seq)
            pairs = n_pairs(rec)
            fb_pairs = n_pairs(fb_by_key[seq_keys[idx]]) if seq_keys[idx] in fb_by_key else None
            if idx in skipped:
                reason = "skipped: longest N-free stretch %d nt is shorter than the minimum of %d nt" % skipped[idx]
            elif pairs > 0:
                reason = "ok"
            elif fb_pairs:
                reason = "no pair with probe, but %d pairs possible without probe; " % fb_pairs + explain_reason(rec, longest)
            else:
                reason = "no pair: " + explain_reason(rec, longest)
            out.write("\t".join([
                name, str(len(seq)), str(n), "%.1f" % (100.0 * n / len(seq) if seq else 0.0),
                "%.1f" % gc, str(longest), str(pairs),
                "" if fb_pairs is None else str(fb_pairs),
                reason,
                rec.get("PRIMER_LEFT_EXPLAIN", "") + " | " + rec.get("PRIMER_RIGHT_EXPLAIN", ""),
                rec.get("PRIMER_PAIR_EXPLAIN", ""),
            ]) + "\n")


def retag(args):
    """Copy a Boulder-IO file, replacing the value of the given tags."""
    changes = {}
    for item in args.set or []:
        key, value = item.split("=", 1)
        changes[key.strip()] = value.strip()
    with open(args.input, encoding="utf-8") as src, open(args.output, "w", encoding="utf-8") as out:
        for line in src:
            key = line.split("=", 1)[0]
            if "=" in line and key in changes:
                out.write("%s=%s\n" % (key, changes[key]))
            else:
                out.write(line)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("fasta2boulder")
    a.add_argument("--fasta", required=True)
    a.add_argument("--output", required=True)
    a.add_argument("--tag", action="append")
    a.add_argument("--min-n-free", type=int, default=0, help="skip sequences whose longest N-free stretch is shorter than this")
    a.add_argument("--skipped-out", help="file to list the skipped sequences (index, longest N-free, minimum)")
    a.set_defaults(func=fasta2boulder)
    b = sub.add_parser("boulder2tab")
    b.add_argument("--input", required=True)
    b.add_argument("--output", required=True)
    b.add_argument("--fallback", help="primer3 output of a second run without probe")
    b.add_argument("--probe", type=int, default=0, help="1 if the main run picked a probe")
    b.set_defaults(func=boulder2tab)
    d = sub.add_parser("diagnose")
    d.add_argument("--fasta", required=True)
    d.add_argument("--input", required=True)
    d.add_argument("--fallback")
    d.add_argument("--skipped", help="list of sequences skipped by the N-free filter")
    d.add_argument("--output", required=True)
    d.set_defaults(func=diagnose)
    r = sub.add_parser("retag")
    r.add_argument("--input", required=True)
    r.add_argument("--output", required=True)
    r.add_argument("--set", action="append")
    r.set_defaults(func=retag)
    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
