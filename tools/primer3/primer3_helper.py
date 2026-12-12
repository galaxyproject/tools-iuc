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

Guide RNA and PAM support (for RPA/CRISPR assays): fasta2boulder turns the
site of one or more guide sequences (found on both strands of every template)
into a target, so the amplicon contains it and the primers flank it; boulder2tab and diagnose can count, and
optionally require, a PAM motif in the amplicon between the primers.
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


IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[CG]",
    "W": "[AT]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]",
    "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]",
}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def revcomp(seq):
    return seq.upper().translate(COMPLEMENT)[::-1]


def motif_regexes(motif):
    """Compiled regexes for an IUPAC motif on the forward and on the reverse strand."""
    motif = motif.strip().upper()
    if not motif or any(c not in IUPAC for c in motif):
        sys.exit("Invalid PAM motif (use IUPAC letters): %s" % motif)
    fwd = "".join(IUPAC[c] for c in motif)
    rev = "".join(IUPAC[c] for c in revcomp(motif))
    return re.compile(fwd), re.compile(rev)


def count_motif(region, regexes):
    """Number of (overlapping) motif sites on both strands of region."""
    total = 0
    for rx in dict.fromkeys(regexes):  # a palindromic motif is counted once
        pos = 0
        while True:
            m = rx.search(region, pos)
            if not m:
                break
            total += 1
            pos = m.start() + 1
    return total


def locate_guide(seq, g):
    """(start, strand) of the first exact match of guide g: strand '+' if the guide
    reads as written on the forward strand, '-' if its reverse complement does."""
    fwd = seq.find(g)
    rev = seq.find(revcomp(g))
    if fwd < 0 and rev < 0:
        return None
    if rev < 0 or (fwd >= 0 and fwd <= rev):
        return fwd, "+"
    return rev, "-"


def pam_extension(strand, side):
    """On which side of the guide match (on the forward strand) the PAM lies: 'left' or 'right'."""
    left = (strand == "+" and side == "5") or (strand == "-" and side == "3")
    return "left" if left else "right"


def find_guides(seq, guides, margin, pam=None, side="5"):
    """Target regions (start, length) of the first exact match of every guide, on either strand.

    The region is the guide site plus `margin` nt on both sides and, when a PAM motif is
    given, the PAM (len(pam) nt) on the side where the PAM sits, so that a primer cannot
    cover the PAM. A guide that occurs several times only contributes its first site."""
    regions = []
    for g in guides:
        site = locate_guide(seq, g)
        if site:
            i, strand = site
            start, end = i - margin, i + len(g) + margin
            if pam:
                if pam_extension(strand, side) == "left":
                    start = min(start, i - len(pam))
                else:
                    end = max(end, i + len(g) + len(pam))
            start, end = max(0, start), min(len(seq), end)
            regions.append((start, end - start))
    return regions


def drop_contained(regions):
    """Remove duplicate regions and regions that lie inside another region."""
    unique = sorted(set(regions))
    return [r for r in unique
            if not any(o != r and o[0] <= r[0] and r[0] + r[1] <= o[0] + o[1] for o in unique)]


def parse_targets(text):
    """'300,50 324,34' -> [(300, 50), (324, 34)]; anything else is left to primer3 to reject."""
    out = []
    for tok in text.split():
        try:
            start, length = tok.split(",")[:2]
            out.append((int(start), int(length)))
        except ValueError:
            return None
    return out


def encloses(region, inner_start, inner_end):
    """Does the amplicon part between the primers (inner_start..inner_end, inclusive) contain region?"""
    return inner_start <= region[0] and region[0] + region[1] - 1 <= inner_end


def guide_pam_status(seq, g, pam, side):
    """'yes' / 'no' / 'absent' (guide not found): is the PAM directly next to the guide?

    The PAM is read on the strand the spacer reads on. side '5': PAM directly 5' of
    the spacer (Cas12a, TTTV); side '3': directly 3' of it (Cas9, NGG).
    The window is complete (len(window) == len(pam)) only if the PAM lies inside the
    template, so a guide at the very edge of the sequence is reported as 'no'."""
    site = locate_guide(seq, g)
    if not site:
        return "absent"
    i, strand = site
    n = len(pam)
    fwd_rx, _ = motif_regexes(pam)
    if strand == "+":
        window = seq[i - n:i] if side == "5" and i - n >= 0 else ""
        if side == "3":
            window = seq[i + len(g):i + len(g) + n]
    elif side == "5":
        window = revcomp(seq[i + len(g):i + len(g) + n])
    else:
        window = revcomp(seq[i - n:i]) if i - n >= 0 else ""
    return "yes" if len(window) == n and fwd_rx.fullmatch(window) else "no"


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
    # the target is written per record, merged with the guide sites
    global_target = ""
    for line in list(globals_):
        if line.startswith("SEQUENCE_TARGET="):
            global_target = line.split("=", 1)[1]
            globals_.remove(line)
    guides = [g.strip().upper() for g in args.guide or [] if g.strip()]
    for g in guides:
        if not re.fullmatch("[ACGT]{8,60}", g):
            sys.exit("Invalid guide sequence (8-60 nt of A, C, G, T): %s" % g)
    n = 0
    skipped = []
    guide_hits = []
    guide_pam = []
    required = []
    with open(args.output, "w", encoding="utf-8") as out:
        for name, seq in read_fasta(args.fasta):
            n += 1
            out.write("SEQUENCE_ID=%s\n" % name)
            out.write("SEQUENCE_TEMPLATE=%s\n" % seq)
            for line in globals_:
                out.write(line + "\n")
            hits = find_guides(seq, guides, args.guide_margin, args.pam, args.pam_side) if guides else []
            guide_hits.append(len(hits))
            guide_pam.append(",".join("%d:%s" % (k, guide_pam_status(seq, g, args.pam, args.pam_side))
                                      for k, g in enumerate(guides, 1)) if (guides and args.pam) else "-")
            user_targets = parse_targets(global_target) if global_target else []
            if user_targets is None:
                user_targets = []
                targets = global_target.split()  # not parsable here: primer3 decides
            else:
                targets = []
            # primer3 only demands that a pair flanks AT LEAST ONE target, so with guides the
            # helper keeps, after primer3, only the pairs that enclose every guide site (and one
            # of the user's own targets, if given): see boulder2tab --required
            all_regions = drop_contained(user_targets + hits)
            targets += ["%d,%d" % r for r in all_regions]
            if targets:
                out.write("SEQUENCE_TARGET=%s\n" % " ".join(targets))
            required.append((drop_contained(hits), user_targets) if hits else None)
            if args.min_n_free and longest_n_free(seq) < args.min_n_free:
                # keep the record (so the order stays the same) but exclude the whole sequence
                out.write("SEQUENCE_EXCLUDED_REGION=0,%d\n" % len(seq))
                skipped.append((n - 1, longest_n_free(seq)))
            out.write("=\n")
    if args.skipped_out:
        with open(args.skipped_out, "w", encoding="utf-8") as sk:
            for idx, longest in skipped:
                sk.write("%d\t%d\t%d\n" % (idx, longest, args.min_n_free))
    if args.guide_out:
        with open(args.guide_out, "w", encoding="utf-8") as gh:
            for idx, hits in enumerate(guide_hits):
                gh.write("%d\t%d\t%d\t%s\n" % (idx, hits, len(guides), guide_pam[idx]))
    if args.required_out:
        with open(args.required_out, "w", encoding="utf-8") as rh:
            for idx, req in enumerate(required):
                if req:
                    allr = " ".join("%d,%d" % r for r in req[0])
                    anyr = " ".join("%d,%d" % r for r in req[1]) or "-"
                    rh.write("%d\t%s\t%s\n" % (idx, allr, anyr))
    if guides:
        for idx, hits in enumerate(guide_hits):
            if hits == 0:
                sys.stderr.write("Guide sequence not found in sequence number %d\n" % (idx + 1))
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
    "design_mode", "pam_sites",
]


def n_pairs(rec):
    try:
        return int(rec.get("PRIMER_PAIR_NUM_RETURNED", "0"))
    except ValueError:
        return 0


def pair_rows(rec, mode, pam=None, require_pam=False, required=None):
    """Rows (lists of strings) for all primer pairs of one primer3 record.

    With a PAM motif, pam_sites counts the sites (both strands) in the amplicon
    between the two primers; with require_pam, pairs without a site are dropped.
    With `required` = (all_regions, any_regions), only pairs are kept whose amplicon (the
    part between the primers) contains every region of all_regions and, if any_regions is
    not empty, at least one region of any_regions.

    pair_rank is renumbered after pairs are dropped (0 = best of those kept); it is not
    primer3's PRIMER_LEFT_<i> index, which the pair_explain column still refers to.
    """
    sid = rec.get("SEQUENCE_ID", "")
    template = rec.get("SEQUENCE_TEMPLATE", "").upper()
    regexes = motif_regexes(pam) if pam else None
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
        if required:
            inner_start, inner_end = l_start + l_len, r_end - r_len
            all_regions, any_regions = required
            if not all(encloses(r, inner_start, inner_end) for r in all_regions):
                continue
            if any_regions and not any(encloses(r, inner_start, inner_end) for r in any_regions):
                continue
        pam_sites = ""
        if regexes:
            inner = template[l_start + l_len:r_end - r_len + 1]
            pam_sites = count_motif(inner, regexes)
            if require_pam and pam_sites == 0:
                continue
            pam_sites = str(pam_sites)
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
            mode, pam_sites,
        ])
    for rank, row in enumerate(rows):
        row[1] = str(rank)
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


def read_required(path):
    """idx -> (all_regions, any_regions) from fasta2boulder --required-out."""
    req = {}
    if path and os.path.exists(path):
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                idx, allr, anyr = line.rstrip("\n").split("\t")
                req[int(idx)] = (parse_targets(allr) or [], [] if anyr == "-" else (parse_targets(anyr) or []))
    return req


def boulder2tab(args):
    required = read_required(args.required)
    main_recs = list(records(args.input))
    fallback_recs = list(records(args.fallback)) if args.fallback else []
    fallback_by_key = dict(zip(keyed(fallback_recs), fallback_recs))
    main_mode = "primers_and_probe" if args.probe else "primers_only"
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("#" + "\t".join(COLUMNS) + "\n")
        for idx, (key, rec) in enumerate(zip(keyed(main_recs), main_recs)):
            if rec.get("PRIMER_ERROR"):
                sys.stderr.write("primer3 error for %s: %s\n" % (key[0], rec["PRIMER_ERROR"]))
            req = required.get(idx)
            rows = pair_rows(rec, main_mode, args.pam, args.require_pam, req)
            if not rows and key in fallback_by_key:
                rows = pair_rows(fallback_by_key[key], "fallback_primers_only", args.pam, args.require_pam, req)
            for row in rows:
                out.write("\t".join(row) + "\n")


# ---------------------------------------------------------------- diagnosis

DIAG_COLUMNS = [
    "sequence_id", "length", "n_count", "n_percent", "gc_percent",
    "longest_n_free", "pairs_found", "pairs_found_without_probe",
    "main_reason", "primer_explain", "pair_explain", "guide_sites", "guide_pam",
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
    required = read_required(args.required)
    guide_sites = {}
    if args.guide_hits and os.path.exists(args.guide_hits):
        with open(args.guide_hits, encoding="utf-8") as handle:
            for line in handle:
                idx, hits, total, status = line.split()
                if int(total):  # no guides asked for: leave the columns empty
                    guide_sites[int(idx)] = (int(hits), int(total), status)
    with open(args.output, "w", encoding="utf-8") as out:
        out.write("#" + "\t".join(DIAG_COLUMNS) + "\n")
        for idx, (name, seq) in enumerate(seqs):
            rec = main_by_key.get(seq_keys[idx], {})
            n = seq.count("N")
            acgt = len(seq) - n
            gc = (100.0 * (seq.count("G") + seq.count("C")) / acgt) if acgt else 0.0
            longest = longest_n_free(seq)
            raw_pairs = n_pairs(rec)
            req = required.get(idx)
            pairs = len(pair_rows(rec, "", args.pam, args.require_pam, req)) if rec else 0
            kept_by_guides = len(pair_rows(rec, "", None, False, req)) if rec else 0
            fb_rec = fb_by_key.get(seq_keys[idx])
            fb_pairs = len(pair_rows(fb_rec, "", args.pam, args.require_pam, req)) if fb_rec is not None else None
            if idx in skipped:
                reason = "skipped: longest N-free stretch %d nt is shorter than the minimum of %d nt" % skipped[idx]
            elif pairs > 0:
                reason = "ok"
            elif raw_pairs > 0 and kept_by_guides == 0 and not fb_pairs:
                reason = "primer3 found %d pairs, but none encloses all guide sites (and a given target) between the primers" % raw_pairs
            elif raw_pairs > 0 and pairs == 0 and not fb_pairs:
                reason = "primer3 found %d pairs, but none has a PAM site (%s) between the primers" % (kept_by_guides, args.pam)
            elif fb_pairs:
                reason = "no pair with probe, but %d pairs possible without probe; " % fb_pairs + explain_reason(rec, longest)
            else:
                reason = "no pair: " + explain_reason(rec, longest)
            if idx in guide_sites and guide_sites[idx][1] and guide_sites[idx][0] < guide_sites[idx][1]:
                reason += "; only %d of %d guide sequences found, primers designed without the missing ones" % guide_sites[idx][:2]
            if idx in guide_sites and "no" in [x.split(":")[-1] for x in guide_sites[idx][2].split(",")]:
                reason += "; a guide has no PAM (%s) directly %s' of it" % (args.pam, args.pam_side)
            out.write("\t".join([
                name, str(len(seq)), str(n), "%.1f" % (100.0 * n / len(seq) if seq else 0.0),
                "%.1f" % gc, str(longest), str(pairs),
                "" if fb_pairs is None else str(fb_pairs),
                reason,
                rec.get("PRIMER_LEFT_EXPLAIN", "") + " | " + rec.get("PRIMER_RIGHT_EXPLAIN", ""),
                rec.get("PRIMER_PAIR_EXPLAIN", ""),
                str(guide_sites[idx][0]) if idx in guide_sites else "",
                guide_sites[idx][2] if idx in guide_sites and guide_sites[idx][2] != "-" else "",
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
    a.add_argument("--guide", action="append", help="guide sequence; its site (either strand) must lie inside the amplicon, between the primers (repeatable)")
    a.add_argument("--guide-margin", type=int, default=0, help="extra nt around the guide site that must also lie inside the amplicon (the PAM is added automatically)")
    a.add_argument("--pam", help="IUPAC PAM motif; check that it sits directly next to every guide")
    a.add_argument("--pam-side", choices=["5", "3"], default="5", help="PAM directly 5' (Cas12a) or 3' (Cas9) of the spacer")
    a.add_argument("--guide-out", help="file to list the number of guide sites per sequence")
    a.add_argument("--required-out", help="file to list the regions every kept primer pair must enclose")
    a.set_defaults(func=fasta2boulder)
    b = sub.add_parser("boulder2tab")
    b.add_argument("--input", required=True)
    b.add_argument("--output", required=True)
    b.add_argument("--fallback", help="primer3 output of a second run without probe")
    b.add_argument("--required", help="regions every pair must enclose (from fasta2boulder --required-out)")
    b.add_argument("--probe", type=int, default=0, help="1 if the main run picked a probe")
    b.add_argument("--pam", help="IUPAC PAM motif; count its sites between the primers")
    b.add_argument("--require-pam", action="store_true", help="drop pairs without a PAM site between the primers")
    b.set_defaults(func=boulder2tab)
    d = sub.add_parser("diagnose")
    d.add_argument("--fasta", required=True)
    d.add_argument("--input", required=True)
    d.add_argument("--fallback")
    d.add_argument("--skipped", help="list of sequences skipped by the N-free filter")
    d.add_argument("--guide-hits", help="number of guide sites per sequence (from fasta2boulder --guide-out)")
    d.add_argument("--required", help="regions every pair must enclose (from fasta2boulder --required-out)")
    d.add_argument("--pam", help="IUPAC PAM motif")
    d.add_argument("--pam-side", choices=["5", "3"], default="5")
    d.add_argument("--require-pam", action="store_true")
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
