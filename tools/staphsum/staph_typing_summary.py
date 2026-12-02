#!/usr/bin/env python3
"""Create a six-sheet Staphylococcus typing workbook using Python stdlib."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
import re
import sys
from typing import Callable
from xml.sax.saxutils import escape
from zipfile import ZipFile, ZIP_DEFLATED

STAPHSUM_VERSION = "0.4.1"
MAX_EXCEL_CELL = 32767
MAX_EXCEL_ROWS = 1_048_576
MAX_EXCEL_COLS = 16_384

PIPELINE_2026 = {
    "amrfinder_version": "4.2.7",
    "amrfinder_database": "V4.2-2026-05-15.1",
    "sccmec_version": "1.2.0",
    "sccmec_software_release": "2024-08-25 (v1.2.0, commit b901cc6)",
    "sccmec_target_schema": "1.2.0",
    "sccmec_region_schema": "1.2.0",
    "agrvate_version": "1.0.2",
    "spatyper_version": "0.3.3",
    "spatyper_reference_commit": "2e69302",
    "spatyper_reference_commit_date": "2026-06-05",
    "spatyper_repeat_sha256": (
        "1704157f34ce075015bae2c45c8baf6299934f4319080e4cd059e3cea935cf62"
    ),
    "spatyper_types_sha256": (
        "259b18b24403b240b3fbe16670f4a4bbad335772d32a1cba085619539c4c723d"
    ),
}


class ReportError(Exception):
    """Invalid input or an Excel report limitation."""


@dataclass
class Table:
    name: str
    raw: list[list[str]]
    records: list[dict[str, str]]
    present: bool


def _normal(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower().lstrip("#").strip())


def _read_tsv(path: Path) -> list[list[str]]:
    if not path.is_file():
        raise ReportError(f"Missing input file: {path}")

    try:
        with path.open("r", encoding="utf-8-sig", newline="") as fh:
            data = list(csv.reader(fh, delimiter="\t"))
    except (OSError, UnicodeError, csv.Error) as exc:
        raise ReportError(f"Cannot read {path}: {exc}") from exc

    for rownum, row in enumerate(data, 1):
        for colnum, cell in enumerate(row, 1):
            if "\x00" in cell:
                raise ReportError(
                    f"{path}: NUL character in row {rownum}, column {colnum}"
                )

    return [row for row in data if any(c.strip() for c in row)]


def _records(
    rows: list[list[str]],
    name: str,
    required: set[str],
    header_index: int = 0,
) -> list[dict[str, str]]:
    if not rows:
        return []

    if header_index >= len(rows):
        raise ReportError(f"{name}: missing header")

    headers = [_normal(x) for x in rows[header_index]]
    missing = sorted(required - set(headers))

    if missing:
        raise ReportError(
            f"{name}: cannot find required header(s): {', '.join(missing)}"
        )

    if len(set(headers)) != len(headers):
        raise ReportError(f"{name}: duplicate column names")

    result = []

    for n, row in enumerate(rows[header_index + 1:], header_index + 2):
        if len(row) > len(headers) and any(
            value.strip() for value in row[len(headers):]
        ):
            raise ReportError(f"{name}: row {n} exceeds header width")

        result.append({
            key: row[i].strip() if i < len(row) else ""
            for i, key in enumerate(headers)
        })

    return result


def parse_amrfinder(path: Path) -> Table:
    raw = _read_tsv(path)
    return Table(
        "AMRFinderPlus",
        raw,
        _records(raw, "AMRFinderPlus", {
            "elementsymbol", "type", "subtype",
        }),
        bool(raw),
    )


def parse_spatyper(path: Path) -> Table:
    raw = _read_tsv(path)

    if not raw:
        return Table("spaTyper", raw, [], False)

    header_index = next(
        (
            i for i, row in enumerate(raw)
            if {"repeats", "type"}.issubset(
                {_normal(x) for x in row}
            )
        ),
        -1,
    )

    if header_index >= 0:
        return Table(
            "spaTyper",
            raw,
            _records(
                raw, "spaTyper",
                {"repeats", "type"},
                header_index,
            ),
            True,
        )

    # Special no-hit format produced by spaTyper.
    if not {"sample", "spatyperresult"}.issubset(
        {_normal(x) for x in raw[0]}
    ):
        raise ReportError(
            "spaTyper: missing nested Repeats/Type header"
        )

    records = _records(
        raw, "spaTyper",
        {"sample", "spatyperresult"},
    )

    if not records or any(
        r.get("spatyperresult", "").lower()
        != "no spa type detected"
        for r in records
    ):
        raise ReportError(
            "spaTyper: unsupported no-hit output"
        )

    return Table("spaTyper", raw, records, True)


def parse_agrvate(path: Path) -> Table:
    raw = _read_tsv(path)
    return Table(
        "AgrVATE",
        raw,
        _records(raw, "AgrVATE", {
            "agrgroup",
            "matchscore",
            "canonicalagrd",
            "multipleagr",
            "frameshifts",
        }),
        bool(raw),
    )


def parse_sccmec(path: Path) -> Table:
    raw = _read_tsv(path)
    return Table(
        "SCCmec",
        raw,
        _records(raw, "SCCmec", {
            "type", "subtype", "meca",
            "coverage", "hits",
        }),
        bool(raw),
    )


def distinct(values: list[str]) -> list[str]:
    seen = set()
    result = []

    for value in values:
        value = str(value).strip()

        if (
            value
            and value.upper()
            not in {"NA", "N/A", "NONE", "NULL", ".", "-"}
            and value not in seen
        ):
            result.append(value)
            seen.add(value)

    return result


def joined(
    values: list[str],
    missing: str = "Not reported",
) -> str:
    values = distinct(values)
    return ", ".join(values) if values else missing


def sample_id_from_label(label: str) -> str:
    name = label.strip().replace("\\", "/").rsplit("/", 1)[-1]

    for suffix in (
        ".fasta.gz", ".fa.gz", ".fna.gz", ".fas.gz",
        ".fasta", ".fna", ".fas", ".fa",
    ):
        if name.lower().endswith(suffix):
            name = name[:-len(suffix)]
            break

    if not name or name in {".", ".."}:
        raise ReportError("Invalid original FASTA dataset name")

    return name


def one_or_more(
    table: Table,
    column: str,
    pretty: Callable[[str], str] | None = None,
) -> str:
    values = distinct([
        r.get(column, "") for r in table.records
    ])

    if pretty:
        values = [pretty(x) for x in values]

    return joined(values)


def pretty_agr(value: str) -> str:
    groups = {
        "gp1": "I (gp1)",
        "gp2": "II (gp2)",
        "gp3": "III (gp3)",
        "gp4": "IV (gp4)",
    }
    return "/".join(
        groups.get(p.strip().lower(), p.strip())
        for p in value.split("/")
    )


def pretty_bool(value: str) -> str:
    mapping = {
        "1": "Yes",
        "0": "No",
        "+": "Yes",
        "-": "No",
        "true": "Yes",
        "false": "No",
        "y": "Yes",
        "n": "No",
    }
    return mapping.get(value.lower(), f"Unknown ({value})")


def pretty_multi(value: str) -> str:
    return {
        "s": "Single agr group",
        "m": "Multiple agr groups",
    }.get(value.lower(), f"Unknown ({value})")


def pretty_frameshift(value: str) -> str:
    return {
        "u": "Unknown",
        "0": "No frameshifts reported",
        "1": "Frameshift reported",
    }.get(value.lower(), value)


def pretty_meca(value: str) -> str:
    return {
        "+": "Detected",
        "-": "Not detected",
    }.get(value.lower(), f"Unclear ({value})")


def _source_metadata(
    table: Table,
    field: str,
    default: str = "Not recorded",
) -> str:
    values = distinct([
        r.get(_normal(field), "")
        for r in table.records
    ])
    return ", ".join(values) if values else default


def _schema_metadata(
    table: Table,
    name_key: str,
    version_key: str,
) -> str:
    values = distinct([
        " ".join(filter(None, (
            r.get(_normal(name_key), ""),
            r.get(_normal(version_key), ""),
        )))
        for r in table.records
    ])
    return joined(values, "Not recorded")


def _provided_or_output(
    manual_value: str,
    table: Table,
    field: str,
) -> str:
    recorded = _source_metadata(table, field)

    if recorded != "Not recorded":
        return recorded

    return manual_value.strip() or "Not recorded"


def summarize(
    sample: str,
    amr: Table,
    spa: Table,
    agr: Table,
    scc: Table,
    metadata: dict[str, str] | None = None,
    generated_at: str | None = None,
) -> dict:
    warnings = []

    categories = {
        "genes": [],
        "point": [],
        "stress": [],
        "virulence": [],
        "other": [],
    }

    counts = {
        "AMR": 0,
        "POINT": 0,
        "STRESS": 0,
        "VIRULENCE": 0,
        "OTHER": 0,
    }

    for r in amr.records:
        kind = r.get("type", "").upper()
        subtype = r.get("subtype", "").upper()
        gene = r.get("elementsymbol", "")

        if kind == "AMR" and subtype == "POINT":
            counts["POINT"] += 1
            categories["point"].append(gene)

        elif kind == "AMR":
            counts["AMR"] += 1
            categories["genes"].append(gene)

        elif kind == "STRESS":
            counts["STRESS"] += 1
            categories["stress"].append(gene)

        elif kind == "VIRULENCE":
            counts["VIRULENCE"] += 1
            categories["virulence"].append(gene)

        else:
            counts["OTHER"] += 1
            categories["other"].append(
                gene or r.get("elementname", "Unclassified")
            )

    categories = {
        key: distinct(value)
        for key, value in categories.items()
    }

    if not amr.records:
        warnings.append(
            "AMRFinderPlus: no reported findings; "
            "this is NOT evidence that resistance is absent."
        )

    if counts["OTHER"]:
        warnings.append(
            f"AMRFinderPlus: {counts['OTHER']} "
            "unclassified row(s); review original results."
        )

    spa_types = distinct([
        r.get("type", "") for r in spa.records
    ])
    agr_groups = distinct([
        r.get("agrgroup", "") for r in agr.records
    ])
    scc_types = distinct([
        r.get("type", "") for r in scc.records
    ])
    scc_subtypes = distinct([
        r.get("subtype", "") for r in scc.records
    ])

    for label, table in (
        ("spaTyper", spa),
        ("AgrVATE", agr),
        ("SCCmec", scc),
    ):
        if not table.records or (
            label == "spaTyper" and not spa_types
        ):
            warnings.append(
                f"{label}: no reported typing result; "
                "do not interpret as a negative genotype."
            )

    for label, values in (
        ("spa types", spa_types),
        ("agr groups", agr_groups),
        ("SCCmec types", scc_types),
        ("SCCmec subtypes", scc_subtypes),
    ):
        if len(values) > 1:
            warnings.append(
                f"Multiple distinct {label}: {', '.join(values)}. "
                "Review original results."
            )

    for r in scc.records:
        for field, label, pattern in (
            (
                "targetcomment",
                "target-level",
                r"could not be determined|undetermined|ambiguous|uncertain",
            ),
            (
                "regioncomment",
                "region-level",
                r"overlap|ambiguous|uncertain",
            ),
            (
                "comment",
                "interpretation",
                r"ambiguous|uncertain",
            ),
        ):
            value = r.get(field, "")

            if value and re.search(pattern, value, re.I):
                warnings.append(
                    f"SCCmec {label} warning: {value}"
                )

        coverage = r.get("coverage", "")

        if coverage:
            try:
                number = float(coverage)

                if not 0 <= number <= 100:
                    warnings.append(
                        "SCCmec coverage is outside 0-100%."
                    )

            except ValueError:
                warnings.append(
                    "SCCmec coverage is not numeric."
                )

    for field in ("databaseversion", "toolversion"):
        values = distinct([
            r.get(field, "") for r in amr.records
        ])

        if len(values) > 1:
            warnings.append(
                f"AMRFinderPlus: conflicting {field} values."
            )

    for label, table in (
        ("spaTyper", spa),
        ("AgrVATE", agr),
        ("SCCmec", scc),
    ):
        for field in (
            "Tool version",
            "Database version",
            "Galaxy wrapper version",
            "Reference SHA256",
            "Analysis datetime (UTC)",
        ):
            values = distinct([
                r.get(_normal(field), "")
                for r in table.records
            ])

            if len(values) > 1:
                warnings.append(
                    f"{label}: conflicting {field} values."
                )

    amr_meca = "mecA" in categories["genes"]
    scc_meca = distinct([
        r.get("meca", "") for r in scc.records
    ])

    if not amr.records or not scc.records or not scc_meca:
        mec_agreement = "Not assessable (incomplete results)"

    elif len(scc_meca) != 1 or scc_meca[0] not in {"+", "-"}:
        mec_agreement = "Unclear SCCmec mecA result"
        warnings.append("Unclear SCCmec mecA status")

    elif scc_meca[0] == "+" and amr_meca:
        mec_agreement = "Concordant: mecA detected by both tools"

    elif scc_meca[0] == "-" and not amr_meca:
        mec_agreement = "No mecA reported by either tool"

    else:
        mec_agreement = "DISCORDANT: examine mecA outputs"
        warnings.append(
            "mecA detection differs between AMRFinderPlus and SCCmec."
        )

    warnings = distinct(warnings)

    metadata = {
        "spatyper_version": PIPELINE_2026["spatyper_version"],
        "agrvate_version": PIPELINE_2026["agrvate_version"],
        "sccmec_version": PIPELINE_2026["sccmec_version"],
        **{
            k: v
            for k, v in (metadata or {}).items()
            if str(v).strip()
        },
    }

    generated_at = generated_at or datetime.now(
        timezone.utc
    ).strftime("%Y-%m-%dT%H:%M:%SZ")

    return {
        "sample": sample,
        "generated_at": generated_at,
        "staphsum_version": STAPHSUM_VERSION,
        "tools_included": (
            "AMRFinderPlus, spaTyper, AgrVATE, SCCmec"
        ),

        "spatyper_version": _provided_or_output(
            metadata.get("spatyper_version", ""),
            spa, "toolversion"
        ),
        "spatyper_db_version": _provided_or_output(
            metadata.get("spatyper_db_version", ""),
            spa, "databaseversion"
        ),
        "agrvate_version": _provided_or_output(
            metadata.get("agrvate_version", ""),
            agr, "toolversion"
        ),
        "agrvate_db_version": _provided_or_output(
            metadata.get("agrvate_db_version", ""),
            agr, "databaseversion"
        ),
        "sccmec_version": _provided_or_output(
            metadata.get("sccmec_version", ""),
            scc, "toolversion"
        ),
        "sccmec_db_version": _provided_or_output(
            metadata.get("sccmec_db_version", ""),
            scc, "databaseversion"
        ),

        "sccmec_target_schema": _schema_metadata(
            scc, "targetschema", "targetschemaversion"
        ),
        "sccmec_region_schema": _schema_metadata(
            scc, "regionschema", "regionschemaversion"
        ),
        "camlhmp_version": _source_metadata(
            scc, "camlhmpversion"
        ),

        "spatyper_wrapper_version": _source_metadata(
            spa, "galaxywrapperversion"
        ),
        "spatyper_reference_sha256": _source_metadata(
            spa, "referencesha256"
        ),
        "spatyper_analysis_utc": _source_metadata(
            spa, "analysisdatetimeutc"
        ),
        "agrvate_wrapper_version": _source_metadata(
            agr, "galaxywrapperversion"
        ),
        "agrvate_reference_sha256": _source_metadata(
            agr, "referencesha256"
        ),
        "agrvate_analysis_utc": _source_metadata(
            agr, "analysisdatetimeutc"
        ),
        "sccmec_wrapper_version": _source_metadata(
            scc, "galaxywrapperversion"
        ),
        "sccmec_reference_sha256": _source_metadata(
            scc, "referencesha256"
        ),
        "sccmec_analysis_utc": _source_metadata(
            scc, "analysisdatetimeutc"
        ),

        "spa_type": joined(spa_types),
        "spa_repeats": one_or_more(spa, "repeats"),
        "agr_group": joined([
            pretty_agr(x) for x in agr_groups
        ]),
        "agr_score": one_or_more(agr, "matchscore"),
        "agr_canonical": one_or_more(
            agr, "canonicalagrd", pretty_bool
        ),
        "agr_multiple": one_or_more(
            agr, "multipleagr", pretty_multi
        ),
        "agr_frameshift": one_or_more(
            agr, "frameshifts", pretty_frameshift
        ),
        "scc_type": joined(scc_types),
        "scc_subtype": joined(scc_subtypes),
        "scc_meca": one_or_more(scc, "meca", pretty_meca),
        "scc_coverage": one_or_more(scc, "coverage"),
        "scc_hits": one_or_more(scc, "hits"),

        "mec_agreement": mec_agreement,
        "db": one_or_more(amr, "databaseversion"),
        "tool_version": one_or_more(amr, "toolversion"),

        "categories": categories,
        "counts": counts,
        "amr_rows": len(amr.records),
        "amr_uniq": len(categories["genes"]),
        "warnings": warnings,
        "tools_with_records": (
            sum(bool(t.records) for t in (amr, agr, scc))
            + bool(spa_types)
        ),
    }


# ----------------------------------------------------
# Excel writer
# ----------------------------------------------------

NS = (
    "http://schemas.openxmlformats.org/"
    "spreadsheetml/2006/main"
)
REL = (
    "http://schemas.openxmlformats.org/"
    "officeDocument/2006/relationships"
)
PKG_REL = (
    "http://schemas.openxmlformats.org/"
    "package/2006/relationships"
)


def xescape(value: object) -> str:
    value = "".join(
        ch for ch in str(value)
        if ch in "\t\n\r" or ord(ch) >= 32
    )
    return escape(
        value[:MAX_EXCEL_CELL],
        {'"': "&quot;", "'": "&apos;"},
    )


def col_ref(index: int) -> str:
    index += 1
    letters = []

    while index:
        index, rem = divmod(index - 1, 26)
        letters.append(chr(65 + rem))

    return "".join(reversed(letters))


def txt_cell(
    row: int,
    col: int,
    value: object,
    style: int = 0,
) -> str:
    if value is None or value == "":
        return ""

    ref = f"{col_ref(col)}{row}"

    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return f'<c r="{ref}" s="{style}"><v>{value}</v></c>'

    space = (
        ' xml:space="preserve"'
        if str(value) != str(value).strip()
        else ""
    )

    # Untrusted strings cannot become Excel formulas.
    return (
        f'<c r="{ref}" s="{style}" t="inlineStr">'
        f'<is><t{space}>{xescape(value)}</t></is></c>'
    )


def row_xml(
    row_num: int,
    cells: dict[int, tuple[object, int]],
    height: int | None = None,
) -> str:
    attr = (
        f' ht="{height}" customHeight="1"'
        if height else ""
    )
    contents = "".join(
        txt_cell(row_num, col, value, style)
        for col, (value, style) in sorted(cells.items())
    )

    return f'<row r="{row_num}"{attr}>{contents}</row>'


def sheet_xml(
    rows: list,
    filter_range: str | None = None,
    freeze: int = 0,
    widths: dict[int, float] | None = None,
    freeze_cols: int = 0,
) -> bytes:
    if len(rows) > MAX_EXCEL_ROWS:
        raise ReportError("Excel row limit exceeded")

    widths = widths or {}

    chunks = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        f'<worksheet xmlns="{NS}">',
        '<sheetViews><sheetView workbookViewId="0">',
    ]

    if freeze or freeze_cols:
        parts = []

        if freeze_cols:
            parts.append(f'xSplit="{freeze_cols}"')

        if freeze:
            parts.append(f'ySplit="{freeze}"')

        active = (
            "bottomRight"
            if freeze and freeze_cols
            else "bottomLeft"
            if freeze
            else "topRight"
        )

        parts.extend([
            f'topLeftCell="{col_ref(freeze_cols)}{freeze + 1}"',
            f'activePane="{active}"',
            'state="frozen"',
        ])
        chunks.append("<pane " + " ".join(parts) + "/>")

    chunks.append(
        "</sheetView></sheetViews>"
        '<sheetFormatPr defaultRowHeight="16"/>'
    )

    if widths:
        chunks.append("<cols>")

        for index, width in sorted(widths.items()):
            chunks.append(
                f'<col min="{index+1}" max="{index+1}" '
                f'width="{width:.1f}" customWidth="1"/>'
            )

        chunks.append("</cols>")

    chunks.append("<sheetData>")

    for index, cells, height in rows:
        chunks.append(row_xml(index, cells, height))

    chunks.append("</sheetData>")

    if filter_range:
        chunks.append(f'<autoFilter ref="{filter_range}"/>')

    chunks.append(
        '<pageMargins left="0.5" right="0.5" '
        'top="0.75" bottom="0.75" '
        'header="0.3" footer="0.3"/>'
    )

    chunks.append("</worksheet>")
    return "".join(chunks).encode("utf-8")


def style_xml() -> bytes:
    return f'''<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="{NS}">
<fonts count="3">
 <font><sz val="10"/><name val="Aptos"/></font>
 <font><b/><sz val="10"/><name val="Aptos"/><color rgb="FFFFFFFF"/></font>
 <font><b/><sz val="10"/><name val="Aptos"/><color rgb="FF234366"/></font>
</fonts>
<fills count="5">
 <fill><patternFill patternType="none"/></fill>
 <fill><patternFill patternType="gray125"/></fill>
 <fill><patternFill patternType="solid"><fgColor rgb="FF17324F"/></patternFill></fill>
 <fill><patternFill patternType="solid"><fgColor rgb="FFF0F5FA"/></patternFill></fill>
 <fill><patternFill patternType="solid"><fgColor rgb="FFFFF4DF"/></patternFill></fill>
</fills>
<borders count="2">
 <border><left/><right/><top/><bottom/><diagonal/></border>
 <border><left/><right/><top/><bottom style="hair"/></border>
</borders>
<cellStyleXfs count="1">
 <xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
</cellStyleXfs>
<cellXfs count="10">
 <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="3" borderId="0" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="3" borderId="0" xfId="0"/>
 <xf numFmtId="0" fontId="2" fillId="3" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="4" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="3" borderId="1" xfId="0"/>
 <xf numFmtId="0" fontId="0" fillId="3" borderId="1" xfId="0"/>
</cellXfs>
<cellStyles count="1">
 <cellStyle name="Normal" xfId="0" builtinId="0"/>
</cellStyles>
</styleSheet>'''.encode("utf-8")


def number_if_simple(value: str):
    if re.fullmatch(r"\d+", value):
        return int(value)

    if re.fullmatch(r"\d+\.\d+", value):
        return float(value)

    return value


# ----------------------------------------------------
# Summary worksheet
# ----------------------------------------------------

def summary_columns(data: dict) -> list[tuple[str, object, int]]:
    c = data["categories"]

    return [
        ("Sample ID", data["sample"], 27),
        ("spa type", data["spa_type"], 15),
        ("spa repeats", data["spa_repeats"], 38),
        ("agr group", data["agr_group"], 19),
        ("agr match score", number_if_simple(data["agr_score"]), 19),
        ("Canonical agrD", data["agr_canonical"], 18),
        ("Multiple agr", data["agr_multiple"], 23),
        ("agr frameshifts", data["agr_frameshift"], 23),
        ("SCCmec type", data["scc_type"], 17),
        ("SCCmec subtype", data["scc_subtype"], 19),
        ("SCCmec mecA", data["scc_meca"], 20),
        ("SCCmec coverage (%)", number_if_simple(data["scc_coverage"]), 22),
        ("SCCmec hits", number_if_simple(data["scc_hits"]), 16),
        ("AMR genes", joined(c["genes"]), 57),
        ("Unique AMR genes (n)", len(c["genes"]), 22),
        ("AMR point mutations", joined(c["point"]), 43),
        ("Point mutations (n)", len(c["point"]), 22),
        ("Stress genes", joined(c["stress"]), 36),
        ("Stress genes (n)", len(c["stress"]), 19),
        ("Virulence genes", joined(c["virulence"]), 51),
        ("Virulence genes (n)", len(c["virulence"]), 21),
        ("Other findings", joined(c["other"]), 39),
        ("Other findings (n)", len(c["other"]), 20),
        ("AMRFinderPlus hits (n)", data["amr_rows"], 24),
        ("mecA agreement", data["mec_agreement"], 48),
        ("Tool outputs with results (of 4)", data["tools_with_records"], 30),
        ("AMRFinderPlus database", data["db"], 27),
        ("AMRFinderPlus version", data["tool_version"], 24),
        ("Report generated (UTC)", data["generated_at"], 28),
        ("StaphSum version", data["staphsum_version"], 20),
        ("Source tools", data["tools_included"], 46),
        ("spaTyper version", data["spatyper_version"], 22),
        ("spaTyper database version", data["spatyper_db_version"], 29),
        ("AgrVATE version", data["agrvate_version"], 22),
        ("AgrVATE database version", data["agrvate_db_version"], 29),
        ("SCCmec tool version", data["sccmec_version"], 22),
        ("SCCmec reference DB version", data["sccmec_db_version"], 30),
        ("SCCmec target schema/version", data["sccmec_target_schema"], 35),
        ("SCCmec region schema/version", data["sccmec_region_schema"], 35),
        ("SCCmec cAMlhmp version", data["camlhmp_version"], 26),
        ("spaTyper Galaxy wrapper version", data["spatyper_wrapper_version"], 30),
        ("spaTyper reference SHA256", data["spatyper_reference_sha256"], 76),
        ("spaTyper analysis timestamp (UTC)", data["spatyper_analysis_utc"], 34),
        ("AgrVATE Galaxy wrapper version", data["agrvate_wrapper_version"], 30),
        ("AgrVATE reference SHA256", data["agrvate_reference_sha256"], 76),
        ("AgrVATE analysis timestamp (UTC)", data["agrvate_analysis_utc"], 34),
        ("SCCmec Galaxy wrapper version", data["sccmec_wrapper_version"], 30),
        ("SCCmec reference SHA256", data["sccmec_reference_sha256"], 76),
        ("SCCmec analysis timestamp (UTC)", data["sccmec_analysis_utc"], 34),
        (
            "QC status",
            "Review required" if data["warnings"]
            else "No parser warnings",
            22,
        ),
        ("QC warnings (n)", len(data["warnings"]), 18),
        (
            "QC warnings / interpretation notes",
            " | ".join(data["warnings"])
            if data["warnings"] else "None",
            74,
        ),
    ]


def summary_sheet(data: dict | list[dict]) -> bytes:
    samples = [data] if isinstance(data, dict) else data

    if not samples:
        raise ReportError("No samples supplied")

    if len(samples) + 1 > MAX_EXCEL_ROWS:
        raise ReportError("Excel row limit exceeded")

    template = summary_columns(samples[0])

    if len(template) > MAX_EXCEL_COLS:
        raise ReportError("Excel column limit exceeded")

    rows = [(
        1,
        {
            i: (name, 7)
            for i, (name, _, _) in enumerate(template)
        },
        42,
    )]

    for n, sample in enumerate(samples, 2):
        columns = summary_columns(sample)

        if (
            [x[0] for x in columns]
            != [x[0] for x in template]
        ):
            raise ReportError("Inconsistent summary columns")

        values = {}

        for i, (name, value, _) in enumerate(columns):
            if (
                isinstance(value, str)
                and len(value) > MAX_EXCEL_CELL
            ):
                raise ReportError(
                    f"Summary value exceeds Excel limit: {name}"
                )

            style = (
                6 if name == "QC status" and sample["warnings"]
                else 8 if n % 2 == 0
                else 5
            )

            values[i] = (value, style)

        rows.append((n, values, 92))

    return sheet_xml(
        rows,
        filter_range=(
            f"A1:{col_ref(len(template) - 1)}{len(rows)}"
        ),
        freeze=1,
        freeze_cols=1,
        widths={
            i: float(width)
            for i, (_, _, width) in enumerate(template)
        },
    )


def raw_sheet(table: Table) -> bytes:
    if not table.raw:
        return sheet_xml(
            [(1, {0: ("No tabular records returned.", 6)}, 30)],
            widths={0: 65},
        )

    if len(table.raw) > MAX_EXCEL_ROWS:
        raise ReportError("Excel row limit exceeded")

    for ri, row in enumerate(table.raw, 1):
        for ci, value in enumerate(row, 1):
            if len(value) > MAX_EXCEL_CELL:
                raise ReportError(
                    f"{table.name}: cell {ri},{ci} too long"
                )

    column_count = max(len(r) for r in table.raw)

    if column_count > MAX_EXCEL_COLS:
        raise ReportError("Excel column limit exceeded")

    header_count = (
        2
        if (
            table.name == "spaTyper"
            and len(table.raw) >= 2
            and "Repeats" in table.raw[1]
        )
        else 1
    )

    rows = [
        (
            i,
            {
                j: (
                    value,
                    7 if i <= header_count else 5,
                )
                for j, value in enumerate(row)
            },
            33 if i <= header_count else 21,
        )
        for i, row in enumerate(table.raw, 1)
    ]

    widths = {}

    for column in range(column_count):
        max_length = max(
            (
                len(row[column])
                for row in table.raw[:1000]
                if column < len(row)
            ),
            default=12,
        )
        widths[column] = float(
            min(44, max(12, max_length + 2))
        )

    filt = (
        f"A{header_count}:"
        f"{col_ref(column_count-1)}{len(rows)}"
        if len(rows) > header_count
        else None
    )

    return sheet_xml(
        rows,
        filter_range=filt,
        freeze=header_count,
        widths=widths,
    )


# ----------------------------------------------------
# Fixed 2026 tool versions
# ----------------------------------------------------

def _comparison(
    expected: str,
    observed: str,
    amrfinder_db: bool = False,
) -> str:
    if observed == "Not recorded":
        return "Not verified from this tool output"

    values = [
        x.strip() for x in observed.split(", ")
    ]

    if amrfinder_db:
        expected = expected.removeprefix("V4.2-")
        values = [
            v.removeprefix("V4.2-")
            for v in values
        ]

    if values == [expected]:
        return "Confirmed by output"

    return "MISMATCH: output differs from fixed 2026 profile"


def tool_versions_sheet(
    amr: Table,
    spa: Table,
    agr: Table,
    scc: Table,
) -> bytes:
    frozen = PIPELINE_2026

    amr_v = _source_metadata(amr, "Tool version")
    amr_db = _source_metadata(amr, "Database version")

    scc_v = _source_metadata(scc, "Tool version")
    scc_target = _source_metadata(scc, "target_schema_version")
    scc_region = _source_metadata(scc, "region_schema_version")
    scc_component = _source_metadata(scc, "camlhmp_version")

    agr_v = _source_metadata(agr, "Tool version")
    spa_v = _source_metadata(spa, "Tool version")

    headers = [
        "Tool",
        "2026 software version",
        "Version observed in TSV",
        "Reference / database",
        "2026 DB / schema version",
        "DB / schema observed in TSV",
        "Reference date / commit",
        "Software release date / commit",
        "Reference SHA-256",
        "Evidence / qualification",
    ]

    records = [
        [
            "AMRFinderPlus",
            frozen["amrfinder_version"],
            amr_v,
            "NCBI AMRFinderPlus database",
            frozen["amrfinder_database"],
            amr_db,
            "2026-05-15 (encoded in DB identifier)",
            "Not independently verified",
            "Not supplied",
            (
                "Fixed 2026 profile; software: "
                + _comparison(
                    frozen["amrfinder_version"], amr_v
                )
                + "; database: "
                + _comparison(
                    frozen["amrfinder_database"],
                    amr_db,
                    amrfinder_db=True,
                )
            ),
        ],
        [
            "SCCmec",
            frozen["sccmec_version"],
            scc_v,
            "SCCmec targets and regions; cAMlhmp component",
            "Target schema 1.2.0; region schema 1.2.0",
            f"Target {scc_target}; region {scc_region}",
            "Reference release date not verified",
            frozen["sccmec_software_release"],
            "Not supplied",
            (
                "Target: "
                + _comparison(
                    frozen["sccmec_target_schema"],
                    scc_target,
                )
                + "; region: "
                + _comparison(
                    frozen["sccmec_region_schema"],
                    scc_region,
                )
                + f"; cAMlhmp: {scc_component}. "
                "Software version manually supplied."
            ),
        ],
        [
            "AgrVATE",
            frozen["agrvate_version"],
            agr_v,
            "Bundled agrvate_databases",
            "Separate database version not verified",
            "Not recorded",
            "Reference date or commit not verified",
            "Not independently verified",
            "Not supplied",
            (
                "Software version manually supplied; "
                + _comparison(
                    frozen["agrvate_version"], agr_v
                )
            ),
        ],
        [
            "spaTyper",
            frozen["spatyper_version"],
            spa_v,
            "Ridom sparepeats.fasta and spatypes.txt",
            "Separate database version not verified",
            _source_metadata(spa, "Database version"),
            (
                "NVI reference commit "
                + frozen["spatyper_reference_commit"]
                + " ("
                + frozen["spatyper_reference_commit_date"]
                + "); not the Ridom release date"
            ),
            "Not independently verified",
            (
                "sparepeats.fasta: "
                + frozen["spatyper_repeat_sha256"]
                + "\nspatypes.txt: "
                + frozen["spatyper_types_sha256"]
            ),
            (
                "Hashes from local NVI checkout, not verified "
                "against usegalaxy.eu. Software: "
                + _comparison(
                    frozen["spatyper_version"], spa_v
                )
            ),
        ],
        [
            "StaphSum",
            STAPHSUM_VERSION,
            STAPHSUM_VERSION,
            "Not applicable",
            "Not applicable",
            "Not applicable",
            (
                "Report generated "
                + datetime.now(timezone.utc).strftime(
                    "%Y-%m-%dT%H:%M:%SZ"
                )
            ),
            "Not applicable",
            "Not applicable",
            "Fixed 2026 profile, with output comparison where possible.",
        ],
    ]

    rows = [(
        1,
        {i: (value, 7) for i, value in enumerate(headers)},
        44,
    )]

    for row_number, record in enumerate(records, 2):
        rows.append((
            row_number,
            {
                i: (
                    value,
                    8 if row_number % 2 == 0 else 5,
                )
                for i, value in enumerate(record)
            },
            100 if record[0] == "spaTyper" else 90,
        ))

    widths = {
        0: 18,
        1: 23,
        2: 25,
        3: 51,
        4: 49,
        5: 43,
        6: 65,
        7: 48,
        8: 74,
        9: 87,
    }

    return sheet_xml(
        rows,
        filter_range="A1:J6",
        freeze=1,
        widths=widths,
    )


# ----------------------------------------------------
# Write XLSX archive
# ----------------------------------------------------

def write_workbook(
    path: Path,
    sheets: list[tuple[str, bytes]],
) -> None:
    types = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">',
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
        '<Default Extension="xml" ContentType="application/xml"/>',
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
        '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-properties+xml"/>',
        '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.extended-properties+xml"/>',
    ]

    for i in range(1, len(sheets) + 1):
        types.append(
            f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
            'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        )

    types.append("</Types>")

    workbook = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<workbook xmlns="{NS}" xmlns:r="{REL}">'
        '<bookViews><workbookView activeTab="0"/></bookViews>'
        "<sheets>"
        + "".join(
            f'<sheet name="{xescape(name)}" '
            f'sheetId="{i}" r:id="rId{i}"/>'
            for i, (name, _) in enumerate(sheets, 1)
        )
        + "</sheets></workbook>"
    )

    wb_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<Relationships xmlns="{PKG_REL}">'
        + "".join(
            f'<Relationship Id="rId{i}" '
            f'Type="{REL}/worksheet" '
            f'Target="worksheets/sheet{i}.xml"/>'
            for i in range(1, len(sheets) + 1)
        )
        + (
            f'<Relationship Id="rId{len(sheets)+1}" '
            f'Type="{REL}/styles" Target="styles.xml"/>'
        )
        + "</Relationships>"
    )

    root_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        f'<Relationships xmlns="{PKG_REL}">'
        f'<Relationship Id="rId1" Type="{REL}/officeDocument" '
        'Target="xl/workbook.xml"/>'
        '<Relationship Id="rId2" '
        'Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties" '
        'Target="docProps/core.xml"/>'
        '<Relationship Id="rId3" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/extended-properties" '
        'Target="docProps/app.xml"/>'
        "</Relationships>"
    )

    stamp = datetime.now(timezone.utc).strftime(
        "%Y-%m-%dT%H:%M:%SZ"
    )

    core = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<cp:coreProperties '
        'xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" '
        'xmlns:dcterms="http://purl.org/dc/terms/" '
        'xmlns:dcmitype="http://purl.org/dc/dcmitype/" '
        'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">'
        '<dc:creator>Staphylococcus Typing Summary</dc:creator>'
        f'<dcterms:created xsi:type="dcterms:W3CDTF">{stamp}</dcterms:created>'
        "</cp:coreProperties>"
    )

    app = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Properties '
        'xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties" '
        'xmlns:vt="http://schemas.openxmlformats.org/officeDocument/2006/docPropsVTypes">'
        '<Application>Staphylococcus Typing Summary</Application>'
        f'<TitlesOfParts><vt:vector size="{len(sheets)}" baseType="lpstr">'
        + "".join(
            f"<vt:lpstr>{xescape(name)}</vt:lpstr>"
            for name, _ in sheets
        )
        + "</vt:vector></TitlesOfParts>"
        '<HeadingPairs><vt:vector size="2" baseType="variant">'
        "<vt:variant><vt:lpstr>Worksheets</vt:lpstr></vt:variant>"
        f"<vt:variant><vt:i4>{len(sheets)}</vt:i4></vt:variant>"
        "</vt:vector></HeadingPairs>"
        "</Properties>"
    )

    path.parent.mkdir(parents=True, exist_ok=True)

    try:
        with ZipFile(
            path, "w", ZIP_DEFLATED, compresslevel=6
        ) as archive:
            archive.writestr(
                "[Content_Types].xml", "".join(types)
            )
            archive.writestr("_rels/.rels", root_rels)
            archive.writestr("xl/workbook.xml", workbook)
            archive.writestr(
                "xl/_rels/workbook.xml.rels", wb_rels
            )
            archive.writestr(
                "xl/styles.xml", style_xml()
            )
            archive.writestr("docProps/core.xml", core)
            archive.writestr("docProps/app.xml", app)

            for i, (_, contents) in enumerate(sheets, 1):
                archive.writestr(
                    f"xl/worksheets/sheet{i}.xml",
                    contents,
                )

    except OSError as exc:
        raise ReportError(
            f"Could not write Excel report: {exc}"
        ) from exc


# ----------------------------------------------------
# Main program
# ----------------------------------------------------

def build_report(
    sample_name: str,
    amrfinder: Path,
    spatyper: Path,
    agrvate: Path,
    sccmec: Path,
    output: Path,
    metadata: dict[str, str] | None = None,
) -> dict:
    sample = sample_id_from_label(sample_name)

    amr = parse_amrfinder(amrfinder)
    spa = parse_spatyper(spatyper)
    agr = parse_agrvate(agrvate)
    scc = parse_sccmec(sccmec)

    info = summarize(
        sample, amr, spa, agr, scc,
        metadata=metadata,
    )

    sheets = [
        ("Summary", summary_sheet(info)),
        ("AMRFinderPlus", raw_sheet(amr)),
        ("spaTyper", raw_sheet(spa)),
        ("AgrVATE", raw_sheet(agr)),
        ("SCCmec", raw_sheet(scc)),
        ("Tool Versions", tool_versions_sheet(amr, spa, agr, scc)),
    ]

    write_workbook(output, sheets)
    return info


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--assembly", type=Path, required=True
    )

    names = parser.add_mutually_exclusive_group(
        required=True
    )
    names.add_argument("--sample-name")
    names.add_argument("--sample-name-file", type=Path)

    for field in (
        "spatyper_version",
        "spatyper_db_version",
        "agrvate_version",
        "agrvate_db_version",
        "sccmec_version",
        "sccmec_db_version",
    ):
        parser.add_argument(
            "--" + field.replace("_", "-"),
            default="",
        )

    for field in (
        "amrfinder",
        "spatyper",
        "agrvate",
        "sccmec",
        "output",
    ):
        parser.add_argument(
            "--" + field,
            type=Path,
            required=True,
        )

    args = parser.parse_args(argv)

    try:
        if not args.assembly.is_file():
            raise ReportError(
                "FASTA assembly does not exist"
            )

        with args.assembly.open("rb") as fh:
            if fh.read(1) != b">":
                raise ReportError(
                    "Original assembly is not plain FASTA"
                )

        sample_name = (
            args.sample_name_file.read_text(
                encoding="utf-8"
            ).strip()
            if args.sample_name_file
            else args.sample_name
        )

        manual_metadata = {
            field: getattr(args, field)
            for field in (
                "spatyper_version",
                "spatyper_db_version",
                "agrvate_version",
                "agrvate_db_version",
                "sccmec_version",
                "sccmec_db_version",
            )
        }

        report = build_report(
            sample_name,
            args.amrfinder,
            args.spatyper,
            args.agrvate,
            args.sccmec,
            args.output,
            metadata=manual_metadata,
        )

        print(
            f"Report created for {report['sample']}: "
            f"{report['amr_rows']} AMRFinderPlus rows, "
            f"{report['tools_with_records']}/4 tools with results, "
            f"{len(report['warnings'])} warnings"
        )

        for warning in report["warnings"]:
            print(
                f"WARNING: {warning}",
                file=sys.stderr,
            )

        return 0

    except (OSError, UnicodeError, ReportError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())

