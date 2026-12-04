"""Read GenBank records as the sequences and GFF3-style features Annostat analyzes.

Coordinates are 1-based inclusive, as in GFF3. Biopython locations are 0-based
and end-exclusive; they are converted once here.
"""

from __future__ import annotations

import warnings as python_warnings
from collections import Counter
from pathlib import Path

from Bio import BiopythonParserWarning, SeqIO
from Bio.SeqFeature import AfterPosition, BeforePosition

from annostat.models import Feature


# GenBank qualifiers renamed to their GFF3 attribute names; others keep their key.
_ATTRIBUTE_NAMES = {"db_xref": "Dbxref", "note": "Note"}
# Flag qualifiers that NCBI GFF3 records as an ``exception`` value.
_EXCEPTION_FLAGS = {"ribosomal_slippage": "ribosomal slippage", "trans_splicing": "trans-splicing"}
_STRANDS = {1: "+", -1: "-"}


def _rows(feature, length: int, circular: bool) -> list[tuple[int, int, str]]:
    """Return 1-based inclusive rows in biological order for one GenBank feature.

    A circular join across the origin becomes one row ending beyond the sequence
    length, as in NCBI GFF3, so that downstream sorting keeps biological order.
    """

    rows: list[list] = []
    for part in feature.location.parts:
        if part.ref:
            raise ValueError(f"location refers to another record ({part.ref})")
        start, end = int(part.start) + 1, int(part.end)
        if end < start:
            raise ValueError("between-base location has no 1-based inclusive coordinates")
        strand = _STRANDS.get(part.strand, ".")
        if rows and circular and strand == rows[-1][2]:
            previous = rows[-1]
            if strand != "-" and previous[1] == length and start == 1:
                previous[1] = length + end
                continue
            if strand == "-" and previous[0] == 1 and end == length:
                rows[-1] = [start, length + previous[1], strand]
                continue
        rows.append([start, end, strand])
    return [tuple(row) for row in rows]


def _attributes(qualifiers: dict[str, list[str]]) -> dict[str, str]:
    """Map GenBank qualifiers to GFF3-style attributes; flags become ``true``."""

    attributes: dict[str, str] = {}
    for key, values in qualifiers.items():
        if key in {"translation", "codon_start"}:
            continue
        if key in _EXCEPTION_FLAGS:
            attributes.setdefault("exception", _EXCEPTION_FLAGS[key])
            continue
        text = ",".join(" ".join(value.split()) for value in values)
        attributes[_ATTRIBUTE_NAMES.get(key, key)] = text or "true"
    return attributes


def parse_genbank(path: str | Path) -> tuple[dict[str, str], list[Feature], list[str]]:
    """Read GenBank records into sequences and GFF3-style features.

    Records are read one at a time. Each record's ``ACCESSION.VERSION`` (or its
    LOCUS name) is the sequence ID. Each ``source`` feature becomes a ``region``
    row, marked ``Is_circular=true`` for circular topology. A feature becomes one
    row per location part sharing one ``ID``; CDS IDs are the ``locus_tag``,
    else the ``protein_id``, else ``cds:<seqid>:<start>-<end><strand>``. CDS
    phase comes from ``codon_start``. Fuzzy ``<``/``>`` ends become
    ``partial=true`` with ``start_range=.,N`` or ``end_range=N,.`` on the
    genomic side, as in NCBI GFF3. A gene with ``/pseudo`` or ``/pseudogene`` is
    a ``pseudogene`` row, and features sharing a gene's ``locus_tag`` get that
    gene as ``Parent``. Returns sequences, features and warnings (skipped
    non-CDS features, Biopython parser warnings). Organism and assembly header
    lines are not read, matching GFF3 inputs without organism comments.
    Unreadable records, records without sequence and CDSs that cannot be
    represented raise ``ValueError``.
    """

    genome: dict[str, str] = {}
    features: list[Feature] = []
    warnings: list[str] = []
    used_ids: set[str] = set()

    def unique_id(candidates: list[str]) -> str:
        for candidate in candidates:
            if candidate and candidate not in used_ids:
                used_ids.add(candidate)
                return candidate
        base, number = candidates[-1], 2
        while f"{base}_{number}" in used_ids:
            number += 1
        used_ids.add(f"{base}_{number}")
        return f"{base}_{number}"

    with Path(path).open(encoding="utf-8") as handle, python_warnings.catch_warnings(record=True) as caught:
        # Biopython parser warnings become validation warnings instead of raw stderr text.
        python_warnings.simplefilter("always", BiopythonParserWarning)
        for record in SeqIO.parse(handle, "genbank"):
            seqid = record.id if record.id and record.id != "<unknown id>" else record.name
            if not seqid or seqid == "<unknown name>":
                raise ValueError(f"{path}: GenBank record without ACCESSION, VERSION or LOCUS name")
            if seqid in genome:
                raise ValueError(f"{path}: duplicate GenBank record {seqid!r}")
            try:
                sequence = str(record.seq).upper()
            except ValueError as error:
                raise ValueError(
                    f"{path}: GenBank record {seqid!r} has no sequence (CONTIG or WGS master record?)"
                ) from error
            if not sequence:
                raise ValueError(f"{path}: GenBank record {seqid!r} contains no sequence")
            genome[seqid] = sequence
            length = len(sequence)
            circular = record.annotations.get("topology") == "circular"

            parsed = []
            for feature in record.features:
                label = f"{path}: {seqid}: {feature.type} {feature.location}"
                try:
                    if feature.location is None:
                        raise ValueError("unreadable location")
                    rows = _rows(feature, length, circular)
                    strand = rows[0][2]
                    if feature.type == "CDS" and len({row[2] for row in rows}) == 1 and sorted(
                        rows, key=lambda row: row[0], reverse=strand == "-"
                    ) != rows:
                        raise ValueError("parts cannot be ordered biologically by start coordinate")
                except ValueError as error:
                    if feature.type == "CDS":
                        raise ValueError(f"{label}: {error}") from error
                    warnings.append(f"{label} skipped: {error}")
                    continue
                parsed.append((feature, label, rows))
            if not any(feature.type == "source" for feature, _, _ in parsed):
                parsed.insert(0, (None, f"{path}: {seqid}: source", [(1, length, "+")]))

            # Assign every ID first so that Parent links do not depend on feature order.
            identifiers = []
            for feature, _, rows in parsed:
                key = feature.type if feature is not None else "source"
                qualifiers = feature.qualifiers if feature is not None else {}
                locus_tag = qualifiers.get("locus_tag", [""])[0]
                strand = rows[0][2]
                start, end = min(row[0] for row in rows), max(row[1] for row in rows)
                if key == "source":
                    candidates = [f"{seqid}:{start}..{end}"]
                elif key == "CDS":
                    candidates = [locus_tag, qualifiers.get("protein_id", [""])[0],
                                  f"cds:{seqid}:{start}-{end}{strand}"]
                else:
                    candidates = [f"{key}-{locus_tag}" if locus_tag else "",
                                  f"{key}:{seqid}:{start}-{end}{strand}"]
                identifiers.append(unique_id(candidates))
            gene_tags = Counter(
                feature.qualifiers["locus_tag"][0] for feature, _, _ in parsed
                if feature is not None and feature.type == "gene" and "locus_tag" in feature.qualifiers
            )
            gene_ids = {
                feature.qualifiers["locus_tag"][0]: identifier
                for (feature, _, _), identifier in zip(parsed, identifiers)
                if feature is not None and feature.type == "gene"
                and gene_tags[feature.qualifiers.get("locus_tag", [""])[0]] == 1
            }

            for (feature, label, rows), identifier in zip(parsed, identifiers):
                key = feature.type if feature is not None else "source"
                qualifiers = feature.qualifiers if feature is not None else {}
                attributes = {"ID": identifier, **_attributes(qualifiers)}
                locus_tag = qualifiers.get("locus_tag", [""])[0]
                strand, first, last = rows[0][2], rows[0], rows[-1]
                feature_type = key
                if key == "source":
                    feature_type = "region"
                    if circular:
                        attributes["Is_circular"] = "true"
                elif key == "gene" and ("pseudo" in qualifiers or "pseudogene" in qualifiers):
                    feature_type = "pseudogene"
                if key not in {"source", "gene"} and locus_tag in gene_ids:
                    attributes["Parent"] = gene_ids[locus_tag]
                if feature is not None:
                    # Fuzzy ends mark the genomic side, as NCBI GFF3 start_range/end_range do.
                    parts = feature.location.parts
                    if strand == "-":
                        left, right, left_row, right_row = parts[-1].start, parts[0].end, last, first
                    else:
                        left, right, left_row, right_row = parts[0].start, parts[-1].end, first, last
                    if isinstance(left, BeforePosition):
                        attributes.update(partial="true", start_range=f".,{left_row[0]}")
                    if isinstance(right, AfterPosition):
                        attributes.update(partial="true", end_range=f"{right_row[1]},.")
                phase = None
                if key == "CDS":
                    codon_start = qualifiers.get("codon_start", ["1"])[0]
                    if codon_start not in {"1", "2", "3"}:
                        raise ValueError(f"{label}: codon_start must be 1, 2 or 3")
                    phase = int(codon_start) - 1
                coding_bases = 0
                for index, (row_start, row_end, row_strand) in enumerate(rows):
                    if key == "CDS":
                        # Later rows follow GFF3 phase: bases before the next complete codon.
                        if index:
                            phase = (3 - coding_bases % 3) % 3
                        coding_bases += row_end - row_start + 1 - (phase if index == 0 else 0)
                    features.append(Feature(
                        seqid=seqid, source=".", type=feature_type, start=row_start, end=row_end,
                        score=None, strand=row_strand, phase=phase, attributes=dict(attributes),
                    ))
    for warning in caught:
        if issubclass(warning.category, BiopythonParserWarning):
            message = f"{path}: Biopython: {' '.join(str(warning.message).split())}"
            if message not in warnings:
                warnings.append(message)
        else:
            python_warnings.warn_explicit(warning.message, warning.category, warning.filename, warning.lineno)
    if not genome:
        raise ValueError(f"{path}: no GenBank records found")
    return genome, features, warnings
