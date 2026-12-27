"""CDS correspondence on identical assemblies, using 1-based inclusive intervals."""

from __future__ import annotations

import hashlib
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from itertools import islice

from Bio.Data import CodonTable

from annostat.models import CdsSequence, Feature
from annostat.consequences import CONSEQUENCE_COLUMNS, protein_consequence
from annostat.sequences import CDS_ANNOTATION_ATTRIBUTES as _ATTRIBUTES, complete_cds_start, inherit_cds_attributes


GENE_COMPARISON_COLUMNS = (
    "dataset_a", "dataset_b", "seqid", "strand", "status", "relationship",
    *(f"{name}_{suffix}" for suffix in ("a", "b") for name in (
        "id", "segments", "phase", "cds_length", "protein_length", "genetic_code",
        *(attribute.lower() for attribute in _ATTRIBUTES),
    )),
    "overlap_bp", "start_delta_bp", "stop_delta_bp", "protein_identical", "changed_attributes",
    "start_codon_a", "start_codon_b", *CONSEQUENCE_COLUMNS,
    *(f"{name}_{suffix}" for suffix in ("a", "b") for name in
      ("first_codon_positions", "first_amino_acid", "start_context")),
    "unapplied_transl_except_a", "unapplied_transl_except_b",
    "product_status_a", "product_status_b",
    "overlaps_paired_ids", "overlaps_paired_relationships",
)


PRODUCT_STATUS_LABELS = {
    "missing": "Missing product",
    "explicit_hypothetical": "Explicit hypothetical",
    "other_product_text": "Other product text",
}


def product_status(product: str | None) -> str:
    """Classify source text, not the certainty of a biological function."""
    if not product or not product.strip():
        return "missing"
    return "explicit_hypothetical" if "hypothetical protein" in product.lower() else "other_product_text"


def description_summary(rows: list[dict], labels: tuple[str, str]) -> dict:
    """Compare descriptions only within reliable identical-protein pairs."""
    accepted = [row for row in rows if row["status"] == "matched"]
    identical = [row for row in accepted if row["protein_consequence"] == "identical"]
    counts = Counter(row["protein_consequence"] for row in accepted)
    matrix = Counter((row["product_status_a"], row["product_status_b"]) for row in identical)
    total = len(identical)
    return {
        "accepted_pairs": len(accepted),
        "identical_protein_pairs": total,
        "interpretable_protein_difference_pairs": sum(counts[key] for key in
                                                     ("terminal_only", "initiator_recoding", "translation_difference")),
        "limited_protein_pairs": counts["limited"],
        "unresolved_cds_counts": {
            label: len({(row["seqid"], row["strand"], row[f"id_{side}"]) for row in rows
                        if row["status"] != "matched" and row[f"id_{side}"] is not None})
            for label, side in zip(labels, ("a", "b"))
        },
        "product_status_matrix": [
            {"product_status_a": a, "product_status_b": b, "pair_count": matrix[a, b],
             "percent_of_identical_pairs": 100 * matrix[a, b] / total if total else None}
            for a in PRODUCT_STATUS_LABELS for b in PRODUCT_STATUS_LABELS
        ],
        "product_text_difference_pairs": sum((row["product_a"] or "") != (row["product_b"] or "") for row in identical),
        "gene_symbol_counts": {
            label: {"provided": sum(bool(row[f"gene_{side}"]) for row in identical),
                    "missing": sum(not row[f"gene_{side}"] for row in identical)}
            for label, side in zip(labels, ("a", "b"))
        },
        "methods": 'Product and gene-symbol summaries use accepted pairs with protein_consequence=identical; '
                   'different proteins, limited evidence and unresolved correspondence are excluded. '
                   'Missing/blank product fields are missing; explicit hypothetical means the case-insensitive '
                   'substring "hypothetical protein"; every other nonempty description is other product text. '
                   'Exported descriptions have normalized whitespace and are compared case-sensitively, '
                   'with missing and blank treated alike. Other product text does not establish a known or '
                   'experimentally characterized function. Gene symbols are source labels, not orthology. '
                   'Unresolved counts use distinct CDS models per source, not relationship rows.',
    }


MODEL_OUTCOME_LABELS = {
    "unchanged": "Unchanged structure",
    "start_changed": "Start changed",
    "stop_changed": "Stop changed",
    "duplicate_structure": "Identical structure, not unique",
    "boundary_alternative": "Start/stop alternative, not unique",
    "internal_change": "Same ends, different internal structure",
    "partial_overlap": "Partial overlap",
    "frame_disagreement": "Frame disagreement",
    "overlaps_paired": "Overlaps only already paired models",
    "no_overlap": "No overlapping call",
}
PAIRED_OUTCOMES = ("unchanged", "start_changed", "stop_changed")


def row_outcome(row: dict) -> str:
    """Describe one relationship row; the most similar row defines a model's outcome."""
    relationship = row["relationship"]
    if row["status"] == "matched":
        return {"exact": "unchanged", "start_shift": "start_changed", "stop_shift": "stop_changed"}[relationship]
    if row["status"] == "unmatched":
        return "overlaps_paired" if row["overlaps_paired_ids"] is not None else "no_overlap"
    if relationship == "exact":
        return "duplicate_structure"
    if relationship in {"start_shift", "stop_shift"}:
        return "boundary_alternative"
    if relationship == "frame_disagreement":
        return "frame_disagreement"
    return "internal_change" if row["start_delta_bp"] == 0 and row["stop_delta_bp"] == 0 else "partial_overlap"


def _best_outcomes(rows: list[dict], side: str) -> dict[tuple, tuple[str, list[dict]]]:
    """Map each (seqid, strand, id) model of one side to its best outcome and all rows with that outcome."""
    rank = {key: index for index, key in enumerate(MODEL_OUTCOME_LABELS)}
    best: dict[tuple, tuple[str, list[dict]]] = {}
    for row in rows:
        identifier = row[f"id_{side}"]
        if identifier is None:
            continue
        key = (row["seqid"], row["strand"], identifier)
        outcome = row_outcome(row)
        if key not in best or rank[outcome] < rank[best[key][0]]:
            best[key] = (outcome, [row])
        elif outcome == best[key][0]:
            best[key][1].append(row)
    return best


def model_outcomes(rows: list[dict], labels: tuple[str, str]) -> dict:
    """Assign every CDS model of each source to exactly one structural outcome."""
    counts, profiles = {}, {}
    for label, side in zip(labels, ("a", "b")):
        best = _best_outcomes(rows, side)
        tally = Counter(outcome for outcome, _ in best.values())
        counts[label] = {key: tally[key] for key in MODEL_OUTCOME_LABELS}

        def profile(selected):
            lengths = sorted(row[f"protein_length_{side}"] for _, (row, *_) in selected if row[f"protein_length_{side}"] is not None)
            hypothetical = sum(row[f"product_status_{side}"] == "explicit_hypothetical" for _, (row, *_) in selected)
            middle = len(lengths) // 2
            return {
                "models": len(selected),
                "median_protein_length_aa": (None if not lengths else lengths[middle] if len(lengths) % 2
                                             else (lengths[middle - 1] + lengths[middle]) / 2),
                "explicit_hypothetical_percent": 100 * hypothetical / len(selected) if selected else None,
            }

        profiles[label] = {
            "no_overlap": profile([item for item in best.values() if item[0] == "no_overlap"]),
            "paired": profile([item for item in best.values() if item[0] in PAIRED_OUTCOMES]),
        }
    return {
        "labels": MODEL_OUTCOME_LABELS,
        "counts": counts,
        "profiles": profiles,
        "methods": "Each CDS model of each source is counted once, by its most similar relationship row: accepted pairs "
                   "(unchanged structure, start changed, stop changed), then unpaired overlaps in the order identical "
                   "structure, start/stop alternative, same start and stop with different internal structure, other "
                   "frame-compatible partial overlap and frame disagreement, then overlap only with same-strand models "
                   "that are already in an accepted pair, then no overlapping call on the same strand. An unpaired model "
                   "with rows to other unpaired models is classified by those rows alone, even if it also overlaps a "
                   "paired model. "
                   "Counts per source sum to its CDS models. Outcomes describe structure only and do not establish gene "
                   "gain, loss or which model is correct. Profiles compare models without an overlapping call with "
                   "accepted-pair models of the same source.",
    }


GENE_MODEL_COLUMNS = (
    "source", "id", "seqid", "strand", "start", "end", "segments", "outcome", "partner_ids",
    "partner_relationships", "protein_consequence", "protein_length_aa", "product", "gene", "product_status",
)


def _genomic_span(blocks: list[tuple[int, int]], strand: str, circular_length: int | None) -> tuple[int, int]:
    """Return GFF3-style 1-based inclusive start <= end; an origin-spanning span ends past the sequence length."""
    forward = blocks if strand == "+" else blocks[::-1]
    if circular_length is not None:
        for index in range(1, len(forward)):
            if forward[index - 1][1] == circular_length and forward[index][0] == 1:
                return (min(start for start, _ in forward[:index]),
                        circular_length + max(end for _, end in forward[index:]))
    return min(start for start, _ in blocks), max(end for _, end in blocks)


def gene_model_rows(rows: list[dict], labels: tuple[str, str], circular_lengths: Mapping[str, int]) -> list[dict]:
    """List every CDS model once per source with its outcome and best-outcome partners.

    start/end follow GFF3 (1-based inclusive, start <= end on both strands):
    the lowest and highest covered positions, or for a model crossing the
    origin of a circular sequence of length L, the first position before the
    origin and L plus the last position after it. Segments keep biological order.
    """
    table = []
    for label, side in zip(labels, ("a", "b")):
        other = "b" if side == "a" else "a"
        models = []
        for (seqid, strand, identifier), (outcome, selected) in _best_outcomes(rows, side).items():
            row = selected[0]
            blocks = [tuple(map(int, part.split("-"))) for part in row[f"segments_{side}"].split(";")]
            start, end = _genomic_span(blocks, strand, circular_lengths.get(seqid))
            partners = sorted((item[f"id_{other}"], item["relationship"]) for item in selected if item[f"id_{other}"] is not None)
            partner_ids = ";".join(partner for partner, _ in partners) or row["overlaps_paired_ids"]
            relationships = ";".join(relationship for _, relationship in partners) or row["overlaps_paired_relationships"]
            models.append({
                "source": label, "id": identifier, "seqid": seqid, "strand": strand, "start": start, "end": end,
                "segments": row[f"segments_{side}"], "outcome": outcome,
                "partner_ids": partner_ids, "partner_relationships": relationships,
                "protein_consequence": row["protein_consequence"] if outcome in PAIRED_OUTCOMES else None,
                "protein_length_aa": row[f"protein_length_{side}"], "product": row[f"product_{side}"],
                "gene": row[f"gene_{side}"], "product_status": row[f"product_status_{side}"],
            })
        table += sorted(models, key=lambda model: (model["seqid"], model["start"], model["id"]))
    return table


def genome_fingerprint(genome: Mapping[str, str]) -> str:
    """Hash sequence IDs and uppercase bases independently of FASTA formatting."""

    digest = hashlib.sha256()
    for seqid in sorted(genome):
        sequence = genome[seqid]
        digest.update(seqid.encode("utf-8") + b"\0")
        digest.update(str(len(sequence)).encode("ascii") + b"\0")
        for offset in range(0, len(sequence), 65536):
            digest.update(sequence[offset:offset + 65536].upper().encode("ascii"))
    return digest.hexdigest()


@dataclass(frozen=True, slots=True)
class CdsModel:
    """Retain coordinates, metadata, and translated protein evidence, not DNA.

    Each block stores its inclusive start/end and codon-position offset. Blocks
    remain in biological order; this also preserves repeated/slippage segments.
    """

    feature: Feature
    blocks: tuple[tuple[int, int, int], ...]
    length: int
    protein_length: int
    protein_sha256: str
    genetic_code: int
    circular: bool
    sequence_length: int
    protein: str | None = None
    start_codon: str | None = None
    initiator_amino_acid: str | None = None
    start_context: str | None = None
    unapplied_translation_exceptions: tuple[str, ...] = ()

    def coding_positions(self) -> Iterable[int]:
        """Yield oriented, phase-adjusted genomic positions (1-based inclusive)."""

        positions = (position for start, end, _ in self.blocks for position in
                     (range(start, end + 1) if self.feature.strand == "+" else range(end, start - 1, -1)))
        return islice(positions, self.feature.phase or 0, None)

    def protein_codons(self) -> list[tuple[int, int, int]]:
        """Map each predicted residue to its ordered 1-based genomic triplet."""
        coding = islice(self.coding_positions(), 3 * self.protein_length)
        return list(zip(coding, coding, coding))

    @property
    def signature(self) -> tuple:
        """Identify a structural model independently of feature IDs and labels."""

        return (self.feature.seqid, self.feature.strand, self.feature.phase, self.blocks)

    @property
    def start(self) -> int:
        """Return the biological 5-prime boundary, not the lower coordinate."""

        return self.blocks[0][0 if self.feature.strand == "+" else 1]

    @property
    def stop(self) -> int:
        """Return the biological 3-prime boundary."""

        return self.blocks[-1][1 if self.feature.strand == "+" else 0]


def cds_model(record: CdsSequence, sequence_length: int, genetic_code: int, circular: bool) -> CdsModel:
    """Normalize circular coordinates and preserve the frame across CDS segments."""

    if record.feature.strand not in {"+", "-"}:
        raise ValueError("--gene-level requires explicit + or - strands for every CDS")
    direction = 1 if record.feature.strand == "+" else -1
    offset = -(record.feature.phase or 0)
    blocks = []
    for segment in record.segments or (record.feature,):
        intervals = [(segment.start, min(segment.end, sequence_length))]
        if circular and segment.end > sequence_length:
            intervals.append((1, segment.end - sequence_length))
        ordered_intervals = intervals if direction == 1 else reversed(intervals)
        for start, end in ordered_intervals:
            boundary = start if direction == 1 else end
            frame = (offset - direction * boundary) % 3
            adjacent = blocks and (blocks[-1][1] + 1 == start if direction == 1 else blocks[-1][0] - 1 == end)
            if adjacent and blocks[-1][2] == frame:
                previous = blocks.pop()
                blocks.append((min(previous[0], start), max(previous[1], end), frame))
            else:
                blocks.append((start, end, frame))
            offset += end - start + 1
    start_codon = record.coding_nucleotide[:3] if len(record.coding_nucleotide) >= 3 else None
    table = CodonTable.unambiguous_dna_by_id[genetic_code]
    context = ("unavailable" if start_codon is None else
               "translation_exception" if 0 in record.translation_exception_indices else
               "incomplete_start" if not complete_cds_start(record.feature) else
               "initiator" if start_codon in table.start_codons else "unrecognized_codon")
    initiator = table.forward_table.get(start_codon) if record.protein.startswith("M") and context == "initiator" else None
    return CdsModel(
        record.feature, tuple(blocks), record.length, len(record.protein),
        hashlib.sha256(record.protein.encode("ascii")).hexdigest(), genetic_code, circular,
        sequence_length, record.protein,
        start_codon, initiator, context, record.unapplied_translation_exceptions,
    )


def _intervals(model: CdsModel) -> list[tuple[int, int]]:
    """Return disjoint physical intervals so overlap bases are not double-counted."""

    merged = []
    for start, end, _ in sorted(model.blocks):
        if merged and start <= merged[-1][1] + 1:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def _candidate_links(left: list[CdsModel], right: list[CdsModel]) -> tuple[list[set[int]], list[set[int]]]:
    """Sweep intervals to find same-sequence, same-strand cross-annotation overlaps."""

    links = ([set() for _ in left], [set() for _ in right])
    events = sorted(
        (model.feature.seqid, model.feature.strand, start, end, side, index)
        for side, models in enumerate((left, right))
        for index, model in enumerate(models)
        for start, end in _intervals(model)
    )
    active = [{}, {}]
    previous = None
    for seqid, strand, start, end, side, index in events:
        if previous != (seqid, strand):
            active = [{}, {}]
            previous = (seqid, strand)
        active = [{key: value for key, value in items.items() if value >= start} for items in active]
        for other in active[1 - side]:
            links[side][index].add(other)
            links[1 - side][other].add(index)
        active[side][index] = max(end, active[side].get(index, end))
    return links


def _boundary_alternative(short: CdsModel, long: CdsModel, at_start: bool) -> bool:
    """Require the shorter coding path to be a prefix or suffix of the longer."""

    if len(short.blocks) > len(long.blocks):
        return False
    shared = long.blocks[-len(short.blocks):] if at_start else long.blocks[:len(short.blocks)]
    if at_start:
        if short.blocks[1:] != shared[1:]:
            return False
        a, b = short.blocks[0], shared[0]
    else:
        if short.blocks[:-1] != shared[:-1]:
            return False
        a, b = short.blocks[-1], shared[-1]
    fixed_boundary = (1 if short.feature.strand == "+" else 0) if at_start else (0 if short.feature.strand == "+" else 1)
    return a[fixed_boundary] == b[fixed_boundary] and a[2] == b[2] and b[0] <= a[0] <= a[1] <= b[1]


def _relationship(left: CdsModel, right: CdsModel) -> str:
    """Classify structure without asserting that a candidate is the same gene."""

    if left.signature == right.signature:
        return "exact"
    shared_frames = [a[2] == b[2] for a in left.blocks for b in right.blocks if max(a[0], b[0]) <= min(a[1], b[1])]
    if not all(shared_frames):
        return "frame_disagreement"
    short, long = (left, right) if left.length <= right.length else (right, left)
    if left.stop == right.stop and _boundary_alternative(short, long, at_start=True):
        return "start_shift"
    if left.start == right.start and _boundary_alternative(short, long, at_start=False):
        return "stop_shift"
    return "overlap"


def _attribute(model: CdsModel, name: str) -> str | None:
    """Normalize whitespace and Dbxref ordering, retaining absent values as null."""

    value = model.feature.attributes.get(name)
    if value is None:
        return None
    if name == "Dbxref":
        return ",".join(sorted({item.strip() for item in value.split(",") if item.strip()}))
    return " ".join(value.split())


def _row(left: CdsModel | None, right: CdsModel | None, labels: tuple[str, str], status: str,
         overlapped: Iterable[CdsModel] = ()) -> dict[str, object]:
    """Build a flat, JSON/TSV-compatible relationship row.

    ``overlapped`` lists the already paired models that an unmatched model overlaps.
    """

    model = left or right
    row = {"dataset_a": labels[0], "dataset_b": labels[1], "seqid": model.feature.seqid, "strand": model.feature.strand, "status": status}
    relationship = _relationship(left, right) if left and right else "unmatched"
    row["relationship"] = relationship
    for suffix, item in (("a", left), ("b", right)):
        row.update({
            f"id_{suffix}": item.feature.id if item else None,
            f"segments_{suffix}": ";".join(f"{start}-{end}" for start, end, _ in item.blocks) if item else None,
            f"phase_{suffix}": item.feature.phase if item else None,
            f"cds_length_{suffix}": item.length if item else None,
            f"protein_length_{suffix}": item.protein_length if item else None,
            f"genetic_code_{suffix}": item.genetic_code if item else None,
            f"first_codon_positions_{suffix}": ",".join(map(str, islice(item.coding_positions(), 3))) if item and item.start_codon else None,
            f"first_amino_acid_{suffix}": (item.protein[:1] or None) if item and item.protein is not None else None,
            f"start_context_{suffix}": item.start_context if item else None,
            f"unapplied_transl_except_{suffix}": "; ".join(item.unapplied_translation_exceptions) if item else None,
            **{f"{name.lower()}_{suffix}": _attribute(item, name) if item else None for name in _ATTRIBUTES},
        })
        row[f"product_status_{suffix}"] = product_status(row[f"product_{suffix}"]) if item else None
    overlap = None
    start_delta = stop_delta = None
    changed = None
    if left and right:
        overlap = sum(max(0, min(a[1], b[1]) - max(a[0], b[0]) + 1) for a in _intervals(left) for b in _intervals(right))
        direction = 1 if left.feature.strand == "+" else -1
        if not (left.circular or right.circular):
            start_delta = direction * (right.start - left.start)
            stop_delta = direction * (right.stop - left.stop)
        elif relationship == "exact" or (
                (right.start - left.start) % left.sequence_length == 0 and (right.stop - left.stop) % left.sequence_length == 0):
            # Shared biological ends need no wrap direction; other circular offsets stay unavailable.
            start_delta = stop_delta = 0
        elif relationship in {"start_shift", "stop_shift"}:
            at_start = relationship == "start_shift"
            delta = direction * ((right.start - left.start) if at_start else (right.stop - left.stop))
            downstream = (right.length < left.length) if at_start else (right.length > left.length)
            delta = delta % left.sequence_length if downstream else -((-delta) % left.sequence_length)
            start_delta, stop_delta = (delta, 0) if at_start else (0, delta)
        differences = [name for name in _ATTRIBUTES if _attribute(left, name) != _attribute(right, name)]
        if left.genetic_code != right.genetic_code:
            differences.append("genetic_code")
        changed = ";".join(differences)
    row.update({
        "overlap_bp": overlap, "start_delta_bp": start_delta, "stop_delta_bp": stop_delta,
        "protein_identical": left.protein_sha256 == right.protein_sha256 if left and right else None,
        "changed_attributes": changed,
    })
    row.update(start_codon_a=left.start_codon if left else None, start_codon_b=right.start_codon if right else None)
    if status == "matched":
        if left.unapplied_translation_exceptions or right.unapplied_translation_exceptions:
            row.update(dict.fromkeys(CONSEQUENCE_COLUMNS))
            row.update(protein_consequence="limited",
                       consequence_note="Unapplied source transl_except in " +
                       ", ".join(side for side, item in (("A", left), ("B", right)) if item.unapplied_translation_exceptions) +
                       "; translations and their lengths are provisional; no residue-level consequence assigned.")
        else:
            boundary = {"start_shift": "N", "stop_shift": "C"}.get(relationship)
            row.update(protein_consequence(left.protein, right.protein, boundary,
                                           codons_a=left.protein_codons(), codons_b=right.protein_codons(),
                                           initiator_a=left.initiator_amino_acid, initiator_b=right.initiator_amino_acid))
    else:
        row.update(dict.fromkeys(CONSEQUENCE_COLUMNS))
        row.update(protein_consequence="unresolved", consequence_note="No accepted one-to-one CDS correspondence; no protein consequence assigned.")
    paired = sorted((item.feature.id, _relationship(left or item, right or item)) for item in overlapped)
    row.update(overlaps_paired_ids=";".join(identifier for identifier, _ in paired) or None,
               overlaps_paired_relationships=";".join(kind for _, kind in paired) or None)
    return row


def compare_cds(left: Iterable[CdsModel], right: Iterable[CdsModel], labels: tuple[str, str]) -> dict[str, object]:
    """Anchor exact/unique boundary matches; retain other candidates and ambiguity."""

    def sort_key(model: CdsModel) -> tuple:
        return (model.signature, model.feature.id, tuple(sorted(model.feature.attributes.items())))

    a, b = sorted(left, key=sort_key), sorted(right, key=sort_key)
    links_a, links_b = _candidate_links(a, b)
    signatures = (defaultdict(list), defaultdict(list))
    for side, models in enumerate((a, b)):
        for index, model in enumerate(models):
            signatures[side][model.signature].append(index)
    common = signatures[0].keys() & signatures[1].keys()
    exact_count = sum(min(len(signatures[0][key]), len(signatures[1][key])) for key in common)
    rows = []
    matched_a, matched_b = set(), set()

    def match(i: int, j: int) -> None:
        matched_a.add(i)
        matched_b.add(j)
        rows.append(_row(a[i], b[j], labels, "matched"))

    for key in sorted(common):
        if len(signatures[0][key]) == len(signatures[1][key]) == 1:
            match(signatures[0][key][0], signatures[1][key][0])
    # Treat start and stop alternatives together, so their priority cannot choose
    # between two different plausible counterparts.
    # Unresolved exact duplicates also block weaker boundary matches.
    eligible_a, eligible_b = defaultdict(set), defaultdict(set)
    for i, neighbours in enumerate(links_a):
        if i in matched_a or a[i].signature in common:
            continue
        for j in neighbours:
            if j not in matched_b and b[j].signature not in common and _relationship(a[i], b[j]) in {"start_shift", "stop_shift"}:
                eligible_a[i].add(j)
                eligible_b[j].add(i)
    for i, neighbours in sorted(eligible_a.items()):
        if len(neighbours) == 1:
            j = next(iter(neighbours))
            if len(eligible_b[j]) == 1:
                match(i, j)
    remaining_a = [neighbours - matched_b if i not in matched_a else set() for i, neighbours in enumerate(links_a)]
    remaining_b = [neighbours - matched_a if j not in matched_b else set() for j, neighbours in enumerate(links_b)]
    for i, neighbours in enumerate(remaining_a):
        if i in matched_a:
            continue
        if not neighbours:
            rows.append(_row(a[i], None, labels, "unmatched", [b[j] for j in links_a[i]]))
        for j in sorted(neighbours):
            status = "candidate" if len(neighbours) == len(remaining_b[j]) == 1 else "ambiguous"
            rows.append(_row(a[i], b[j], labels, status))
    for j, neighbours in enumerate(remaining_b):
        if j not in matched_b and not neighbours:
            rows.append(_row(None, b[j], labels, "unmatched", [a[i] for i in links_b[j]]))
    rows.sort(key=lambda row: (row["seqid"], row["strand"], row["id_a"] or "", row["id_b"] or "", row["status"]))
    return {
        "schema_version": "1.8", "coordinate_system": "1-based inclusive",
        "scope": "CDS models only; RNA and gene-only pseudogene records are not matched. Unmatched CDS calls do not establish biological absence.",
        "cds_counts": {labels[0]: len(a), labels[1]: len(b)},
        "exact_model_count": exact_count,
        "exact_agreement": 2 * exact_count / (len(a) + len(b)) if a or b else None,
        "status_counts": dict(sorted(Counter(row["status"] for row in rows).items())),
        "relationship_counts": dict(sorted(Counter(row["relationship"] for row in rows).items())),
        "consequence_counts": dict(sorted(Counter(row["protein_consequence"] for row in rows if row["status"] == "matched").items())),
        "unmatched_cds_counts": {label: sum(row["status"] == "unmatched" and row[f"id_{suffix}"] is not None for row in rows) for label, suffix in zip(labels, ("a", "b"))},
        "consequence_methods": "Accepted pairs use ordered genomic codon coordinates, not score-optimized protein alignment. Protein-length and terminal deltas are B minus A. Identity includes gap columns. Initiation-specific mismatches are separated from other non-gap mismatches; neither represents a DNA mutation on these identical assemblies. Unknown/stop residues and unresolved codon mapping are marked limited. Source partial/pseudogene/exception context is not experimental validation.",
        "description_summary": description_summary(rows, labels),
        "model_outcomes": model_outcomes(rows, labels),
        "relationships": rows,
    }
