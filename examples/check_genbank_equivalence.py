"""Check that GenBank input gives the same scientific results as FASTA + GFF3.

For every manifest annotation with a GenBank file, run ``annostat analyze`` from
FASTA + GFF3 and from ``--genbank``, and ``annostat compare --gene-level``
RefSeq versus each other annotation from both input forms. Annostat runs only
through its CLI. CDS models are keyed by (sequence ID, strand, segments in
biological order), never by ID, because RefSeq GFF3 CDS IDs (``cds-WP_...``)
differ from GenBank locus tags. Coordinates are 1-based inclusive.

Required equal: CDS models, nucleotide and protein sequences, gene/product
labels, CDS-level and dataset-level QC findings, CDS metrics, and the gene-level
relationships, consequences and model outcomes. Some differences are expected
and are printed as NOTE lines with counts: feature-type and RNA counts (GFF3 and
GenBank name non-CDS features differently), QC findings of non-CDS rows, the
genetic-code source label, RefSeq GFF3 ``Dbxref`` entries for the protein ID (``GenBank:`` or ``Genbank:``),
gene/product text that differs only in whitespace (a wrapped GenBank qualifier
line does not record whether it broke at a space; Biopython joins with one),
gene/product text where the source GenBank and GFF3 files themselves disagree
(HOMD Prokka), Prodigal ``partial=00`` codes, comparison taxonomic scope and
warnings (GenBank header metadata is not read; a GenBank "mixed species" result
fails), and models whose GenBank location has fuzzy ends that the GFF3 row does
not mark (Bakta GFF3 omits them). Prints one PASS or FAIL line per check.

Run from the source checkout, for example:
  python examples/check_genbank_equivalence.py --inputs tmp/current-audit/prepared --output out
"""
import argparse
import csv
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

from Bio import SeqIO
from Bio.SeqFeature import AfterPosition, BeforePosition

SUMMARY_FIELDS = (
    'cds_count', 'cds_row_count', 'genetic_code', 'genetic_code_counts', 'start_codon_counts',
    'recognized_start_count', 'complete_codon_count', 'top_codons', 'hypothetical_cds_count',
    'cds_with_gene_count', 'cds_with_cog_count', 'cog_category_counts', 'cog_data_available',
    'genome_length', 'genetic_code_check',
)
QC_FIELDS = ('genome_gc_percent', 'coding_density_percent', 'cds_per_kb')
GENE_SUMMARY_FIELDS = (
    'cds_counts', 'exact_model_count', 'status_counts', 'relationship_counts', 'consequence_counts',
    'unmatched_cds_counts', 'description_summary',
)


def run(arguments, log):
    command = [sys.executable, '-m', 'annostat', *map(str, arguments)]
    result = subprocess.run(command, capture_output=True, text=True, encoding='utf-8')
    log.parent.mkdir(parents=True, exist_ok=True)
    log.with_name(log.name + '.stdout').write_text(result.stdout, encoding='utf-8')
    log.with_name(log.name + '.stderr').write_text(result.stderr, encoding='utf-8')
    if result.returncode != 0:
        raise RuntimeError(f'exit {result.returncode}: {" ".join(command)}\n{result.stderr[-1500:]}')
    return result


def table(path, delimiter='\t'):
    with path.open(encoding='utf-8', newline='') as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def fasta(path):
    records, name = {}, None
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
                records[name] = []
            elif line:
                records[name].append(line)
    return {name: ''.join(parts) for name, parts in records.items()}


def gff_cds(path):
    """Map GFF3 CDS IDs to (seqid, partial marker as Annostat reads it), read independently.

    Prodigal-style codes such as ``partial=10`` are not truthy and do not mark a CDS partial.
    """
    result = {}
    with path.open(encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('##FASTA'):
                break
            fields = line.rstrip('\n').split('\t')
            if line.startswith('#') or len(fields) != 9 or fields[2] != 'CDS':
                continue
            attributes = dict(item.split('=', 1) for item in fields[8].split(';') if '=' in item)
            identifier = unquote(attributes['ID'])
            marked = (attributes.get('partial', '').lower() in {'1', 'true', 'yes'}
                      or 'start_range' in attributes or 'end_range' in attributes)
            result[identifier] = (fields[0], marked)
    return result


def genbank_cds(path, mapping):
    """Map GenBank locus tags and protein IDs to (seqid, fuzzy ends, expected segments, gene/product text)."""
    result = {}
    with path.open(encoding='utf-8') as handle:
        for record in SeqIO.parse(handle, 'genbank'):
            seqid = mapping.get(record.id, record.id)
            length = len(record.seq)
            circular = record.annotations.get('topology') == 'circular'
            for feature in record.features:
                if feature.type != 'CDS':
                    continue
                parts = feature.location.parts
                strand = '-' if parts[0].strand == -1 else '+'
                segments = []
                for part in parts:
                    start, end = int(part.start) + 1, int(part.end)
                    previous = segments[-1] if segments else None
                    if previous and circular and strand == '+' and previous[1] == length and start == 1:
                        segments[-1] = (previous[0], length + end)
                    elif previous and circular and strand == '-' and previous[0] == 1 and end == length:
                        segments[-1] = (start, length + previous[1])
                    else:
                        segments.append((start, end))
                fuzzy = any(isinstance(position, (BeforePosition, AfterPosition))
                            for part in parts for position in (part.start, part.end))
                text = {name: ' '.join(feature.qualifiers.get(name, [''])[0].split()) for name in ('gene', 'product')}
                info = (seqid, fuzzy, (seqid, strand, tuple(segments)), text)
                for name in ('locus_tag', 'protein_id'):
                    for value in feature.qualifiers.get(name, [])[:1]:
                        result.setdefault(value, info)
    return result


def models(folder, seqids):
    """Group analysis rows into CDS models keyed by coordinates; return (models, ID-to-key)."""
    rows = defaultdict(list)
    labels = {}
    for row in table(folder/'tables/features.tsv'):
        if row['Feature type'] != 'CDS':
            continue
        rows[row['ID']].append((int(row['Start position']), int(row['Stop position']), row['Strand']))
        labels.setdefault(row['ID'], (' '.join(row['Gene name'].split()), ' '.join(row['Product'].split())))
    proteins = fasta(folder/'sequences/cds_protein.fasta')
    nucleotides = fasta(folder/'sequences/cds_nucleotide.fasta')
    result, keys = {}, {}
    for identifier, parts in rows.items():
        strand = parts[0][2]
        segments = tuple((start, end) for start, end, _ in sorted(parts, key=lambda p: p[0], reverse=strand == '-'))
        key = (seqids[identifier], strand, segments)
        if key in result:
            raise AssertionError(f'two CDS models share coordinates {key}')
        keys[identifier] = key
        result[key] = dict(id=identifier, gene=labels[identifier][0], product=labels[identifier][1],
                           protein=proteins[identifier], nucleotide=nucleotides[identifier])
    return result, keys


def findings(folder, keys):
    """Split QC rows into CDS-level (keyed), dataset-level and other-feature findings."""
    cds, dataset, other = Counter(), Counter(), Counter()
    for row in table(folder/'tables/annotation_issues.csv', ','):
        if not row['feature_id']:
            dataset[row['issue_type'], row['severity'], row['details']] += 1
        elif row['feature_id'] in keys:
            related = keys.get(row['related_feature_id'], row['related_feature_id'])
            cds[row['issue_type'], row['severity'], keys[row['feature_id']], related, row['details']] += 1
        else:
            other[row['issue_type']] += 1
    return cds, dataset, other


def report(status, *words):
    print(status, *words, flush=True)


def same_text(first, second):
    """Equal apart from whitespace: GenBank cannot record whether a wrapped qualifier line broke at a space."""
    return ''.join(str(first).split()) == ''.join(str(second).split())


def wrap_only(fields, first, second):
    """Only gene/product text differs, in whitespace alone (plus the attribute list that follows from it)."""
    texts = [name for name in fields if name.split('_')[0] in {'product', 'gene'}]
    return bool(texts) and all(same_text(first[name], second[name]) for name in texts) \
        and set(fields) <= set(texts) | {'changed_attributes'}


def check_analysis(case, label, source, root, output, failures):
    """Run both input forms for one annotation; return per-form ID-to-key maps and fuzzy keys."""
    acc = case['accession']
    mapping = source.get('seqid_mapping', {})
    base = output/'analyses'/acc/label.replace(' ', '_')
    table_option = ['--genetic-code', source['genetic_code']] if 'genetic_code' in source else []
    run(['analyze', '-f', root/source['fasta'], '-g', root/source['gff'], '-o', base/'gff3',
         '--table-format', 'tsv', '-q', *table_option], base/'gff3.log')
    run(['analyze', '--genbank', root/source['gbff'], '-o', base/'genbank', '--table-format', 'tsv', '-q'],
        base/'genbank.log')
    gff = gff_cds(root/source['gff'])
    gbk = genbank_cds(root/source['gbff'], mapping)
    gff_models, gff_keys = models(base/'gff3', {identifier: seqid for identifier, (seqid, _) in gff.items()})
    id_seqids = {}
    for identifier in {row['ID'] for row in table(base/'genbank/tables/features.tsv') if row['Feature type'] == 'CDS'}:
        id_seqids[identifier] = gbk[identifier][0] if identifier in gbk else identifier.split(':')[1]
    gb_models, gb_keys = models(base/'genbank', id_seqids)
    problems, notes = [], []

    # GenBank-derived coordinates must equal the independently parsed GenBank locations.
    wrong = [identifier for identifier, key in gb_keys.items() if identifier in gbk and gbk[identifier][2] != key]
    if wrong:
        problems.append(f'{len(wrong)} GenBank CDS coordinates differ from Biopython locations, e.g. {wrong[:3]}')
    fuzzy = {key for identifier, key in gb_keys.items() if identifier in gbk and gbk[identifier][1]}
    unmarked = {key for key in fuzzy if key in gff_models and not gff[gff_models[key]['id']][1]}

    only_gff, only_gb = gff_models.keys() - gb_models.keys(), gb_models.keys() - gff_models.keys()
    if only_gff or only_gb:
        problems.append(f'CDS models differ: {len(only_gff)} only in GFF3, {len(only_gb)} only in GenBank, '
                        f'e.g. {sorted(only_gff)[:2]} {sorted(only_gb)[:2]}')
    differing, relabelled = defaultdict(list), set()
    for key in gff_models.keys() & gb_models.keys():
        for field in ('protein', 'nucleotide', 'gene', 'product'):
            if gff_models[key][field] != gb_models[key][field]:
                differing[field].append(key)
    for field, keys in sorted(differing.items()):
        explained = [key for key in keys if key in unmarked]
        wrapped = [key for key in keys if key not in unmarked and field in {'gene', 'product'}
                   and same_text(gff_models[key][field], gb_models[key][field])]
        # The GenBank qualifier itself says something else than the GFF3 (Prokka HOMD files disagree).
        relabel = [key for key in keys if key not in unmarked and key not in wrapped and field in {'gene', 'product'}
                   and gb_models[key]['id'] in gbk and gbk[gb_models[key]['id']][3][field] == gb_models[key][field]]
        relabelled.update(relabel)
        other = sorted(set(keys) - set(explained) - set(wrapped) - set(relabel))
        if other:
            problems.append(f'{len(other)} {field} differences, e.g. '
                            + '; '.join(f'{gff_models[key][field]!r} / {gb_models[key][field]!r}' for key in other[:2]))
        if explained:
            notes.append(f'{len(explained)} {field} differences on GenBank-fuzzy models: '
                         + ', '.join(gb_models[key]['id'] for key in sorted(explained)))
        if wrapped:
            notes.append(f'{len(wrapped)} {field} labels differ only in whitespace at GenBank line wraps: '
                         + ', '.join(gb_models[key]['id'] for key in sorted(wrapped)))
        if relabel:
            notes.append(f'{len(relabel)} {field} labels differ between the source GenBank and GFF3 texts: '
                         + '; '.join(f'{gb_models[key]["id"]} {gff_models[key][field]!r} / {gb_models[key][field]!r}'
                                     for key in sorted(relabel)))

    summaries = [json.loads((base/form/'summary.json').read_text(encoding='utf-8')) for form in ('gff3', 'genbank')]
    for field in SUMMARY_FIELDS:
        if summaries[0][field] != summaries[1][field]:
            label_count = field in {'hypothetical_cds_count', 'cds_with_gene_count'} and relabelled
            (notes if label_count else problems).append(
                f'summary {field}: GFF3 {summaries[0][field]}, GenBank {summaries[1][field]}'
                + (' (source label differences)' if label_count else ''))
    for field in QC_FIELDS:
        if summaries[0]['quality_control'][field] != summaries[1]['quality_control'][field]:
            problems.append(f'quality_control {field} differs')
    if summaries[0]['sequence_ids'] != sorted(mapping.get(s, s) for s in summaries[1]['sequence_ids']):
        problems.append('sequence IDs differ')
    if summaries[0]['circular_sequence_ids'] != sorted(mapping.get(s, s) for s in summaries[1]['circular_sequence_ids']):
        problems.append('circular sequence IDs differ')
    for field in ('feature_type_counts', 'rna_counts'):
        a, b = summaries[0][field], summaries[1][field]
        delta = {name: b.get(name, 0) - a.get(name, 0) for name in sorted(a.keys() | b.keys()) if a.get(name) != b.get(name)}
        if delta:
            notes.append(f'{field} GenBank minus GFF3: {delta}')
    for field in ('total_features', 'gff_row_count'):
        if summaries[0][field] != summaries[1][field]:
            notes.append(f'{field}: GFF3 {summaries[0][field]}, GenBank {summaries[1][field]}')
    sources = summaries[0]['genetic_code_source'], summaries[1]['genetic_code_source']
    if sources[0] != sources[1]:
        notes.append(f'genetic_code_source: GFF3 {sources[0]}, GenBank {sources[1]}')

    (gff_cds_qc, gff_dataset, gff_other), (gb_cds_qc, gb_dataset, gb_other) = (
        findings(base/'gff3', gff_keys), findings(base/'genbank', gb_keys))
    if gff_dataset != gb_dataset:
        problems.append(f'dataset-level QC differs: {dict(gff_dataset - gb_dataset)} / {dict(gb_dataset - gff_dataset)}')
    qc_difference = (gff_cds_qc - gb_cds_qc) + (gb_cds_qc - gff_cds_qc)
    explained = Counter({item: n for item, n in qc_difference.items() if item[2] in unmarked
                         or (item[0] == 'adjacent_duplicate_annotation' and {item[2], item[3]} & relabelled)})
    if qc_difference - explained:
        problems.append(f'{sum((qc_difference - explained).values())} CDS QC differences, e.g. {list(qc_difference - explained)[:2]}')
    if explained:
        notes.append('CDS QC differences on GenBank-fuzzy or source-relabelled models: '
                     + str(dict(Counter(item[0] for item in explained.elements()))))
    if gff_other != gb_other:
        delta = {name: gb_other[name] - gff_other[name] for name in sorted(gff_other.keys() | gb_other.keys())
                 if gff_other[name] != gb_other[name]}
        notes.append(f'non-CDS QC findings GenBank minus GFF3: {delta}')
    if unmarked:
        notes.append(f'{len(unmarked)} CDS with fuzzy GenBank ends but no GFF3 partial marker: '
                     + ', '.join(gb_models[key]['id'] for key in sorted(unmarked)))
    if 'GCF_040556925.1' == acc and label.startswith('Bakta'):
        check = summaries[1]['genetic_code_check']
        faa = fasta(root/source['faa'])
        proteins = {model['id']: model['protein'] for model in gb_models.values()}
        same = sum(proteins.get(name) == sequence for name, sequence in faa.items())
        notes.append(f'GenBank table counts {summaries[1]["genetic_code_counts"]}, genetic-code hint '
                     f'{"absent" if check is None else check}, {same}/{len(faa)} source FAA proteins equal')
        if check is not None or same != len(faa) or set(summaries[1]['genetic_code_counts']) != {'4'}:
            problems.append('M. genitalium GenBank table 4 / hint / FAA check failed')
    for note in notes:
        report('NOTE', acc, label, 'analyze:', note)
    if problems:
        failures.append((acc, label, 'analyze'))
        report('FAIL', acc, label, 'analyze:', '; '.join(problems))
    else:
        report('PASS', acc, label, f'analyze: {len(gb_models):,} CDS models, sequences, labels, CDS QC and metrics equal')
    return unmarked


def check_pair(case, left, right, root, output, unmarked, failures):
    acc, sources = case['accession'], case['tools']
    base = output/'pairs'/acc/f'{left}-vs-{right}'.replace(' ', '_')
    gff_command, gb_command = ['compare', '--gene-level'], ['compare', '--gene-level']
    for label in (left, right):
        source = sources[label]
        gff_command += ['--genome', label, root/source['fasta'], root/source['gff']]
        if 'genetic_code' in source:
            gff_command += ['--genetic-code', label, source['genetic_code']]
        gb_command += ['--genbank-genome', label, root/source['gbff']]
    run([*gff_command, '-o', base/'gff3', '-q'], base/'gff3.log')
    run([*gb_command, '-o', base/'genbank', '-q'], base/'genbank.log')
    documents = [json.loads((base/form/'comparison.json').read_text(encoding='utf-8')) for form in ('gff3', 'genbank')]
    genes = [document['gene_level_comparison'] for document in documents]
    fuzzy = {(left, key) for key in unmarked[left]} | {(right, key) for key in unmarked[right]}
    problems, notes, explained = [], [], Counter()
    # Aggregate profile context: identical DNA must never be reported as different species.
    scopes = [document['taxonomic_scope'] for document in documents]
    if scopes[1] == 'mixed_species':
        problems.append(f'GenBank form reports mixed species (GFF3 form: {scopes[0]})')
    elif scopes[0] != scopes[1]:
        notes.append(f'taxonomic_scope: GFF3 {scopes[0]}, GenBank {scopes[1]}')
    for kind, items in (('only in GFF3 form', set(documents[0]['warnings']) - set(documents[1]['warnings'])),
                        ('only in GenBank form', set(documents[1]['warnings']) - set(documents[0]['warnings']))):
        if items:
            notes.append(f'warnings {kind}: ' + ' | '.join(sorted(item.split(';')[0] for item in items)))

    def model_key(seqid, strand, segments):
        return seqid, strand, tuple(tuple(map(int, segment.split('-'))) for segment in segments.split(';'))

    def rows_by_key(rows):
        result = defaultdict(list)
        for row in rows:
            key = (row['seqid'], row['strand'], row['segments_a'], row['segments_b'], row['status'])
            result[key].append({name: value for name, value in row.items() if name not in {'id_a', 'id_b'}})
        return result

    def fuzzy_row(key):
        return any((label, model_key(key[0], key[1], segments)) in fuzzy
                   for label, segments in ((left, key[2]), (right, key[3])) if segments)

    rows = [rows_by_key(gene['relationships']) for gene in genes]
    involved = set()  # models in relationship rows that differ for an explained reason
    for key in rows[0].keys() ^ rows[1].keys():
        if fuzzy_row(key):
            explained['relationship row on a GenBank-fuzzy model'] += 1
        else:
            problems.append(f'relationship row {key} present in only one form')
    dbxref = 0
    for key in rows[0].keys() & rows[1].keys():
        for gff_row, gb_row in zip(rows[0][key], rows[1][key]):
            fields = sorted(name for name in gff_row if gff_row[name] != gb_row[name])
            allowed = set()  # attribute names that may appear in changed_attributes of one form only
            for side in ('a', 'b'):
                name = 'dbxref_' + side
                if name in fields:
                    gff_set = set(filter(None, (gff_row[name] or '').split(',')))
                    gb_set = set(filter(None, (gb_row[name] or '').split(',')))
                    extra, missing = gff_set - gb_set, gb_set - gff_set
                    if not missing and all(item.lower().startswith(('genbank:', 'ncbi_gp:')) for item in extra):
                        fields.remove(name)
                        dbxref += 1
                        allowed.add('Dbxref')
                name = 'partial_' + side
                # Prodigal's partial=00 means complete; GenBank has no counterpart.
                if name in fields and gff_row[name] == '00' and gb_row[name] is None:
                    fields.remove(name)
                    explained['Prodigal partial=00 code (complete) absent from GenBank'] += 1
                    allowed.add('partial')
            changed = [set(filter(None, (row['changed_attributes'] or '').split(';'))) for row in (gff_row, gb_row)]
            if allowed and 'changed_attributes' in fields and changed[0] ^ changed[1] <= allowed:
                fields.remove('changed_attributes')
                explained['changed_attributes differs only by ' + '/'.join(sorted(changed[0] ^ changed[1]))] += 1
            if not fields:
                continue
            if fuzzy_row(key):
                explained.update(f'{name} on a GenBank-fuzzy model' for name in fields)
            elif wrap_only(fields, gff_row, gb_row):
                explained.update(f'{name}, whitespace only' for name in fields)
            else:
                problems.append(f'row {key[:4]} differs in {fields}')
                continue
            for label, segments in ((left, key[2]), (right, key[3])):
                if segments:
                    involved.add((label, model_key(key[0], key[1], segments)))
    if dbxref:
        notes.append(f'{dbxref} Dbxref values where RefSeq GFF3 adds GenBank:<protein_id> to the GenBank db_xref set')

    columns = ('outcome', 'partner_relationships', 'protein_consequence', 'protein_length_aa', 'product', 'gene',
               'product_status')
    tables = []
    for form in ('gff3', 'genbank'):
        # Partners are listed in partner-ID order, and IDs differ between the forms.
        tables.append({(row['source'], row['seqid'], row['strand'], row['segments']):
                       {**{name: row[name] for name in columns},
                        'partner_relationships': sorted(row['partner_relationships'].split(';'))}
                       for row in table(base/form/'tables/gene_models.tsv')})
    for key in tables[0].keys() | tables[1].keys():
        first, second = tables[0].get(key), tables[1].get(key)
        if first == second:
            continue
        model = (key[0], model_key(key[1], key[2], key[3]))
        fields = sorted(name for name in columns if first and second and first[name] != second[name])
        if model in fuzzy or model in involved:
            explained['gene_models.tsv row of a model with an explained relationship difference'] += 1
        elif first and second and wrap_only(fields, first, second):
            explained['gene_models.tsv label, whitespace only'] += 1
        else:
            problems.append(f'gene_models.tsv row {key} differs in {fields or "presence"}')

    aggregates = [(field, genes[0][field], genes[1][field]) for field in GENE_SUMMARY_FIELDS]
    aggregates.append(('model outcome counts', genes[0]['model_outcomes']['counts'], genes[1]['model_outcomes']['counts']))
    for field, first, second in aggregates:
        if first != second:
            message = (f'{field} differs in ' + ', '.join(name for name in first if first[name] != second.get(name))
                       if field == 'description_summary' else f'{field}: GFF3 {first} / GenBank {second}')
            # Aggregates may differ only when every row-level difference is explained.
            (notes if explained and not problems else problems).append(message)
    if explained:
        notes.append('explained differences: ' + str(dict(sorted(explained.items()))))
    for note in notes:
        report('NOTE', acc, f'{left} vs {right}', 'gene-level:', note)
    if problems:
        failures.append((acc, f'{left} vs {right}', 'gene-level'))
        report('FAIL', acc, f'{left} vs {right}', 'gene-level:', '; '.join(problems[:5]))
    else:
        matched = genes[1]['status_counts'].get('matched', 0)
        report('PASS', acc, f'{left} vs {right}',
               f'gene-level: {sum(map(len, rows[1].values())):,} relationship rows, {matched:,} accepted pairs, '
               'consequences and model outcomes equal' + (' apart from the explained differences' if explained else ''))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--inputs', type=Path, required=True, help='prepared directory with input-manifest.json')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--accession', action='append', help='limit to these accessions; repeatable')
    parser.add_argument('--no-pairs', action='store_true', help='skip gene-level comparisons')
    args = parser.parse_args()
    root, output = args.inputs.resolve(), args.output.resolve()
    manifest = json.loads((root/'input-manifest.json').read_text(encoding='utf-8'))
    failures, checks = [], 0
    for case in manifest['cases']:
        if args.accession and case['accession'] not in args.accession:
            continue
        sources = {label: source for label, source in case['tools'].items() if 'gbff' in source}
        unmarked = {}
        for label, source in sources.items():
            checks += 1
            try:
                unmarked[label] = check_analysis(case, label, source, root, output, failures)
            except Exception as error:
                failures.append((case['accession'], label, 'analyze'))
                report('FAIL', case['accession'], label, 'analyze:', repr(error))
        if args.no_pairs or 'RefSeq' not in unmarked:
            continue
        for label in unmarked:
            if label == 'RefSeq' or 'seqid_mapping' in sources[label]:
                continue
            checks += 1
            try:
                check_pair(case, 'RefSeq', label, root, output, unmarked, failures)
            except Exception as error:
                failures.append((case['accession'], label, 'gene-level'))
                report('FAIL', case['accession'], f'RefSeq vs {label}', 'gene-level:', repr(error))
    print(f'{"FAIL" if failures else "PASS"} {checks - len(failures)}/{checks} GenBank equivalence checks', flush=True)
    raise SystemExit(1 if failures else 0)


if __name__ == '__main__':
    main()
