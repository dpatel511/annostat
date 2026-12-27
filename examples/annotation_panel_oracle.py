"""Independent checks for public annotation panels; no Annostat imports.

GFF3/output coordinates are 1-based inclusive; Biopython locations and internal
position arrays are 0-based. Source proteins establish annotation consistency,
not experimental correctness. Optional audit dependencies: gffutils, numpy.
"""
import csv
import json
import math
import re
from collections import Counter, defaultdict
from statistics import median

import gffutils
import numpy as np
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.SeqFeature import AfterPosition, BeforePosition

ATTRS = ('gene', 'product', 'Dbxref', 'pseudo', 'pseudogene', 'partial',
         'start_range', 'end_range', 'transl_except', 'exception')


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def fasta(path):
    result = {}
    for record in SeqIO.parse(path, 'fasta'):
        check(record.id not in result, 'duplicate FASTA ID: ' + record.id)
        result[record.id] = str(record.seq).upper()
    return result


def attr(attrs, key):
    if key not in attrs:
        return None
    text = ','.join(attrs[key])
    return ','.join(sorted(set(text.split(',')))) if key == 'Dbxref' else ' '.join(text.split())


def load_models(root, source):
    """Join independently parsed GFF, GenBank and published FAA by locus tag."""
    rows = list(gffutils.iterators.DataIterator(str(root / source['gff'])))
    parents = {attr(r.attributes, 'ID'): r for r in rows if r.featuretype in {'gene', 'pseudogene'}}
    circular = {r.seqid for r in rows if r.featuretype == 'region' and attr(r.attributes, 'Is_circular') == 'true'}
    groups = defaultdict(list)
    for r in rows:
        if r.featuretype == 'CDS':
            groups[attr(r.attributes, 'ID')].append(r)
    reference = {}
    genome = fasta(root/source['fasta'])
    seen_sequences = set()
    mapping = source.get('seqid_mapping', {})
    for record in SeqIO.parse(root / source['gbff'], 'genbank'):
        seqid = mapping.get(record.id, record.id)
        check(seqid in genome and str(record.seq).upper() == genome[seqid], 'GenBank/FASTA genome DNA differs')
        seen_sequences.add(seqid)
        for feature in record.features:
            if feature.type == 'CDS':
                key = (seqid, feature.qualifiers['locus_tag'][0])
                check(key not in reference, 'duplicate source locus tag')
                reference[key] = record, feature
    check(seen_sequences == set(genome), 'GenBank/FASTA sequence ID coverage differs')
    check(len(groups) == len(reference), 'GFF/GenBank CDS counts differ')
    published = fasta(root / source['faa'])
    result, used, published_ids = {}, set(), set()
    for identifier, pieces in groups.items():
        first = min(pieces, key=lambda r: r.start) if pieces[0].strand == '+' else max(pieces, key=lambda r: r.end)
        locus = attr(first.attributes, 'locus_tag') or identifier
        key = first.seqid, locus
        check(key in reference and key not in used, 'non-bijective GFF/GenBank join: ' + str(key))
        used.add(key)
        record, feature = reference[key]
        strand = '+' if feature.location.strand == 1 else '-'
        parts = [(int(p.start), int(p.end)) for p in feature.location.parts]
        path = np.concatenate([np.arange(s, e, dtype=np.int32) if strand == '+' else np.arange(e-1, s-1, -1, dtype=np.int32) for s, e in parts])
        intervals = []
        for r in pieces:
            check(r.seqid == key[0] and r.strand == strand, 'GFF/GenBank strand differs')
            intervals.append((r.start-1, min(r.end, len(record))))
            if r.end > len(record):
                intervals.append((0, r.end-len(record)))
        check(sorted(parts) == sorted(intervals), 'GFF/GenBank intervals differ: ' + identifier)
        phase = int(feature.qualifiers.get('codon_start', ['1'])[0])-1
        check(phase == int(first.frame), 'GFF/GenBank initial phase differs')
        raw = dict(first.attributes)
        inherited = {}
        parent = parents.get(attr(raw, 'Parent'))
        if parent:
            inherited = {k: v for k, v in parent.attributes.items() if k in ATTRS}
            if parent.featuretype == 'pseudogene':
                inherited['pseudo'] = ['true']
        attrs = {**inherited, **raw}
        nt = str(feature.extract(record.seq)).upper()
        code = int(feature.qualifiers.get('transl_table', ['11'])[0])
        table = CodonTable.unambiguous_dna_by_id[code]
        marker = 'end_range' if strand == '-' else 'start_range'
        generic = attr(attrs, 'partial') in {'true', 'yes', '1'} and not ({'start_range', 'end_range'} & attrs.keys())
        complete = not phase and marker not in attrs and not generic
        coding = nt[phase:]
        if 'translation' in feature.qualifiers:
            protein = feature.qualifiers['translation'][0]
            protein_id = attr(raw, 'protein_id') or locus
            check(protein_id in published and published[protein_id].removesuffix('*') == protein,
                  'source FAA/GenBank protein mismatch: ' + protein_id)
            published_ids.add(protein_id)
            # NCBI translates an unambiguous incomplete final codon of a 3'-partial CDS; Annostat does not.
            three_prime = feature.location.end if strand == '+' else feature.location.start
            trimmed = (len(coding) % 3 and len(protein) == len(coding)//3+1 and
                       isinstance(three_prime, (AfterPosition, BeforePosition)))
            if trimmed:
                protein = protein[:-1]
        else:
            trimmed = False
            check('pseudo' in feature.qualifiers or 'pseudogene' in feature.qualifiers,
                  'missing source translation without pseudogene context')
            aa = [table.forward_table.get(c, '*' if c in table.stop_codons else 'X')
                  for c in (coding[i:i+3] for i in range(0, len(coding)-2, 3))]
            if aa and complete and coding[:3] in table.start_codons:
                aa[0] = 'M'
            protein = ''.join(aa).removesuffix('*')
            if locus in published:  # Bakta >=1.12 lists pseudogene proteins in its FAA only.
                check(published[locus].removesuffix('*') == protein, 'source FAA/computed pseudogene protein mismatch: ' + locus)
                published_ids.add(locus)
        positions = path[phase:phase+3*len(protein)]+1
        codons = [tuple(map(int, x)) for x in positions.reshape((-1, 3))]
        result[identifier] = dict(seqid=first.seqid, strand=strand, phase=phase,
            path=path, physical=np.unique(path), lo=int(path.min()), hi=int(path.max()),
            signature=(first.seqid, strand, phase, path.tobytes()),
            nt=nt, coding=coding, protein=protein, code=code, attrs=attrs, codons=codons, trimmed_partial_codon=trimmed,
            initiator=table.forward_table.get(coding[:3]) if complete and coding[:3] in table.start_codons else None,
            circular=first.seqid in circular, genome_length=len(record))
    check(used == set(reference), 'unused GenBank CDS records')
    check(published_ids == set(published), 'unused published FAA records')
    return result, rows, len(published_ids)


def product_status(model):
    product = attr(model['attrs'], 'product')
    if product is None or not product.strip():
        return 'missing'
    return 'explicit_hypothetical' if 'hypothetical protein' in product.lower() else 'other_product_text'


# Documented order: accepted pairs, unpaired overlaps from most to least similar, overlap with paired models only, no overlap.
OUTCOMES = ('unchanged', 'start_changed', 'stop_changed', 'duplicate_structure', 'boundary_alternative',
            'internal_change', 'partial_overlap', 'frame_disagreement', 'overlaps_paired', 'no_overlap')


def position_partners(links):
    """Per side: every model of the other source sharing same-strand CDS positions, whatever its pairing status."""
    partners = [defaultdict(list), defaultdict(list)]
    for (i, j), (kind, _) in sorted(links.items()):
        partners[0][i].append((j, kind))
        partners[1][j].append((i, kind))
    return partners


def link_outcome(a, b, i, j, status, links):
    """Outcome of one expected graph entry, from the independent link kind and genomic paths."""
    kind = links[i, j][0]
    if status == 'matched':
        return {'exact': 'unchanged', 'start_shift': 'start_changed', 'stop_shift': 'stop_changed'}[kind]
    if kind in {'exact', 'frame_disagreement'}:
        return 'duplicate_structure' if kind == 'exact' else kind
    if kind in {'start_shift', 'stop_shift'}:
        return 'boundary_alternative'
    pa, pb = a[i]['path'], b[j]['path']
    return 'internal_change' if pa[0] == pb[0] and pa[-1] == pb[-1] else 'partial_overlap'


def expected_outcomes(a, b, expected, links):
    """Each model's most similar relationship, from the independent graph and genomic paths."""
    best = [{}, {}]
    overlapping = position_partners(links)
    accepted = [{pair[side] for pair, status in expected.items() if status == 'matched'} for side in (0, 1)]
    for (i, j), status in expected.items():
        if status == 'unmatched':
            side, key = (0, i) if j is None else (1, j)
            found = overlapping[side].get(key, [])
            check(all(partner in accepted[1-side] for partner, _ in found), 'unmatched model overlaps an unpaired model: ' + key)
            best[side][key] = 'overlaps_paired' if found else 'no_overlap'
            continue
        outcome = link_outcome(a, b, i, j, status, links)
        for side, key in enumerate((i, j)):
            if key is not None and (key not in best[side] or OUTCOMES.index(outcome) < OUTCOMES.index(best[side][key])):
                best[side][key] = outcome
    return best


def check_outcomes(gene, a, b, expected, links):
    document = gene['model_outcomes']
    labels = list(gene['cds_counts'])
    check(tuple(document['labels']) == OUTCOMES, 'model outcome labels/order differ')
    for label, models, best in zip(labels, (a, b), expected_outcomes(a, b, expected, links)):
        check(set(best) == set(models), 'model outcome coverage differs: ' + label)
        tally = Counter(best.values())
        check(document['counts'][label] == {key: tally[key] for key in OUTCOMES}, 'model outcome counts differ: ' + label)
        for group, members in (('no_overlap', {'no_overlap'}), ('paired', {'unchanged', 'start_changed', 'stop_changed'})):
            selected = [models[k] for k, outcome in best.items() if outcome in members]
            profile = document['profiles'][label][group]
            lengths = [len(m['protein']) for m in selected]
            hypothetical = sum(product_status(m) == 'explicit_hypothetical' for m in selected)
            check(profile['models'] == len(selected), 'outcome profile size differs: ' + group)
            for key, value in (('median_protein_length_aa', median(lengths) if lengths else None),
                               ('explicit_hypothetical_percent', 100*hypothetical/len(selected) if selected else None)):
                check(profile[key] == value if value is None else math.isclose(profile[key], value), f'outcome profile differs: {group}/{key}')


MODEL_TABLE_COLUMNS = ['source', 'id', 'seqid', 'strand', 'start', 'end', 'segments', 'outcome', 'partner_ids',
                       'partner_relationships', 'protein_consequence', 'protein_length_aa', 'product', 'gene', 'product_status']


def genomic_span(m):
    """GFF3 start <= end (1-based inclusive) from the 0-based oriented path.

    A circular model whose path steps between L-1 and 0 spans the origin: start is
    the lowest position before the origin (genome order), end is L plus the
    highest position after it.
    """
    path, length = m['path'], m['genome_length']
    crossings = np.flatnonzero(np.abs(np.diff(path)) == length-1) if m['circular'] else []
    if len(crossings):
        k = crossings[0]+1
        high, low = (path[:k], path[k:]) if path[k-1] == length-1 else (path[k:], path[:k])
        return int(high.min())+1, length+int(low.max())+1
    return int(path.min())+1, int(path.max())+1


def check_models_table(folder, gene, a, b):
    """Check tables/gene_models.tsv row by row against the independent graph and models.

    start/end follow genomic_span (GFF3 low-high). Segments are not rederived here.
    """
    expected, links, _ = expected_graph(a, b)
    best = expected_outcomes(a, b, expected, links)
    partners = [defaultdict(list), defaultdict(list)]
    overlapping = position_partners(links)
    for (i, j), status in expected.items():
        if status == 'unmatched':
            side, key = (0, i) if j is None else (1, j)
            partners[side][key] = overlapping[side].get(key, [])
            continue
        outcome = link_outcome(a, b, i, j, status, links)
        for side, key, other in ((0, i, j), (1, j, i)):
            if outcome == best[side][key]:
                partners[side][key].append((other, links[i, j][0]))
    accepted = {(r['id_a'], r['id_b']): r['protein_consequence'] for r in gene['relationships'] if r['status'] == 'matched'}
    labels = list(gene['cds_counts'])
    wanted = []
    for side, (label, models) in enumerate(zip(labels, (a, b))):
        rows = []
        for key, m in models.items():
            found = sorted(partners[side][key])
            outcome = best[side][key]
            consequence = ''
            if outcome in {'unchanged', 'start_changed', 'stop_changed'}:
                check(len(found) == 1, 'accepted model has several best partners: ' + key)
                consequence = accepted[(key, found[0][0]) if side == 0 else (found[0][0], key)]
            rows.append({'source': label, 'id': key, 'seqid': m['seqid'], 'strand': m['strand'],
                         **dict(zip(('start', 'end'), map(str, genomic_span(m)))), 'outcome': outcome,
                         'partner_ids': ';'.join(p for p, _ in found), 'partner_relationships': ';'.join(k for _, k in found),
                         'protein_consequence': consequence, 'protein_length_aa': str(len(m['protein'])),
                         'product': attr(m['attrs'], 'product') or '', 'gene': attr(m['attrs'], 'gene') or '',
                         'product_status': product_status(m)})
        wanted += sorted(rows, key=lambda r: (r['seqid'], int(r['start']), r['id']))
    with (folder/'tables/gene_models.tsv').open(encoding='utf-8', newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        check(reader.fieldnames == MODEL_TABLE_COLUMNS, 'model TSV columns differ')
        exported = list(reader)
    check([(r['source'], r['id']) for r in exported] == [(r['source'], r['id']) for r in wanted], 'model TSV rows/order differ')
    for saved, row in zip(exported, wanted):
        for key, value in row.items():
            check(saved[key] == value, f'model TSV {key} differs: {row["source"]}/{row["id"]}')
    for label, counts in gene['model_outcomes']['counts'].items():
        tally = Counter(r['outcome'] for r in exported if r['source'] == label)
        check(counts == {key: tally[key] for key in counts}, 'model TSV/JSON outcome counts differ: ' + label)


def relation(a, b):
    shared, i, j = np.intersect1d(a['path'], b['path'], return_indices=True)
    if a['signature'] == b['signature']:
        return 'exact', len(shared)
    frames = np.any((i-a['phase']) % 3 != (j-b['phase']) % 3)
    for m in (a, b):
        positions, counts = np.unique(m['path'], return_counts=True)
        for p in np.intersect1d(positions[counts > 1], shared):
            residues = set((np.flatnonzero(a['path'] == p)-a['phase']) % 3) | set((np.flatnonzero(b['path'] == p)-b['phase']) % 3)
            frames |= len(residues) != 1
    if frames:
        return 'frame_disagreement', len(shared)
    short, long = sorted((a['path'], b['path']), key=len)
    if a['path'][-1] == b['path'][-1] and np.array_equal(short, long[-len(short):]):
        return 'start_shift', len(shared)
    if a['path'][0] == b['path'][0] and np.array_equal(short, long[:len(short)]):
        return 'stop_shift', len(shared)
    return 'overlap', len(shared)


def expected_graph(a, b):
    """Exhaustive interval masks, independent of Annostat's sweep algorithm."""
    ids = list(b)
    low, high = np.array([b[k]['lo'] for k in ids]), np.array([b[k]['hi'] for k in ids])
    groups = np.array([(b[k]['seqid'], b[k]['strand']) for k in ids])
    links = {}
    for ai, am in a.items():
        mask = (low <= am['hi']) & (high >= am['lo']) & (groups[:, 0] == am['seqid']) & (groups[:, 1] == am['strand'])
        for j in np.flatnonzero(mask):
            kind, overlap = relation(am, b[ids[j]])
            if overlap:
                links[ai, ids[j]] = kind, overlap
    ca, cb = Counter(m['signature'] for m in a.values()), Counter(m['signature'] for m in b.values())
    common = ca.keys() & cb.keys()
    accepted = {(i, j) for (i, j), (kind, _) in links.items()
                if kind == 'exact' and ca[a[i]['signature']] == cb[b[j]['signature']] == 1}
    anchored_a, anchored_b = {i for i, _ in accepted}, {j for _, j in accepted}
    alternatives = {(i, j) for (i, j), (kind, _) in links.items() if kind in {'start_shift', 'stop_shift'}
                    and i not in anchored_a and j not in anchored_b and a[i]['signature'] not in common and b[j]['signature'] not in common}
    da, db = Counter(i for i, _ in alternatives), Counter(j for _, j in alternatives)
    accepted |= {(i, j) for i, j in alternatives if da[i] == db[j] == 1}
    anchored_a, anchored_b = {i for i, _ in accepted}, {j for _, j in accepted}
    remaining = {(i, j) for i, j in links if i not in anchored_a and j not in anchored_b}
    da, db = Counter(i for i, _ in remaining), Counter(j for _, j in remaining)
    expected = {pair: 'matched' for pair in accepted}
    expected.update({(i, j): 'candidate' if da[i] == db[j] == 1 else 'ambiguous' for i, j in remaining})
    expected.update({(i, None): 'unmatched' for i in a if i not in anchored_a and not da[i]})
    expected.update({(None, j): 'unmatched' for j in b if j not in anchored_b and not db[j]})
    return expected, links, sum(min(ca[s], cb[s]) for s in common)


def check_pair(gene, a, b):
    expected, links, exact = expected_graph(a, b)
    rows = gene['relationships']
    check(len(rows) == len(expected), 'relationship cardinality differs')
    check({(r['id_a'], r['id_b']): r['status'] for r in rows} == expected, 'relationship graph differs')
    check(gene['exact_model_count'] == exact, 'exact model count differs')
    check(gene['exact_agreement'] == 2*exact/(len(a)+len(b)), 'exact agreement denominator differs')
    overlapping = position_partners(links)
    for row in rows:
        ma, mb = a.get(row['id_a']), b.get(row['id_b'])
        found = (sorted(overlapping[0].get(row['id_a'], []) if ma else overlapping[1].get(row['id_b'], []))
                 if row['status'] == 'unmatched' else [])
        check((row['overlaps_paired_ids'], row['overlaps_paired_relationships'])
              == (';'.join(k for k, _ in found) or None, ';'.join(k for _, k in found) or None), 'overlapped paired models differ')
        for side, m in (('a', ma), ('b', mb)):
            if not m:
                continue
            expected_fields = {'cds_length': len(m['path']), 'protein_length': len(m['protein']),
                'phase': m['phase'], 'genetic_code': m['code'], 'start_codon': m['coding'][:3],
                'first_amino_acid': m['protein'][:1] or None,
                'first_codon_positions': ','.join(map(str, m['path'][m['phase']:m['phase']+3]+1))}
            for key, value in expected_fields.items():
                check(row[key+'_'+side] == value, f'{key} differs: {row["id_"+side]}')
            for key in ATTRS:
                check(row[key.lower()+'_'+side] == attr(m['attrs'], key), 'attribute differs: '+key)
        if ma and mb:
            kind, overlap = links[row['id_a'], row['id_b']]
            check((row['relationship'], row['overlap_bp']) == (kind, overlap), 'overlap/type differs')
            check(row['protein_identical'] == (ma['protein'] == mb['protein']), 'protein equality differs')
            direction = 1 if ma['strand'] == '+' else -1
            delta = [direction*int(mb['path'][k]-ma['path'][k]) for k in (0,-1)]
            if ma['circular'] or mb['circular']:
                if kind == 'exact':
                    delta = [0,0]
                elif kind in {'start_shift','stop_shift'}:
                    index = 0 if kind == 'start_shift' else 1
                    downstream = len(mb['path']) < len(ma['path']) if index == 0 else len(mb['path']) > len(ma['path'])
                    delta[index] = delta[index] % ma['genome_length'] if downstream else -((-delta[index]) % ma['genome_length'])
                    delta[1-index] = 0
                elif ma['path'][0] != mb['path'][0] or ma['path'][-1] != mb['path'][-1]:
                    delta = [None,None]
                else:
                    delta = [0,0]
            check([row['start_delta_bp'],row['stop_delta_bp']] == delta, 'source-derived boundary offsets differ')
        if row['status'] != 'matched':
            check(row['protein_consequence'] == 'unresolved' and row['alignment_identity_percent'] is None,
                  'unaccepted link has a protein verdict')
            continue
        pa, pb, ka, kb = ma['protein'], mb['protein'], ma['codons'], mb['codons']
        if row['protein_consequence'] == 'limited':
            check(row['alignment_identity_percent'] is None, 'limited evidence has identity')
            check(set(pa+pb)-set('ACDEFGHIKLMNPQRSTVWYOU') or row['unapplied_transl_except_a'] or row['unapplied_transl_except_b'] or len(set(ka)) != len(ka) or len(set(kb)) != len(kb), 'unexplained limited protein evidence')
            continue
        check(row['protein_length_delta_aa'] == len(pb)-len(pa), 'protein delta differs')
        lookup = {key: j for j, key in enumerate(kb)}
        common = [(i, lookup[key]) for i, key in enumerate(ka) if key in lookup]
        check(common and all(y[1] > x[1] for x, y in zip(common, common[1:])), 'unordered common codons')
        same = initiation = other = 0
        for i, j in common:
            if pa[i] == pb[j]:
                same += 1
            elif (i == 0 and pa[i] == 'M' and pb[j] == ma['initiator']) or (j == 0 and pb[j] == 'M' and pa[i] == mb['initiator']):
                initiation += 1
            else:
                other += 1
        check((row['shared_codon_count'], row['identical_aa'], row['initiator_mismatch_count'], row['internal_mismatch_count']) == (len(common), same, initiation, other), 'shared-codon residue counts differ')
        left, right = (pa, pb) if row['protein_consequence'] == 'identical' else (row['alignment_a'], row['alignment_b'])
        check(left.replace('-', '') == pa and right.replace('-', '') == pb and len(left) == len(right), 'alignment does not retain source proteins')
        ia = ib = gaps = 0
        for x, y in zip(left, right):
            if x != '-' and y != '-':
                check(ka[ia] == kb[ib], 'aligned residues from different genomic codons')
            else:
                gaps += 1
            ia += x != '-'
            ib += y != '-'
        check(row['substitution_count'] == initiation+other and row['gap_aa'] == gaps, 'alignment counts differ')
        check(math.isclose(row['alignment_identity_percent'], 100*same/len(left)), 'identity denominator differs')
        fa, fb = common[0]
        la, lb = common[-1]
        check((row['n_terminal_delta_aa'], row['c_terminal_delta_aa']) == (fb-fa, (len(pb)-lb-1)-(len(pa)-la-1)), 'terminal deltas differ')
        for key, value in [('n_terminal_residues_a', pa[:fa]), ('n_terminal_residues_b', pb[:fb]), ('c_terminal_residues_a', pa[la+1:]), ('c_terminal_residues_b', pb[lb+1:])]:
            check(row[key] == value, 'terminal sequence differs')
        category = row['protein_consequence']
        if category == 'identical':
            check(pa == pb and ka == kb, 'false identical verdict')
        elif category == 'terminal_only':
            check(not (initiation or other) and gaps and row['relationship'] in {'start_shift', 'stop_shift'}, 'false terminal-only verdict')
        elif category == 'initiator_recoding':
            check(initiation and not other, 'false initiation-context verdict')
    labels = list(gene['cds_counts'])
    check(gene['unmatched_cds_counts'] == {label: sum(r['status'] == 'unmatched' and r['id_'+side] is not None for r in rows) for label, side in zip(labels, ('a','b'))}, 'unmatched CDS denominator differs')
    check(gene['status_counts'] == dict(Counter(r['status'] for r in rows)), 'status totals differ')
    check(gene['relationship_counts'] == dict(Counter(r['relationship'] for r in rows)), 'relationship totals differ')
    check(gene['consequence_counts'] == dict(Counter(r['protein_consequence'] for r in rows if r['status'] == 'matched')), 'consequence totals differ')
    check_outcomes(gene, a, b, expected, links)


def check_descriptions(folder, gene, a, b):
    """Check label summaries against independently parsed source models."""
    rows = gene['relationships']
    labels = list(gene['cds_counts'])
    expected, _, _ = expected_graph(a, b)
    accepted = [(i, j) for (i, j), status in expected.items() if status == 'matched']
    by_pair = {(row['id_a'], row['id_b']): row for row in rows}
    identical = []
    for i, j in accepted:
        left, right = a[i], b[j]
        row = by_pair[i, j]
        reliable = (bool(left['protein']) and left['protein'] == right['protein'] and
                    not (set(left['protein']) - set('ACDEFGHIKLMNPQRSTVWYOU')) and
                    left['codons'] == right['codons'] and len(set(left['codons'])) == len(left['codons']) and
                    not row['unapplied_transl_except_a'] and not row['unapplied_transl_except_b'])
        check((row['protein_consequence'] == 'identical') == reliable, 'source-derived identical-protein membership differs')
        if reliable:
            identical.append((i, j))

    for row in rows:
        for side, models in [('a', a), ('b', b)]:
            model = models.get(row['id_'+side])
            check(row['product_status_'+side] == (product_status(model) if model else None), 'source product-status field differs')
    matrix = Counter((product_status(a[i]), product_status(b[j])) for i, j in identical)
    description = gene['description_summary']
    total = len(identical)
    check(description['accepted_pairs'] == len(accepted), 'description accepted denominator differs')
    check(description['identical_protein_pairs'] == total, 'description identical denominator differs')
    different = sum(by_pair[i,j]['protein_consequence'] in {'terminal_only', 'initiator_recoding', 'translation_difference'} for i,j in accepted)
    limited = sum(by_pair[i,j]['protein_consequence'] == 'limited' for i,j in accepted)
    check(description['interpretable_protein_difference_pairs'] == different and description['limited_protein_pairs'] == limited,
          'description exclusion counts differ')
    check(total+different+limited == len(accepted), 'description accepted partition differs')
    unresolved = {label: len(set(models)-{pair[index] for pair in accepted})
                  for index, (label, models) in enumerate(zip(labels, (a,b)))}
    check(description['unresolved_cds_counts'] == unresolved, 'distinct unresolved model count differs')
    changed = sum((attr(a[i]['attrs'], 'product') or '') != (attr(b[j]['attrs'], 'product') or '') for i,j in identical)
    check(description['product_text_difference_pairs'] == changed, 'source description-difference count differs')
    symbols = {label: {'provided': sum(bool(attr(models[pair[index]]['attrs'], 'gene')) for pair in identical),
                       'missing': sum(not attr(models[pair[index]]['attrs'], 'gene') for pair in identical)}
               for index, (label, models) in enumerate(zip(labels, (a,b)))}
    check(description['gene_symbol_counts'] == symbols, 'source gene-symbol counts differ')
    statuses = ('missing', 'explicit_hypothetical', 'other_product_text')
    cells = description['product_status_matrix']
    check(len(cells) == 9 and {(c['product_status_a'],c['product_status_b']) for c in cells} ==
          {(x,y) for x in statuses for y in statuses}, 'description matrix cells missing/duplicated')
    for cell in cells:
        check(cell['pair_count'] == matrix[cell['product_status_a'],cell['product_status_b']], 'source product matrix differs')
        percent = 100*cell['pair_count']/total if total else None
        check(cell['percent_of_identical_pairs'] is None if percent is None else
              math.isclose(cell['percent_of_identical_pairs'], percent, abs_tol=1e-12), 'product-matrix percentage differs')
    with (folder/'tables/gene_product_status.tsv').open(encoding='utf-8', newline='') as handle:
        exported = list(csv.DictReader(handle, delimiter='\t'))
    check(len(exported) == 9, 'product-status TSV cardinality differs')
    text = (folder/'comparison.txt').read_text(encoding='utf-8')
    titles = {'missing':'Missing product', 'explicit_hypothetical':'Explicit hypothetical', 'other_product_text':'Other product text'}
    for saved, cell in zip(exported, cells):
        check(saved['dataset_a'] == labels[0] and saved['dataset_b'] == labels[1], 'product TSV source direction differs')
        for key, value in cell.items():
            check(saved[key] == ('' if value is None else str(value)), 'product TSV/JSON differs: '+key)
        check(int(saved['identical_protein_pairs']) == total, 'product TSV denominator differs')
        percentage = cell['percent_of_identical_pairs']
        percent = ('percentage unavailable' if percentage is None else '<0.1%' if 0 < percentage < 0.1 else f'{percentage:.1f}%')
        line = f'A {titles[cell["product_status_a"]]} / B {titles[cell["product_status_b"]]}: {cell["pair_count"]:,} / {total:,} ({percent})'
        check(line in text, 'product text matrix differs')
    for label, counts in symbols.items():
        check(f'{label}: gene symbol provided {counts["provided"]:,} / {total:,}; missing {counts["missing"]:,}' in text,
              'gene-symbol text denominator differs')


def check_analysis(folder, models, rows, genome):
    summary = json.loads((folder/'summary.json').read_text())
    nt, aa = fasta(folder/'sequences/cds_nucleotide.fasta'), fasta(folder/'sequences/cds_protein.fasta')
    check(set(nt) == set(aa) == set(models), 'exported CDS ID sets differ')
    for key, m in models.items():
        check(nt[key] == m['nt'] and aa[key] == m['protein'], 'exported sequence differs: '+key)
    length = sum(map(len, genome.values()))
    bases = Counter(''.join(genome.values()))
    gc = 100*(bases['G']+bases['C'])/sum(bases[x] for x in 'ACGT')
    covered = sum(len(np.unique(np.concatenate(parts))) for sid in genome  # Draft contigs may carry no CDS.
                  if (parts := [m['physical'] for m in models.values() if m['seqid'] == sid]))
    check(summary['cds_count'] == len(models) and summary['genome_length'] == length, 'CDS/genome count differs')
    check(summary['cds_row_count'] == sum(r.featuretype == 'CDS' for r in rows), 'CDS row count differs')
    check(summary['genetic_code_counts'] == {str(k): v for k, v in Counter(m['code'] for m in models.values()).items()}, 'per-CDS genetic-code counts differ')
    check(summary['recognized_start_count'] == sum(m['coding'][:3] in CodonTable.unambiguous_dna_by_id[m['code']].start_codons
                                                   for m in models.values() if len(m['coding']) >= 3), 'recognized start count differs')
    check(math.isclose(summary['quality_control']['genome_gc_percent'], gc), 'GC differs')
    check(math.isclose(summary['quality_control']['coding_density_percent'], 100*covered/length), 'union coding density differs')
    seen, types = set(), Counter()
    for i, r in enumerate(rows):
        key = (r.featuretype, attr(r.attributes, 'ID') or ('anonymous', i))
        if key not in seen:
            seen.add(key)
            types[r.featuretype] += 1
    check(summary['feature_type_counts'] == dict(types) and summary['gff_row_count'] == len(rows), 'feature row/model counts differ')
    check(summary['total_features'] == sum(types.values()), 'feature total differs')
    with (folder/'tables/features.tsv').open(newline='') as f:
        overview = list(csv.DictReader(f, delimiter='\t'))
    check([(r['ID'], r['Feature type'], int(r['Start position']), int(r['Stop position']), r['Strand']) for r in overview] ==
          [(attr(r.attributes,'ID') or '', r.featuretype, r.start, r.end, r.strand) for r in rows], 'feature TSV coordinates/IDs differ')
    check(summary['rna_counts'] == {k: v for k, v in types.items() if k.lower().endswith('rna')}, 'RNA count differs')
    categories, annotated = Counter(), 0
    for m in models.values():
        letters = [letter for token in m['attrs'].get('Dbxref', []) if token.startswith('COG:')
                   and token[4:].isalpha() and token[4:].isupper() for letter in token[4:]]
        categories.update(letters)
        annotated += bool(letters)
    check(summary['cog_category_counts'] == dict(categories) and summary['cds_with_cog_count'] == annotated, 'COG assignments/coverage differ')
    named = sum(bool(attr(m['attrs'], 'gene')) for m in models.values())
    hypothetical = sum('hypothetical protein' in (attr(m['attrs'], 'product') or '').lower() for m in models.values())
    check(summary['cds_with_gene_count'] == named and summary['hypothetical_cds_count'] == hypothetical, 'annotation coverage differs')
    starts = Counter(m['coding'][:3] for m in models.values() if len(m['coding']) >= 3)
    codons = Counter(m['coding'][i:i+3] for m in models.values() for i in range(0, len(m['coding'])-2, 3))
    check(summary['start_codon_counts'] == dict(starts) and summary['complete_codon_count'] == sum(codons.values()), 'codon totals differ')
    with (folder/'tables/codon_usage.csv').open() as f:
        table = list(csv.DictReader(f))
    check({r['codon']: int(r['count']) for r in table} == dict(codons), 'codon CSV differs')
    for r in table:
        check(abs(float(r['percentage'])-100*codons[r['codon']]/sum(codons.values())) < 1e-6, 'codon percentage differs')
    check(all((folder/x).is_file() for x in summary['output_files']), 'declared output missing')
    return summary


def check_figures(folder, summary=None, profiles=None, gene=None, models=None):
    """Read actual SVG bar geometry/labels, not the plotting functions."""
    from xml.etree import ElementTree as ET
    ns = '{http://www.w3.org/2000/svg}'
    def axes(path):
        return [g for g in ET.parse(path).iter(ns+'g') if g.get('id', '').startswith('axes_')]
    def texts(node):
        return [''.join(t.itertext()) for t in node.iter(ns+'text')]
    def scale(axis, letter):
        points = []
        for g in axis.iter(ns+'g'):
            if g.get('id', '').startswith(letter+'tick_'):
                t = next(g.iter(ns+'text'))
                try:
                    value = float(''.join(t.itertext()).replace(',', '').replace('−', '-'))
                    points.append((value, float(t.get(letter))))
                except (ValueError, TypeError):
                    continue
        check(len(points) >= 2, 'numeric SVG scale unavailable')
        a, b = points[0], points[-1]
        return (b[1]-a[1])/(b[0]-a[0]), a[1]-a[0]*(b[1]-a[1])/(b[0]-a[0])
    def bars(axis):
        result = []
        for g in axis:
            if g.tag != ns+'g' or not g.get('id', '').startswith('patch_'):
                continue
            for p in g.findall(ns+'path'):
                if p.get('clip-path') and 'fill: none' not in p.get('style', ''):
                    coords = list(map(float, re.findall(r'-?\d+(?:\.\d+)?(?:e[+-]?\d+)?', p.get('d', ''), re.I)))
                    if len(coords) == 8:
                        result.append(coords)
        return result
    if gene is not None:
        axis = axes(folder/'plots/gene_consequences.svg')[0]
        slope, _ = scale(axis, 'x')
        expected = [gene['consequence_counts'].get(k, 0) for k in ('identical', 'terminal_only', 'initiator_recoding', 'translation_difference', 'limited')]
        actual = [(v[2]-v[0])/slope for v in bars(axis)]
        check(np.allclose(actual, expected, atol=1e-3), 'gene SVG bar lengths differ')
        labels = Counter(texts(axis))
        required = Counter(f"{v:,} / {gene['status_counts'].get('matched', 0):,}" for v in expected)
        check(not (required-labels), 'gene SVG denominator labels differ')
        check('Accepted CDS pairs (count)' in labels, 'gene SVG terminology differs')
    if summary is not None:
        starts = summary['start_codon_counts']
        table = CodonTable.unambiguous_dna_by_id[summary['genetic_code']]
        expected = [starts.get(c, 0) for c in ('ATG', 'GTG', 'TTG')]
        expected += [sum(v for c, v in starts.items() if c in table.start_codons and c not in {'ATG','GTG','TTG'}),
                     sum(v for c, v in starts.items() if c not in table.start_codons), len(models)-sum(starts.values())]
        axis = axes(folder/'plots/start_codons.svg')[0]
        slope, _ = scale(axis, 'x')
        check(np.allclose([(v[2]-v[0])/slope for v in bars(axis)], expected, atol=1e-3), 'first-codon SVG bar lengths differ')
        for v in expected:
            check(f'{v:,} ({100*v/len(models):.2f}%)' in texts(axis), 'first-codon SVG labels differ')
        axis = axes(folder/'plots/cds_lengths.svg')[0]
        sx, ox = scale(axis, 'x')
        sy, _ = scale(axis, 'y')
        geometry = bars(axis)
        edges = [(v[0]-ox)/sx for v in geometry]+[(geometry[-1][2]-ox)/sx]
        lengths = np.array([len(m['path']) for m in models.values()])
        description = ET.parse(folder/'plots/cds_lengths.svg').getroot().find(ns+'desc').text
        trim = re.search(r'([\d,]+) CDS above ([\d,]+) nt', description)
        if trim:
            outliers, cutoff = (int(x.replace(',', '')) for x in trim.groups())
            check(cutoff == np.quantile(lengths, .99, method='lower') and np.sum(lengths > cutoff) == outliers, 'histogram cutoff disclosure differs')
            plotted = lengths[lengths <= cutoff]
        else:
            plotted = lengths
        counts, _ = np.histogram(plotted, bins=np.rint(edges).astype(int))
        heights = [abs(v[5]-v[1])/abs(sy) for v in geometry]
        check(np.allclose(heights, counts, atol=1e-3), 'CDS histogram heights differ')
        labels = texts(axis)
        check(f'Median: {median(lengths):,.0f} nt' in labels and f'Mean: {sum(lengths)/len(lengths):,.0f} nt' in labels, 'histogram summary markers differ')
        if summary['cog_data_available']:
            expected = [v for _, v in sorted(summary['cog_category_counts'].items(), key=lambda x: (-x[1], x[0]))]
            axis = axes(folder/'plots/cog_categories.svg')[0]
            slope, _ = scale(axis, 'x')
            check(np.allclose([(v[2]-v[0])/slope for v in bars(axis)], expected, atol=1e-3), 'COG SVG bar lengths differ')
    if profiles is not None:
        metrics = [('gc_percent','%'), ('coding_density_percent','%'), ('cog_coverage_percent','%'),
                   ('hypothetical_percent','%'), ('gene_name_percent','%'), ('cds_per_mb',' / Mb')]
        for axis, (key, suffix) in zip(axes(folder/'plots/dataset_overview.svg'), metrics):
            required = Counter('Not available' if p[key] is None else f'{p[key]:.2f}{suffix}' for p in profiles)
            check(not (required-Counter(texts(axis))), 'overview SVG measurement labels differ: '+key)
