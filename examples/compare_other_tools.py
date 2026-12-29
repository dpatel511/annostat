"""Run gffcompare and AGAT on the pairs of a panel audit and tabulate them against Annostat.

Reads the output folder of check_annotation_panel.py and prints the outcome tables of
docs/tool-comparison.md. gffcompare and agat_sp_compare_two_annotations.pl must be on PATH.
Each CDS model is written as one gene with one transcript whose exons are the CDS segments.
"""
import argparse
import csv
import json
import re
import shutil
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote

GFFCOMPARE = {'default': [], 'strict': ['--strict-match', '-e', '0'],
              'cds': ['--strict-match', '-e', '0', '--cds-match']}
CODES = '=~_ckmnjeopuxsiyr'
OUTCOMES = ('unchanged', 'start_changed', 'stop_changed', 'duplicate_structure', 'boundary_alternative',
            'internal_change', 'partial_overlap', 'frame_disagreement', 'overlaps_paired', 'no_overlap')


def check(condition, message):
    if not condition:
        raise SystemExit(f'CHECK FAILED: {message}')


def tsv(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def read_models(tables):
    """Models of A and B from Annostat's tables, by percent-encoded ID, with the phase of the first segment."""
    pairs = tsv(tables/'gene_comparisons.tsv')
    labels = pairs[0]['dataset_a'], pairs[0]['dataset_b']
    rows = tsv(tables/'gene_models.tsv')
    sides = []
    for side, label in zip('ab', labels):
        phases = {r[f'id_{side}']: int(r[f'phase_{side}'] or 0) for r in pairs}
        own = [r for r in rows if r['source'] == label]
        models = {quote(r['id'], safe='_.-:'): {**r, 'phase': phases[r['id']]} for r in own}
        check(len(models) == len(own), f'{tables}: repeated CDS IDs in {label}')
        sides.append(models)
    check(sum(map(len, sides)) == len(rows), f'{tables}: rows from another source')
    return sides


def write_annotation(models, prefix):
    """Write PREFIX.gtf for gffcompare and PREFIX.gff3 for AGAT; coordinates stay 1-based inclusive."""
    gtf, gff = [], ['##gff-version 3\n']
    for name, r in models.items():
        blocks = [tuple(map(int, s.split('-'))) for s in r['segments'].split(';')]  # translation order
        low, high = min(s for s, _ in blocks), max(e for _, e in blocks)
        check(blocks == sorted(blocks, reverse=r['strand'] == '-') and (low, high) == (int(r['start']), int(r['end'])),
              f'{r["id"]} crosses the origin of a circular sequence, which is not supported')
        parts, phase = [], r['phase']
        for s, e in blocks:
            parts.append((s, e, str(phase)))
            phase = (phase - (e-s+1)) % 3
        parts.sort()

        def line(kind, start, end, phase, attributes):
            return '\t'.join((r['seqid'], 'cds_model', kind, str(start), str(end), '.', r['strand'], phase, attributes)) + '\n'

        ids = f'gene_id "g.{name}"; transcript_id "{name}";'
        gtf.append(line('transcript', low, high, '.', ids))
        gtf += [line('exon', s, e, '.', ids) for s, e, _ in parts] + [line('CDS', s, e, p, ids) for s, e, p in parts]
        gff += [line('gene', low, high, '.', f'ID=g.{name}'), line('mRNA', low, high, '.', f'ID={name};Parent=g.{name}')]
        gff += [line('exon', s, e, '.', f'Parent={name}') for s, e, _ in parts]
        gff += [line('CDS', s, e, p, f'ID=cds.{name};Parent={name}') for s, e, p in parts]
    Path(f'{prefix}.gtf').write_bytes(''.join(gtf).encode())
    Path(f'{prefix}.gff3').write_bytes(''.join(gff).encode())


def run_tools(models_a, models_b, folder):
    folder.mkdir(parents=True)
    write_annotation(models_a, folder/'a')
    write_annotation(models_b, folder/'b')
    commands = {name: ['gffcompare', *options, '-r', 'a.gtf', '-o', name, 'b.gtf'] for name, options in GFFCOMPARE.items()}
    commands['agat'] = ['agat_sp_compare_two_annotations.pl', '--gff1', 'a.gff3', '--gff2', 'b.gff3', '-o', 'agat']
    for name, command in commands.items():
        with (folder/f'{name}.log').open('wb') as log:
            code = subprocess.run(command, cwd=folder, stdout=log, stderr=subprocess.STDOUT).returncode
        check(code == 0, f'{command[0]} exited with {code}; see {folder/name}.log')


def tabulate(models_a, models_b, folder):
    """Count models by 'outcome|class code' and 'outcome|AGAT case'. Every model must occur exactly once."""
    counts = {'models': [len(models_a), len(models_b)],
              'no_overlap': [sum(r['outcome'] == 'no_overlap' for r in m.values()) for m in (models_a, models_b)]}
    codes = {}
    for mode in GFFCOMPARE:
        rows = tsv(folder/f'{mode}.b.gtf.tmap')
        codes[mode] = {r['qry_id']: r['class_code'] for r in rows}
        check(len(rows) == len(codes[mode]) and codes[mode].keys() == models_b.keys(), f'{folder}: gffcompare {mode} model IDs differ')
        counts[mode] = Counter(f'{models_b[i]["outcome"]}|{code}' for i, code in codes[mode].items())
    counts['strict_to_cds'] = Counter(f'{code}|{codes["cds"][i]}' for i, code in codes['strict'].items())
    counts['default_equal_protein'] = Counter(models_b[i]['protein_consequence'] or 'no accepted pair'
                                              for i, code in codes['default'].items() if code == '=')
    stats = (folder/'strict.stats').read_text(encoding='utf-8')
    counts['exons_without_match'] = [int(re.search(rf'{kind} exons:\s+(\d+)/', stats).group(1)) for kind in ('Missed', 'Novel')]
    sides = []
    for models in (models_a, models_b):  # AGAT writes gene IDs in lower case
        sides.append({f'g.{name}'.lower(): r['outcome'] for name, r in models.items()})
        check(len(sides[-1]) == len(models), f'{folder}: CDS IDs differ only in case')
    seen, cases = (Counter(), Counter()), (Counter(), Counter())
    for path in (folder/'agat').glob('*_id_list.txt'):
        size = tuple(map(int, re.search(r'_(\d+)_(\d+)_id_list', path.name).groups()))
        case = {(1, 1): '1:1', (1, 0): 'only in A', (0, 1): 'only in B'}.get(size, 'group')
        for line in filter(str.strip, path.read_text(encoding='utf-8').splitlines()):
            for side, names in enumerate(line.split(' | ')):
                for name in (n.strip() for n in names.split(',')):
                    if name != '-':
                        seen[side][name] += 1
                        cases[side][f'{sides[side].get(name)}|{case}'] += 1
    for side in (0, 1):
        check(seen[side] == Counter(sides[side].keys()), f'{folder}: AGAT gene IDs of {"AB"[side]} differ')
    return {**counts, 'agat_a': cases[0], 'agat_b': cases[1]}


def table(counts, columns, title):
    """Markdown table of 'outcome|column' counts; empty rows and columns are left out."""
    columns = [c for c in columns if any(k.endswith(f'|{c}') for k in counts)]
    print(f'\n{title}\n\n| Annostat outcome | ' + ' | '.join(f'`{c}`' for c in columns) + ' |\n|---|' + '---:|'*len(columns))
    for outcome in OUTCOMES:
        if any(k.startswith(f'{outcome}|') for k in counts):
            print(f'| {outcome} | ' + ' | '.join(f'{counts[f"{outcome}|{c}"]:,}' for c in columns) + ' |')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--audit', type=Path, required=True, help='output folder of check_annotation_panel.py')
    parser.add_argument('--output', type=Path, required=True, help='new folder for converted files, tool outputs and counts.json')
    parser.add_argument('--jobs', type=int, default=4, help='pairs run at the same time (default: 4)')
    parser.add_argument('--check-only', action='store_true', help='tabulate existing tool outputs without running the tools')
    args = parser.parse_args()
    pairs = sorted((args.audit/'pairs').glob('*/*/forward/tables'))
    check(pairs, f'no pairs in {args.audit}')
    versions = {}
    if not args.check_only:
        check(not args.output.exists(), f'{args.output} already exists')
        for tool in ('gffcompare', 'agat', 'agat_sp_compare_two_annotations.pl'):
            check(shutil.which(tool), f'{tool} is not on PATH')
        for tool in ('gffcompare', 'agat'):
            text = subprocess.run([tool, '--version'], capture_output=True, text=True, check=True)
            versions[tool] = re.search(r'v[\d.]+', text.stdout + text.stderr).group()
        print('Versions:', versions)
        args.output.mkdir(parents=True)

    def one(tables):
        name = tables.relative_to(args.audit/'pairs').parents[1]
        models = read_models(tables)
        if not args.check_only:
            run_tools(*models, args.output/name)
        return name.as_posix(), tabulate(*models, args.output/name)

    with ThreadPoolExecutor(args.jobs) as pool:
        results = dict(pool.map(one, pairs))
    if not args.check_only:
        (args.output/'counts.json').write_text(json.dumps({'versions': versions, 'pairs': results}, indent=1), encoding='utf-8')

    def total(key):
        return sum((Counter(r[key]) for r in results.values()), Counter())

    print(f'Pairs: {len(results)}; models in A and B:', *(f'{sum(r["models"][i] for r in results.values()):,}' for i in (0, 1)))
    print('Pairs where missed and novel exons equal the no_overlap models of A and B:',
          sum(r['exons_without_match'] == r['no_overlap'] for r in results.values()))
    print('Class codes, exact ends | with --cds-match:', dict(total('strict_to_cds')))
    print("Protein consequence of default '=' models:", dict(total('default_equal_protein')))
    table(total('strict'), CODES, 'B models by gffcompare code, exact ends')
    table(total('default'), CODES, 'B models by gffcompare code, default settings')
    table(total('agat_b'), ('1:1', 'group', 'only in B'), 'B models by AGAT case')
    table(total('agat_a'), ('1:1', 'group', 'only in A'), 'A models by AGAT case')


if __name__ == '__main__':
    main()
