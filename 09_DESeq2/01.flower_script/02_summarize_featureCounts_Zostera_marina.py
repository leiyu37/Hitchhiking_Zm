#!/usr/bin/env python3
"""Reformat featureCounts gene-level results and summarize fragment assignment QC.

Inputs:
- featureCounts output (*.txt with # comment and Geneid/Chr/Start... columns)
- *.txt.summary (Status by BAM)

Outputs:
- Zostera_marina_counts_matrix.tsv: Geneid + A01..A11 + P01..P10
- sample_metadata.tsv: Sample,Group
- featureCounts_assignment_QC.tsv: sample-level statuses and assignment %
- featureCounts_group_QC.tsv: total assigned/processed fragments by group
"""
import argparse
import csv
from collections import OrderedDict
from pathlib import Path

EXPECTED = [f'A{i:02d}' for i in range(1, 12)] + [f'P{i:02d}' for i in range(1, 11)]


def sample_from_column(col):
    p = Path(col)
    # Supported from bash: /04_STAR/A01/Aligned.sortedByCoord.out.bam
    # and /04_STAR/A01/A01.Aligned.sortedByCoord.out.bam
    candidates = [p.parent.name, p.name.split('.')[0]]
    found = [x for x in candidates if x in EXPECTED]
    if len(set(found)) == 1:
        return found[0]
    raise ValueError(f'Cannot recognize sample ID in BAM column: {col!r}')


def load_table(path):
    with open(path, newline='', encoding='utf-8') as fin:
        rows = csv.reader((ln for ln in fin if not ln.startswith('#') and ln.strip()), delimiter='\t')
        header = next(rows)
        if len(header) < 7 or header[0] != 'Geneid':
            raise ValueError(f'Unrecognized featureCounts table header: {header[:7]}')
        names = [sample_from_column(s) for s in header[6:]]
        if names != EXPECTED:
            raise ValueError(f'Unexpected sample order: {names}; expected: {EXPECTED}')
        genes = []
        for n, cols in enumerate(rows, start=2):
            if len(cols) != len(header):
                raise ValueError(f'Invalid count table row {n}: columns={len(cols)} expected={len(header)}')
            # Standard raw-count workflow requires integer counts.
            try:
                counts = [int(v) for v in cols[6:]]
            except ValueError as e:
                raise ValueError(f'Non-integer count on gene {cols[0]} (row {n})') from e
            if any(v < 0 for v in counts):
                raise ValueError(f'Negative count on gene {cols[0]}')
            genes.append([cols[0]] + counts)
    if not genes:
        raise ValueError(f'Empty gene count table: {path}')
    if len({r[0] for r in genes}) != len(genes):
        raise ValueError('Duplicate Geneid values in count table')
    return genes


def load_summary(path):
    with open(path, newline='', encoding='utf-8') as fin:
        reader = csv.reader(fin, delimiter='\t')
        head = next(reader)
        if not head or head[0] != 'Status':
            raise ValueError(f'Invalid featureCounts summary header: {head}')
        names = [sample_from_column(x) for x in head[1:]]
        if names != EXPECTED:
            raise ValueError(f'Unexpected summary column order: {names}')
        data = OrderedDict()
        for row in reader:
            if not row or not row[0].strip():
                continue
            if len(row) != len(head):
                raise ValueError(f'Invalid featureCounts summary row: {row[:3]}')
            if row[0] in data:
                raise ValueError(f'Duplicate status in summary: {row[0]}')
            data[row[0]] = [int(x) for x in row[1:]]
    if 'Assigned' not in data:
        raise ValueError('Missing Assigned status in featureCounts summary')
    return data


def write_tsv(path, header, rows):
    with open(path, 'w', newline='', encoding='utf-8') as fout:
        writer = csv.writer(fout, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--counts', required=True, type=Path)
    ap.add_argument('--summary', required=True, type=Path)
    ap.add_argument('--outdir', required=True, type=Path)
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    genes = load_table(args.counts)
    status = load_summary(args.summary)

    write_tsv(args.outdir / 'Zostera_marina_counts_matrix.tsv', ['Geneid'] + EXPECTED, genes)
    write_tsv(args.outdir / 'sample_metadata.tsv', ['Sample', 'Group'],
              ([s, 'A' if s.startswith('A') else 'P'] for s in EXPECTED))

    other = [s for s in status if s != 'Assigned']
    header = ['Sample', 'Group', 'Total_fragments_processed', 'Assigned_fragments', 'Assignment_rate_pct'] + other
    rows = []
    for i, sample in enumerate(EXPECTED):
        total = sum(values[i] for values in status.values())
        assigned = status['Assigned'][i]
        ratio = f'{assigned/total*100:.2f}' if total else 'NA'
        rows.append([sample, 'A' if sample.startswith('A') else 'P', total, assigned, ratio]
                    + [status[k][i] for k in other])
    write_tsv(args.outdir / 'featureCounts_assignment_QC.tsv', header, rows)

    groups = [('A', range(0, 11)), ('P', range(11, 21)), ('ALL', range(0, 21))]
    group_rows = []
    for group, idx in groups:
        selected = list(idx)
        assigned = sum(status['Assigned'][i] for i in selected)
        total = sum(sum(v[i] for v in status.values()) for i in selected)
        ratio = f'{assigned/total*100:.2f}' if total else 'NA'
        group_rows.append([group, len(selected), total, assigned, ratio])
    write_tsv(args.outdir / 'featureCounts_group_QC.tsv',
              ['Group', 'N_samples', 'Total_fragments_processed', 'Assigned_fragments', 'Assignment_rate_pct'],
              group_rows)

    # For this setup, each Assigned fragment contributes exactly one count.
    assigned_from_matrix = [sum(row[i+1] for row in genes) for i in range(21)]
    mismatches = [(EXPECTED[i], assigned_from_matrix[i], status['Assigned'][i])
                  for i in range(21) if assigned_from_matrix[i] != status['Assigned'][i]]
    if mismatches:
        raise ValueError(f'Count-matrix total differs from Assigned count: {mismatches[:5]}')

    print(f'Count matrix: {len(genes)} gene rows x {len(EXPECTED)} samples')
    print('Per-sample QC: featureCounts_assignment_QC.tsv')
    print('Group QC: featureCounts_group_QC.tsv')
    print('The 21 columns use the same sample order as the original BAM list.')


if __name__ == '__main__':
    main()
