#!/usr/bin/env bash
# Summarize 32 low-light Zostera marina STAR alignment QC reports.
# Run: bash 03_summarize_STAR_QC_lowlight.sh
set -Eeuo pipefail

BASE="${BASE:-$HOME/03_SouthKorea_article}"
ROOT="${ROOT:-$BASE/lowlight}"
STAR_DIR="${STAR_DIR:-$ROOT/06_STAR}"
OUT_DIR="${OUT_DIR:-$ROOT/07_STAR_QC}"
command -v python3 >/dev/null 2>&1 || { echo '[ERROR] python3 missing' >&2; exit 1; }
mkdir -p "$OUT_DIR"

python3 - "$STAR_DIR" "$OUT_DIR" <<'PY'
import csv
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

star_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
expected = (
    [(f'LL25_{i:02d}', 'LL25') for i in range(1, 11)] +
    [(f'LL60_{i:02d}', 'LL60') for i in range(1, 11)] +
    [(f'HL150_{i:02d}', 'HL150') for i in range(1, 13)]
)

# Preserve original summary's 20 columns (including approximate strandedness).
header = [
    'Sample', 'Group', 'Input_reads', 'Uniquely_mapped_reads',
    'Unique_mapping_rate(%)', 'Multiple_loci(%)', 'Too_many_loci(%)',
    'Unmapped_too_short(%)', 'Unmapped_mismatches(%)',
    'Mismatch_rate_per_base(%)', 'Gene_assigned_unstranded',
    'Gene_assignment_unique(%)', 'Gene_assignment_input(%)',
    'Strand3_gene_counts', 'Strand4_gene_counts', 'Strand_ratio_3_to_4',
    'Strandedness', 'Strand3_over_unstranded', 'Strand4_over_unstranded',
    'QC_status',
]

metrics_keys = {
    'Input_reads': 'Number of input reads',
    'Uniquely_mapped_reads': 'Uniquely mapped reads number',
    'Unique_mapping_rate(%)': 'Uniquely mapped reads %',
    'Multiple_loci(%)': '% of reads mapped to multiple loci',
    'Too_many_loci(%)': '% of reads mapped to too many loci',
    'Unmapped_too_short(%)': '% of reads unmapped: too short',
    'Unmapped_mismatches(%)': '% of reads unmapped: too many mismatches',
    'Mismatch_rate_per_base(%)': 'Mismatch rate per base',
}

def locate(sample, suffix):
    for name in (suffix, f'{sample}.{suffix}'):
        path = star_dir / sample / name
        if path.is_file() and path.stat().st_size > 0:
            return path
    return None

def get_log_metrics(path):
    result = {}
    with path.open(encoding='utf-8', errors='replace') as stream:
        for line in stream:
            if '|' in line:
                k, v = line.split('|', 1)
                result[k.strip()] = v.strip().replace('%', '').replace(',', '')
    return result

def get_gene_counts(path):
    totals = [0, 0, 0]
    n = 0
    with path.open(encoding='utf-8', errors='replace') as stream:
        for line_no, line in enumerate(stream):
            if line_no < 4:
                continue  # STAR N_unmapped, N_multimapping, N_noFeature, N_ambiguous
            cols = line.rstrip('\n').split('\t')
            if len(cols) < 4:
                raise ValueError(f'Invalid gene counts line {line_no + 1}: {path}')
            for i in range(3):
                totals[i] += int(cols[i+1])
            n += 1
    if n == 0:
        raise ValueError(f'No gene rows in {path}')
    return totals

def pct(a, b):
    return f'{100 * a / b:.2f}' if b is not None and b > 0 else 'NA'

def as_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None

def fmt(value):
    return 'NA' if value is None else value

rows = []
for sample, group in expected:
    row = dict.fromkeys(header, 'NA')
    row.update(Sample=sample, Group=group)
    problems = []
    log_path = locate(sample, 'Log.final.out')
    gene_path = locate(sample, 'ReadsPerGene.out.tab')
    if log_path is None:
        problems.append('MISSING_LOG')
    else:
        try:
            lm = get_log_metrics(log_path)
            for output_col, log_key in metrics_keys.items():
                val = lm.get(log_key, '') or next((value for key, value in lm.items() if key.startswith(log_key)), '')
                if val:
                    row[output_col] = val
                else:
                    problems.append('MISSING_METRIC_' + output_col)
        except (OSError, ValueError) as exc:
            problems.append('BAD_LOG')
            print(f'[WARNING] {sample}: {exc}', file=sys.stderr)
    if gene_path is None:
        problems.append('MISSING_GENECOUNTS')
    else:
        try:
            u, s3, s4 = get_gene_counts(gene_path)
            row['Gene_assigned_unstranded'] = u
            row['Strand3_gene_counts'] = s3
            row['Strand4_gene_counts'] = s4
            if s4:
                row['Strand_ratio_3_to_4'] = f'{s3 / s4:.3f}'
            elif s3:
                row['Strand_ratio_3_to_4'] = 'Inf'
            if u > 0:
                f3, f4 = s3 / u, s4 / u
                row['Strand3_over_unstranded'] = f'{f3:.4f}'
                row['Strand4_over_unstranded'] = f'{f4:.4f}'
                if .35 <= f3 <= .65 and .35 <= f4 <= .65:
                    row['Strandedness'] = 'Unstranded'
                elif f3 >= .80 and f4 <= .20:
                    row['Strandedness'] = 'Forward-stranded'
                elif f4 >= .80 and f3 <= .20:
                    row['Strandedness'] = 'Reverse-stranded'
                else:
                    row['Strandedness'] = 'Ambiguous'
        except (ValueError, OSError) as exc:
            problems.append('BAD_GENECOUNTS')
            print(f'[WARNING] {sample}: {exc}', file=sys.stderr)

    input_pairs = as_int(row['Input_reads'])
    unique_pairs = as_int(row['Uniquely_mapped_reads'])
    assigned = as_int(row['Gene_assigned_unstranded'])
    if assigned is not None:
        row['Gene_assignment_unique(%)'] = pct(assigned, unique_pairs)
        row['Gene_assignment_input(%)'] = pct(assigned, input_pairs)

    # Require completion mark and all samtools outputs before assigning COMPLETE.
    sd = star_dir / sample
    other_outputs = [
        ('MISSING_BAM', sd / 'Aligned.sortedByCoord.out.bam'),
        ('MISSING_BAI', sd / 'Aligned.sortedByCoord.out.bam.bai'),
        ('MISSING_FLAGSTAT', sd / f'{sample}.flagstat.txt'),
        ('MISSING_IDXSTATS', sd / f'{sample}.idxstats.txt'),
        ('MISSING_SAMTOOLS_STATS', sd / f'{sample}.samtools.stats.txt'),
        ('MISSING_SUCCESS_STAMP', sd / 'STAR_QC_OK'),
    ]
    for code, file in other_outputs:
        if not file.is_file() or (code != 'MISSING_SUCCESS_STAMP' and file.stat().st_size == 0):
            problems.append(code)
    for k in ('Input_reads','Uniquely_mapped_reads','Unique_mapping_rate(%)',
              'Multiple_loci(%)','Too_many_loci(%)','Unmapped_too_short(%)',
              'Unmapped_mismatches(%)','Mismatch_rate_per_base(%)'):
        if row[k] == 'NA' and not problems:
            problems.append('INCOMPLETE_METRICS')
    row['QC_status'] = ';'.join(dict.fromkeys(problems)) if problems else 'COMPLETE'
    rows.append(row)
    print(f'[STAR QC] {sample}: {row["QC_status"]}')

sample_path = out_dir / 'STAR_QC_summary.tsv'
with sample_path.open('w', newline='', encoding='utf-8') as stream:
    writer = csv.DictWriter(stream, delimiter='\t', fieldnames=header)
    writer.writeheader()
    writer.writerows(rows)

# Group totals use weighted pooled rates, not an arithmetic mean of percentages.
groups = ('LL25', 'LL60', 'HL150', 'ALL')
summary_header = [
    'Group', 'Expected_samples', 'Complete_samples', 'Input_reads_sum',
    'Uniquely_mapped_reads_sum', 'Unique_mapping_rate_pooled(%)',
    'Gene_assigned_unstranded_sum', 'Gene_assignment_unique_pooled(%)',
    'Forward_stranded_n', 'Reverse_stranded_n', 'Unstranded_n',
    'Ambiguous_n', 'Not_evaluated_n',
]
group_path = out_dir / 'STAR_QC_group_summary.tsv'
with group_path.open('w', newline='', encoding='utf-8') as stream:
    writer = csv.DictWriter(stream, delimiter='\t', fieldnames=summary_header)
    writer.writeheader()
    for group in groups:
        all_group = [r for r in rows if group == 'ALL' or r['Group'] == group]
        completed = [r for r in all_group if r['QC_status'] == 'COMPLETE']
        input_total = sum(int(r['Input_reads']) for r in completed)
        unique_total = sum(int(r['Uniquely_mapped_reads']) for r in completed)
        assigned_total = sum(int(r['Gene_assigned_unstranded']) for r in completed)
        strands = Counter(r['Strandedness'] for r in completed)
        writer.writerow({
            'Group': group,
            'Expected_samples': len(all_group),
            'Complete_samples': len(completed),
            'Input_reads_sum': input_total,
            'Uniquely_mapped_reads_sum': unique_total,
            'Unique_mapping_rate_pooled(%)': pct(unique_total, input_total),
            'Gene_assigned_unstranded_sum': assigned_total,
            'Gene_assignment_unique_pooled(%)': pct(assigned_total, unique_total),
            'Forward_stranded_n': strands['Forward-stranded'],
            'Reverse_stranded_n': strands['Reverse-stranded'],
            'Unstranded_n': strands['Unstranded'],
            'Ambiguous_n': strands['Ambiguous'],
            'Not_evaluated_n': len(all_group) - len(completed),
        })

notes = out_dir / 'STAR_QC_notes.txt'
notes.write_text(
    'Input_reads and uniquely mapped reads from STAR Log.final.out denote paired-end fragments/read pairs, not individual mates.\n'
    'GeneCounts assigns one count per pair/fragment for paired-end data.\n'
    'Gene_assignment_unique(%) = sum(GeneCounts column 2) / uniquely mapped fragments * 100.\n'
    'Gene_assignment_input(%) = sum(GeneCounts column 2) / input fragments * 100.\n'
    'Pooled rates are ratios of summed numerator and denominator, not means of sample percentages.\n'
    'STAR ReadsPerGene.out.tab: column 2 unstranded, column 3 forward, column 4 reverse orientation.\n'
    'Strandedness is an approximate diagnostic from expression; confirm from library preparation/RSeQC before selecting featureCounts -s.\n'
    'samtools flagstat counts BAM alignment records, not STAR read pairs: do not directly compare their counts.\n'
    'Only samples with COMPLETE QC_status are included in group pooled statistics.\n',
    encoding='utf-8'
)
complete = sum(r['QC_status'] == 'COMPLETE' for r in rows)
print(f'\n[SUMMARY] Completed {complete} / {len(rows)} samples')
print('[SUMMARY]', sample_path)
print('[SUMMARY]', group_path)
print('[SUMMARY]', notes)
if complete != len(rows):
    print('[WARNING] Some samples are incomplete; inspect STAR_QC_summary.tsv', file=sys.stderr)
    sys.exit(2)
PY
