#!/usr/bin/env bash
# Zostera marina low-light PE RNA-seq QC: raw FastQC -> fastp -> clean FastQC -> MultiQC
# Run: bash run_lowlight_qc.sh
# Optional: FASTQC_THREADS=4 FASTP_THREADS=8 bash run_lowlight_qc.sh
set -Eeuo pipefail
shopt -s nullglob

ROOT="${ROOT:-$HOME/03_SouthKorea_article/lowlight}"
RAW="$ROOT/rawdata"
RAW_QC="$ROOT/01_fastqc_raw"
CLEAN="$ROOT/02_fastp/clean"
FP_REPORT="$ROOT/02_fastp/reports"
CLEAN_QC="$ROOT/03_fastqc_clean"
MQ="$ROOT/04_multiqc"
FASTQC_THREADS="${FASTQC_THREADS:-4}"
FASTP_THREADS="${FASTP_THREADS:-8}"

fail() { printf '[ERROR] %s\n' "$*" >&2; exit 1; }
msg()  { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
trap 'printf "[ERROR] Stopped at line %s; inspect preceding log.\n" "$LINENO" >&2' ERR

for tool in fastqc fastp multiqc python3; do
    command -v "$tool" >/dev/null 2>&1 || fail "Missing command: $tool; activate the QC conda environment first"
done
[[ -d "$RAW" ]] || fail "Raw data directory does not exist: $RAW"
mkdir -p "$RAW_QC" "$CLEAN" "$FP_REPORT" "$CLEAN_QC" "$MQ/raw" "$MQ/clean_fastp"

raw_files=("$RAW"/*.fq.gz)
((${#raw_files[@]} == 64)) || fail "Expected 64 raw FASTQ files, found ${#raw_files[@]}; check renaming and file count"
r1_files=("$RAW"/LL25_*_1.fq.gz "$RAW"/LL60_*_1.fq.gz "$RAW"/HL150_*_1.fq.gz)
((${#r1_files[@]} == 32)) || fail "Expected 32 R1 files, found ${#r1_files[@]}"
samples=()
for r1 in "${r1_files[@]}"; do
    file="${r1##*/}"
    sample="${file%_1.fq.gz}"
    [[ -s "$r1" && -s "$RAW/${sample}_2.fq.gz" ]] || fail "Missing/empty input mate(s) for: $sample"
    samples+=("$sample")
done
msg "Validated ${#samples[@]} samples and ${#raw_files[@]} raw FASTQ files"

# Run FastQC only for missing reports, supporting clean restart.
run_fastqc_missing() {
    local source_dir="$1" dest_dir="$2"; shift 2
    local -a files=("$@") pending=()
    local f basename
    for f in "${files[@]}"; do
        basename="${f##*/}"
        basename="${basename%.fq.gz}"
        if [[ -s "$dest_dir/${basename}_fastqc.zip" && -s "$dest_dir/${basename}_fastqc.html" ]]; then
            continue
        fi
        pending+=("$f")
    done
    if ((${#pending[@]})); then
        msg "Running FastQC on ${#pending[@]} files -> $dest_dir"
        fastqc --threads "$FASTQC_THREADS" --outdir "$dest_dir" "${pending[@]}"
    else
        msg "FastQC reports already present in: $dest_dir"
    fi
    for f in "${files[@]}"; do
        basename="${f##*/}"; basename="${basename%.fq.gz}"
        [[ -s "$dest_dir/${basename}_fastqc.zip" && -s "$dest_dir/${basename}_fastqc.html" ]] || fail "FastQC report missing for $f"
    done
}

msg "STEP 1 / 4: Raw FastQC"
run_fastqc_missing "$RAW" "$RAW_QC" "${raw_files[@]}"

msg "STEP 2 / 4: fastp trimming and filtering"
for sample in "${samples[@]}"; do
    r1="$RAW/${sample}_1.fq.gz"
    r2="$RAW/${sample}_2.fq.gz"
    out1="$CLEAN/${sample}_1.clean.fq.gz"
    out2="$CLEAN/${sample}_2.clean.fq.gz"
    json="$FP_REPORT/${sample}.fastp.json"
    html="$FP_REPORT/${sample}.fastp.html"
    done_flag="$FP_REPORT/${sample}.fastp.done"
    if [[ -f "$done_flag" ]]; then
        [[ -s "$out1" && -s "$out2" && -s "$json" && -s "$html" ]] || fail "Incomplete successful sample: $sample"
        msg "Skipping completed fastp: $sample"
        continue
    fi
    for path in "$out1" "$out2" "$json" "$html"; do
        [[ ! -e "$path" ]] || fail "Partial output exists: $path. Inspect/remove only that sample's partial output before restarting."
    done
    msg "fastp: $sample"
    if ! fastp \
        --in1 "$r1" --in2 "$r2" \
        --out1 "$out1" --out2 "$out2" \
        --detect_adapter_for_pe \
        --qualified_quality_phred 20 \
        --unqualified_percent_limit 30 \
        --n_base_limit 5 \
        --length_required 50 \
        --thread "$FASTP_THREADS" \
        --json "$json" --html "$html" \
        > "$FP_REPORT/${sample}.fastp.log" 2>&1; then
        fail "fastp failed for $sample; inspect $FP_REPORT/${sample}.fastp.log"
    fi
    [[ -s "$out1" && -s "$out2" && -s "$json" && -s "$html" ]] || fail "Incomplete fastp outputs: $sample"
    touch "$done_flag"
done

msg "STEP 3 / 4: Clean FastQC"
clean_files=("$CLEAN"/*.fq.gz)
((${#clean_files[@]} == 64)) || fail "Expected 64 clean FASTQ files, found ${#clean_files[@]}"
run_fastqc_missing "$CLEAN" "$CLEAN_QC" "${clean_files[@]}"

msg "STEP 4 / 4: MultiQC and QC summary"
multiqc --force --module fastqc --outdir "$MQ/raw" \
    --filename "lowlight_raw_fastqc_multiqc.html" "$RAW_QC"
multiqc --force --module fastqc --module fastp --outdir "$MQ/clean_fastp" \
    --filename "lowlight_clean_fastp_multiqc.html" "$CLEAN_QC" "$FP_REPORT"

python3 - "$FP_REPORT" "$MQ/fastp_summary.tsv" "${samples[@]}" <<'PY'
import csv
import json
import os
import sys

report_dir, output_path, *samples = sys.argv[1:]
header = [
    'sample', 'group', 'raw_read_pairs', 'clean_read_pairs', 'reads_retained_pct',
    'raw_bases', 'clean_bases', 'bases_retained_pct',
    'raw_Q20_pct', 'raw_Q30_pct', 'clean_Q20_pct', 'clean_Q30_pct',
    'raw_GC_pct', 'clean_GC_pct'
]

def pct(numer, denom):
    return f'{100.0 * numer / denom:.2f}' if denom else 'NA'

def rate(obj, key):
    return f'{100.0 * obj[key]:.2f}' if key in obj else 'NA'

with open(output_path, 'w', newline='', encoding='utf-8') as out:
    writer = csv.writer(out, delimiter='\t')
    writer.writerow(header)
    for sample in samples:
        path = os.path.join(report_dir, f'{sample}.fastp.json')
        with open(path, encoding='utf-8') as stream:
            summary = json.load(stream)['summary']
        before = summary['before_filtering']
        after = summary['after_filtering']
        raw_reads = int(before['total_reads'])
        clean_reads = int(after['total_reads'])
        if raw_reads % 2 or clean_reads % 2:
            raise ValueError(f'Unexpected odd read count for paired-end sample {sample}')
        raw_bases = int(before['total_bases'])
        clean_bases = int(after['total_bases'])
        writer.writerow([
            sample, sample.rsplit('_', 1)[0], raw_reads // 2, clean_reads // 2,
            pct(clean_reads, raw_reads), raw_bases, clean_bases,
            pct(clean_bases, raw_bases),
            rate(before, 'q20_rate'), rate(before, 'q30_rate'),
            rate(after, 'q20_rate'), rate(after, 'q30_rate'),
            rate(before, 'gc_content'), rate(after, 'gc_content')
        ])
print(f'Wrote {len(samples)} samples: {output_path}')
PY

msg "All QC steps finished."
msg "QC table: $MQ/fastp_summary.tsv"
msg "Raw FastQC MultiQC: $MQ/raw/lowlight_raw_fastqc_multiqc.html"
msg "Clean FastQC + fastp MultiQC: $MQ/clean_fastp/lowlight_clean_fastp_multiqc.html"
