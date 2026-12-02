#!/usr/bin/env bash
# Low-light Zostera marina RNA-seq: 32 paired-end fastp-clean samples to STAR
# All samples: THREADS=16 QC_THREADS=4 bash 02_run_STAR_32_lowlight.sh
# Subset:      bash 02_run_STAR_32_lowlight.sh LL25_01 HL150_12
set -Eeuo pipefail

BASE="${BASE:-$HOME/03_SouthKorea_article}"
ROOT="${ROOT:-$BASE/lowlight}"
READS="${READS:-$ROOT/02_fastp/clean}"
INDEX="${INDEX:-$ROOT/05_STAR_index}"
RESULT="${RESULT:-$ROOT/06_STAR}"
THREADS="${THREADS:-16}"
QC_THREADS="${QC_THREADS:-4}"
SORT_RAM="${SORT_RAM:-12000000000}"  # bytes; BAM sorting budget per STAR process

fail() { echo "[ERROR] $*" >&2; exit 1; }
trap 'echo "[ERROR] STAR pipeline stopped at line $LINENO" >&2' ERR
for exe in STAR samtools zcat sha256sum; do
    command -v "$exe" >/dev/null 2>&1 || fail "Missing $exe in PATH"
done
for n in "$THREADS" "$QC_THREADS" "$SORT_RAM"; do
    [[ "$n" =~ ^[1-9][0-9]*$ ]] || fail "THREADS, QC_THREADS and SORT_RAM must be positive integers"
done
for file in Genome SA SAindex genomeParameters.txt; do
    [[ -s "$INDEX/$file" ]] || fail "STAR index missing or incomplete: $INDEX/$file"
done
# Only reuse this index if its reference checksums still match the files.
[[ -s "$INDEX/reference.sha256" ]] || fail "Index provenance missing: $INDEX/reference.sha256"
sha256sum --status -c "$INDEX/reference.sha256" || fail "Indexed genome/GTF differ from current references"
mkdir -p "$RESULT"

if (( $# > 0 )); then
    samples=("$@")
else
    samples=(LL25_{01..10} LL60_{01..10} HL150_{01..12})
fi

# Preflight all selected samples before starting expensive alignments.
for sample in "${samples[@]}"; do
    [[ "$sample" =~ ^(LL25_(0[1-9]|10)|LL60_(0[1-9]|10)|HL150_(0[1-9]|1[0-2]))$ ]] || fail "Invalid sample ID: $sample"
    [[ -s "$READS/${sample}_1.clean.fq.gz" ]] || fail "R1 missing/empty for $sample"
    [[ -s "$READS/${sample}_2.clean.fq.gz" ]] || fail "R2 missing/empty for $sample"
done

echo "[INFO] STAR $(STAR --version); samtools $(samtools --version | sed -n '1p')"
echo "[INFO] Samples (${#samples[@]}): ${samples[*]}"
echo "[INFO] THREADS=$THREADS QC_THREADS=$QC_THREADS SORT_RAM=$SORT_RAM"
echo "[INFO] Reads: $READS | Index: $INDEX | Output: $RESULT"

for sample in "${samples[@]}"; do
    r1="$READS/${sample}_1.clean.fq.gz"
    r2="$READS/${sample}_2.clean.fq.gz"
    out="$RESULT/$sample"
    bam="$out/Aligned.sortedByCoord.out.bam"
    bai="$bam.bai"
    stamp="$out/STAR_QC_OK"

    # Never infer success from a BAM alone; require outputs and a validation stamp.
    if [[ -f "$stamp" && -s "$bam" && -s "$bai" && -s "$out/Log.final.out" \
       && -s "$out/ReadsPerGene.out.tab" \
       && -s "$out/${sample}.flagstat.txt" \
       && -s "$out/${sample}.idxstats.txt" \
       && -s "$out/${sample}.samtools.stats.txt" ]]; then
        if samtools quickcheck -v "$bam"; then
            echo "[$(date -Is)] SKIP completed sample $sample"
            continue
        fi
        fail "BAM quickcheck failed for previously completed sample $sample"
    fi

    # An interrupted sample should be examined before rerun to avoid clobbering outputs.
    if [[ -d "$out" ]] && [[ -n "$(ls -A "$out")" ]]; then
        fail "Incomplete outputs already exist in $out. Inspect/rename this sample directory before retrying"
    fi
    mkdir -p "$out"
    echo "[$(date -Is)] BEGIN $sample"
    {
        echo "Sample=$sample"
        echo "R1=$r1"
        echo "R2=$r2"
        echo "Index=$INDEX"
        echo "STAR_version=$(STAR --version)"
        echo "Threads=$THREADS"
        echo "Sort_RAM_bytes=$SORT_RAM"
        echo "twopassMode=Basic"
        echo "quantMode=GeneCounts"
        echo "Started=$(date -Is)"
    } > "$out/run_parameters.txt"

    STAR --runThreadN "$THREADS" \
        --genomeDir "$INDEX" \
        --readFilesIn "$r1" "$r2" \
        --readFilesCommand zcat \
        --twopassMode Basic \
        --outSAMtype BAM SortedByCoordinate \
        --quantMode GeneCounts \
        --outFileNamePrefix "$out/" \
        --limitBAMsortRAM "$SORT_RAM" \
        > "$out/star.command.log" 2>&1 || fail "STAR alignment failed for $sample; inspect $out/star.command.log"

    [[ -s "$bam" && -s "$out/Log.final.out" && -s "$out/ReadsPerGene.out.tab" ]] || fail "Missing STAR outputs: $sample"
    samtools quickcheck -v "$bam" || fail "BAM quickcheck failed: $sample"
    samtools index -@ "$QC_THREADS" "$bam"
    samtools flagstat -@ "$QC_THREADS" "$bam" > "$out/${sample}.flagstat.txt"
    samtools idxstats "$bam" > "$out/${sample}.idxstats.txt"
    samtools stats -@ "$QC_THREADS" -F 0x900 "$bam" > "$out/${sample}.samtools.stats.txt"
    [[ -s "$bai" && -s "$out/${sample}.flagstat.txt" && -s "$out/${sample}.idxstats.txt" \
       && -s "$out/${sample}.samtools.stats.txt" ]] || fail "Samtools QC files missing: $sample"
    samtools quickcheck -v "$bam" || fail "Final BAM validation failed: $sample"
    echo "Completed=$(date -Is)" >> "$out/run_parameters.txt"
    touch "$stamp"
    echo "[$(date -Is)] DONE $sample"
done

echo "[OK] All requested samples have been processed. STAR outputs: $RESULT"
