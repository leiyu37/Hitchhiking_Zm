#!/usr/bin/env bash
set -Eeuo pipefail

BASE="$HOME/03_SouthKorea_article"
READS="$BASE/toYuZhang"
INDEX="$BASE/flower/03_STAR_index"
RESULT="$BASE/flower/04_STAR"
THREADS="${THREADS:-16}"
QC_THREADS="${QC_THREADS:-4}"
SORT_RAM="${SORT_RAM:-12000000000}" # 12 GB, bytes; RAM budget is per STAR job

for exe in STAR samtools zcat; do
  command -v "$exe" >/dev/null 2>&1 || { echo "ERROR: $exe not found" >&2; exit 1; }
done
[[ -s "$INDEX/Genome" && -s "$INDEX/SA" && -s "$INDEX/genomeParameters.txt" ]] || {
  echo 'ERROR: STAR genome index missing. Run 01_build_STAR_index.sh' >&2; exit 1;
}
mkdir -p "$RESULT"

if (( $# > 0 )); then
  samples=("$@")  # e.g. ./02_run_STAR_21.sh A01 P02
else
  samples=(A{01..11} P{01..10})
fi

echo "STAR version $(STAR --version)"
echo "samtools version $(samtools --version | sed -n '1p')"
echo "Samples: ${samples[*]}"
echo "THREADS=$THREADS QC_THREADS=$QC_THREADS SORT_RAM=$SORT_RAM TWOPASS=Basic QUANT=GeneCounts"

for sample in "${samples[@]}"; do
  [[ "$sample" =~ ^(A(0[1-9]|1[01])|P(0[1-9]|10))$ ]] || {
    echo "ERROR: invalid sample id: $sample" >&2; exit 1;
  }
  r1="$READS/${sample}_bbduk_1.fq.gz"
  r2="$READS/${sample}_bbduk_2.fq.gz"
  [[ -s "$r1" && -s "$r2" ]] || {
    echo "ERROR: missing input for $sample: $r1 / $r2" >&2; exit 1;
  }
  out="$RESULT/$sample"
  mkdir -p "$out"
  bam="$out/Aligned.sortedByCoord.out.bam"
  bai="$bam.bai"
  stamp="$out/STAR_QC_OK"
  if [[ -f "$stamp" && -s "$bam" && -s "$bai" && -s "$out/Log.final.out" \
     && -s "$out/${sample}.flagstat.txt" && -s "$out/${sample}.idxstats.txt" \
     && -s "$out/${sample}.samtools.stats.txt" \
     && -s "$out/ReadsPerGene.out.tab" ]]; then
    if samtools quickcheck -v "$bam"; then
      echo "[$(date -Is)] SKIP $sample (complete + quickcheck passed)"
      continue
    fi
  fi

  # Only remove a STAR-specific interrupted temporary directory for this sample.
  rm -f "$stamp"
  for tmp in "$out/_STARtmp" "$out/_STARpass1"; do
    if [[ -d "$tmp" ]]; then
      echo "[$(date -Is)] Removing interrupted STAR temp folder: $tmp"
      rm -rf "$tmp"
    fi
  done

  echo "[$(date -Is)] BEGIN $sample"
  {
    echo "Sample: $sample"
    echo "R1: $r1"
    echo "R2: $r2"
    echo "Index: $INDEX"
    echo "STAR version: $(STAR --version)"
    echo "Run start: $(date -Is)"
  } > "$out/run_parameters.txt"

  # STAR alignment: only the user-requested parameters.
  # --quantMode GeneCounts produces ReadsPerGene.out.tab for each sample.
  if ! STAR \
      --runThreadN "$THREADS" \
      --genomeDir "$INDEX" \
      --readFilesIn "$r1" "$r2" \
      --readFilesCommand zcat \
      --twopassMode Basic \
      --outSAMtype BAM SortedByCoordinate \
      --quantMode GeneCounts \
      --outFileNamePrefix "$out/" \
      --limitBAMsortRAM "$SORT_RAM" \
      > "$out/star.command.log" 2>&1; then
    echo "ERROR: STAR failed for $sample; inspect $out/star.command.log and Log.out" >&2
    exit 1
  fi
  [[ -s "$bam" && -s "$out/Log.final.out" && -s "$out/ReadsPerGene.out.tab" ]] || {
    echo "ERROR: STAR finished without expected BAM/log/GeneCounts for $sample" >&2; exit 1;
  }

  samtools quickcheck -v "$bam"
  samtools index -@ "$QC_THREADS" "$bam"
  samtools quickcheck -v "$bam"
  samtools flagstat -@ "$QC_THREADS" "$bam" > "$out/${sample}.flagstat.txt"
  samtools idxstats "$bam" > "$out/${sample}.idxstats.txt"
  samtools stats -@ "$QC_THREADS" -F 0x900 "$bam" > "$out/${sample}.samtools.stats.txt"
  [[ -s "$bai" && -s "$out/${sample}.flagstat.txt" \
     && -s "$out/${sample}.idxstats.txt" \
     && -s "$out/${sample}.samtools.stats.txt" ]] || {
    echo "ERROR: incomplete QC files for $sample" >&2; exit 1;
  }
  echo "Run completed: $(date -Is)" >> "$out/run_parameters.txt"
  touch "$stamp"
  echo "[$(date -Is)] DONE $sample"
done

echo "All requested samples processed. Results: $RESULT"
