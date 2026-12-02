#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Zostera marina (South Korea) RNA-seq, n=21
# Gene-level featureCounts quantification from STAR BAM files
# Groups: A01-A11 (11), P01-P10 (10)
# Data: paired-end (PE150), unstranded
# Read assignment: exon -> gene_id, one count per fragment
# Criteria retained from the provided Thalassia hemprichii script:
#   -p --countReadPairs -B -C -s 0 -t exon -g gene_id
# ============================================================

BASE="${BASE:-$HOME/03_SouthKorea_article}"
GTF="$BASE/00_genome/Zostera_marina.gtf"
BAM_DIR="$BASE/flower/04_STAR"
OUT_DIR="$BASE/flower/06_featureCounts"
COUNTS="$OUT_DIR/Zostera_marina_gene_counts.txt"
SUMMARY="$COUNTS.summary"
THREADS="${THREADS:-32}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"

err() { echo "ERROR: $*" >&2; exit 1; }

# 1. Dependencies and input checks
command -v featureCounts >/dev/null 2>&1 || err "featureCounts is not in PATH; activate a Subread environment."
command -v samtools >/dev/null 2>&1 || err "samtools is not in PATH."
command -v python3 >/dev/null 2>&1 || err "python3 is not in PATH."
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || err "THREADS must be a positive integer: $THREADS"
[[ -s "$GTF" ]] || err "GTF missing or empty: $GTF"

# Subread 2.x uses both -p and --countReadPairs to count fragments.
fc_help="$(featureCounts -h 2>&1 || true)"
if [[ "$fc_help" != *'--countReadPairs'* ]]; then
    err "Installed featureCounts lacks --countReadPairs. Please use Subread >= 2.0.2."
fi

# Check annotation: exon count and gene_id field on EVERY exon record
read -r EXONS NO_GENE_ID < <(
    awk -F '\t' '
    $0 !~ /^#/ && $3 == "exon" {
        n++
        if ($9 !~ /(^|[; \t])gene_id[ \t]+"[^"]+"/) bad++
    }
    END { print n+0, bad+0 }
    ' "$GTF"
)
(( EXONS > 0 )) || err "No exon records in $GTF"
(( NO_GENE_ID == 0 )) || err "$NO_GENE_ID exon records lack gene_id: $GTF"

mkdir -p "$OUT_DIR"

echo '============================================================'
echo "featureCounts started: $(date -Is)"
echo "Tool: $(command -v featureCounts)"
featureCounts -v 2>&1 || true
echo "GTF: $GTF"
echo "Annotated exon records: $EXONS"
echo "BAM dir: $BAM_DIR"
echo "Output: $OUT_DIR"
echo "Threads: $THREADS"
echo '============================================================'

# 2. Build BAM list in the exact A01...A11, P01...P10 sample order
SAMPLES=(A{01..11} P{01..10})
BAMS=()
for sample in "${SAMPLES[@]}"; do
    # STAR output prefix from the supplied 02_run_STAR_21.sh is "$BAM_DIR/$sample/"
    bam1="$BAM_DIR/$sample/Aligned.sortedByCoord.out.bam"
    # Also accept an older convention with a sample prefix in the output filename.
    bam2="$BAM_DIR/$sample/${sample}.Aligned.sortedByCoord.out.bam"
    if [[ -s "$bam1" ]]; then
        bam="$bam1"
    elif [[ -s "$bam2" ]]; then
        bam="$bam2"
    else
        err "Missing BAM for $sample; tried $bam1 and $bam2"
    fi
    samtools quickcheck -v "$bam" || err "BAM failed samtools quickcheck: $bam"
    BAMS+=("$bam")
done

(( ${#BAMS[@]} == 21 )) || err "Expected 21 valid BAMs; found ${#BAMS[@]}"
printf '%s\n' "${SAMPLES[@]}" > "$OUT_DIR/sample_order.txt"
printf '%s\n' "${BAMS[@]}" > "$OUT_DIR/bam_files.txt"

echo "Validated ${#BAMS[@]} paired-end BAM files:"
for k in "${!SAMPLES[@]}"; do
    printf '  %-4s %s\n' "${SAMPLES[k]}" "${BAMS[k]}"
done

# 3. Count paired-end fragments using the exact criteria in the provided template
# Default behavior: no multi-mapping (-M absent), no overlapping gene double count
# (-O absent); input STAR BAMs are coordinate sorted (featureCounts supports this).
echo "[$(date -Is)] Running featureCounts..."
featureCounts \
    -T "$THREADS" \
    -p \
    --countReadPairs \
    -B \
    -C \
    -s 0 \
    -t exon \
    -g gene_id \
    -a "$GTF" \
    -o "$COUNTS" \
    "${BAMS[@]}"

# 4. Verify outputs and make a clean DESeq2 matrix + assignment-QC reports
[[ -s "$COUNTS" ]] || err "Count table not produced: $COUNTS"
[[ -s "$SUMMARY" ]] || err "Assignment summary not produced: $SUMMARY"

PY_SUMMARY="$SCRIPT_DIR/02_summarize_featureCounts_Zostera_marina.py"
[[ -s "$PY_SUMMARY" ]] || err "Companion script missing: $PY_SUMMARY"
python3 "$PY_SUMMARY" --counts "$COUNTS" --summary "$SUMMARY" --outdir "$OUT_DIR"

echo '============================================================'
echo "featureCounts completed successfully: $(date -Is)"
echo "Full featureCounts table: $COUNTS"
echo "Assignment summary:       $SUMMARY"
echo "DESeq2 raw count matrix:  $OUT_DIR/Zostera_marina_counts_matrix.tsv"
echo "Sample metadata:          $OUT_DIR/sample_metadata.tsv"
echo "Sample assignment QC:     $OUT_DIR/featureCounts_assignment_QC.tsv"
echo "Group assignment QC:      $OUT_DIR/featureCounts_group_QC.tsv"
echo '============================================================'
