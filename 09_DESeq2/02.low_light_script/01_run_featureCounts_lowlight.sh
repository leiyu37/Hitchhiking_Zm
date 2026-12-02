#!/usr/bin/env bash
set -Eeuo pipefail

# ============================================================
# Zostera marina (South Korea) lowlight RNA-seq, n=32
# Gene-level featureCounts quantification from STAR BAM files
# Groups: LL25_01-10, LL60_01-10, HL150_01-12
# Data: paired-end (PE150), unstranded
# Read assignment: exon -> gene_id, one count per fragment
# Criteria retained from the provided Thalassia hemprichii script:
#   -p --countReadPairs -B -C -s 0 -t exon -g gene_id
# ============================================================

BASE="${BASE:-$HOME/03_SouthKorea_article}"
WORK="${WORK:-$BASE/lowlight}"
GTF="${GTF:-$BASE/00_genome/Zostera_marina.gtf}"
BAM_DIR="${BAM_DIR:-$WORK/06_STAR}"
OUT_DIR="${OUT_DIR:-$WORK/08_featureCounts}"
STAR_QC="${STAR_QC:-$WORK/07_STAR_QC/STAR_QC_summary.tsv}"
COUNTS="$OUT_DIR/Zostera_marina_gene_counts.txt"
SUMMARY="$COUNTS.summary"
THREADS="${THREADS:-32}"
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
PY_SUMMARY="$SCRIPT_DIR/02_summarize_featureCounts_lowlight.py"

err() { echo "ERROR: $*" >&2; exit 1; }

# 1. Dependencies and input checks
command -v featureCounts >/dev/null 2>&1 || err "featureCounts is not in PATH; activate a Subread environment."
command -v samtools >/dev/null 2>&1 || err "samtools is not in PATH."
command -v python3 >/dev/null 2>&1 || err "python3 is not in PATH."
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || err "THREADS must be a positive integer: $THREADS"
[[ -s "$GTF" ]] || err "GTF missing or empty: $GTF"
[[ -s "$PY_SUMMARY" ]] || err "Companion script missing: $PY_SUMMARY"
command -v flock >/dev/null 2>&1 || err "flock is not in PATH."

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
exec 9>"$OUT_DIR/.featureCounts.lock"
flock -n 9 || err "Another featureCounts job is using $OUT_DIR"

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

# 2. Build BAM list in the exact lowlight sample order
SAMPLES=(LL25_{01..10} LL60_{01..10} HL150_{01..12})
BAMS=()
for sample in "${SAMPLES[@]}"; do
    # STAR output prefix from the supplied 02_run_STAR_32_lowlight.sh is "$BAM_DIR/$sample/"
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
    [[ -f "$BAM_DIR/$sample/STAR_QC_OK" ]] || err "STAR completion marker missing: $sample"
    samtools quickcheck -v "$bam" || err "BAM failed samtools quickcheck: $bam"
    BAMS+=("$bam")
done

(( ${#BAMS[@]} == 32 )) || err "Expected 32 valid BAMs; found ${#BAMS[@]}"
printf '%s\n' "${SAMPLES[@]}" > "$OUT_DIR/sample_order.txt"
printf '%s\n' "${BAMS[@]}" > "$OUT_DIR/bam_files.txt"

echo "Validated ${#BAMS[@]} paired-end BAM files:"
for k in "${!SAMPLES[@]}"; do
    printf '  %-4s %s\n' "${SAMPLES[k]}" "${BAMS[k]}"
done

# 3. Count paired-end fragments using the exact criteria in the provided template
# Default behavior: no multi-mapping (-M absent), no overlapping gene double count
# (-O absent); input STAR BAMs are coordinate sorted (featureCounts supports this).
# Guard against stale or overwritten results. Move the old output directory
# to a backup before recounting, or specify a new OUT_DIR.
if [[ -e "$COUNTS" || -e "$SUMMARY" ]]; then
    err "Count output already exists; run the Python summary alone or use a new OUT_DIR."
fi
{
    date -Is
    featureCounts -v 2>&1 || true
    echo "GTF=$GTF"
    echo "BAM_DIR=$BAM_DIR"
    echo "THREADS=$THREADS"
    echo 'Options: -p --countReadPairs -B -C -s 0 -t exon -g gene_id'
    sha256sum "$GTF"
} > "$OUT_DIR/run_parameters.txt"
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

QC_ARGS=()
if [[ -s "$STAR_QC" ]]; then
    QC_ARGS=(--star-qc "$STAR_QC")
else
    echo "WARNING: STAR QC file missing; skipping optional STAR comparison: $STAR_QC" >&2
fi
python3 "$PY_SUMMARY" --counts "$COUNTS" --summary "$SUMMARY" --outdir "$OUT_DIR" "${QC_ARGS[@]}"
touch "$OUT_DIR/featureCounts_QC_OK"

echo '============================================================'
echo "featureCounts completed successfully: $(date -Is)"
echo "Full featureCounts table: $COUNTS"
echo "Assignment summary:       $SUMMARY"
echo "DESeq2 raw count matrix:  $OUT_DIR/Zostera_marina_counts_matrix.tsv"
echo "Sample metadata:          $OUT_DIR/sample_metadata.tsv"
echo "Sample assignment QC:     $OUT_DIR/featureCounts_assignment_QC.tsv"
echo "Group assignment QC:      $OUT_DIR/featureCounts_group_QC.tsv"
echo '============================================================'
