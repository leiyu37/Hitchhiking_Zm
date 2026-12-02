#!/usr/bin/env bash
# Low-light Zostera marina RNA-seq: build STAR index (PE150)
# Run: THREADS=32 bash 01_build_STAR_index_lowlight.sh
set -Eeuo pipefail

BASE="${BASE:-$HOME/03_SouthKorea_article}"
ROOT="${ROOT:-$BASE/lowlight}"
GENOME="${GENOME:-$BASE/00_genome/hap1.main.SM.fa}"
GTF="${GTF:-$BASE/00_genome/Zostera_marina.gtf}"
INDEX="${INDEX:-$ROOT/05_STAR_index}"
THREADS="${THREADS:-32}"

fail() { echo "[ERROR] $*" >&2; exit 1; }
trap 'echo "[ERROR] Index building stopped at line $LINENO" >&2' ERR

for exe in STAR samtools awk sort comm sha256sum mktemp; do
    command -v "$exe" >/dev/null 2>&1 || fail "Missing $exe in PATH"
done
[[ -s "$GENOME" ]] || fail "Genome FASTA missing/empty: $GENOME"
[[ -s "$GTF" ]] || fail "GTF missing/empty: $GTF"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be positive integer"
mkdir -p "$INDEX"

# Confirm chromosome names from GTF exon records all occur in the FASTA.
tmpdir=$(mktemp -d "$INDEX/.refcheck.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT
awk '/^>/{gsub(/^>/,"",$1); print $1}' "$GENOME" | sort -u > "$tmpdir/fasta.chr"
awk -F '\t' '$0 !~ /^#/ && $3=="exon" {print $1}' "$GTF" | sort -u > "$tmpdir/gtf.chr"
comm -23 "$tmpdir/gtf.chr" "$tmpdir/fasta.chr" > "$tmpdir/missing.chr"
if [[ -s "$tmpdir/missing.chr" ]]; then
    cat "$tmpdir/missing.chr" >&2
    fail "GTF exon chromosome IDs absent from reference FASTA"
fi
awk -F '\t' '
  $0 !~ /^#/ && $3=="exon" {
    n++
    if ($9 !~ /gene_id[[:space:]]+"[^"]+"/ || $9 !~ /transcript_id[[:space:]]+"[^"]+"/) bad++
  }
  END {printf "GTF exon rows: %d; malformed gene_id/transcript_id: %d\n",n,bad;
       if(n==0 || bad>0) exit 1}
' "$GTF" || fail "Invalid GTF exon or identifiers"

required=(Genome SA SAindex genomeParameters.txt)
complete=true
for file in "${required[@]}"; do
    [[ -s "$INDEX/$file" ]] || complete=false
done
if [[ "$complete" == true ]]; then
    [[ -s "$INDEX/reference.sha256" ]] || fail "STAR index exists but reference.sha256 is absent; verify manually before reuse"
    sha256sum --status -c "$INDEX/reference.sha256" || fail "Reference FASTA/GTF changed since index was created"
    echo "[OK] Existing complete index matches FASTA/GTF: $INDEX"
    exit 0
fi

# Never overwrite an interrupted or older index silently.
if [[ -e "$INDEX/Genome" || -e "$INDEX/SA" || -e "$INDEX/SAindex" || -e "$INDEX/genomeParameters.txt" ]]; then
    fail "Partial index in $INDEX; inspect it, then remove/rename this directory before rebuilding"
fi

samtools faidx "$GENOME"
{
    echo "Date: $(date -Is)"
    echo "STAR: $(STAR --version)"
    echo "samtools: $(samtools --version | sed -n '1p')"
    echo "GENOME=$GENOME"
    echo "GTF=$GTF"
    echo "INDEX=$INDEX"
    echo "THREADS=$THREADS"
    echo 'sjdbOverhang=149'
    echo 'genomeSAindexNbases=13'
} > "$INDEX/index_provenance.txt"

printf '[%s] STAR index building: %s\n' "$(date -Is)" "$INDEX"
STAR --runMode genomeGenerate \
    --runThreadN "$THREADS" \
    --genomeDir "$INDEX" \
    --genomeFastaFiles "$GENOME" \
    --sjdbGTFfile "$GTF" \
    --sjdbOverhang 149 \
    --genomeSAindexNbases 13 \
    > "$INDEX/index_build.run.log" 2>&1

for file in "${required[@]}"; do
    [[ -s "$INDEX/$file" ]] || fail "STAR index output missing: $file"
done
sha256sum "$GENOME" "$GTF" > "$INDEX/reference.sha256"
echo "[OK] STAR index complete: $INDEX"
echo "[INFO] STAR index log: $INDEX/index_build.run.log"
