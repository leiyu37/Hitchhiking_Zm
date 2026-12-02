#!/usr/bin/env bash
set -Eeuo pipefail

BASE="$HOME/03_SouthKorea_article"
GENOME="$BASE/00_genome/hap1.main.SM.fa"
GTF="$BASE/00_genome/Zostera_marina.gtf"
INDEX="$BASE/flower/03_STAR_index"
THREADS="${THREADS:-32}"

for exe in STAR samtools python3; do
  command -v "$exe" >/dev/null 2>&1 || { echo "ERROR: $exe not in PATH" >&2; exit 1; }
done
[[ -s "$GENOME" && -s "$GTF" ]] || { echo 'ERROR: genome or GTF missing/empty' >&2; exit 1; }
mkdir -p "$INDEX"

# Verify all GTF exon chromosome names exist in the reference FASTA.
tmpdir=$(mktemp -d "$INDEX/.refcheck.XXXXXX")
trap 'rm -rf "$tmpdir"' EXIT
awk '/^>/{sub(/^>/, "", $1); print $1}' "$GENOME" | sort -u > "$tmpdir/ref.chr"
awk -F '\t' '$0 !~ /^#/ && $3=="exon" {print $1}' "$GTF" | sort -u > "$tmpdir/gtf.chr"
comm -23 "$tmpdir/gtf.chr" "$tmpdir/ref.chr" > "$tmpdir/missing.chr"
if [[ -s "$tmpdir/missing.chr" ]]; then
  echo 'ERROR: chromosomes referenced by GTF exons but absent from FASTA:' >&2
  cat "$tmpdir/missing.chr" >&2
  exit 1
fi
awk -F '\t' '
  $0 !~ /^#/ && $3=="exon" {
    n++;
    if ($9 !~ /gene_id[[:space:]]+"[^"]+"/ || $9 !~ /transcript_id[[:space:]]+"[^"]+"/) bad++
  }
  END {printf "GTF exon lines: %d; malformed IDs: %d\n",n,bad;
       if(n==0 || bad>0) exit 1}
' "$GTF"

if [[ -s "$INDEX/Genome" && -s "$INDEX/SA" && -s "$INDEX/SAindex" && -s "$INDEX/genomeParameters.txt" ]]; then
  echo "Index already appears complete: $INDEX"
  echo 'Verify reference/index provenance before reusing an existing index.'
  exit 0
fi
if [[ -e "$INDEX/Genome" || -e "$INDEX/SA" || -e "$INDEX/genomeParameters.txt" ]]; then
  echo "ERROR: partial STAR index exists at $INDEX; inspect/backup it before a clean rebuild" >&2
  exit 1
fi

samtools faidx "$GENOME"
printf 'STAR: '; STAR --version
printf 'samtools: '; samtools --version | sed -n '1p'
{
  echo "GENOME=$GENOME"
  echo "GTF=$GTF"
  echo 'sjdbOverhang=149'
  echo 'genomeSAindexNbases=13'
  echo "THREADS=$THREADS"
  date -Is
  sha256sum "$GENOME" "$GTF"
} > "$INDEX/index_provenance.txt"

STAR --runMode genomeGenerate \
     --runThreadN "$THREADS" \
     --genomeDir "$INDEX" \
     --genomeFastaFiles "$GENOME" \
     --sjdbGTFfile "$GTF" \
     --sjdbOverhang 149 \
     --genomeSAindexNbases 13 \
     > "$INDEX/index_build.run.log" 2>&1

for required in Genome SA SAindex genomeParameters.txt; do
  [[ -s "$INDEX/$required" ]] || { echo "ERROR: missing index file $required" >&2; exit 1; }
done
echo "SUCCESS: STAR index built in $INDEX"
echo "Build log: $INDEX/index_build.run.log"
