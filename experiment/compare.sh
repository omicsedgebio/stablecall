#!/usr/bin/env bash
# One compare job (one genome x one region): label every PASS call of every run as
# stable (0) or flipped (1) under three comparisons, with rtg vcfeval (haplotype-aware):
#   repeat    - same molecules, other basecall model (hac <-> sup), same flowcell
#   reproduce - same basecall model, other flowcell of the same genome
#   truth     - against the GIAB v4.2.1 benchmark (correctness, for context)
# Usage: compare.sh SAMPLE REGION RID CALLDIR OUTDIR
set -euo pipefail
SAMPLE=$1 REGION=$2 RID=$3 IN=$4 OUT=$5
HERE=$(cd "$(dirname "$0")" && pwd)
CHROM=${REGION%%:*}
cfg() { python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print($1)"; }
mkdir -p work/cmp "$OUT"
[ -s work/ref/$CHROM.fa ] || { mkdir -p work/ref; curl -sSfL "$(cfg "config.REF_URL.format(chrom='$CHROM')")" | gunzip -c > work/ref/$CHROM.fa; }
[ -d work/ref/$CHROM.sdf ] || rtg format -o work/ref/$CHROM.sdf work/ref/$CHROM.fa >/dev/null
START=${REGION#*:}; START=${START%-*}; END=${REGION#*-}
printf '%s\t%d\t%d\n' "$CHROM" $((START-1)) "$END" > work/cmp/region.bed

TRUTH=$(cfg "config.GIAB + '/' + config.SAMPLES['$SAMPLE']['truth']")
BEDSUF=$(cfg "config.SAMPLES['$SAMPLE']['bed']")
bcftools view -r "$REGION" -Oz -o work/cmp/truth.vcf.gz "$TRUTH.vcf.gz" && tabix -f work/cmp/truth.vcf.gz
curl -sSfL "$TRUTH$BEDSUF" | awk -v c="$CHROM" '$1==c' > work/cmp/truth_all.bed
bedtools intersect -a work/cmp/truth_all.bed -b work/cmp/region.bed > work/cmp/truth.bed

FCS=($(cfg "' '.join(config.SAMPLES['$SAMPLE']['flowcells'])"))
for f in "$IN"/$SAMPLE.*.$RID.vcf.gz; do bcftools index -f -t "$f"; done

run_pair() {  # A (query) B (baseline) evalbed kind
  local A=$1 B=$2 E=$3 KIND=$4 TAG=$5
  local D=work/cmp/$TAG.$KIND
  rm -rf "$D"
  rtg vcfeval -b "$B" -c "$A" -t work/ref/$CHROM.sdf -e "$E" -o "$D" --threads "$(nproc)" >/dev/null
  python3 "$HERE/labels.py" --tp "$D/tp.vcf.gz" --fp "$D/fp.vcf.gz" --tag "$TAG" --kind "$KIND" >> "$OUT/$SAMPLE.$RID.labels.tsv"
}

echo -e "sample\tflowcell\tmodel\tchrom\tpos\tref\tkind\tflip" > "$OUT/$SAMPLE.$RID.labels.tsv"
for FC in "${FCS[@]}"; do
  for M in hac sup; do
    A=$IN/$SAMPLE.$FC.$M.$RID.vcf.gz; TAG=$SAMPLE.$FC.$M
    OM=$([ $M = hac ] && echo sup || echo hac)
    OFC=$([ "$FC" = "${FCS[0]}" ] && echo "${FCS[1]}" || echo "${FCS[0]}")
    bedtools intersect -a "$IN/$SAMPLE.$FC.$M.$RID.callable.bed" -b "$IN/$SAMPLE.$FC.$OM.$RID.callable.bed" > work/cmp/e1.bed
    run_pair "$A" "$IN/$SAMPLE.$FC.$OM.$RID.vcf.gz" work/cmp/e1.bed repeat "$TAG"
    bedtools intersect -a "$IN/$SAMPLE.$FC.$M.$RID.callable.bed" -b "$IN/$SAMPLE.$OFC.$M.$RID.callable.bed" > work/cmp/e2.bed
    run_pair "$A" "$IN/$SAMPLE.$OFC.$M.$RID.vcf.gz" work/cmp/e2.bed reproduce "$TAG"
    bedtools intersect -a "$IN/$SAMPLE.$FC.$M.$RID.callable.bed" -b work/cmp/truth.bed > work/cmp/e3.bed
    run_pair "$A" work/cmp/truth.vcf.gz work/cmp/e3.bed truth "$TAG"
  done
done
wc -l "$OUT/$SAMPLE.$RID.labels.tsv"
