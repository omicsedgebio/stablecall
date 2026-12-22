#!/usr/bin/env bash
# One call job: region BAM from ONT open data -> Clair3 -> per-call features + callable bed.
# Usage: call.sh SAMPLE FLOWCELL MODEL REGION RID OUTDIR
set -euo pipefail
SAMPLE=$1 FC=$2 MODEL=$3 REGION=$4 RID=$5 OUT=$6
HERE=$(cd "$(dirname "$0")" && pwd)
CHROM=${REGION%%:*}
ONT=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.ONT)")
CMODEL=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.BASECALLS['$MODEL'])")
IMAGE=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.CLAIR3_IMAGE)")
REFURL=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.REF_URL.format(chrom='$CHROM'))")
MURL=$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.CLAIR3_MODEL_URL.format(model='$CMODEL'))")
W=work/$SAMPLE.$FC.$MODEL.$RID; mkdir -p "$W" "$OUT"
TAG=$SAMPLE.$FC.$MODEL.$RID

[ -s work/ref/$CHROM.fa ] || { mkdir -p work/ref; curl -sSfL "$REFURL" | gunzip -c > work/ref/$CHROM.fa; samtools faidx work/ref/$CHROM.fa; }
[ -d work/models/$CMODEL ] || { mkdir -p work/models; curl -sSfL "$MURL" | tar -xz -C work/models; }

# Region fetch by HTTP range; run inside $W so the cached remote index cannot be confused between files.
(cd "$W" && samtools view -b -F 0x900 -o region.bam "$ONT/$MODEL/$SAMPLE/$FC/calls.sorted.bam" "$REGION" && samtools index region.bam)
echo "$TAG reads: $(samtools view -c "$W/region.bam")"

START=${REGION#*:}; START=${START%-*}; END=${REGION#*-}
printf '%s\t%d\t%d\n' "$CHROM" $((START-1)) "$END" > "$W/region.bed"
docker run --rm -v "$PWD/work:/work" "$IMAGE" /opt/bin/run_clair3.sh \
  --bam_fn=/work/$SAMPLE.$FC.$MODEL.$RID/region.bam --ref_fn=/work/ref/$CHROM.fa \
  --threads="$(nproc)" --platform=ont --model_path=/work/models/$CMODEL \
  --bed_fn=/work/$SAMPLE.$FC.$MODEL.$RID/region.bed --output=/work/$SAMPLE.$FC.$MODEL.$RID/clair3 >/dev/null 2>"$W/clair3.log" \
  || { tail -50 "$W/clair3.log"; exit 1; }

cp "$W/clair3/merge_output.vcf.gz" "$OUT/$TAG.vcf.gz"
samtools depth -a -r "$REGION" "$W/region.bam" | awk -v m="$(python3 -c "import sys; sys.path.insert(0,'$HERE'); import config; print(config.MIN_DEPTH)")" \
  '$3>=m{print $1"\t"$2-1"\t"$2}' | python3 "$HERE/merge_bed.py" > "$OUT/$TAG.callable.bed"
python3 "$HERE/extract_features.py" --vcf "$OUT/$TAG.vcf.gz" --bam "$W/region.bam" --ref work/ref/$CHROM.fa \
  --out "$OUT/$TAG.features.tsv" --sample "$SAMPLE" --flowcell "$FC" --model "$MODEL"
