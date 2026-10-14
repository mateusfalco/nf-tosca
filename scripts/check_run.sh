#!/usr/bin/env bash
# check_run.sh <results_dir>
#
# Prints a compact, deterministic signature of a TOSCA run so two runs (e.g.
# a new server vs. a reference) can be compared. Run it on both and diff the
# output -- the numbers should match, and `PASS variant positions (md5)`
# should be identical for the same sample + params.
#
# Needs bcftools on PATH (any 1.x). Uses only the published outputs.
set -euo pipefail

OUT="${1:?usage: check_run.sh <results_dir>}"
[ -d "$OUT" ] || { echo "no such dir: $OUT" >&2; exit 1; }

bt() { command -v bcftools >/dev/null && bcftools "$@"; }

echo "=== TOSCA run signature: $OUT ==="

# --- calls (pre-mask) -------------------------------------------------------
RAW=$(find "$OUT" -path '*03_mutect2_calls*' -name '*.vcf.gz' | head -1)
if [ -n "${RAW:-}" ]; then
  echo "[03 raw Mutect2]        total=$(bt view -H "$RAW" | wc -l)"
fi

# --- filtered (pre-mask) ---------------------------------------------------
FILT=$(find "$OUT" -path '*05_filtered_vcfs*' -name '*.vcf.gz' | head -1)
if [ -n "${FILT:-}" ]; then
  echo "[05 FilterMutectCalls]  total=$(bt view -H "$FILT" | wc -l)  PASS=$(bt view -H -f PASS "$FILT" | wc -l)"
fi

# --- masked (goes to VEP) -------------------------------------------------
MASK=$(find "$OUT" -path '*05b_masked_vcfs*' -name '*.vcf.gz' | head -1)
if [ -n "${MASK:-}" ]; then
  echo "[05b masked]            total=$(bt view -H "$MASK" | wc -l)  PASS=$(bt view -H -f PASS "$MASK" | wc -l)"
  echo "    PASS variant positions (md5): $(bt query -f '%CHROM\t%POS\t%REF\t%ALT\n' -i 'FILTER="PASS"' "$MASK" | LC_ALL=C sort | md5sum | cut -d' ' -f1)"
  echo "    TOSCA_TIER histogram:"
  bt view -H "$MASK" | grep -oE 'TOSCA_TIER=[a-z_]+' | LC_ALL=C sort | uniq -c | sed 's/^/      /'
fi

# --- MAF -----------------------------------------------------------------
MAF=$(find "$OUT" -path '*07_maf_annotated*' -name '*.maf' | head -1)
if [ -n "${MAF:-}" ]; then
  N=$(grep -vc '^#' "$MAF" || true)
  echo "[07 MAF]                rows=$((N-1))   file=$(basename "$MAF")"
  echo "    Variant_Classification histogram:"
  awk -F'\t' 'NR==2{for(i=1;i<=NF;i++) if($i=="Variant_Classification") c=i}
              NR>2 && c {print $c}' "$MAF" | LC_ALL=C sort | uniq -c | sed 's/^/      /'
  echo "    FILTER histogram:"
  awk -F'\t' 'NR==2{for(i=1;i<=NF;i++) if($i=="FILTER") c=i}
              NR>2 && c {print ($c==""?"(empty)":$c)}' "$MAF" \
    | awk '{print ($0 ~ /;/ ? "multi-reason" : $0)}' | LC_ALL=C sort | uniq -c | sort -rn | head | sed 's/^/      /'
  echo "    key-column md5 (Chrom/Start/Ref/Alt2/VarClass/FILTER, sorted):"
  awk -F'\t' 'NR==2{for(i=1;i<=NF;i++) h[$i]=i}
              NR>2 {print $h["Chromosome"]"\t"$h["Start_Position"]"\t"$h["Reference_Allele"]"\t"$h["Tumor_Seq_Allele2"]"\t"$h["Variant_Classification"]"\t"$h["FILTER"]}' "$MAF" \
    | LC_ALL=C sort | md5sum | cut -d' ' -f1 | sed 's/^/      /'
fi

echo "=== end signature ==="
