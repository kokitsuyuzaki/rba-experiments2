#!/usr/bin/env bash
# Fetch GEO-supplied raw count tables for the CelEsT benchmark studies (pre-specified file-name rule; no values inspected).
# Usage: celest_fetch_counts.sh <suppl.tsv: GSE \t filename>   Output: /data/rba2/raw/r4/nonhuman/celest_geo_counts/<GSE>/
set -uo pipefail
OUT=/data/rba2/raw/r4/nonhuman/celest_geo_counts
mkdir -p "$OUT"
LOG="$OUT/fetch_log.tsv"; : > "$LOG"
for g in $(cut -f1 "$1" | sort -u); do
  s=${g:0:${#g}-3}nnn; base="https://ftp.ncbi.nlm.nih.gov/geo/series/$s/$g/suppl"
  mkdir -p "$OUT/$g"
  combined=$(awk -F'\t' -v g="$g" '$1==g{print $2}' "$1" | grep -i 'count' | grep -viE 'norm|cpm|fpkm|rpkm|tpm|diff|deseq|chip|promoter|total|coEx' | grep -iE '\.(txt|tsv|csv|tab|xls|xlsx)(\.gz)?$')
  if [ -n "$combined" ]; then
    for f in $combined; do curl -s -o "$OUT/$g/$f" "$base/$f"; echo -e "$g\tcombined\t$f" >> "$LOG"; done
    continue
  fi
  if awk -F'\t' -v g="$g" '$1==g{print $2}' "$1" | grep -q 'RAW.tar'; then
    fl=$(curl -s "$base/filelist.txt")
    tarsize=$(echo "$fl" | awk -F'\t' '$2 ~ /RAW.tar/{print $4}')
    members=$(echo "$fl" | awk -F'\t' 'NR>1 && $1=="File"{print $2}' | grep -i 'count' | grep -viE 'fpkm|tpm|norm')
    if [ -n "$members" ] && [ "${tarsize:-0}" -lt 60000000 ]; then
      curl -s -o "$OUT/$g/${g}_RAW.tar" "$base/${g}_RAW.tar"
      tar -xf "$OUT/$g/${g}_RAW.tar" -C "$OUT/$g" $members && rm -f "$OUT/$g/${g}_RAW.tar"
      echo -e "$g\tper_sample\t$(echo $members | wc -w) files" >> "$LOG"; continue
    fi
    echo -e "$g\tnone\tRAW.tar without count members or too large (${tarsize:-NA} B)" >> "$LOG"; continue
  fi
  echo -e "$g\tnone\tno raw-count file by name rule" >> "$LOG"
done
