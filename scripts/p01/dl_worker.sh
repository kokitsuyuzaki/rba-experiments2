#!/usr/bin/env bash
# Parallel-safe PerturBase downloader (mkdir lock per dataset); verifies Content-Length recorded in sizes.txt
cd /data/rba2/raw/p01/perturbase
declare -A SZ; while read -r d rest; do SZ[$d]=$(echo "$rest" | awk '{print $NF}'); done < sizes.txt
for d in $(tail -n +2 /data/rba2/src/p01_zhu/dataset/dataset_filtered.csv | cut -d, -f1); do
  mkdir "$d.lock" 2>/dev/null || continue
  mkdir -p "$d"; curl -sL --retry 5 -C - -o "$d/$d.raw.tar.gz" "http://www.perturbase.cn/static/$d/$d.raw.tar.gz"
  sz=$(stat -c %s "$d/$d.raw.tar.gz")
  if [ "$sz" = "${SZ[$d]}" ]; then sha256sum "$d/$d.raw.tar.gz" > "$d/sha256.txt"; touch "$d/DONE"; echo "$d ok $(date +%T)"; else echo "$d SIZE MISMATCH $sz ${SZ[$d]}"; fi
done
