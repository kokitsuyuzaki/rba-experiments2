#!/usr/bin/env bash
# 01 per-dataset pipeline, parallel-safe: each dataset gets its own hard-linked TFact copy (filter.py rewrites dataset.csv).
# Usage: pipeline_parallel.sh   (start N copies; mkdir locks pick datasets)
RUN=/data/rba2/runs/r01_full_patched_v1; BASE=$RUN/home/TFact; PB=/data/rba2/raw/p01/perturbase; PY=/data/conda/envs/rba2-dcp/bin/python
mkdir -p $RUN/logs $RUN/selfexpr $RUN/per $RUN/locks
while read d typ; do
  [ -f $RUN/logs/$d.DONE ] && continue
  mkdir $RUN/locks/$d 2>/dev/null || continue
  while [ ! -f $PB/$d/DONE ]; do sleep 30; done
  H=$RUN/per/$d/home; mkdir -p $H; [ -d $H/TFact ] || cp -al $BASE $H/TFact
  rm -f $H/TFact/dataset/dataset.csv; cp $RUN/dataset_candidates_original.csv $H/TFact/dataset/dataset.csv   # private, writable copy
  rm -f $H/TFact/dataset/dataset_filtered.csv
  D=$H/TFact/dataset/$typ/$d; mkdir -p $D; rm -f $D/*.h5ad $D/perturb.csv
  tar xzf $PB/$d/$d.raw.tar.gz -C $D/
  ( cd $H/TFact/dataset && /usr/bin/time -v env HOME=$H $PY filter.py --type $typ --name $d ) > $RUN/logs/$d.filter.log 2>&1
  echo "$d filter exit=$? $(date +%T)" >> $RUN/logs/status.txt
  if [ -f $D/filtered.h5ad ]; then
    $PY ~/rba-experiments2/scripts/p01/selfexpr.py $D/filtered.h5ad $typ $d $RUN/selfexpr > $RUN/logs/$d.selfexpr.log 2>&1
    echo "$d selfexpr exit=$? $(date +%T)" >> $RUN/logs/status.txt
  fi
  rm -f $D/raw.h5ad
  touch $RUN/logs/$d.DONE
done < $RUN/order.txt
