#!/usr/bin/env bash
# 01 per-dataset pipeline: extract -> patched filter.py (sequential) -> lean ULM/self-expression analysis
RUN=/data/rba2/runs/r01_full_patched_v1; T=$RUN/home/TFact; PB=/data/rba2/raw/p01/perturbase; PY=/data/conda/envs/rba2-dcp/bin/python
mkdir -p $RUN/logs $RUN/selfexpr
tail -n +2 /data/rba2/src/p01_zhu/dataset/dataset_filtered.csv | python3 -c "
import csv,sys
for r in csv.reader(sys.stdin): print(r[0], r[4])" > $RUN/order.txt
while read d typ; do
  [ -f $RUN/logs/$d.DONE ] && continue
  while [ ! -f $PB/$d/DONE ]; do sleep 30; done
  mkdir -p $T/dataset/$typ/$d
  [ -f $T/dataset/$typ/$d/raw.h5ad ] || tar xzf $PB/$d/$d.raw.tar.gz -C $T/dataset/$typ/$d/
  ( cd $T/dataset && /usr/bin/time -v env HOME=$RUN/home $PY filter.py --type $typ --name $d ) > $RUN/logs/$d.filter.log 2>&1
  echo "$d filter exit=$?" >> $RUN/logs/status.txt
  if [ -f $T/dataset/$typ/$d/filtered.h5ad ]; then
    $PY ~/rba-experiments2/scripts/p01/selfexpr.py $T/dataset/$typ/$d/filtered.h5ad $typ $d $RUN/selfexpr > $RUN/logs/$d.selfexpr.log 2>&1
    echo "$d selfexpr exit=$?" >> $RUN/logs/status.txt
  fi
  rm -f $T/dataset/$typ/$d/raw.h5ad
  touch $RUN/logs/$d.DONE
done < $RUN/order.txt
echo ALLDONE >> $RUN/logs/status.txt
