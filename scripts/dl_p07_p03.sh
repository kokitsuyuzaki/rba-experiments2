#!/usr/bin/env bash
# sequential partial downloads (Zenodo rate limit): 07 B1/B2/consensus, then 03 in_vitro data/output
PY=/data/conda/envs/rba2-dcp/bin/python; F=~/rba-experiments2/scripts/zip_partial_fixoffset.py
$PY $F https://zenodo.org/api/records/2646279/files/data.zip/content /data/rba2/raw/p07 'regulons_QC/B1_perturbations/(design/|results/|activities/|attribute_list|contrasts/)' 'regulons_QC/B2_perturbations/aggregated' 'regulons_QC/benchmark[123]_TFs' 'TF_target_sources/consensus/'
sleep 60
$PY $F https://zenodo.org/api/records/3564179/files/data.zip/content /data/rba2/raw/p03 'in_vitro_benchmark/' 'regulons/'
sleep 60
$PY $F https://zenodo.org/api/records/3564179/files/output.zip/content /data/rba2/raw/p03 'in_vitro_benchmark/'
