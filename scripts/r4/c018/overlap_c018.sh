#!/usr/bin/env bash
# C018 overlap map: C018 evaluated cells vs paper 03 (Holland day7/day13 guide matrices) and paper 01 (Zhu k562_tfs_7 filtered.h5ad).
# Output: /data/rba2/runs/r4_c018_v1/overlap_cells.tsv.gz (+ printed crosstabs). Read-only on inputs.
set -euo pipefail
RUN=/data/rba2/runs/r4_c018_v1
TMP=$RUN/overlap_tmp; mkdir -p $TMP
nice -n 10 /data/conda/envs/rba2-r/bin/Rscript -e '
for (d in c("day7","day13")) { e <- new.env(); n <- load(sprintf("/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/perturbseq/%s/guide_matrix.RData", d), envir=e); m <- as.matrix(get(n[1], envir=e));
 gm <- data.frame(cell=rownames(m), guides=apply(m,1,function(v) paste(colnames(m)[v>0],collapse="+")));
 write.table(gm, sprintf("'$TMP'/p03_%s_guides.tsv", d), row.names=FALSE, quote=FALSE, sep="\t") }'
nice -n 10 /data/conda/envs/rba2-dcp/bin/python -I - <<EOF
import anndata as ad, pandas as pd, re
TMP="$TMP"
p01=ad.read_h5ad('/data/rba2/runs/r01_full_patched_v1/per/k562_tfs_7/home/TFact/dataset/Inhibition/k562_tfs_7/filtered.h5ad', backed='r')
p01c=pd.DataFrame({'cell':p01.obs_names,'gene':p01.obs['gene'].astype(str).values})
a=ad.read_h5ad('/data/rba2/raw/r4/c018/pertpy_figshare_34014608/Dixit_2016.h5ad', backed='r')
o=a.obs[['perturbation_name','guide']].copy(); o['exp']=o.index.str.split('_').str[1]; o['base']=[re.sub(r'(-\d+)+$','',c) for c in o.index]
pn=o.perturbation_name.astype(str)
o['set']='other'; o.loc[pn=='control','set']='control'; o.loc[pn.str.match(r'^([A-Z0-9]+)\+\1$'),'set']='double'; o.loc[pn.isin(['YY10+YY1']),'set']='yy1_double'
p03=pd.concat([pd.read_csv(f'{TMP}/p03_{d}_guides.tsv',sep='\t',keep_default_na=False).assign(day=d) for d in ['day7','day13']])
m=p03.set_index('cell').guides
o['in_p03']=o.base.isin(set(p03.cell)); o['in_p01']=o.base.isin(set(p01c.cell))
sel=o[o.set!='other'].copy()
sel['p03_guides']=[m.get(b,'NA') for b in sel.base]
print(pd.crosstab([sel.set, sel.exp],[sel.in_p03, sel.in_p01]))
c=sel[sel.in_p03]; g=c.p03_guides
cat=pd.Series('none',index=c.index); cat[g.str.contains('sg')]='has_TF_guide'; cat[(g!='')&~g.str.contains('sg')]='intergenic_only'
print(pd.crosstab(c.exp,cat))
sel.to_csv('$RUN/overlap_cells.tsv.gz',sep='\t')
EOF
