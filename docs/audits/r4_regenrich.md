# 第4ラウンド監査 RegEnrich: Tao et al. 2022 — 自己DE 項の分解

記録 2026-12-28。事前指定 `docs/r4_prespec/regenrich.md`（21:56 UTC, 採点前）と同ファイルの「変更 (post-hoc)」。

## 出典と版
- Tao W, Radstake TRDJ, Pandit A. Commun Biol 2022;5:31, doi 10.1038/s42003-021-02991-5（Crossref で確認, PMC8752721）。bioRxiv 10.1101/2021.01.24.428029 と統合。
- 本文・補足: PMC OA S3（`/data/rba2/raw/r4/regenrich/paper/`）。解析コード: GitHub paodan/RegEnrich_CustomCode commit 5baa860（2021-11-13）。
- RegEnrich: 原著は v0.99.14（R 4.0.1）。再計算は bioconda の RegEnrich 1.0.1（R 4.0.5）を新しい環境 `rba2-regenrich`（`envs/rba2-regenrich.yml`, lock あり）で使用。
  既定の調節因子は TFs.rda（1,712 行、固有遺伝子名 1,572）。
- コード `scripts/r4/regenrich/`、出力 `/data/rba2/runs/r4_regenrich_v1/`（DONE）。

## 確認したこと
- 式 6: score = f(−log PE) + f(−log PD)。PD は調節因子自身の limma p 値（両側）→ **RegEnrich はすでに自己発現を使う複合手法**。標的だけを使う手法（VIPER など）とは別の群に置く。
  自己 DE 項のみ・濃縮項のみの比較は原著にない → 未比較（成分分解として実施）。
- Table 1 は 4 GEO・9 実験（二重沈黙は 2 遺伝子を別々に順位づけ）。独立な単位は 4 つ（<5）のため推測統計なし。
- 原著の選択: GSE17172 は MYB の対比も含むが Table 1 は FOXM1 のみ。コードに `contrast = c(0, 1, 0) # NT vs Fox (******* This works ******* !!!!!!)` の記述がある（理由の記載なし。意図は推測しない）。
  二重沈黙は「片方だけ沈黙に成功」と事後に解釈され（BTIC は STAT3、SNB19 は CEBPB）、BTIC の CEBPB 単独は沈黙失敗の対照として入れられている。
  非 TF の調節因子: CHAF1A（クロマチン集合因子、既定リストに含まれる）。ARACNE+VIPER の "–"/"n/a" は欠測として扱った。

## 再現（再計算できたのは HG-U95Av2 の 2 実験）
- 原著スクリプトの前処理・設計・パラメータ・乱数 seed を写した（`regenrich_u95.R`; env 修正 = ローカルの GEO ファイルと RegEnrich 1.0.1）。
- GSE17172 FOXM1: FET 2、GSEA 1（原著 2, 1）。GSE2350 BCL6: FET 32、GSEA 11（原著 32, 11）→ **4 値とも完全一致**（`r4_regenrich_repro.tsv`）。実測 7–10 分、最大 6.3 GB。
- GSE19114（原著の前処理で 37,804 遺伝子; BTIC と SNB19 の 2 ネットワーク）と GSE51978（23,347 遺伝子）の COEN は、原著補足データ 1 の実測から
  それぞれ約 15–25 時間・100–124 GB、約 3.4–6.5 時間・41–58 GB と見積もられ、共用機の負荷を考え事前指定どおり実行しなかった。

## 結果 1: 同じ候補での 3 変種（再計算 2 実験, 主 = COEN+GSEA）
| 実験 | 候補数 | 和（RegEnrich）| 自己DE 項のみ | 濃縮項のみ |
|---|---|---|---|---|
| ST486 FOXM1（GSEA）| 1,048 | 1 | 1 | 35 |
| ST486 FOXM1（FET）| 787 | 2 | 1 | 11 |
| Ramos BCL6（GSEA）| 1,051 | 11 | 10 | 271 |
| Ramos BCL6（FET）| 774 | 32 | 10 | 85 |
| 追加: ST486 MYB（GSEA）| 1,048 | 835 | 855（片側 443）| 674 |
| 追加: ST486 MYB（FET）| 816 | 743 | 743（片側 386）| 581.5 |

- 判定（主: GSEA）: 2 実験とも自己DE 項のみが和と同順位か上位（FOXM1 引き分け、BCL6 10 vs 11）→ 事前規則で **baseline ahead**（2 実験だけの結果、9 実験全体の主張ではない）。
  濃縮項だけでは大きく順位が下がる（35 位, 271 位）。成功例での RegEnrich の順位は主に自己 DE 項によるもの。
- GSEA の濃縮項は置換 p の下限（nperm=10000）に張り付く調節因子が多く（FOXM1 131/1,048、BCL6 105/1,051）、和の順位を分ける力が弱い。
- 原著が外した MYB は 3 変種ともに失敗。原著の前処理（記号ごとに最初のプローブ）では MYB の自己 DE も低い（両側 855 位）。
  C015 の前処理（平均発現が最大のプローブ）では MYB の t は −12.6 で上位 3 位相当であり、プローブの選び方で自己 DE の結果が大きく変わる。

## 結果 2: ネットワークを使わない近似比較（全 9 実験 / 12 の正解）
自己DE 項（両側 limma p）を既定の調節因子 ∩ 測定遺伝子（1,074–1,513）の中で順位づけし、Table 1 の報告順位と並べた（候補集合が原著より大きいので自己 DE に不利な近似）。
- 自己DE のみ vs RegEnrich-GSEA（報告値）: BTIC STAT3 1 vs 1、FOXM1 1 vs 1、SNB19 STAT3 5 vs 5、Ramos BCL6 10 vs 11、SNB19 CEBPB 24 vs 24、
  BTIC 二重 STAT3 1 vs 1 / CEBPB 323 vs 957、SNB19 二重 STAT3 34 vs 38 / CEBPB 11 vs 11、CHAF1A 5 日目 15 vs 15 / 10 日目 46 vs 46、BTIC CEBPB 1,410 vs 793。
  12 件中 8 件が同じ順位。自己 DE の方が上位 3 件、下位 1 件（沈黙失敗の対照 BTIC CEBPB。logFC +0.015 で自己 mRNA が下がっていない）。
- ARACNE+VIPER（Table 1）が順位を出せた 2 件では、自己 DE がどちらも上位（BTIC STAT3 1 vs 7、二重 STAT3 1 vs 6）。公開 regulon の VIPER（補足表 2）は全件で自己 DE より下位。
- 原著の主張「RegEnrich が VIPER を上回る」は、RegEnrich が自己 DE を入れているのに対し VIPER は入れていないことで大部分が説明できる。

## 分類
- Table 1: **direct_partial_panel**。3 変種の厳密な比較は 2/9 実験（patched_official_rerun, 原著値を完全再現）。残りの 7 実験は報告値＋自己DE（近似候補集合）。
- 手法の群: 「自己発現をすでに使う複合手法」（標的のみの手法とは別に集計する）。

## 限界・未確認
- 近似比較の候補集合は、原著の順位表（ネットワーク内の調節因子）ではない。順位が一致する件数が多いことは観察であり、濃縮項が飽和しているという説明は再計算した 2 実験でしか確かめていない。
- RegEnrich 1.0.1 と 0.99.14 の違いが他のデータで結果に効くかは未確認（U95 の 2 実験は完全一致）。
- GSE51978 の記号処理は原著どおり "/" で分割している（"A /// B" は "A " になり末尾に空白が残る）。結果への影響は未確認。
- 摂動の識別を測っている。生理的な TF 活性に一般化しない。

## 重複
- GSE17172 FOXM1: C015、07 B1、C012。GSE19114 SNB19 STAT3（GSM473827–29 vs 24–26）: C015 の感度分析の設計 (a) と同じ試料。C012 は GSE19114 FOSL2（別対比）。
- GSE2350 Ramos BCL6（GSM476221–28）: C015 の GSE45838 とは別の細胞・実験。GSE51978 CHAF1A: 確認した範囲では既存 8 報になし。

## README 用断片（新規表）
- `r4_regenrich_selfmrna.tsv`: RegEnrich。(a) 再計算した 2 実験（＋追加の MYB）で method = 和（式 6）または濃縮項のみ、own = 自己DE 項のみ。いずれも同じ候補集合。
  (b) 全 12 の正解で method = Table 1 / 補足表 2 の報告順位、own = 既定の調節因子の中での自己DE 順位（近似）。diff = own − method（正 = 手法が上位）。
- `r4_regenrich_repro.tsv`: Table 1 の FOXM1/BCL6 の順位の原著値 vs 再計算値。
- `r4_regenrich_sources.tsv`: 4 GEO の試料・対照・対比。
- `results/plot_data/r4_regenrich_variants.tsv`: 3 変種の順位・候補数・診断（濃縮 p が NA の件数・下限に張り付いた件数）。
