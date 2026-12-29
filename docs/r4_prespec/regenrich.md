# RegEnrich 事前指定（第4ラウンド, 自己mRNA基準線, 条件付き候補）

記録 2026-12-28 21:56 UTC（自己DE 項の順位は未計算。閲覧済み: 原著本文・Table 1・補足表 1/2、公開解析コード、RegEnrich パッケージのソース、
GEO series matrix のメタデータのみ）。

## 対象
- Tao W, Radstake TRDJ, Pandit A. RegEnrich gene regulator enrichment analysis reveals a key role of the ETS transcription factor family
  in interferon signaling. Commun Biol 2022;5:31, doi 10.1038/s42003-021-02991-5（Crossref で確認, PMC8752721）。
  プレプリント bioRxiv doi 10.1101/2021.01.24.428029 と統合して 1 報とする。
- 解析コード: GitHub paodan/RegEnrich_CustomCode（commit 5baa860, 2021-11-13）`6_evaluateOnGeneKnockDown_{GSE17172_ref17,GSE2350,GSE19114_secondBatch,GSE19114_thirdBatch,GSE51978}_v0.99.14.R`。
  RegEnrich v0.99.14（R 4.0.1）を使用。
- 主表: **Table 1**（9 遺伝子沈黙実験、4 GEO: GSE19114, GSE17172, GSE2350, GSE51978; RegEnrich FET/GSEA と ARACNE+VIPER の順位）。
  式 6: score = f(−log PE) + f(−log PD), f = min–max 正規化（候補の調節因子の範囲で）。PD は調節因子自身の差次的発現 p 値（limma, 両側）。
- 本文の主張: 「RegEnrich（FET, GSEA とも）が全データで VIPER を上回り、RegEnrich 内では GSEA が多くの場合 FET より良い」。

## 既比較・手法の分類
- RegEnrich は式 6 で**自己 DE（PD）をすでにスコアに含む複合手法**。標的のみを使う手法（VIPER など）とは別の群として記録する。
- 著者は自己 DE 項のみ・標的濃縮項のみを、同じ課題・指標で比較していない → **未比較**（already_compared ではない）。
  ただし自己 DE は手法の入力特徴なので、本候補の比較は「成分分解」（自己 DE 項 / 濃縮項 / 和）として行う。

## 原著の選択・失敗例・非 TF（コードと本文から確認済み）
- GSE17172 は FOXM1 と MYB の 2 対比を含むが、Table 1 は FOXM1 のみ。コードに `contrast = c(0, 1, 0) # NT vs Fox (******* This works ******* !!!!!!)`
  と NT vs MYB のコメントアウト行がある（MYB を評価対象から外した理由は本文に記載なし。著者の意図は推測しない）。
- 二重沈黙（STAT3+CEBPB, BTIC と SNB19）: 本文は「片方だけ沈黙に成功した」と解釈し、BTIC では STAT3、SNB19 では CEBPB を期待正解とした。
  BTIC の CEBPB 単独は「沈黙失敗」の偽陽性対照として含めた。これらの解釈は自己 mRNA の変化に基づく判断であり、本監査では
  沈黙を意図した遺伝子をすべて正解として個別に採点し、著者の期待正解に限った集計を別に示す。
- 非 TF 調節因子: CHAF1A（クロマチン集合因子）は RegEnrich 既定の調節因子リスト（TFs.rda: 1,712 行, 1,572 固有遺伝子名）に含まれるか確認して記録。
- ARACNE+VIPER 列の "–"（ARACNe がネットワークを作れず）と "n/a"（順位なし）は欠測として扱い、ゼロ・最下位で埋めない。

## 主要比較（採点前に固定）
- 単位: Table 1 の各実験 × 沈黙遺伝子。候補 = その実験で RegEnrich の順位表に載る調節因子（原著と同じ候補集合）。
- 3 変種: (i) 自己 DE 項のみ f(−log10 PD)、(ii) 濃縮項のみ f(−log10 PE)、(iii) 和（RegEnrich score）。COEN＋GSEA を主（著者が最良とした組合せ）、
  COEN＋FET を副。順位は降順、同点は平均順位。差 = rank(自己 DE のみ) − rank(和)（正 = 和が上位）、および rank(自己 DE のみ) − rank(濃縮のみ)。
- 独立な出典は 4 GEO（<5）→ 推測統計は付けず、実験別の順位を示す。
- 判定: 実験ごとに 3 変種の首位（最良順位）を記録。全実験で自己 DE のみ ≤ 和 → "baseline ahead"、全実験で和が上 → "method ahead"、それ以外 "mixed"。

## 実行可能性（採点前の見積もり）
- COEN（WGCNA TOM）の計算量は原著補足データ 1 の実測で、遺伝子数 ~9,000 なら約 15–45 分・約 12 GB、~20,000 なら約 3.4 時間・約 41 GB、
  ~25,000 なら約 6.5 時間・約 58 GB（1 コア）。
- 軽量に再計算できるのは HG-U95Av2 の 2 実験（GSE17172 FOXM1, GSE2350 BCL6; 約 9,000 遺伝子）。RegEnrich 1.0.1（bioconda, R 4.0; 原著の v0.99.14 に最も近い公開版）
  の新規 conda 環境 `rba2-regenrich` で、原著スクリプトと同じ前処理・設計・パラメータ（softPower, minMeanExpr=−20, maxSize=15000, GSEA nperm=10000, seed 1234）で実行する。
- GSE19114（Illumina, 約 2 万遺伝子以上; BTIC 44 試料と SNB19 12 試料の 2 ネットワーク）と GSE51978（GPL570, 約 2 万遺伝子）は、
  共用機の負荷（load ~40）を考え実行しない（上記の見積もり: 合計約 10–17 CPU 時間、各 40–60 GB）。これらは原著値の記録と、
  ネットワーク不要な自己 DE 項のみの順位（候補 = 既定調節因子リスト ∩ 測定遺伝子; 原著の候補集合の上位集合なので自己 DE に不利な近似）を示す。
- 環境作成または実行が失敗した場合は、上記の近似比較のみとし、分類を aggregate ではなく「部分パネル＋近似」として理由を記録する。

## 自己 DE 項（自己mRNA）の定義
- 原著コードどおりの前処理（GSE17172: MAS5 log2 → 試料ごとの scale()、記号の最初のプローブ; GSE2350: スクリプトどおり; GSE19114: 記号の最初のプローブ・scale なし）と
  limma の設計・対比で得た調節因子自身の p 値（両側）。向き: 原著が両側 p を使うので向きなし（direction=0）を主、感度分析で片側（低下側, t の小さい順）。
- 自己遺伝子が測定されない候補は除外（件数を記録）。予測行列は正解を使わずに作り、ラベル置換で不変であることを検査。

## 感度分析
1. 片側（低下側）の自己 DE。2. 著者の期待正解（二重沈黙で片方のみ, CEBPB-BTIC を除外）に限った集計。3. FET 版。

## 重複
- GSE17172 FOXM1: C015 VIPER, 07（DoRothEA B1）, C012 Trescher。GSE19114 SNB19 STAT3: C015（同じ 12 試料の部分）, C012（FOSL2 は別対比）。
  GSE2350 Ramos BCL6（GSM476221–28）: C015 の GSE45838 BCL6 とは別細胞・別実験。GSE51978 CHAF1A: 既存 8 報には見当たらない（確認範囲で）。

## 変更 (post-hoc)
記録 2026-12-28 22:40 UTC（以下はすべて結果を見た後の記録）。
1. 追加条件: 原著が Table 1 から外した GSE17172 の NT vs MYB を、同じネットワーク上で採点した（additional_condition, 主比較に含めない）。
2. RegEnrich の順位表で濃縮 p 値が NA の調節因子（GSEA で 9–27 件）は、原著の並べ方（arrange(desc(score)) で NA が最後）に合わせて最下位として順位を計算した。
3. 診断の追加: GSEA の濃縮項が置換 p の下限（nperm=10000 → −log10 p ≈ 4）に張り付く調節因子の数を記録した（FOXM1 131/1048, BCL6 105/1051）。
4. ネットワーク不要の近似比較（全 9 実験）で、自己 DE のみの順位が Table 1 の RegEnrich（GSEA）順位と 12 件中 8 件で一致した。これは結果を見た後の観察であり、
   一致の理由（濃縮項が多数の候補で飽和し、和の順位が自己 DE 項でほぼ決まる）は再計算できた 2 実験でのみ確認した。
5. 遺伝子数の実測: GSE19114 は原著の前処理で 37,804 遺伝子（ILMN_Gene）、GSE51978 は 23,347 遺伝子。原著補足データ 1 から COEN は前者で約 15–25 時間・100–124 GB、
   後者で約 3.4–6.5 時間・41–58 GB と見積もられ、事前指定どおり実行しなかった。U95 の 2 実験は実測で 7–10 分・最大 6.3 GB だった。
