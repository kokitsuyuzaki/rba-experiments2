# GEDI Madrigal et al. 2024 (Nat Commun) — 第4ラウンド事前指定

記録 2026-12-28 22:00 UTC（自己mRNA得点の計算前。再現計算も未実施。原著の Source Data の TF 別 AUROC は閲覧済み）。
書誌: Madrigal A, Lu T, Soto LM, Najafabadi HS. A unified model for interpretable latent embedding of multi-sample,
multi-condition single-cell data. Nat Commun 15:6573 (2024). doi:10.1038/s41467-024-50963-0（Crossref で確認; プレプリント
bioRxiv 10.1101/2023.08.15.553327 と統合して 1 報）。PMC11298001, PMID 39097589。

## 0. 読んだ資料（順序 1）
- 本文（PMC XML）: Results「Modeling the manifold as a function of gene-level variables」の最終段落、Methods「Assessment of estimated TF activities」。
- Supplementary Information（MOESM1）: 補図 11 と凡例、SI 2.1.7「Genga dataset」、補表 1（Zenodo ファイル一覧）。
- Source Data（MOESM7.xlsx）: シート SuppFig11a（142 行）・SuppFig11b（152 行）。
  左表 = 閾値（LRT p ≤ 1, 0.1, …, 1e-10）ごとの手法別平均 AUROC、右表 = p ≤ 1e-5 の TF ごとの AUROC（10 手法）。
- コード: github.com/csglab/GEDI_manuscript（commit cbabd33, 2024-05-17）に **補図 11 / Genga のノートブックはない**。
  csglab/GEDI（vignettes）、gedi2・gedi2_manuscript のツリーにも Genga/CRISPR の名前のファイルはない。
  補表 1 の Zenodo 4 件にも Genga 関連ファイルの記載はない。→ 補図 11 専用のコード・著者出力（活性行列）は**未公開**。著者出力は Source Data の AUROC のみ。

## 1. 著者は自己mRNAを競争相手として比較済みか（順序 2）
- 補図 11 の比較対象は GEDI（hyperplane / hyperellipsoid）と decoupleR 8 手法（aucell, gsva, mlm, ora, ulm, viper, norm_wmean, norm_wsum）。
  自己mRNAは入っていない。
- PBMC・COVID-19 での「活性と TF mRNA の相関」（89 TF 中 74 TF, 補図 10）は単なる相関で、規則 2 により比較済みに数えない。→ 新規追加の対象。

## 2. 対象と原著の主張
- データ: Genga 2019 CRISPRi（GSE127202）の Holland 2020 再解析版（Zenodo 3564178/3564179; 5,281 細胞 × 12,781 遺伝子）。
  これは 03 の監査でローカルにある `/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/crispri/`（count / guide / batch 行列）と同じ記載の行列。
- 設計（本文 Methods + 補図 11 凡例）:
  - 2 つの技術バッチを分け、一方（学習側）で TF ごとの遺伝子シグネチャー（scran scoreMarkers、摂動細胞 vs 非摂動細胞の mean standardized Cohen's d）
    と主成分との関連（正規化発現の PCA 40 成分、各 TF の摂動有無を PC 得点で予測するロジスティック回帰 vs 切片のみ、尤度比検定）を求める。
  - もう一方（評価側）で各手法の活性を推定し、TF ごとに「その TF が摂動された細胞 vs 他の細胞」を AUROC で評価。バッチを入れ替えて繰り返す。
  - 補図 11a: 学習 = batch 1、評価 = batch 2。11b: 学習 = batch 2、評価 = batch 1。
  - 右パネル（TF 別）は p ≤ 1e-5 の TF（11a: 14 TF, 11b: 15 TF）。
- 主張（本文）: 主軸に沿った状態変化を伴う TF について、GEDI（hyperellipsoid）は 8 手法と比べ上位で、平均 AUROC 0.86。
  - Source Data の p ≤ 1e-5 の平均は hyperellipsoid 0.855（11a）/ 0.844（11b）。0.86 は 11a の 0.855 の丸めと読めるが、どの値かは**未確認**。
  - 全 TF（p ≤ 1）の平均は 0.658（11a）/ 0.655（11b）で、この集合では GEDI は 10 手法中下位（ulm 0.721/0.715 が最大）。
  - 0.86 は主成分関連 TF 群の値で、全 TF の評価とは分けて扱う。

## 3. 再現（順序 4）の手順
- R1 学習側の TF 選抜の再現:
  - 正規化 = scran/scuttle logNormCounts（学習バッチ内）。PCA は 40 成分。
  - PCA に使う遺伝子と中心化・尺度化は記載がない。次の順で試し、11a・11b の p ≤ 1e-5 の TF 集合（14 / 15 TF）が両方とも一致した最初の設定を採る:
    (i) 全遺伝子・中心化のみ, (ii) scran modelGeneVar 上位 2,000 HVG・中心化のみ, (iii) (ii) を尺度化,
    (iv) 全遺伝子・尺度化。一致しなければ最も近い設定を記録し、TF 集合は原著（Source Data の TF 名）を使う。
  - 摂動群 = その TF のいずれかの guide を持つ細胞（guide 併合）。対象 TF = 学習・評価の両バッチに摂動細胞がある TF。最小細胞数は不明（試行で記録）。
- R2 評価側の細胞と向きの確認:
  - 学習側で得たシグネチャー（mean.logFC.cohen）を重みとして decoupleR ulm（と wmean, mlm）を評価側の logNormCounts に適用する。
  - 原著の p ≤ 1e-5 の TF 別 AUROC と照合。陽性 = 評価バッチ内の当該 TF の guide を持つ細胞、陰性 = 評価バッチの他の全細胞、
    得点が高いほど摂動（シグネチャーは摂動 vs 非摂動の向き）。
  - 許容: TF ごとに |差| ≤ 0.02 を一致とし、一致率と相関を記録。decoupleR は 2.16.0（原著 2.8.0）なので完全一致は求めない。
  - 照合結果から、原著が向きを固定していたか（AUROC < 0.5 があり得るか）を判断する。

## 4. 主要比較（採点前に固定）
- **P1（主要）: 評価バッチでの TF 別 AUROC、GEDI hyperellipsoid（原著 Source Data の値）vs 自己mRNA、両方向別々**。
  - 単位 = 11a の 14 TF（評価 batch 2）、11b の 15 TF（評価 batch 1）。
  - 自己mRNA = 評価バッチの当該 TF 遺伝子の logNormCounts 値。低いほど摂動（CRISPRi）。陽性・陰性は R2 と同じ。
  - 差 = GEDI − 自己mRNA（正 = GEDI が良い）。各方向で平均差と TF 単位 bootstrap（B=2000, seed 20261228, group = TF）。
  - 両方向の統合（副次）: 29 組を TF でクラスタ化した bootstrap。
  - **出典研究は GSE127202 の 1 件のみ**。区間は同一研究内の TF 間ばらつき。
  - 分類: GEDI の値は原著の TF 別報告値（run_type = reported）、自己mRNA は同じ評価細胞（R2 で細胞と向きを確認）で計算（additional_condition）。
    R2 で細胞集合が確認できれば direct_partial_panel（GEDI 自体は再実行していないため full ではない）、確認できなければ aggregate_only に下げる。
- P1b（副次）: 同じ TF 集合で、原著の他の 9 手法（Source Data）− 自己mRNA。首位が変わるかを示す。
- **P2: 全 TF（p ≤ 1）の評価**。GEDI の TF 別値は公開されていない → 原著平均（0.658 / 0.655）と、再現した全 TF 集合での自己mRNA 平均を並べるだけ（aggregate_only、差・区間なし）。
  追加として再現した ulm（additional_condition / independent_reimpl）と自己mRNA の TF 別対応差を示す（GEDI の主張とは別の推定対象）。
- 閾値曲線（p ≤ 1 … 1e-10）に自己mRNA の平均を重ねる（図の元データ `results/plot_data/r4_gedi_threshold_curve.tsv`）。

## 5. 向き・欠測・ラベル
- 自己mRNA は「低いほど摂動」で固定。R2 で原著が向きを問わない（max(AUC, 1−AUC)）と判明した場合に限り、同じ規則の自己mRNA を感度分析として追加する。
- 自己遺伝子が 12,781 遺伝子にない TF は全手法から除外して件数を記録（ゼロで埋めない）。0 カウントは測定値。
- 予測行列はラベルなしで構築し、ラベル置換不変を検査。
- 補足: 原著のシグネチャーは学習バッチの摂動応答から作られ、TF 自身の遺伝子（CRISPRi で直接低下）を含みうる。各 TF のシグネチャーでの
  自己遺伝子の重みの順位を記録する（経路 B 相当: 同じ TF の別細胞の摂動応答に由来する重み。評価細胞は使わないので A・C ではない）。

## 6. 判定規則
- P1 の各方向で、平均差の 95% 区間が 0 を含まなければその側が上回った。両方向で同じ向きなら「GEDI が上回る / 自己mRNA が上回る」、
  向きが割れれば「混在」、区間が 0 を含めば「判定できない」。
- 原著の主要手法間の順位（GEDI が上位）が変わったか、と自己mRNA を含めた首位が変わったかを分けて書く。

## 7. 感度分析
- S1: 陰性を Scramble 細胞のみにする（自己mRNA と再現 ulm のみ。GEDI 値は原著の陰性定義のまま比較できないので差は作らない）。
- S2: 自己mRNA を 0 カウントの多さで層別（評価側の対照で検出率 < 10% の TF）して報告。

## 7b. 重複
- 03（同じ Zenodo 行列）、BITFAM（C020, 同じ行列と推定）、04（GEO 再構成）、01（PerturBase PRJNA524331）。細胞 ID の重なりを `results/tables/r4_gedi_sources.tsv` に記録。

## 変更 (post-hoc)
- 2026-12-28 22:36 UTC（自己mRNA・再現結果とも未閲覧）: R1 の PCA 設定の候補を差し替えた。最初の実行が BLAS の過剰スレッドで 1 時間以上終わらず停止したため、
  全遺伝子の厳密 PCA 2 種を外し、(i) scater::runPCA の既定（分散上位 500 遺伝子・中心化のみ）を模した設定、(ii) その学習バッチ内正規化版、
  (iii) HVG 2,000 中心化、(iv) HVG 2,000 尺度化、(v) 全遺伝子・中心化（irlba 近似）の 5 通りにした。どれも両パネルで完全一致はしなかった
  （(i)(ii) は原著集合 + 1 TF）。事前指定どおり主要比較は原著 Source Data の TF 集合を使い、閾値曲線にだけ (i) を使った（(ii) と同点、全データ正規化の記載に合う方）。
- 2026-12-28 23:30 UTC（自己mRNA未計算）: R2 の確認を decoupleR (R 2.16.0) の代わりに decoupler-py 2.1.1（ulm, mlm）で行った。R 版は共用機の負荷で
  1 時間以上終わらなかったため。同じシグネチャー・同じ評価細胞。R 版は 23:45 UTC に停止した（`02_eval_decoupler_STOPPED.txt`）。wmean の再現は行っていない。
- 2026-12-28 23:40 UTC（P1 の結果を閲覧後）: 感度分析「GSC を除く」を追加。理由: 再実装の ulm/mlm で原著値と 0.02 以上ずれたのは両方向とも GSC だけで、
  GSC の評価細胞（guide の割り当て）が原著と違う可能性があるため。主要比較は変えない。

