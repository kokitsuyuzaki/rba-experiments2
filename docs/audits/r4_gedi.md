# r4 GEDI Madrigal et al. 2024 (Nat Commun) 監査記録 — 自己mRNA比較（第4ラウンド）

作成 2026-12-28。事前指定 `docs/r4_prespec/gedi.md`（22:00 UTC, 自己mRNA計算前）。run_id `r4_gedi_v1`（`/data/rba2/runs/r4_gedi_v1/`）。

## 1. 資料と版
- 論文: Nat Commun 15:6573 (2024), doi:10.1038/s41467-024-50963-0（Crossref で題名・著者・誌名を確認。プレプリント 10.1101/2023.08.15.553327 と同一研究として扱う）。
  PMC11298001（efetch XML）。補足 MOESM1–7 を PMC OA S3 `PMC11298001.1` から取得 → `/data/rba2/raw/r4/gedi/supp/`。
- 対象: 補図 11（MOESM1 p.15）と本文 Results の 1 文（「…mean AUROC of 0.86…」）、Methods「Assessment of estimated TF activities」。
- Source Data（MOESM7.xlsx）: SuppFig11a・SuppFig11b シートに (左) 閾値ごとの手法別平均 AUROC、(右) p ≤ 1e-5 の TF ごとの AUROC（10 手法）。
- コード: github.com/csglab/GEDI_manuscript（cbabd33, 2024-05-17）に補図 11 / Genga のノートブックはない。csglab/GEDI、gedi2、gedi2_manuscript にもない。
  補表 1 の Zenodo 4 件にも Genga 関連ファイルの記載なし。→ **補図 11 専用のコード・活性行列は未公開**。著者出力は Source Data の AUROC のみ。
- データ: SI 2.1.7 に「Holland らの再解析版（Zenodo 3564178）を使用、QC 後 5,281 細胞・12,781 遺伝子」とある。
  03 の監査で取得済みの `/data/rba2/raw/p03/data_zenodo/in_vitro_benchmark/crispri/` と同じ行列（細胞数・遺伝子数一致）。
  batch_matrix の 1/2 = DE_TERA_1/2（2,558 / 2,723 細胞）。

## 2. 著者は自己mRNAを比較済みか
- 補図 11 の比較は GEDI 2 種と decoupleR 8 手法のみ。自己mRNAは入っていない。PBMC/COVID の活性–mRNA 相関（補図 10）は相関で、比較済みに数えない。→ 新規追加。

## 3. 再現（independent_reimpl）
- R1 学習側の TF 選抜（`scripts/r4/gedi/01_train_side.R`, env rba3-r: scran 1.34.0 / scuttle 1.16.0 を読み取りのみで使用）:
  - logNormCounts → PCA 40 成分 → TF ごとにロジスティック回帰（40 PC vs 切片のみ）の尤度比検定。評価側にも摂動細胞がある 48 TF が対象。
  - PCA の遺伝子選択は記載がないため 5 設定を試した。p ≤ 1e-5 の集合は**どの設定でも原著の TF をすべて含む**が、両パネルで完全一致した設定はない
    （分散上位 500 遺伝子の設定で 11a は + ZBTB33, 11b は + CREB3。他設定は 0–3 TF 余分）。主要比較は事前指定どおり原著 Source Data の TF 集合を使う。
- R2 評価側の細胞・向きの確認（`02b_eval_decoupler_py.py` → `03_repro.py _py`; decoupler-py 2.1.1。R 版 decoupleR 2.16.0 は負荷で停止）:
  - シグネチャー = 学習バッチで scoreMarkers（摂動 vs その他）の mean.logFC.cohen、全遺伝子を重み付き標的とした。評価バッチで ulm・mlm を実行。
  - 陽性 = 評価バッチで当該 TF の guide を持つ細胞、陰性 = 評価バッチの他の全細胞、得点が高いほど摂動。
  - 結果（`results/tables/r4_gedi_repro.tsv`）: TF 別 AUROC は 11a で 13/14 TF、11b で 14/15 TF が原著と ±0.02 以内（Pearson 0.97–0.99）。
    外れは両方向とも GSC だけ（再実装が 0.06–0.09 低い）。全 TF（p ≤ 1）の平均も ±0.02 以内（例: ulm 11a 0.705 vs 0.721）。
  - → 評価細胞・ラベル・向きの定義は確認できたとみなす。GSC の評価細胞（guide の扱い）は原著と違う可能性がある（未確認）。
  - 向き: ulm は全 TF で AUROC ≥ 0.5、mlm は 0.5 未満を含み、固定向きの平均（0.659）が原著（0.669）に近い。向き固定と判断し、自己mRNAも「低いほど摂動」のまま。
- 原著の本文値 0.86: Source Data の p ≤ 1e-5 の GEDI hyperellipsoid 平均は 0.855（11a）/ 0.844（11b）。0.86 は 11a の丸めと読めるが未確認。
- GEDI 自体は再実行していない（パッケージ未導入、補図 11 の設定（K, hyperellipsoid の指定, 事前行列の作り方）が未公開）。

## 4. 自己mRNA（additional_condition; `scripts/r4/gedi/04_own.py`）
- 定義: logNormCounts（データ全体）の TF 自身の遺伝子、評価バッチの細胞。低いほど摂動。予測行列はラベル置換で不変（検査済み）。
- 被覆: 50 TF 中 NR5A2 のみ非測定（12,781 遺伝子にない）。p ≤ 1e-5 の TF（14 / 15）は全て測定済み → 原著全体 = ペア共通 = 全手法共通。

### 主要比較 P1（GEDI hyperellipsoid − 自己mRNA, TF 単位 bootstrap B=2000, seed 20261228）
| パネル | 評価バッチ | TF 数 | GEDI | 自己mRNA | 差 [95% CI] | GEDI 勝ち / 自己勝ち |
|---|---|---|---|---|---|---|
| 11a（学習 1 → 評価 2） | 2 | 14 | 0.855 | 0.691 | +0.164 [0.119, 0.209] | 14 / 0 |
| 11b（学習 2 → 評価 1） | 1 | 15 | 0.844 | 0.707 | +0.136 [0.078, 0.193] | 13 / 2（NFE2L2, ZIC3） |
| 両方向（16 TF でクラスタ化） | — | 29 | 0.849 | 0.699 | +0.150 [0.101, 0.196] | 27 / 2 |

- GEDI hyperplane も同様（+0.161 / +0.130）。原著の 10 手法すべてが、この TF 集合で自己mRNAを上回る（最小は viper: 11a +0.100 [0.061, 0.137], 11b +0.073 [0.014, 0.128]）。
- 自己mRNAを加えても首位は変わらない（11a: mlm 0.858 ≈ GEDI 0.855、11b: mlm 0.845 ≈ GEDI 0.844。自己mRNAは最下位）。原著の手法間の順位はそのまま。
- 感度分析（`sensitivity.tsv`）: 陰性 = Scramble の自己mRNA でも差 +0.144 / +0.123（記述的）。対照での検出率 ≥ 0.10 の TF に限っても +0.157 / +0.129。
  GSC を除いても +0.157 [0.111, 0.205] / +0.135 [0.070, 0.194]。

### 全 TF（p ≤ 1）— 本文の 0.86 とは別の推定対象
- 原著の平均: GEDI hyperellipsoid 0.658（11a）/ 0.655（11b）。自己mRNAの平均（再現した評価 TF 47）: 0.641 / 0.642。
  GEDI の TF 別値が非公開なので aggregate_only（差・区間は作らない）。この集合では原著でも ulm（0.721 / 0.715）が首位で、GEDI は 10 手法中下位。
- 追加（GEDI ではない）: 再実装 ulm − 自己mRNA = +0.066 [0.031, 0.101]（11a）/ +0.057 [0.022, 0.093]（11b）、47 TF。mlm は +0.021 [−0.022, 0.064] / +0.018 [−0.025, 0.062]（判定できない）。
- 閾値曲線（`results/plot_data/r4_gedi_threshold_curve.tsv`）: 自己mRNAの平均は p ≤ 1 の 0.64 から p ≤ 1e-5 で 0.68–0.72 に上がるが、手法側の上昇（0.66 → 0.85）の方がずっと大きい。
  主成分に沿った状態変化を伴う TF ほど、標的遺伝子の応答が大きく、シグネチャーを使う手法が有利になる。

## 5. 判定
- **主要比較 P1: GEDI が上回る**（両方向とも 95% 区間が 0 を含まない）。原著の主張（主成分関連 TF で GEDI は上位、平均 ~0.86）は、自己mRNAを加えても維持される。
- 全 TF では GEDI の TF 別値がなく判定しない（aggregate_only）。数値上は GEDI 0.658 vs 自己mRNA 0.641 で差は小さい。

## 6. 解釈上の注意（経路）
- シグネチャーは**同じ TF の別バッチの摂動応答**（scoreMarkers の Cohen's d）から作る。経路 B（同種知識）に当たる設計で、評価細胞は使わない（A・C ではない）。
  ただし同じ実験（GSE127202）の同じ guide の別の技術反復なので、外部の GRN を使う通常の設定よりも評価課題に近い情報が入る。著者は外部 GRN の質の影響を除くための設計と説明している。
- シグネチャーには TF 自身の遺伝子が強い負の重みで入る（p ≤ 1e-5 の 29 組のうち 12 組で |d| の上位 10 遺伝子内、中央値 19 位; `self_gene_in_signature.tsv`）。
  したがって手法の得点は自己mRNAを一部含んだうえで、標的遺伝子の応答を足し合わせたものになる。
- 摂動ラベルは操作の記録であり、TF 活性の実測ではない。ここで測っているのは保持バッチでの摂動細胞の識別である。
- 出典研究は 1 件（GSE127202）。区間は同じ研究の中での TF 間のばらつきを表すだけである。

## 7. 重複（`results/tables/r4_gedi_sources.tsv`）
- 03・C020（BITFAM）と同じ行列。04（GEO 再構成）とは 5,281 細胞すべてが共通（04 の 1 guide 規則では 1,835 細胞が複数 guide）。
- 01（PerturBase PRJNA524331）とは batch 1 で 1,199 細胞、batch 2 で 1,264 細胞が共通（TF ラベルは全て一致）。
- 01・03・04・BITFAM・GEDI はすべて同じ CRISPRi 実験の別抽出・別対比で、独立な証拠ではない。

## 8. 未確認・限界
- 補図 11 のコード・GEDI の活性行列（非公開）。GSC の再現差の原因。原著の評価 TF 数（p ≤ 1 の集合の大きさ）。本文 0.86 の出どころ（11a の 0.855 の丸めか）。
- R1 の TF 集合は完全一致しなかった（各パネル 1 TF 余分）。PCA の詳細が記載されていないため。
- decoupleR R 版（2.16.0, 原著 2.8.0）の再現は負荷のため停止し、確認は decoupler-py 2.1.1（ulm, mlm）だけによる。wmean・viper 等は再現していない。

## 9. 表（README 断片）
- `results/tables/r4_gedi_selfmrna.tsv`: 第4ラウンド共通列。主要行 = 補図 11a/11b 右（p ≤ 1e-5）の GEDI hyperellipsoid（run_type reported, Source Data）vs 自己mRNA、
  direct_partial_panel。他 9 手法の行、両方向統合の行、全 TF（aggregate_only）の行、再実装 ulm/mlm vs 自己mRNA（independent_reimpl, 追加）の行を含む。
- `results/tables/r4_gedi_repro.tsv`: R1（TF 選抜, PCA 設定ごと）と R2（再実装 decoupler 手法の TF 別・平均 AUROC vs 原著）。
- `results/tables/r4_gedi_sources.tsv`: 重複表（パネル × TF 対比ごと 1 行; 01・04 との細胞の重なりを notes に）。
- `results/plot_data/r4_gedi_threshold_curve.tsv`: 閾値ごとの原著平均（GEDI 2 種・ulm・首位手法）と、再現 TF 集合での自己mRNA・再実装 ulm の平均。
