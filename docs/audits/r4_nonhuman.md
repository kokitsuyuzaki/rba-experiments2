# 第4ラウンド 監査ノート: nonhuman（非ヒト 3 報、別集計）

記録 2026-12-28。事前指定は `docs/r4_prespec/nonhuman.md`（21:51 UTC、追記 22:00 UTC、変更欄 22:52 UTC）。
集計は初回 6 報・他の第4ラウンド候補と分け、「非ヒト」として別に示す。05 とは無関係。
測っているのは既知摂動の識別で、生理的な TF 活性の推定性能ではない。

## 0. 要約

| 副ID | 論文・図 | 既比較 | 分類 | 再現 | 自己mRNA vs 推奨手法 | 判定（主要比較）|
|---|---|---|---|---|---|---|
| mabrent | Ma & Brent 2021, Fig. 2A（酵母） | いいえ（TF mRNA は第3指標の参照、入力から除外） | direct_full（著者出力の再集計） | 補助ファイルは README 期待値と完全一致。Fig.2A 文中値とは ChIP-PC 一致、ChIP-CC と DE-PC は 1.5–2 pt ずれ | DE-PC median rank percentile: TFKO 評価 91 vs 自己 100（差 −9）、ZEV 評価 98 vs 100（差 −2）。direction: 0.68 vs 0.98、0.84 vs 1.00 | ベースライン優位（両評価データ。出典研究は各1で推測統計なし）。原著4ネットワークすべてで同じ |
| celest | Perez 2024, Fig. 1f（線虫） | いいえ（補図8は検証条件での記述的相関のみ） | not_recoverable（直接比較） | 不能（DE 行列未公開、生リード再処理は不実施） | 追加条件（GEO 投稿カウント、31 実験/25 GSE）: mlm AUROC 0.701 vs 自己 0.760、差 −0.059 [−0.230, 0.123] | 判定できない（追加条件、分母外）|
| hollandmouse | Holland et al. 2020 BBA-GRM, Fig. 3（マウス） | 未確認（本文未入手） | not_recoverable | 著者図データから 0.711 を読み取り（再計算ではない）| なし | 復元不能 |

## 1. nonhuman_mabrent（Ma CZ & Brent MR 2021, Bioinformatics, doi 10.1093/bioinformatics/btaa947）

### 資料と版
- 本文: Europe PMC PMC8189679（全文 XML）。補足 PDF は未取得。
- コード・著者出力: GitHub BrentLab/TFA-evaluation commit ca1795c（2020-12-15）。`Paper_Inputs/` に Fig.2A 用の 50-TF × 180 試料の TFA（補助ファイル S5, S6, S11, S12, S17, S18, S23, S24）と TF・試料ラベル、`NetworkConstruction/input/` に手法の入力発現行列（Kemmeren 2014 欠失、Hackett 2020 ZEV 15 分、log2FC、WT 列 = 0）。
- 本文記載の Zenodo 10.5281/zenodo.4050573（最新 4323566）は HTTP 403（アクセス制限）で照合できず。GitHub 版と同一かは未確認。
- 取得先: `/data/rba2/raw/r4/nonhuman/mabrent_github/`。実行: `/data/rba2/runs/r4_nonhuman_v1/mabrent/`。

### 確認したこと
- 原著の評価（Fig.1A, §2.2, Methods）: ネットワーク CS を一方のデータで学習し、他方のデータで TFA を再推定。評価データの摂動キーと **TF 自身の mRNA は第2フィットに使わない（入力から除外）**。指標は (1) direction（摂動試料の TFA が WT 参照より KO で低い／ZEV で高い割合）、(2) median rank percentile（log2(TFA+1e-4) を TF ごとに 180 試料で z 化、各摂動試料で 50 TF 中の順位）、(3) TFA と TF mRNA の正相関の割合。2 方向の平均を報告。
- 自己mRNAとの比較: なし。TF mRNA は第3指標の「部分的な正解」として使われるのみ。→ 新規追加として扱う。
- 欠失株の自己遺伝子: マイクロアレイ log2FC として**測定値が存在**（欠測・ゼロではない）。TFKO 評価 200 単位で中央値 −2.28、平均 −2.17、最大 +0.069（YFL052W）。NaN は 0 件、除外候補 0。原著は TF 遺伝子を入力から除いており、欠失株の自己遺伝子の扱いは「評価に使わない」で一貫。
- 自己値は著者配布の `S*_TF_mRNA_in_*.csv`（第3指標用）と完全一致（最大差 0）。

### 再現（`results/tables/r4_nonhuman_mabrent_repro.tsv`）
- 補助ファイル S5（ChIP-CC, TFKO→ZEV）: median 86.0、direction 0.66 — README の期待出力と完全一致。
- Fig.2A 文中値（2方向平均）: ChIP-CC median 76.5 → 再集計 78.5（許容外）、ChIP-CC direction 0.66 → 0.66（一致）、ChIP-PC median 92 → 91.5（許容内）、DE-PC median 96 → 94.5（許容外）。補助ファイルが図と別の乱数初期化・停止規則の出力である可能性があるが**未確認**（Zenodo 照合不可）。

### 自己mRNAの結果（`results/tables/r4_nonhuman_mabrent_selfmrna.tsv`、TF 別 `results/plot_data/r4_nonhuman_mabrent_per_tf.tsv`）
自己mRNA = 同じ入力行列の当該 TF 遺伝子の log2FC を 180 試料で z 化し、同じ 50 TF 内・同じ向き・同じ percentileofscore で順位。ラベル置換で予測行列が不変なことを確認。

| ネットワーク | 評価データ | 手法 median | 自己 median | 差 | 手法 direction | 自己 direction | TF 別 手法>自己 / 同 / 自己>手法 |
|---|---|---|---|---|---|---|---|
| DE-PC（推奨）| TFKO（S18）| 91 | 100 | −9 | 0.68 | 0.98 | 1 / 12 / 37 |
| DE-PC（推奨）| ZEV（S17）| 98 | 100 | −2 | 0.84 | 1.00 | 0 / 23 / 27 |
| ChIP-PC | TFKO / ZEV | 97 / 86 | 100 / 100 | −3 / −14 | 0.74 / 0.78 | 1.00 / 1.00 | |
| ChIP-CC | TFKO / ZEV | 71 / 86 | 100 / 100 | −29 / −14 | 0.66 / 0.66 | 1.00 / 1.00 | |
| PWM-PC | TFKO / ZEV | 66 / 78 | 100 / 100 | −34 / −22 | 0.66 / 0.72 | 1.00 / 1.00 | |

- 2方向平均（Fig.2A の形式）: DE-PC 94.5 vs 100（差 −5.5）、direction 0.76 vs 0.99。
- 自己mRNAが 50 TF 中 1 位でなかった単位は 400 中 3（S18 の YFL052W: log2FC +0.07、YKR034W、S24 の YJL089W）。direction で外れたのは S18 の YFL052W のみ。
- 感度分析: z 化なしの生 log2FC でも全組で median 100。全 179 TF 候補で順位づけても median 100（TFKO で 1 位の割合 0.961、ZEV 1.000）。
- 判定（事前規則）: 両評価データで自己mRNA ≥ DE-PC → **ベースライン優位**。各評価データは単一の出典研究（独立単位 2 < 5）なので区間なし。原著の手法間の順位（DE-PC ≈ ChIP-PC > PWM-PC, ChIP-CC）は変わらないが、自己mRNAを加えると首位は全指標で自己mRNA。
- 解釈の範囲: 欠失（転写産物がほぼ無い）と強制誘導（15 分で強く上昇）は、どちらも自己遺伝子を直接操作する摂動なので、この比較は自己mRNAに構造的に有利。原著は TF mRNA を入力から除いた上で「摂動データが必要十分」と主張しており、この主張（ネットワーク構築法の比較）自体を否定するものではない。

## 2. nonhuman_celest（Perez MF 2024, Genetics, doi 10.1093/genetics/iyae189）

### 資料と版
- 本文: Europe PMC PMC11912867。GitHub IBMB-MFP/CelEsT-MS（2025-02-21 更新、v1.1 ネットワーク追加あり。評価は論文版 v1 = CelEsT-app `www/CelEsT_GRN.txt`、487 TF、512,871 辺）。補表 S2（90 実験、45 TF、73 研究）。
- 取得先: `/data/rba2/raw/r4/nonhuman/celest_*`。実行: `/data/rba2/runs/r4_nonhuman_v1/celest/`。

### 確認したこと
- 主図 Fig.1f: CelEsT（ChIP+motif+eY1H の重み付き統合）、decoupler benchmark、mlm、AUROC 0.638 / AUPRC 0.719（AUPRC は decoupler の較正版 pi0=0.5）。評価は最大 87 実験 / 42 TF（S2 の 90 実験のうち lin-35, chd-7, nhr-62 はネットワーク外）。
- 入力統計量: DESeq2 の Wald stat（RAPToR で発生段階補正）、OE 実験は符号反転、**NA は 0 埋め**（`01_Benchmark_DE_stats.R` 366, 667 行）。benchmark は perturb=target_gseq, sign=−1。
- 自己mRNAとの比較: なし。補図 8 は検証条件（daf-2, 熱ショック等）で TF 発現と活性の関係を記述したもので、摂動ベンチマークでの競争比較ではない。
- 摂動型（S2）: LoF 79（mutant 58、RNAi 19、degron 1、mutation 1）、OE 11（transgenic 4、gain-of-function 対立遺伝子 7）。

### 直接比較が復元不能な理由と見積もり
- `benchmark_DEstats_RAPToR.txt` / `_RAW.txt` はリポジトリ・FigShare に無い（FigShare は補表 3, 5 のみ）。
- 再処理: SRA 581 ラン、ENA の fastq 合計は推定約 0.9 TB（15 ラン標本の平均約 1.5 GB/ラン）。HISAT2 整列は負荷 ~40 の共用機で推定 100–150 CPU 時間、空き 518 GB を超える。ブリーフ規則により実行しない。

### 追加条件（additional_condition、分母に足さない）
- 事前指定（22:00 UTC）どおり、GEO 投稿者の遺伝子単位生カウント表から S2 の対照・処理を GSM 名で一意に対応できた **33 実験 / 27 GSE** を使用（除外 57 実験の理由は `experiment_status.tsv` と `results/tables/r4_nonhuman_celest_sources.tsv` の notes）。うち TF がネットワーク内 **31 実験 / 18 TF / 25 GSE**。対応付けの一部は列名からの推定（Experiment06/09 ceh-60=ok1485、36/37、51、59、81）。RSEM 期待カウント（GSE111338, GSE179166 など）は丸め。
- DE: DESeq2 1.46.0（新規環境 `envs/rba2-nonhuman-deseq2.yml`）、~条件、RAPToR なし、整列は各投稿者のもの。手法入力は原著どおり NA→0。自己mRNAは NA のまま（候補×実験 15,097 組中 594 組を全手法から除外。正解 TF の欠測は 0）。
- 結果（全 31 実験、プール、ペア共通）:

| 層 | 実験 / GSE | mlm AUROC | 自己 AUROC | 差 [95% GSE 再標本化] | mlm 較正AUPRC | 自己 | scaled rank 差 [95%] | 実験別 勝/分/負 |
|---|---|---|---|---|---|---|---|---|
| 全体 | 31 / 25 | 0.701 | 0.760 | −0.059 [−0.230, 0.123] | 0.769 | 0.833 | −0.086 [−0.253, 0.088] | 12/3/16 |
| LoF mutant | 19 / 16 | 0.743 | 0.784 | −0.041 [−0.277, 0.194] | 0.820 | 0.846 | −0.071 [−0.300, 0.162] | 6/3/10 |
| LoF RNAi | 7 / 6 | 0.648 | 0.540 | +0.107 [−0.218, 0.399] | 0.700 | 0.696 | +0.080 [−0.226, 0.364] | 5/0/2 |
| OE | 5 / 4 | 0.618 | 0.981 | −0.363（GSE<5、区間なし）| 0.685 | 0.977 | −0.376 | 1/0/4 |

  ulm・wsum も全体で自己mRNAを下回る（AUROC 0.672, 0.636; 区間はいずれも 0 を含む）。mlm の全組 AUROC は 0.700（原著 0.638 とは入力が異なり比較しない）。
- ユーザーの問い「発現低下を直接狙わない LoF 変異体でも自己発現は手がかりになるか」: この追加条件では、**変異体 19 実験の 16（84%）で自己遺伝子の DE stat が負**（中央値 −3.9）、自己mRNA単独の AUROC 0.784（mlm 0.743）。変異体の多くが欠失・ナンセンス対立遺伝子で mRNA 自体が減る（NMD など）ためと考えられるが、対立遺伝子の種類は S2 に体系的な記載がなく層別していない（未確認）。正値だったのは atf-6（+2.18）、unc-30（2 実験、+1.69/+1.42）。
  一方 **RNAi 7 実験では自己 stat が負なのは 4/7**、elt-2 RNAi（+4.86）・lin-32 RNAi（+3.82）のように上昇する例があり、自己mRNAの AUROC は 0.540。摂食 RNAi の dsRNA 由来リードが標的遺伝子に数えられる可能性があるが、本監査では検証していない（未確認）。
  OE（5 実験、うち gain-of-function 対立遺伝子 3）は自己遺伝子が 5/5 で上昇。
- 注記: Experiment19（GSE113136）は S2 で RNAi だが試料は zip-3(gk3164) 変異体＋対照 RNAi。S2 の分類のまま RNAi 層に入れた（変更欄 3）。

## 3. nonhuman_hollandmouse（Holland CH, Szalai B, Saez-Rodriguez J 2020, BBA-GRM, doi 10.1016/j.bbagrm.2019.194431）

### 資料と版
- 本文: 有料、未入手（Europe PMC/PMC に無し）。GitHub saezlab/ConservedFootprints commit b93ffed（2019-12-03）の README、解析 Rmd、図用 rds を確認。
- 図データ（`fig/dorothea_benchmark/*.rds`）: マウス DoRothEA AB の VIPER プール AUROC 0.7107（TRRUST 0.6711）、TP 97 / TN 3589、38 TF（DoRothEA と TRRUST の共通 TF）。較正なし AUPRC 0.108。

### 復元不能の理由と見積もり
- README: 「ベンチマークデータはサイズのため GitHub に置かず、要請により提供」。今回は連絡しない（ブリーフ）。
- 公開コードの再構築経路: CREEDS v1.0 単一遺伝子摂動のうちマウス TF 458 シグネチャ / 283 GSE（ヒト TF 名で抽出）を ArrayExpress の E-GEOD 経由で生アレイ取得し、外部モジュール ebits（`src/ebits/process/microarray`、リポジトリに無い）で QC・正規化・注釈。97 件に残った実験の一覧は公開されていない。生アレイの総量は未計測（283 GSE、1 GSE 数十 MB–数 GB）。正規化コードが欠けるため、再構築しても原著の入力とは一致しない → 実行しない。
- 自己mRNAとの比較の有無: 本文未入手のため未確認（コード上は無し）。
- 重複: CREEDS の候補 283 GSE のうち GSE10809, GSE45417 が 07（DoRothEA B1）の評価と重なる。Fig.3 の 97 件に入ったかは不明。

## 4. 他論文との重複
- mabrent（酵母 Kemmeren 2014 / Hackett 2020）、celest（線虫 73 GSE）: 01–08 の評価データ（ヒト・マウス）と生物種が異なり重複なし（`results/tables/*.tsv` の GSE 照合でも 0）。
- hollandmouse: 上記 2 GSE（候補段階）。

## 5. 限界・未確認事項
- Ma & Brent: Fig.2A の 2 値が補助ファイルの再集計と 1.5–2 pt ずれる理由は未確認（Zenodo 403）。ベースライン優位は推測統計なし（出典研究 2）。
- CelEsT 追加条件: 原著と整列・遺伝子モデル・発生段階補正・実験集合（31/87）が異なる。列名推定による対応付けが 7 実験で残る。分母に入れない。
- Holland: 本文未入手、データ非公開。
- いずれも摂動の識別を測っており、生理的 TF 活性の推定には一般化しない。

## 6. 新しい表の README 断片（results/tables/README.md へ統合用）
- `r4_nonhuman_{mabrent,celest,hollandmouse}_selfmrna.tsv`: 第4ラウンド共通列（candidate_id … notes）。非ヒト別集計。celest の run_type=additional_condition 行は GEO 投稿カウントによる代替入力で、直接比較の分母に入れない（comparison_class=not_recoverable）。stratum は figure_panel の [ ] 内（all / LoF_mutant / LoF_RNAi / OE）。mabrent の diff は percentile 点（手法 − 自己）または割合差。
- `r4_nonhuman_{...}_repro.tsv`: original_value, reproduced_value, abs_diff, tolerance, within_tolerance, run_type, notes。
- `r4_nonhuman_{...}_sources.tsv`: 重複地図用（candidate_id, figure_panel, source_study, accession, samples_or_cells, control, tf, perturbation_type, timepoint, contrast_id, cell_line, notes）。hollandmouse は CREEDS 候補全 458 件（Fig.3 採用分は不明）。
- `results/plot_data/r4_nonhuman_mabrent_per_tf.tsv`: 400 単位（8 組 × 50 TF）の手法・自己 rank percentile、direction、自己 log2FC。
- `results/plot_data/r4_nonhuman_celest_per_experiment.tsv`: 31 実験の scaled rank（mlm/ulm/wsum/own）、自己 DE stat（OE 反転後）、層。

## 7. ファイル
- 事前指定: `docs/r4_prespec/nonhuman.md`
- コード: `scripts/r4/nonhuman/{mabrent.py, tables_mabrent.py, celest_fetch_counts.sh, celest_build_counts.py, celest_deseq2.R, celest_bench.py, tables_celest_holland.py}`、テスト `tests/test_r4_nonhuman.py`、環境 `envs/rba2-nonhuman-deseq2.yml`（+ lock）
- 実行: `/data/rba2/runs/r4_nonhuman_v1/`（DONE）
