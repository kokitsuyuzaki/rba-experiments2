# 第4ラウンド事前指定: nonhuman（非ヒト3報、別集計）

記録 2026-12-28 21:51 UTC。自己mRNAの採点（順位・指標の計算）を行う前に記録する。
この時点で閲覧済み: 3報の本文（Europe PMC 全文 XML）、各リポジトリのファイル一覧とコード、CelEsT 補表 S2（実験一覧）、
Ma & Brent の入力ファイルの形状と先頭数行（TF mRNA ファイルの先頭行の生の値を数個見たが、順位・指標は未計算）、
Holland の図用 rds の集計値（AUROC 0.711 など原著値）。自己mRNAの値・順位・差は一切未計算。

集計は初回 6 報・他の第4ラウンド候補と分け、「非ヒト」として別に示す。05 とは無関係（COI 対象外）。

---

## nonhuman_mabrent: Ma CZ & Brent MR 2021, Bioinformatics 37(9):1234, doi 10.1093/bioinformatics/btaa947（酵母）

- 資料: 本文 PMC8189679。コードと著者出力 GitHub BrentLab/TFA-evaluation（commit ca1795c, 2020-12-15。本文の Zenodo 10.5281/zenodo.4050573 は同内容の版と記載。Zenodo は今回アクセス拒否（403）で照合未確認）。
- 対象図: Fig. 2A（ChIP-CC / ChIP-PC / DE-PC / PWM-PC の 50-TF ネットワーク、3 指標）。主張: 「摂動データ由来の DE-PC が必要十分」（DE-PC の median rank percentile 96%、ChIP-PC 92%）。
- 既比較か: いいえ。TF mRNA は (i) 第3指標「TFA と TF mRNA の正の相関の割合」の参照、(ii) 第2フィットの入力から除外、としてのみ使用。自己mRNAを同じ課題（摂動TFの同定・向き）の競争相手としては評価していない → 新規追加。
- 課題: TF同定（各摂動試料で 50 ネットワーク TF を順位づけ）と摂動の向き。
- 評価単位: 各ネットワーク × 評価データ（TFKO=Kemmeren 2014 欠失、ZEV=Hackett 2020 誘導15分）で、ネットワーク TF が摂動された試料（各 TF 1 試料、最大 50）。
- 主要指標（原著どおり）: (1) median rank percentile（各 TF の log2(TFA+1e-4) を全 180 試料で z 化、試料内で KO は低い順・ZEV は高い順、scipy percentileofscore 既定）、(2) direction（摂動試料の値が WT 参照列より KO で低い／ZEV で高い割合）。第3指標（mRNA 相関）は自己mRNAでは定義上 1 になるため比較しない。
- 自己mRNA: 手法が受け取る入力統計量 = 同じ発現行列（log2FC、WT 列=0）の当該 TF 遺伝子の値。主解析は原著の順位規則を鏡写し: 各 TF 遺伝子の値を 180 試料で z 化（log は取らない。log2FC は既に対数）、試料内で同じ向き・同じ percentileofscore で順位。direction は自己値 vs WT 列（=0）。
- 感度分析（事前指定）: (a) z 化なしの生 log2FC で試料内順位、(b) 評価を 50 TF ではなく全 179 TF 候補（mRNA 測定あり）で行う自己mRNA単独の参考値（手法は 50 TF のみなので差は作らない）。
- 欠測: 自己遺伝子が発現行列に無い・NaN の候補は全手法から除外し件数を記録（ゼロ埋めしない）。欠失株の自己遺伝子が「欠測」か「強い負値」かを記述する。
- 主要比較（事前固定）: DE-PC（著者推奨）vs 自己mRNA の median rank percentile と direction を、TFKO 評価（DE-PC-ZEV→TFKO, S18）と ZEV 評価（DE-PC-TFKO→ZEV, S17）で別々に、さらに原著どおり2方向平均。副次: ChIP-PC, ChIP-CC, PWM-PC。
- 差: 手法 − 自己（percentile、direction とも高いほど良い）。TF 単位の差（自己 rank percentile − ... ではなく 手法 percentile − 自己 percentile、正=手法が良い）も保存。
- 不確かさ: 各評価データは 1 出典研究（Kemmeren 2014 / Hackett 2020）。独立単位 < 5 のため推測統計なし。TF ごとの値と勝ち・引き分け・負けの数を示す。
- 判定: 両評価データで自己mRNAの median rank percentile が DE-PC 以上 → 「ベースライン優位（推測統計なし）」、両方で DE-PC が上 → 「手法優位」、割れる → 「混在」。原著の手法間の順位（DE-PC ≥ ChIP-PC > ChIP-CC, PWM-PC）が自己mRNAを加えて首位が変わるかを別に記す。
- 再現: 著者出力 TFA（Paper_Inputs/S5,S6,S11,S12,S17,S18,S23,S24）を著者の evaluateTFA.py と同じ計算で再集計（run_type=reaggregated_author_output）。許容: median rank percentile ±0.5 pt、direction ±0.01（本文 Fig.2A の文中値 ChIP-CC 66%/76.5%、DE-PC 96%、ChIP-PC 92% と比較、図の他の値は数値記載がないため README の期待出力と比較）。

## nonhuman_celest: Perez MF 2024, Genetics 229(3):iyae189, doi 10.1093/genetics/iyae189（線虫）

- 資料: 本文 PMC11912867、GitHub IBMB-MFP/CelEsT-MS（2025-02-21）、補表 S2（90 実験、45 TF、73 研究）。
- 対象図: Fig. 1f（CelEsT ネットワーク、decoupler benchmark、mlm、AUROC 0.638 / AUPRC 0.719、最大 87 実験 / 42 TF）。補図 3c（他手法）。
- 既比較か: いいえ。補図 8 の TF 発現と活性の関係は検証条件（daf-2, 熱ショック等）での記述的相関で、摂動ベンチマークでの競争比較ではない。
- 主要指標: decoupler benchmark の AUROC / AUPRC（実験 × TF をプール、mlm、CelEsT）。
- 自己mRNA: 原著の入力統計量（DESeq2 DE stat、OE 実験は原著どおり符号反転済み）の自己遺伝子値。benchmark の sign=-1 に合わせ、−stat を自己スコアとする（＝LoF は低いほど、OE は高いほど摂動らしい）。
- 層別（ユーザー指示）: 摂動型 mutant / RNAi / degron / OE（transgenic, gof 対立遺伝子）に分ける。mutant は発現低下を直接狙わない LoF（点変異・欠失・挿入）を含むので、可能なら対立遺伝子種別で再分割。
- 主要比較: CelEsT-mlm vs 自己mRNA、同じ 87 実験での AUROC/AUPRC 差と、実験ごとの摂動TFの順位差。出典研究（GSE）単位の再標本化 B=2000 seed 20261228。
- 欠測・再計算の扱い: DE 統計量の行列（benchmark_DEstats_RAPToR.txt）は未公開。生リードからの再処理（SRA 581 ラン、HISAT2、featureCounts、RAPToR、DESeq2）が必要な場合は実行しない（ブリーフの規則）。その場合は分類 not_recoverable とし、見積もりを記録。著者が公開している軽量な表で代替できるかを確認し、代替入力での計算は additional_condition として分母に足さない。

## nonhuman_hollandmouse: Holland CH, Szalai B, Saez-Rodriguez J 2020, BBA Gene Regul Mech 1863(6):194431, doi 10.1016/j.bbagrm.2019.194431（マウス）

- 資料: 本文は有料（未入手）。GitHub saezlab/ConservedFootprints（b93ffed, 2019-12-03）の README・解析コード・図用 rds。
- 対象図: Fig. 3（マウス DoRothEA AB vs TRRUST、VIPER、プール ROC、AUROC 0.711、TP 97 / TN 3589）。
- 既比較か: 本文未入手のため未確認（コード上は自己mRNAとの比較なし）。
- 主要指標: プール AUROC（DoRothEA AB、DoRothEA と TRRUST の共通 TF）。自己mRNA: limma t の自己遺伝子値（KD/KO は低い、OE は高い）。
- 再構築: README によりベンチマーク発現データは非公開（要請により提供）。コードは外部モジュール ebits と ArrayExpress E-GEOD 取得に依存。CREEDS の候補はマウス TF 458 実験 / 283 GSE。公開コードからの再構築ができない場合は not_recoverable とし、作業量の見積もりを記録する（連絡はしない）。

### 追記（採点前）nonhuman_celest の代替入力による追加条件 — 記録 2026-12-28 22:00 UTC
閲覧済み: GEO 補足ファイルの一覧（ファイル名のみ）、SRA ラン一覧と ENA のサイズ情報。カウント値・DE 値・スコアは未閲覧。
- 直接再現の判断: 原著の DE 統計量行列は未公開。原著の処理（581 ラン、FASTQ 約 0.9 TB 圧縮、HISAT2+featureCounts+RAPToR+DESeq2）は
  共用機の空き 518 GB を超え、整列だけで推定 100–150 CPU 時間 → 実行しない。直接比較は not_recoverable。
- 追加条件（additional_condition、分母に足さない）: GEO に投稿者が置いた遺伝子単位の**生カウント**（整数）表から、S2 の対照・処理 SRR を
  GSM・試料名で一意に対応できる実験だけを使う（選抜はファイル形式と対応可否のみで決め、値を見ない。除外理由を全実験について記録）。
  FPKM・CPM・正規化値のみ・DE 結果のみの研究は除外。
- DE: DESeq2 Wald 統計量（~ 条件、処理 vs 対照）。RAPToR の発生段階補正は行わない（原著の補図 3d「補正なし」に相当するが整列は別）。
  OE 実験は原著どおり符号反転。
- 手法: 公開 CelEsT ネットワーク（補表 S3 = app の CelEsT_GRN.txt、v1）、decoupler 2.1.1 の mlm（主）、ulm・wsum（副）。
  評価は decoupler の benchmark と同じプール AUROC と AUPRC（decoupler の metric 実装）を、実験 × ネットワーク TF の組で。
- 自己mRNA: 同じ DE 統計量（OE 反転後）の候補 TF 自身の値に −1 を掛けたもの（LoF は低いほど、OE は高いほど摂動らしい）。
  自己遺伝子が DE 表に無い（測定なし・フィルタ除外）候補は全手法から除外し件数を記録。
- 主要比較: CelEsT-mlm と自己mRNAのプール AUROC 差（手法 − 自己）、GSE 単位の再標本化 B=2000 seed 20261228。
  副次: 実験ごとの摂動 TF の scaled rank（(K−r)/(K−1)）差。摂動型（mutant / RNAi / degron / OE）別に同じ指標と自己遺伝子の DE 統計量の分布を示す
  （層ごとに GSE < 5 なら区間なし）。
- 再現の扱い: 原著 0.638 / 0.719 は別入力のため一致を要求しない（参考として並記）。

## 変更 (post-hoc)
記録 2026-12-28 22:52 UTC。いずれも結果（下記）を見た後の変更・補足で、判定規則・主要比較は変えていない。
1. CelEsT 追加条件の wsum: decoupler 2.1.1 に `mt.wsum` が無いため `mt.waggr(fun="wsum", times=0)` で代用（副次手法のみ。エラーで気づいた。値を見る前）。
2. CelEsT 追加条件の行の comparison_class: ブリーフの分類語彙に additional_condition が無いため、表では comparison_class=not_recoverable、run_type=additional_condition とした（結果閲覧後、分類の付け方のみ）。
3. 摂動型の層は事前指定どおり補表 S2 の method 列に従う。Experiment19（GSE113136, zip-3）は S2 で RNAi だが、試料名は zip-3(gk3164) 変異体に対照 RNAi を与えたもの。層は S2 のまま（変更なし）、監査ノートに注記。
4. Ma & Brent: 変更なし。原著 Fig.2A 文中値と補助ファイルの再集計値が ChIP-CC（76.5 vs 78.5）と DE-PC（96 vs 94.5）で許容外。判定は事前規則どおり補助ファイル（著者出力）で行う。
閲覧済みの結果: Ma & Brent の全集計（自己mRNAは全8組で median rank percentile 100）、CelEsT 追加条件の全集計（31 実験）。
