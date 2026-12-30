# 進捗（最終更新 2026-12-28）

## 現在のフェーズ
再現（01/02/06/08）と介入（01/02）。03/07 はデータ部分取得中。04 は環境作成中。

## 完了
- 台帳・計画 v1.0 固定（1b0fd71）、手計算テスト 17 件 pass。
- 01: 著者CSV再集計 53/53 一致。Dox の pySCENIC/ULM 一致。8 手法の積集合 43/174。経路C コード確認。KnockTF2 照合。
  CollecTRI の PMID 照合: 評価研究 PMID の引用 0（PRJNA831566 は未確認）。
- 01 全データセット: 7/17 で ULM_CollecTRI を著者値に照合（Dox・WTX 完全一致、他は ≤0.0075）。
- 02: 公式 1.2.0 再実行で一致。符号規則の split-half。PMID 除去介入（Δ=0.004）。共通集合で優位維持。
- 06: ChEA3 再実装、6 ライブラリ読取誤差内。
- 08: 92 実験/40 TF 再現。decoupleRBench 0.1.0 + patch 08/0001。

## 実行中（バックグラウンド）
- 01: PRJNA551220 の filter（Mixscape, >7 h）。metaTF C 制限 ctrl アームと rand1 アーム（各 ~6 h, `/data/rba2/runs/r01_metatf_crestrict_v1/status.txt`）。

## 完了（21:45 追加分）
- 01: dcp.py Dox 全手法（r01_dox_patched_v1, 評価 r01_dox_dcp_eval_v1）完了 2026-12-29。比較可能 136 項目中、許容差 0.02 以内 134、0.001 未満 131。許容差外は ORA の NRank（CollecTRI, TFLink）の 2 項目で原因未確認。補足表 S1d と結果第 1 節に反映（2026-12-30）。
- 08 公式 RNA ベンチマーク一致（34/34）。03 Fig 3a 一致（12/12）と TF 単位 bootstrap。07 B1 再集計一致・PMID 経路A・設計選択 split-half・評価器の問題。
- 01 全 16 データセット ULM 照合、自己 mRNA 基準線、metaTF Merge Dox 一致。文献 round 2 選別。経路暴露表（`results/tables/exposure.tsv`）。

## 2026-12-28 05:40 追記
- 01 metaTF C 制限（Dox TP53）: AUROC 全細胞 0.769 → 対照細胞のみ 0.670; 同数ランダム 0.780（1 反復）。
- 01 PRJNA551220 完了: ULM 照合 16 データセット中 15 が許容内（extend_61 部分）。
- 02: 両資源の A 近似除去後も CollecTRI > DoRothEA ABC（+0.055 [0.012, 0.100]）。
- 05: ユーザー（Tsuyuzaki K）が共著者と確認。他論文と同基準で監査（批判含む）、COI 明記、05 除外の感度分析を併記。
  01 データ: CollecTRI と差なし、自己 mRNA 未満。05 自身の KD ベンチ（RPE1/K562）: 自己 edge 除去で AUPRC −0.07〜−0.08、
  T1（> CollecTRI）は維持、T2（学習係数の寄与）は約半分に縮小。TF 単位 bootstrap 実行中。
- 図 4、主張表 claims.tsv、データ辞書、ノートブック 8 本を追加。

## 2026-12-28 07:10 追記（論文化）
- 英語草稿と日本語全文を共通の数値表（manuscript/build/numbers.json, results/tables/manuscript_values.tsv）から生成。
  manuscript/review/RBA2_{EN,JA}.{pdf,docx}（git 管理外）。日英整合検査 OK（差し込み 179、小数一致、図 1–5・表 1–3・文献 10 一致）。
- 主解析: exposure_vs_performance.py。17 層中 12 層推定不能、5 層は記述値のみ（01 C: ρ=−0.082、非暴露 1 手法）。
- 01 Prior vs Merge: 165 対、126 件 Merge 高、+0.133 [0.042, 0.212]（探索的）。
- 照合: 01 の 43/174、順位、ρ を著者 CSV から独立再計算して一致。Dox 617/420/420 一致。

## 2026-12-28 追記（原稿の全面改稿: 初代RBAの Genome Biology 形式に統一）
- 構成・書式を ~/rba-experiments/manuscript に合わせた（Abstract B/R/C ≤250語、Keywords、Background→Results（番号付き）→Discussion（Limitations含む）→Conclusions→Methods→Supplementary information→Abbreviations→Declarations、[@key] 引用＋springer-vancouver CSL、図説明は figure_legends_{en,ja}.md、図は初出直後に埋め込み）。
- 本文から内部記号（論文番号、経路 A/B/C、H1–H4、ファイル名）を除去し、研究名・経路名を平易な言葉に置換。build.py に lint・要旨語数・図表/補足表の初出順・引用キー日英一致の検査を追加。
- 図は 6 枚に再構成（figures.py 全面改稿、日英別）。補足表 S1–S6 を RBA2_supplementary_tables.xlsx（scripts/manuscript/supplementary.py）に出力。
- 文献 20 件を Crossref から作成（references.bib）。別モデルによる独立検証結果は docs/references_verification.tsv。
- PDF は Markdown→Typst で生成（LibreOffice/Word なし。DOCX からの直接書き出しは不可）。

## 2026-12-28 仕切り直し（主題を①→②へ。`docs/phase_decision.md`、`docs/amendments.md` 2026-12-28 の3行）
- ①（同じ細胞で学習すると同じ細胞で性能が上がるか）: 構成比と参加率を分離（`p01_participation.tsv`）、構成比×利得の相関は3種の再抽出ですべて0を含む（`p01_composition_v2.tsv`）。Dox の rand1 学習細胞を復元・指紋照合し、学習内外の差の差 +0.061（細胞ブートストラップ記述区間 [−0.022, 0.153]）。入替設計のモデルBは nice 19 で実行中（`/data/rba2/runs/r01_overlap_swap_v1/DONE_modelB` で完了判定）。旧稿の「Merge−Prior +0.133 はリーケージ寄与の上限」は削除。
- ②（自身のmRNAを1手法として原著比較に追加）: 01/02/03/05/06/07/08 完了（`selfmrna_summary.tsv`）。04 はエージェント実行中（`scripts/p04/`）。02 の研究単位ブートストラップ実行中（`p02_selfmrna_boot.tsv`）。
- 原稿 v2（白紙から）: `manuscript/src/RBA2_{EN,JA}.md`、図4枚（`scripts/manuscript/figures.py`）、`ms_values.py` 書き換え、補足表 S1–S5。旧稿は `manuscript/archive/v1_leakage_eed0a81/`。
- 未記入プレースホルダ: `<<REP04>> <<T1_04>> <<T2_04>> <<BULLET04>> <<METH04>> <<SWAP>>` と `n_added`/`n_beats`（04 の結果後に確定）。

## 第4ラウンド（2026-12-29、自己mRNA比較を既報へ拡張）
- 事前指定 `docs/r4_prespec/`、共通関数 `scripts/rba2/selfmrna.py` とテスト `tests/test_selfmrna_common.py`。候補ごとの監査記録 `docs/audits/r4_*.md`、表 `results/tables/r4_*`、統合 `r4_selfmrna_all.tsv`・`r4_primary.tsv`・`r4_overlap_*.tsv`、検索記録 `docs/search_round4_selfmrna.tsv`。
- 直接（ヒト）: TIGER（ベースライン上位、区間なし）、細胞株別レギュロン（MCF7 でベースライン優位。02 の部分集合）、VIPER（6 中 5 実験、手法が上位か同順位）、GEDI（手法優位、区間あり）、RegEnrich（2 実験、自身の発現項だけで同等以上）。
- 事前の判定規則による集計（ヒト 5 件）: ベースライン優位 3（TIGER・細胞株別レギュロン・RegEnrich）、手法優位 1（GEDI、補足図のみ）、判定できず 1（VIPER: 3 上位・2 同順位で「全実験で上位」を満たさない）。本文の図表に限ると 3 対 0。
- 比較不能・補足: BITFAM（再実行 >12 h）、scRegulate（共通指標なし）、CelEsT・マウス（復元不能）、NeighbourNet（著者が比較済み）、REGA-perturb（未査読、別表）。入力違い: Lu（ベースライン優位）、BARTweb（判定できず）、TRAPT（未測定候補の置き方に依存）。酵母: ベースライン上位（区間なし）。
- 原稿: 結果 7 節、表 3、図 5、方法・考察・限界・結論・要旨に追記。補足表 S5（第4ラウンド）と S6（数値一覧）を入れ替え。

## 次の作業
1. 初見読者・数値検証の指摘を反映し、全ページ目視。
2. 著者確認（commit/push は指示があるまで行わない）。
