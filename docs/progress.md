# 進捗（最終更新 2026-12-27 21:45）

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
- 01: dcp.py Dox 全手法（r01_dox_patched_v1, 長時間）。

## 完了（21:45 追加分）
- 08 公式 RNA ベンチマーク一致（34/34）。03 Fig 3a 一致（12/12）と TF 単位 bootstrap。07 B1 再集計一致・PMID 経路A・設計選択 split-half・評価器の問題。
- 01 全 16 データセット ULM 照合、自己 mRNA 基準線、metaTF Merge Dox 一致。文献 round 2 選別。経路暴露表（`results/tables/exposure.tsv`）。

## 次の作業
1. metaTF C 制限の結果（ctrl, rand1）を評価 → 介入表（paired.tsv）。乱数反復は計算量（1 アーム 6 h）のため 1–2 回に制限 → amendments に記録。
2. 01 PRJNA551220 完了後に ULM 照合を確定。
3. 図 2–5（暴露頻度, 暴露と性能, 介入, 積集合）とノートブック。
4. 02: DoRothEA の A 除去, RegNetwork/Pathway Commons。04/05 の扱い（01 経由の監査に限定するか）。
5. 原稿（ローカル）。最終報告で 05 の著者関係（COI）をユーザーに確認。
