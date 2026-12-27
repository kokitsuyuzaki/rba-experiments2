# 進捗（最終更新 2026-12-27 14:45）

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
- 01: 4 並列パイプライン `scripts/p01/pipeline_parallel.sh`（`/data/rba2/runs/r01_full_patched_v1/logs/status.txt`）。
  RPE1_essential, PRJNA551220 などダウンロード待ち。dcp.py Dox 全手法（r01_dox_patched_v1）。
- 08: 公式 RNA ベンチマーク（`/data/rba2/runs/r08_official_rna_v1/run_rna_bench.log`）。
- 07/03: Zenodo 部分取得 `scripts/dl_p07_p03.sh`（07 zip は中央ディレクトリのオフセットが 4GiB 超で壊れており、
  `scripts/zip_partial_fixoffset.py` で local header を名前一致で探索し CRC 検証）。
- 04: rba2-metatf 環境（01 の metatf.yaml の R 版指定のみ）。

## 次の作業
1. 01: 残りデータセットの ULM 照合と自己発現。metaTF Merge/PUIC の経路C制限（対照細胞のみで PIDC を推定）を Dox で。
2. 08: 結果を Supp. Fig. S3 と比較。
3. 07: B1 の公式結果の再集計 → curated DB の PMID と B1 研究の照合（curated_databases を追加取得）。
4. 03: in_vitro の配布出力から AUROC を再集計。SCENIC の経路C。
5. 02: RegNetwork/Pathway Commons 比較、DoRothEA の A除去。
6. 図 1–5、ノートブック、原稿。
