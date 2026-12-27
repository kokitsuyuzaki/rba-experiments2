# 進捗（最終更新 2026-12-27）

## 現在のフェーズ
Phase 0: 計画固定・環境・手計算テスト・01/02 試走

## 完了
- リポジトリ確認（remote = kokitsuyuzaki/rba-experiments2, main, 初期コミットのみ）。
- 原著コード clone: /data/rba2/src/{p01_zhu,p02_collectri,p04_metatf,p05_tfactprofiler,p07_tfbenchmark,p08_decoupler}。
- 環境 rba2-dcp（01 の dcp.yaml/pt.yaml の版に合わせる）作成。rba2-r 作成中。
- 手計算テスト 15 件通過（tests/test_handcomputed.py）。
- 01 Dox: LFS 実体取得（sha256 がポインタと一致）。filter.py 無修正は :121 `asType` で停止。
  patch 0001（astype）適用後、著者 filtered.h5ad と細胞・順序・遺伝子・counts が完全一致（617 細胞）。

## 実行中
- 01 Dox decoupleR（collectri/tflink/chip）: /data/rba2/runs/r01_dox_patched_v1
- 文献エージェント（01/04/05, 03/06+検索）

## 次の作業
1. 01 Dox: auc.py を実行し著者出力 CSV の Dox 行と比較。pySCENIC 同梱出力の再集計。
2. 02: KnockTF 388 実験の再構成・ULM・出典照合（エージェント報告の独立検証）。
