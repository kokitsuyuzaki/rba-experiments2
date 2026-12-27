# 計算資源計画（2026-12-27）

- マシン: 32 vCPU, 248 GB RAM, GPU L40S ×1（初代RBAと共有; GPU ジョブは `/data/rba/locks/gpu.lock` で排他）。
- ディスク: root 96 GB（使用 5.4 GB）、`/data` 984 GB（空き約 621 GB）。RBA2 は `/data/rba2/`（`RBA2_DATA_ROOT`）。
- 同居ジョブ: 初代RBA・rba-experiments3 の Claude セッションが稼働中。既存の `/data/rba`, `/data/conda/envs/rba-*` は変更しない。
- conda: 共有ロック `/data/rba/locks/conda.lock`、pkgs cache `/data/conda/pkgs`。RBA2 の環境名は `rba2-*`。
- CPU 配分: RBA2 は同時に最大 16 コア（pySCENIC/PISCES 等の並列ジョブは `-n 16` 以下）。RAM 上限目安 120 GB。

## データ取得見積もり（初期）
| 項目 | 推定サイズ | 状態 |
|---|---|---|
| 01 GitHub repo（Dox 同梱） | 324 MB | 取得済 /data/rba2/src/p01_zhu |
| 01 PerturBase raw.h5ad 17件 | 数 GB〜数十 GB（PRJNA551220 Norman, PRJNA831566 Replogle が大） | 未取得（URL 確認中） |
| 02 Zenodo 7035528 | 確認中 | 未取得 |
| 05 TFActProfiler repo | 1.3 GB | 取得済 |
| 08 Zenodo 5645208 | 確認中 | 未取得 |
| KnockTF 2.0 | 数 GB（全 DEG 表） | 公式サイト http://www.licpathway.net/KnockTF/ が 2026-12-27 に接続不可（curl code 000） |

転送量の大きい取得（>20 GB）の前にこの表を更新する。クラウド課金を伴う取得は行わない。
