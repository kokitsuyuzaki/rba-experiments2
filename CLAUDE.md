# CLAUDE.md — RBA2: TF活性推定ベンチマークの後ろ向き監査

セッション開始・コンテキスト圧縮後は必ず本ファイル → `docs/progress.md` → `docs/experiment_plan.md` → `docs/amendments.md` の順に読む。

## 1. 研究目的（変更はユーザー承認が必要）
- 発現データから転写因子活性（TFA）を推定し、既知のTF摂動で性能を主張した論文（手法・資源・比較）の
  **原著の比較をその論文の条件で再現**し、評価情報の利用（情報経路 A/B/C）だけを順に変えたとき、原著の結論が
  どこまで維持されるかを調べる。新しい統一ランキングを作ることは主目的ではない。
- 仮説 H1 頻度 / H2 性能との関係 / H3 積集合の消失 / H4 原著の主張（`docs/experiment_plan.md` §2）。いずれも棄却されうる。
  推定不能も結果として残す。優位性が維持される結果も同じ解像度で報告する。
- 初代RBA（加法モデル監査, ~/rba-experiments）は対象外。運用の参考に限る。

## 2. 情報経路の定義（要約。正式定義は experiment_plan §4）
- **A 同一実験の再利用**: 評価に使う元実験（同一摂動対比の応答・DEG・ラベル）が prior・係数・訓練データに入っているか。
- **B 同種知識の利用**: 別実験だが同じTFの摂動応答に由来する標的・符号・重みを使っているか（Aと重複計上しない）。
- **C 評価データ上の学習**: 評価細胞/試料がGRN・係数・適応パラメータの fit に使われたか。
- 不明はゼロにしない。下限 c/N、上限 (c+u)/N、追跡率 (N−u)/N。N=0 は NA。構造的ゼロは証明できる場合のみ。
- 摂動ラベルは操作の記録であり TF活性の実測ではない。細胞識別・TF同定・edge復元・発現予測を混ぜない。

## 3. 原則
- 原著報告値・配布出力の再集計・公式コード再実行・修正版再実行・独立再実装・追加条件を `run_type` で区別する。
- 再現できなかった原著値と別条件の再実行値の差を介入効果として扱わない。
- 実装修正による差をリーケージ効果に含めない（修正済みの同一評価器で介入前後を計算）。
- 実験を落として母集団が変わる差と、同じ実験で入力情報だけ変えた差は別の推定対象。後者が無理なら NA。
- 確認できない情報は「未確認」と書き理由を添える。著者の意図・不正を推測しない。
- 結果を見た後の計画変更は `docs/amendments.md` に日付・理由・閲覧済み結果を記録。外部に事前登録したとは書かない。

## 4. 実装・保存
- Jupyter Notebook + Conda。原則1報1 Notebook（`notebooks/<ID>_<name>.ipynb`）。共通の小関数は `scripts/rba2/`、テストは `tests/`。
- 環境: `envs/*.yml` を `scripts/conda_create.sh`（初代RBAと共有の `/data/rba/locks/conda.lock` で逐次）で作成。既存 rba-* 環境は触らない。
- 大容量データ: `RBA2_DATA_ROOT`（既定 `/data/rba2`）。`src/`（原著コード、読み取り専用 clone）、`raw/`、`processed/`、`runs/<run_id>/`、`logs/`。
  公式コードは `runs/` に独立コピーして実行（既存結果CSVへの追記を避ける）。
- 修正は `patches/<ID>/` に最小diff。分類: env（パス等の環境修正）/ compute（計算に影響する修正）/ intervention（監査介入）。
- 結果表は `results/tables/*.tsv`（データ辞書: `results/tables/README.md`）。図は `results/figures/`（PDF+PNG）、図の元データ `results/plot_data/`。
- 公開リポジトリ: 生データ・細胞別行列・再配布制限資料・APIキー・個人情報・未確認の断定はコミットしない。原稿（`manuscript/src`, `manuscript/review` の PDF/DOCX, ビルド入力と図）は 2026-12-28 のユーザー指示で公開済み。中間生成物と旧骨子 main.qmd は管理外。
- force push 禁止。クラウド課金追加・システム変更・既存データ削除をしない。

## 5. 再開手順
1. `docs/progress.md` の「次の作業」を読む。`docs/progress_table.md` で論文ごとの状態を確認。
2. 完了済み run は `/data/rba2/runs/<run_id>/DONE` と `results/tables/runs.tsv` で判定し、再計算しない。
3. テスト: `/data/conda/envs/rba2-dcp/bin/python -m pytest -q tests/`。
4. 言語: 進捗・判断材料は日本語。README・公開用図表・論文は英語。加えて著者確認用に、論文は内容を省略しない自然な日本語全文を毎回英語版とセットで出力する
   （`manuscript/src/RBA2_{EN,JA}.md` ＋ `figure_legends_{en,ja}.md` ＋ `references.bib` → `scripts/manuscript/{ms_values,figures,build,supplementary}.py` → `manuscript/review/RBA2_{EN,JA}.{pdf,docx}` と `RBA2_supplementary_tables.xlsx`）。書式は初代RBA（Genome Biology）の原稿に合わせる。
   数値は `{{key}}` で共通表から差し込み、build.py の日英整合検査（差し込み記号・小数・図表番号・引用・文献）を通す。
