# r4 BARTweb（Ma W et al. 2021, NAR Genom Bioinform 3:lqab022）自己mRNA基準線 監査記録

記録 2026-12-29。事前指定 `docs/r4_prespec/bartweb.md`（2026-12-29 00:15 UTC、採点前）。run `/data/rba2/runs/r4_bartweb_v1/`、コード `scripts/r4/bartweb/analyze.py`。
分類: **different_input** かつ手法値は **aggregate_only**（データセット単位の結果が入手不能）。直接比較の分母に足さない。

## 出典と版
- 論文: doi 10.1093/nargab/lqab022（Crossref で確認: 2021-04-09, vol 3, issue 2）、PMC8034776。bioRxiv 10.1101/2020.02.17.952838（2020-02-17）と統合。
- 補足: 唯一の補足ファイル `lqab022_supplemental_file.pdf`（Europe PMC supplementaryFiles, md5 c29e3002…）。Table S1–S4 は**表題のみ**で中身がない。
  OUP の記事ページ（WebFetch）、PMC OA バケット、bioRxiv の補足欄にも表ファイルはない（2026-12-29 確認）→ S3/S4 は入手不能（未確認ではなく非公開）。
- 著者 GitHub zanglab/BARTweb_custom_code（commit 1571469, 2020-06-22）: 512 データセット名、DEG 抽出コード（KnockTF の `up_down`、>100 遺伝子）、BARTweb の出力例（918 TR の全順位）。
  データセット単位の BARTweb 出力（順位・P 値）はリポジトリにない。

## 確認したこと
- 既比較: 摂動 TR 自身の発現を競争相手とした比較はない（未比較）。
- 512 データセット: KnockTF v1 表（C017 Zenodo 11391962）の `up_down` 件数（上昇または下降 >100）で **512 件が名前一覧と完全一致**、TF 名 512/512 一致。
- 354（KD/KO TR が BARTweb ライブラリにある）: 著者の出力例（figure4_example）に載る 918 TR を候補とすると **354 件が一致**。
  `data/human_factor.txt`（Cistrome 全因子 1,359）を使うと 401 件になり一致しない（事前指定の候補源から変更; 変更欄参照）。
  一意 TR は 191（本文 Fig. 3B の分母 181 とは不一致; 原因は未確認）。
- 原著の判定は「上位 10% **かつ** P < 0.01（上昇・下降のどちらか）」の複合規則。単純な上位 k 率と混ぜない。

## 再現
- 手法値（104/354 = 29.4%）はデータセット単位で再現不能（not_recoverable）。原著報告値のみ（run_type = reported）。表 `results/tables/r4_bartweb_repro.tsv`。

## 自己mRNA の結果（記述のみ; 対応差・区間なし）
- 候補 = BARTweb の 918 TR、自己mRNA = −Log2FC（KD/KO）。真の TR が未測定の実験 2/354。自己遺伝子の limma P が無い実験 82（P 列が空の表など）→ 複合判定で「真でない」と数えた。
- **主（事前指定）: 複合判定（上位 10% かつ P<0.01）、保守側順位: 自己mRNA 22.0%（参考区間 [12.2%, 36.8%], PMID クラスタ）vs BARTweb 29.4%（報告値）**。
  楽観側（測定内順位で上位 10%）: 40.4%（[34.5%, 50.4%]）。|Log2FC| では 20.1% / 38.7%。
- 単純な上位 10% 率（複合判定ではない）: 保守側 31.1%、楽観側 67.2%。上位 1%・0.5% の複合判定: 保守側 0%（構造的; 未測定候補数が 9 位/5 位の枠を超える）、楽観側 26.3% / 19.8%。
- **判定: 判定できない（aggregate_only）**。手法側がデータセット単位で無く対応差を作れないうえ、自己mRNA 側の上下の境界（22.0%–40.4%）が BARTweb の 29.4% を挟む。
  また原著の P 値は BART の統計量（Irwin–Hall）で、自己mRNA 側の P は limma の P であり、複合判定は類比にすぎない。

## 限界・未確認
- S3/S4 非公開のため、BARTweb のデータセット別の真偽が無い。C017 の BART（bart2 を top-200 集合で実行）や TRAPT の BART 列は入力・版が違うため代用しない。
- 一意 TR の分母 191 vs 181 の差の原因は未確認。
- 記号の版ずれ（旧記号）を照合していない。BARTweb の 918 TR のうち 44 はどの KnockTF 表にも出ない。

## 重複
- 512 実験は C017・TRAPT と同じ KnockTF v1 Sample_ID。02 との対応は `results/tables/r4_bartweb_sources.tsv` の notes（02 形式 ID と 02 の選抜に入るか）。05 とは重複なし（マウス）。

## 表の README 断片
- `r4_bartweb_selfmrna.tsv`: 共通列。metric = 真の予測率（複合判定 または 上位 % のみ）。method_value は Fig. 3A の報告値（104/354）だけ入り、他は NaN。diff/ci は全て NaN（aggregate_only）。自己mRNA の参考区間は notes。
- `r4_bartweb_repro.tsv`: 512/354 の選抜の再現と、手法値が復元不能であることの記録。
- `r4_bartweb_sources.tsv`: 512 実験の対応表。
