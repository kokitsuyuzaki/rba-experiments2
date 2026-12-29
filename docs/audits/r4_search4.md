# r4_search4: 第4ラウンド 追加文献検索（自己mRNA比較の候補探し）

記録 2026-12-28（担当 ID: search4）。分類だけを行い、新しい候補の解析はしていない。
選別は勝敗に依存しない。自己mRNAのスコアはどの候補についても計算しておらず、他担当の結果も見ていない。
判断材料にしたのは題名・要旨・本文・公開コードだけである。プレプリントと査読版は1報にまとめた。

## 1. 出典と版
- Europe PMC REST（全文検索、11 クエリ E1–E11）。E3（`Genga AND "TF perturbations"`）は 0 件だったため、E8（Genga AND TF activity AND perturbation/CRISPRi）で補った。
- 被引用検索（15 本の起点論文: 01–08、VIPER、Priori、Trescher 2019、NeighbourNet、Holland BBA、KnockTF2、Replogle 2022）
  - Europe PMC: `CITES:<pmid>_MED AND キーワード句`
  - OpenAlex: `cites:<W>` ＋ `search="transcription factor activity perturbation"`。関連度上位 200 件まで（起点ごと）で、題名のみ。
  - OpenAlex で全被引用を取得する試みは、HTTP 401（無料枠の制限と推定、未確認）で P02 の途中で止まった。部分ファイルは `openalex_citedby_full_aborted_partial.jsonl` として残し、件数には含めていない。
- Crossref・bioRxiv API は版と出版状況の確認だけに使った。bioRxiv 本文 XML は Cloudflare の HTTP 520 で取得できなかった。
- 生データは `/data/rba2/raw/r4/search4/`、スクリプトは `scripts/r4/search4/`（fetch_search.py、fetch_citedby.py、screen_prefilter.py、get_abstracts.py、compare_greta_knocktf.py、write_search_record.py）、中間表は `/data/rba2/runs/r4_search4_v1/`（DONE あり）。

## 2. 件数
| 段階 | 件数 |
|---|---|
| 取得した記録（重複あり。キーワード検索 3,678 ＋ 被引用 2,387（Europe PMC 933、OpenAlex 1,454）） | 6,065 |
| DOI または題名で重複を除いた件数 | 4,359 |
| うち既存の検索記録（docs/search*.tsv）にある DOI | 58 |
| 題名・要旨の一次フィルタ（TF/regulon＋activity/enrichment の語。OpenAlex は題名の摂動/benchmark 語）を通過 | 548（うち既知 45、新規 503） |
| 新規 503 件の題名を目で確認 | 503 |
| 要旨を確認 | 40 |
| 本文・コードを確認 | 7（REGA-perturb、NeighbourNet、GRETA、Trescher 2017、Mahajan 2015、SupirFactor、SalmonAct は本文取得失敗） |

候補行の一次判定（`docs/search_round4_selfmrna.tsv`、検索記録行 43 行は除く）:
- 新規に選別した候補: include 1（REGA-perturb。プレプリントなので別表）、already_compared 1（NeighbourNet）、supplementary 1（GRETA）、different_input 2（Mahajan 2015、eRNA-TFEA）、unresolved 2（MARADONER、SalmonAct）、exclude 24（グループ行を含む。理由の内訳は下表）。
- 登録済み（他担当、解析せず記録のみ）: C010、C013、C015、C018、C020、GEDI、RegEnrich、CelEst、Ma&Brent、Holland mouse、C017、BARTweb、TRAPT。今回の検索で GEDI と BARTweb は拾えなかった（要旨に TF activity の語がないため。再現率の限界として記録）。

除外理由の内訳（要旨・本文に基づく）:
| 理由 | 件数（行） |
|---|---|
| TFA ではない（任意遺伝子の摂動標的同定、摂動検索、発現予測、遺伝子優先順位づけ） | 4（S402–S404、S414） |
| GRN の辺単位の評価、または評価プロトコルの監査 | 5（S406、S409、S413、S424、S427） |
| 課題が違う（必須性、薬剤感受性、予後・層別化、系譜、TF–依存性） | 8（S401、S416–S418、S420、S421、S423、S426） |
| 入力・計測が違う（ATAC、レポーター）、整合性スコア | 2（S411、S412） |
| 非ヒトのモデル化、または古い TFA モデルでノックダウン順位の比較なし（グループ行） | 2 行（計 9 報。S419、S428） |
| データベース、またはリガンド応答 TF の優先順位づけ | 2（S405、S422） |
| 本文で自己発現が入力（モデル切替項）として使われるだけ | 1（S407） |

統合したプレプリント・査読版の組（例）: 02、07、C040、C018、C021、C064、C007/Holland、C014、Trauernicht、05、C038、C029。REGA-perturb は bioRxiv と Research Square の同じ原稿を1報として扱った。

## 3. 課題2の確認結果
### NeighbourNet（Deng et al. 2026, Genome Res, 10.1101/gr.281171.125）→ already_compared
- 主図 Fig. 2G（Papalexi 2021 の THP-1 CRISPR、5 TF）: 凡例に「TF expression was served as a baseline」とある。本文は「平均で CoETAS が ETAS と生の TF 発現の両方を上回った」と述べ、SMAD4 で最大の改善、STAT2 で最低としている。
- 補足コード（Zenodo 10.5281/zenodo.18591810 → record 18591811）で比較の中身を確認した。
  - 基準線は対象 TF の対数正規化発現（Seurat `RNA$data`）。
  - 評価する細胞は当該 TF の摂動細胞と対照細胞。
  - `pROC::roc` を既定（direction="auto"）のまま全予測量に使っている。TF ごと・予測量ごとに向きをデータで選ぶため、自己発現を含むすべての AUC が 0.5 以上になる。
- 補図 S1（Dixit 2016 の D7/D13、小バッチ群、AUCell 版）: コードでは ETAS・CoETAS と並んで「TF Expression」列も計算している。補図に実際に表示されているかは未確認（Supplemental_Material.pdf が PMC/cshlp の 403/429 で取得できなかった）。
- コードのファイル名（Figure2.R が Dixit、FigureS1.R が Papalexi）と論文の図番号の対応も未確認。
- 値は図にしかない。TF は 5 個（Dixit は 10 個）なので、TF ごとの値を示すだけにする。新規の自己mRNA追加には数えず、再現枠とする。

### REGA-perturb（Ren & Duren）→ include（未査読のため別表 `docs/search_round4_selfmrna_preprints.tsv`）
- 査読状況: 査読を経ていない。
  - bioRxiv 10.64898/2026.11.02.763749 は v1 が 2026-11-03、v2 が 2026-12-08。
  - Research Square 10.21203/rs.3.rs-11948893/v1（2026-12-17）は「In Review」で、Nature Biotechnology が 2026-12-09 に revise の判定。
- Fig. 4a–c の課題は「学習に入れなかった TF（unseen）の KD 細胞と対照細胞の識別」。
  - 細胞ごとの regulon 活性 = 予測された上位 200 遺伝子の平均発現。
  - データは K562 essential（35 TF）、K562 GWPS（262 TF）、HepG2（41 TF）。
  - 比較相手は PCC、GRNBoost2、CellOracle。平均 AUPR 比は REGA-perturb 2.07/2.08/2.04、相手は 1.38–1.62。
  - 自己mRNAは競争相手に入っていない。自己発現は Fig. 5e で予測した向きとの一致率の確認に使われているだけで、別の課題である。
- AUPR 比の向き: 凡例に「昇順・降順それぞれで計算し、大きい方を採用」とある（補図 6 の AUROC も同じ規則）。向きを固定した評価（KD: 低いほど摂動）の値は報告されていない。
  - 自己mRNAを加える場合は、(i) 原著と同じ両向き最大の規則と、(ii) 両者とも向き固定の規則を、採点前に分けて定める必要がある。
- 未確認: 上位 200 遺伝子の regulon に TF 自身が入りうるか（Methods に記載がない）、評価がメタセル単位か単一細胞単位か（ベンチマークはメタセルで当てはめると記載）、TF ごとの値の公開の有無（PDF にはなく、GitHub は未確認）。

### GRETA（Badia-i-Mompel et al., bioRxiv 10.1101/2024.12.20.629764, v2 2025-02-13）→ supplementary
- GRN ベンチマークであり、TFA 手法の主張ではない。TF 活性の指標（`workflow/scripts/anl/metrics/mech/tfa.py`）は次のとおり。
  - KnockTF のうち組織が一致し、かつ自己 logFC < −0.5 の実験だけを使う。自己mRNAによる選抜である。
  - 各実験で、摂動 TF の GRN regulon だけを ULM で採点する。
  - 「score < 0 かつ FDR < 0.05」を TP として、precision・recall・F0.1 を出す。
- 候補 TF の中での順位づけではない。採用された実験は定義上すべて自己 logFC < −0.5 なので、自己mRNAを競争相手に置く比較は構造的に退化する。直接比較の対象にはしない。
- 公開行列（Zenodo 17872739 の `hg38_prt_knocktf_mat/meta.csv.gz`、md5 132e3956…、d73c66b3…）は 907 実験 × 21,985 遺伝子。値・メタデータともに 02 の Zenodo 7035528 `knockTF_expr/meta.csv` と完全に一致した（max|diff| = 0、NaN なし）。
  - 行列の 35.1% が厳密に 0 で、未測定の遺伝子と区別できない。
  - したがって 02 の独立な代替ではない（同一の出典）。C013 は decoupler の KnockTF ベンチマークを使っており、同じ Zenodo 由来の可能性が高いが、search4 では確かめていない。

## 4. 直接比較を検討する価値のある新規候補（解析は未着手）
| 候補 | 図 | データの入手性 | 推定コスト | 注意 |
|---|---|---|---|---|
| REGA-perturb（未査読、別集計） | Fig. 4a–c（補図 6a–c） | K562 essential: ローカルに単一細胞の生データ（`/data/rba2/raw/p01/perturbase/K562_essential`）と正規化バルク（p05）がある。GWPS は figshare 10.25452/figshare.plus.20029387（数十 GB 規模と推定、未確認）。HepG2 は GEO GSE264667。手法側の TF ごとの AUPR は未公開（GitHub は未確認）。 | 自己mRNA側は K562 essential なら軽い（TF 35 個 × 細胞識別。backed 読み込みでメモリ 数 GB の見込み）。手法側を再現するには REGA-perturb の再学習（非TF摂動のみ、メタセル）が必要で重い。TF ごとの値が公開されていなければ aggregate_only。 | 向きの規則（両向き最大か固定か）。regulon に TF 自身が入るか。対照細胞の定義。 |
| NeighbourNet（再現枠） | Fig. 2G、補図 S1 | Papalexi（GSE153056 と推定、未確認）、Dixit（コードが参照する in_vitro_benchmark の Zenodo 出典は未確認）。コードは公開済み。 | 中程度（NNet 回帰の計算時間は論文 Table 1 で数分〜15 分、メモリ 10–25 GB）。 | 既比較。向きはデータで自動選択。TF 5 個。 |

その他の新規ヒットに、TF 摂動の識別で手法を推した主張に自己mRNAを加えられる人のデータの論文はなかった。Tudose 2023（必須性の予測で mRNA が推定活性を上回る）は課題が違う関連証拠として記録だけした。

## 5. 限界と未確認事項
- 一次フィルタは題名・要旨の語に依存する。本文や補遺だけに TF 摂動ベンチマークを持つ論文は漏れうる（GEDI・BARTweb が実例）。
- OpenAlex の被引用は起点ごとに関連度上位 200 件で打ち切った（P02、P06–P08、VIPER、Replogle で上限に達した）。
- NeighbourNet の補足 PDF、bioRxiv 本文 XML、SalmonAct の本文は取得できなかった（いずれも 403/429/520、または空の全文）。
- 判定は search4 単独で行い、二重チェックはしていない。

## README 断片（results/tables/README.md への統合用）
- `docs/search_round4_selfmrna.tsv`: 第4ラウンドの検索記録。列: search_date, source, query, n_hits_examined, candidate_id, citation, doi, figure_panel, url, first_decision, reason。
  - `candidate_id` が `Q-` で始まる行は検索記録行（first_decision = `query_record`）。
  - それ以外は候補行で、first_decision は include / exclude / already_compared / different_input / supplementary / unresolved のいずれか。
  - 登録済み候補は reason に担当 ID を書いた。
- `docs/search_round4_selfmrna_preprints.tsv`: 未査読の候補（REGA-perturb）。上の列に review_status、metric_direction_rule、fixed_direction_available、per_unit_values_available を加えたもの。
