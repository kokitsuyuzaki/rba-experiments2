# r4 TRAPT（Zhang G et al. 2025, Nat Commun 16:3611）自己mRNA基準線 監査記録

記録 2026-12-29。事前指定 `docs/r4_prespec/trapt.md`（2026-12-29 00:20 UTC、採点前）。run `/data/rba2/runs/r4_trapt_v1/`、コード `scripts/r4/trapt/analyze.py`。
分類: **different_input**（手法は top-500 上昇/下降集合、自己mRNA は連続 logFC）。直接比較の分母に足さない（06 ChEA3 と同じ扱い）。

## 出典と版
- 論文: doi 10.1038/s41467-025-58921-0（Crossref: vol 16, article 3611, 2025-04-16）、PMC12003887（Europe PMC fullTextXML, 2026-12-28 取得）。
- 補足: Springer の静的配布と PMC 画面は自動取得を拒否（403/reCAPTCHA）→ PMC OA の公開バケット `pmc-oa-opendata/PMC12003887.1/` から取得（MOESM1/3/4/8/9/16, md5 は `/data/rba2/raw/r4/trapt/natcomm_esm/` で記録）。
- コード: GitHub TOSTRING-Z/TRAPT（commit 5784f7e, 2025-08-28）`new/script/3.11/Rank_all.py`（MRR・top-10・AUC の定義）。
- 自己mRNA の入力: KnockTF v1 limma 表（C017 の Zenodo 11391962 `knockTF.zip`、同じ Sample_ID）。

## 確認したこと
- 既比較: 本文・補足で摂動 TR 自身の発現を競争相手とした比較はない（未比較）。
- Supplementary Data 6（570 実験 × 5 手法 × 上昇/下降の真の TR 順位）は Source Data「Figure 2a-c」（1,140 行）と手法ごとの (TR, 順位) 多重集合で一致。行の対応（手法間で同じ行か）は Source Data では一致しない（行順の違い; 値は同じ）。
- TF パネル = 真の TR が TRAPT ライブラリで TF ChIP 試料（`@Sample`）を持つもの（Supplementary Data 1、1,363 TR 中 1,026）。400 実験・800 集合・203 TR。
- Supplementary Data 5 の 570 実験は KnockTF v1 表と Sample_ID・TF が 570/570 一致、GSE/ENCSR も 02 の knockTF_meta と一致。
- **対比の一致は未確認**: TRAPT は DE を自分で再解析（Note A.1）し、入力の top-500 集合は未公開。自己mRNA は KnockTF 配布表の Log2FC を使うので、同じ処理である保証はない。
  KnockTF 表から作った「下降 top-500」に摂動 TR 自身が入る実験は TF パネル 400 中 214（54%）、「上昇 top-500」は 3（TRAPT の実際の集合では未確認）。

## 再現（reaggregated_author_output）
- TF パネル MRR: TRAPT 0.0671（報告 0.067）、Lisa 0.0572（0.057）、BART 0.0382（0.038）→ 一致。TRAPT の AUC 0.643（報告 0.643）一致。
  top-10 件数 88/78/47/29/6（TRAPT/Lisa/BART/i-cisTarget/ChEA3）、「Lisa より 13% 多い」= 88/78 = 1.128 で一致。表 `results/tables/r4_trapt_repro.tsv`。

## 自己mRNA の結果（主 = 事前指定）
- 候補 = TRAPT の 1,363 TR。各実験で自己遺伝子が表にない候補は中央値 173（範囲 44–895）。うち 42 TR はどの表にも出ない（AGO1/AGO2/KMT2A 等。旧記号 EIF2C1, MLL などで表にあり、**記号の版ずれ**が一因）。
- 真の TR が測定されている TF パネル集合: 740/800（370 実験）。ラベル置換で予測行列不変を確認。
- **主: MRR（TRAPT − 自己mRNA, 自己mRNA = −Log2FC, 保守側順位）: 0.0705 − 0.0075 = +0.063 [0.040, 0.097]（PMID 232 クラスタ）→ 事前規則では「TRAPT が上」**。
- ただし保守側順位は「未測定候補をすべて真の TR より上に置く」ため、自己mRNA の順位は必ず（未測定数 + 1）以上になり、top-10 率は構造的に 0 になる。
  **楽観側（測定内順位）では逆転**: 自己mRNA の MRR 0.285、差 −0.215 [−0.299, −0.146]; top-10 率 0.446 vs TRAPT 0.115（差 −0.331 [−0.452, −0.227]）。
  事後の探索値（測定内順位を 1,363 に比例換算）でも自己mRNA が上（差 −0.182 [−0.256, −0.122]）。|Log2FC| でも同じ傾向。
- 解釈: TRAPT の全順位が公開されていないため候補を縮小して TRAPT を採点し直せず、自己mRNA 側を上下の境界でしか評価できない。**境界が 0 を挟むので、結論は未測定候補の置き方に依存する**。
  事前規則に従い主判定は「TRAPT が上」と記録するが、これは未測定候補を最悪側に置いた仮定の帰結であり、同じ情報量（測定された候補）での比較では自己mRNA が大きく上回る。報告では両方を同じ解像度で示す。
- 感度: 真の TR 未測定を最下位で残す +0.060 [0.037, 0.095]; GSE/ENCSR 単位 +0.063 [0.044, 0.083]; Lambert TF に限る +0.066 [0.042, 0.099];
  実験単位（TRAPT は上昇/下降の良い方）+0.120 [0.074, 0.187]（いずれも保守側）。
- 原著の主要手法どうしの順位（TRAPT > Lisa > BART）は再集計で不変。自己mRNA を含めた首位は保守側で TRAPT、楽観側で自己mRNA。

## 限界・未確認
- TRAPT 入力集合と DE 表が未公開（対比・処理の一致は未確認）。KnockTF の Log2FC は表ごとに処理が異なり（P 値列が空の表 68/570 等）、厳密 0 は未測定と区別できない。
- 記号の版ずれ（旧記号）を照合していない（事前指定外。照合すると未測定候補が減り、境界の幅が狭まる見込み）。
- Lisa/BART などは候補ライブラリが違い、自己mRNA との対応差は作っていない（原著値を並記）。
- 測っているのは摂動 TR の同定であり、生理的な TF 活性への一般化はしない。

## 重複
- 570 実験は C017・BARTweb と同じ KnockTF v1 実験（Sample_ID 一致）。02（CollecTRI, Zenodo 7035528）の ID は DataSet_01_001 形式で 570/570 対応（TF・GSE 一致; 02 の logFC<−1 選抜に入るのは 260）。
  02 の knockTF_meta は自己遺伝子未測定を logFC=0 として持つ（48 件）ほか、表に値がある 7 件でも 0（版差）。05 はマウス KnockTF 2.0 で重複なし。表: `results/tables/r4_trapt_sources.tsv`。

## 表の README 断片
- `r4_trapt_selfmrna.tsv`: 共通列。metric = "MRR (rank<=1500)" または "top-10 rate"、eval_unit = 遺伝子集合（実験×上昇/下降）または実験。own_value は notes の順位の種類（保守側/楽観側/事後の比例換算）による。
- `r4_trapt_repro.tsv`: Fig. 2a TF パネルの報告値と再集計値。
- `r4_trapt_sources.tsv`: 570 実験の対応表（KnockTF v1 Sample_ID, GSE/ENCSR, PMID, 02 形式 ID, TF パネルか）。
