# TRAPT 事前指定（第4ラウンド, 自己mRNA基準線, 入力違い = different_input）

記録 2026-12-29 00:20 UTC（自己mRNAスコアは未計算）。
採点前に閲覧済み: 本文・補足 PDF（Supplementary Note A.1, A.10）、Supplementary Data 1/5/6、Source Data「Figure 2a-c」、GitHub の `new/script/3.11/Rank_all.py`。
Supplementary Data 6 から Fig. 2a の MRR を再計算済み（TF パネル: TRAPT 0.0671, Lisa 0.0572, BART 0.0382, i-cisTarget 0.0227, ChEA3 0.0056; top-10 件数 88/78/47/29/6）。

## 対象
- Zhang G, et al. **TRAPT: a multi-stage fused deep learning framework for predicting transcriptional regulators based on large-scale epigenomic data.**
  Nat Commun 2025;16:3611（Crossref 確認）, doi 10.1038/s41467-025-58921-0（PMC12003887）。補足は PMC OA（`pmc-oa-opendata` PMC12003887.1, 2026-12-29 取得, md5 記録）。
- 主図: **Fig. 2a（TF パネルのみ）**: KnockTF 570 実験の上昇・下降集合（各 top 500 DEG）を入力とし、真の TR の順位から top-10 件数・Top-N 曲線の AUC・MRR。
  本文: TRAPT の MRR 0.067 は Lisa 0.057 より 18%、BART 0.038 より 76% 高い; top-10 件数は Lisa より 13% 多い。
- 推した手法 = **TRAPT**。Fig. 2b,c（TcoF, CR）・2e,f（Cistrome 背景・Lisa ベンチ）は対象外。

## 原著の評価の定義（コードで確認）
- 単位 = 遺伝子集合（実験 × {上昇, 下降}）。Supplementary Data 6 = 570 行 × 手法 × {up, down} の真の TR の順位（Source Data の 1,140 行と多重集合で一致）。
- TF パネル = 真の TR が TRAPT ライブラリで TF ChIP 試料（`@Sample`）を持つ TR（Supplementary Data 1 から 1,026 TR）。該当 400 実験・800 集合・203 TR。
- MRR = 順位 ≤ 1500 の集合の 1/rank の平均。ランキングに無い TR は手法ごとの既定の最下位値（TRAPT 1352–1364, Lisa 1074, BART 916, i-cisTarget 263, ChEA3 1602）。
- top-10 件数 = 順位 ≤ 10 の集合数。AUC = 累積件数（N=1..10）の台形面積 /(10 × 全手法中の最大件数)。

## 既比較の確認
- 本文・補足を確認。摂動 TR 自身の発現を同じ課題・指標の競争相手とした箇所はない → 未比較。

## 入力の違いと対比の確認
- 手法の入力は上昇・下降それぞれ top 500 遺伝子の集合（順位情報なし）。自己mRNA は連続値（自己遺伝子の logFC）を使う → **different_input**。直接比較の分母に足さない。
- TRAPT の DE は著者が再解析（Note A.1: プローブ平均、ゼロ除去、log2、FC、≥3 試料で limma）。著者の DE 表・入力集合は未公開。
  自己mRNA の入力には同じ Sample_ID の **KnockTF v1 limma 表**（C017 Zenodo 11391962 の配布物）を用いる。TRAPT の著者は KnockTF の開発元で同じ処理と推測されるが、
  **同一表であることは未確認**（対比の一致は Sample_ID・TF・GSE・試料数で照合するのみ）。この不一致の可能性を限界として明記する。

## 自己mRNA の定義（採点前に固定）
- 各実験・各候補 TR c: KnockTF v1 表の遺伝子 c の Log2FC。向き: すべて KD/KO → **主: −Log2FC**（低いほど摂動らしい）。感度: |Log2FC|。
- 候補集合: TRAPT ライブラリの全 TR（Supplementary Data 1 の一意 TR 名, 1,363; TRAPT は全 TR を順位づけるため）。
- 自己遺伝子が表にない候補は NaN（ゼロ埋めしない）。TRAPT の全順位が無いので候補を縮小して TRAPT を再採点できない →
  自己mRNA の順位は **主 = 保守側**（未測定候補をすべて真の TR より上に置く: 測定内順位 + 未測定数）、感度 = 測定内順位（楽観側）。
  真の TR 自身が未測定の実験は自己mRNA の順位が定義できないので、主比較から除き件数を記録（感度: その実験を自己mRNA 最下位 1,363 として残す）。
- 自己mRNA は実験ごとに 1 つの順位なので、同じ実験の上昇・下降の 2 集合に同じ値を割り当てる（原著の単位 = 集合を保つ）。PMID クラスタの再標本化で依存を扱う。
- 予測行列は正解ラベルなしで作り、ラベル置換で不変であることを検査する。

## 主要比較（採点前に固定）
1. **主**: TF パネル（800 集合）で **TRAPT vs 自己mRNA の MRR**（順位 ≤ 1500 の規則を両者に適用; 差 = TRAPT − 自己mRNA）。単位ごとの逆順位の差を PMID クラスタで対応ブートストラップ。
2. 副: top-10 件数（集合単位の 0/1 の差）、実験単位（上昇・下降のうち良い方の順位）での MRR 差、Lisa・BART の原著値の並記（候補集合が違うため自己mRNA との対応差は作らない）。
3. 感度: (a) 楽観側の自己mRNA 順位、(b) |Log2FC|、(c) 真の TR 未測定の実験を最下位で残す、(d) GSE/ENCSR 単位の再標本化、(e) 真の TR が Lambert TF に限る。
- 原著の主要手法どうしの順位（TRAPT > Lisa > BART）が変わったかと、自己mRNA を含めた首位が変わったかを分けて書く。

## 不確かさ・判定規則
- 再標本化単位: Supplementary Data 5 の PubmedID（ENCODE 由来は 22955616 で 1 クラスタ）。欠損時は ProfileID。B=2000, seed 20261228, 95% パーセンタイル区間。
- 判定: 区間が 0 を含まず正 → TRAPT が上、負 → 自己mRNA が上、0 を含む → 判定できない。

## 共有の条件
- C017・BARTweb と Sample_ID・TF・Profile.ID が一致する実験だけ KnockTF v1 表を共有する。手法値（順位）は共有しない（入力集合と版が違う）。

## 計算量
- 570 実験の表読み込みと順位計算のみ（数分）。

## 変更 (post-hoc)
記録 2026-12-29（自己mRNA の結果を閲覧後）。主要比較・判定規則の変更はない。
- 実装: Source Data と Supplementary Data 6 の照合を「手法ごとの多重集合」に変更（行の対応は手法間で一致しないため。値の多重集合は全手法で一致）。
- 追加（事後の探索、判定に使わない）: 測定内順位を 1,363 に比例換算した自己mRNA 順位（rank × 1363 / 測定候補数）。
  保守側（主）と楽観側で符号が逆転し、主判定が未測定候補の置き方の仮定に依存することが分かったため、中間の目安として示す。
- 記録: 未測定候補の一部は記号の版ずれ（AGO1 = EIF2C1 など）による。事前指定外のため照合していない。
