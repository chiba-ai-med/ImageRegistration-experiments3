# reviewer_response 残タスク (2026-12-09 時点)

このリポジトリ (ImageRegistration-experiments3) で残っている査読対応作業の一覧。
完了済みの内容・結果は `reviewer_response/README.md` を参照。

## 1. Kidney への aggPCA 統合（未完了）

aggPCA / aggPCA(LS) の kidney 出力自体は生成済み
(`reviewer_response/output/kidney/{aggpca,aggpca_ls}/`、gitignore 対象) だが、
下流への統合が未実施:

- [ ] `03_pairwise_cc_table.py` を kidney で再実行し、
      `tables/kidney_cc_*.csv` に aggpca / aggpca_ls を追加する。
- [ ] `04_spatial_block_bootstrap.py` を kidney で再実行し、
      aggpca 比較 (aggpca − metadata_baseline 等) の CI を追加する。
      **ブロッカー**: ディスク節約のため kidney の
      metadata_baseline / guidedpls_classbalanced / guidedpls_replication の
      フル `warped.txt` (各 ~1.4GB) を `warped_markers.txt` にトリム済み。
      04 の再実行にはフル warped が必要なので、先に
      `01_metadata_baseline.py` / `02_guidedpls_variants.py` / `00` キャッシュから
      kidney 分を再生成する (数分オーダー、ディスク残量に注意: 前回 98% 到達)。
- [ ] `05_figures.py` を kidney で再実行し、R1/R3 に aggpca を反映する。
- [ ] `README.md` の kidney セクションに aggpca の結果を追記する
      (現状 brain のみ記載)。
- [ ] kidney の aggpca / aggpca_ls の `warped.txt` もブートストラップ後に
      `warped_markers.txt` へトリムしてディスクを回収する。

## 2. Response to Reviewers 本文（このリポジトリ外、原稿側の作業）

- [ ] guided-CCA を追加実験から除外した理由を説明する文章を書く
      (数値不安定性・正則化依存性・計算コスト。sim リポジトリの結果とコードは保持)。
- [ ] multi-block PLS を実施しない理由を説明する文章を書く
      (paired samples が必要。メタデータ集約版は guided-PLS と実質同形)。
- [ ] brain での aggPCA(LS) が baseline を下回った件 (mean CC 0.103)、
      sim とは逆方向であることの扱いを決める
      (アーティファクトでないことは検証済み: 標準化版でも 0.124)。
- [ ] 統計の記述は全て CI ベースで書く。ブートストラップ p 値・BH 調整・
      「significant / 有意」は使用禁止 (通常のブートストラップ分布は観測差を
      中心とするため帰無分布ではない)。95% percentile CI が 0 をまたぐか
      どうかのみで記述する。

## 3. 他リポジトリの計画（このリポジトリでは作業なし、参照のみ)

- Pamona は `guidedPLS-experiments-sc` 側で対応予定 (計画変更なし)。
- granularity / imbalance / uncertainty の方針は変更なし。

## 4. 再生成に関するメモ

- `reviewer_response/output/` と `reviewer_response/cache/` は gitignore 対象。
  クローン直後は `00`→`01`→`06`→`02`→`03`→`04`→`05` の順で再生成する
  (Python: `/home/koki/anaconda3/envs/pytorch/bin/python3`。
  base anaconda の numpy は MKL エラーで動かない)。
- 大規模ベンチマーク (OT 各手法) の再実行は不要。既存の
  `output/{251208,kidney}/{method}/warped.txt` を再利用する。
