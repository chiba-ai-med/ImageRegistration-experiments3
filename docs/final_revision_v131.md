# 改訂版確定記録 (v1.3.1 対応・qGW行順修正・有効ランク規則) — 2026-12-22

対象: BIOINF-2026-2613 改訂稿の Fig. 3（脳 251208）と Suppl. Fig. S2（腎臓）。
開始時 SHA: `d4b0de3309fea957bba3cd6d14a155c1563ddb2c`（作業ツリーはクリーン）。
本書は `docs/revision_summary.md`（397f9c5 時点）を部分的に置き換える。
guidedPLS v1.3.1 の数値検証そのものは `reviewer_response/v1.3.1_check/summary.md` を参照。

## 1. 今回確定した3つの変更

### 1.1 qGW の行順バグ修正（最重要）

`src/myqgw.py` の転送ループは局所輸送計画をターゲットクラスタ j=0..29 の順に
連結し、結果の行（ターゲットスポット）を**クラスタ連結順のまま** warped.txt に
保存していた。評価側（`src/evaluate.R::cor_combination`）は行が元のスポット順で
あることを前提に Pearson 相関を取るため、公開済みの qGW の CC は行がずれた
値だった。

- **証明とテスト**: `reviewer_response/scripts/07_qgw_roworder_test.py`（19項目、
  全PASS）。既知の恒等輸送（非連続分割 part2=[1,0,1,0]、信号 [1,2,3,4] →
  クラスタ順 [2,4,1,3] → 復元 [1,2,3,4]、自己相関1）、独立な密行列積との厳密
  一致、未復元・gather（逆向き）・二重適用の検出、POT 0.9.4 実物での
  `emd_1d` 入力順返却・`format_partitioned_graph` のブロック内昇順の確認を含む。
- **唯一正しい復元**: `target_order = np.concatenate([np.flatnonzero(part2==j)
  for j in range(30)])`; `restored[target_order,:] = cluster_ordered`（scatter、1回）。
- **旧 plan の再利用検証**: `reviewer_response/scripts/08_qgw_verify_fix.py`。
  plan.pkl には分割ラベルが無いため、KMeans(30, random_state=0, n_init="auto")
  を同条件で再計算（pot_0.9.4 環境: Python 3.12.4 / numpy 2.0.0 / sklearn 1.5.1 /
  POT 0.9.4）し、(i) 保存済み全局所ブロックの形状が再計算分割サイズと一致、
  (ii) T_global 周辺分布がクラスタ質量と一致、(iii) **旧方式（クラスタ順）での
  再構成が保存 warped.txt とビットレベル一致**（最大絶対差: 脳 ≤1.3e-15、腎
  ≤1.4e-16）の3条件を全14条件（2組織×7ε）で確認。全条件 PLAN_REUSED —
  **qGW の再実行は不要**だった。検証表:
  `reviewer_response/tables/{ds}_qgw_roworder_check.csv`。
- **修正出力**: `reviewer_response/output/{ds}/qgw_fixed/{ε}/`
  （warped_markers.txt = マーカー列のみ・元の行順、cc.csv、meta.json、
  データセット毎の target_order.npy）。旧 `output/{ds}/qgw/` は無変更。
- **`src/myqgw.py` 本体を修正**: 保存前に復元（置換検証 assert 付き）、
  分割・行順・入力SHA256・版を sidecar（plan.pkl.sidecar.npz / .meta.json）に
  記録。今後の再実行は修正済み経路のみ（08 の復元は旧出力限定なので
  二重適用は起きない）。

**数値（mean CC、修正前→修正後）**

| | 旧(保存値) | 修正後 | 備考 |
|---|---|---|---|
| 脳 ε=1E+10（旧best） | +0.0138 | −0.0492 | |
| 脳 その他6条件 | −0.0059 | −0.0337 | 新best ε=1E+11（同率、数値微差） |
| 腎 全7条件 | −0.0335 | **+0.4746** | 7条件とも plan 同一 |

復元で移動した行: 脳 39,884/39,891、腎 177,369/177,369。
脳では修正後も OT は機能しない（むしろ負へ）。腎では qGW は皮質/髄質軸を
実際に回収しており（FigS2a パネルで旧版の水平縞が消え皮質=高・髄質=低の
構造が出現）、CC 0.475 [0.410, 0.539]。ただし metadata baseline 0.631、
guided-PLS 0.779 より明確に下（対応差 guided-PLS − qGW = +0.303
[0.233, 0.373]、CI は0を跨がない）。
**「qGW はほぼゼロ」という記述は脳では維持、腎では撤回・修正が必要。**

### 1.2 公式 aggrPCA（guidedPLS 1.3.1）を主比較に

- スクリプト: `reviewer_response/scripts/09_aggpca_official.R`（公式
  `aggrPCA()`、.libPaths は検証用 `reviewer_response/v1.3.1_check/Rlib`
  [guidedPLS 1.3.1、読み取りのみ]、R 4.5.1 / OpenBLAS、k=18(脳)/3(腎)、
  `stopifnot(fit$k==r)`、警告保存）→
  `reviewer_response/scripts/10_aggpca_official_warp.py`（生スコア・
  kd_tree 11近傍・非加重平均 = aggPCA系で従来通り、guided-PLS 系の
  列標準化とは混ぜない）。
- 出力: `reviewer_response/output/{ds}/aggpca_official{,_ls}/`。
- 検証: 全ペアの CC が v1.3.1 検証（条件C）と最大偏差 ≤8.3e-17 で一致
  （スクリプト内 assert、閾値 1e-9）。
- 脳はカテゴリ194中 **117使用・77除外**（公式仕様: 両側非空のみ、警告で明示。
  除外内訳 Y1側空47 + Y2側空30）。腎は4カテゴリ全共有で旧結果と完全一致。
- 旧 `06_aggpca.py`（和集合194+ゼロ埋め、sim リポジトリ移植）は
  **感度分析として保持**（出力・表の aggpca / aggpca_ls 行）。

**脳の結論が変わる（10×10, B=2000）:**

| 手法 | mean CC [95% CI] | guided-PLS (0.338) との対応差 |
|---|---|---|
| aggrPCA unit（公式） | 0.297 [0.271, 0.322] | +0.040 [0.028, 0.052] → **guided-PLS が有意に上** |
| aggrPCA LS（公式） | 0.357 [0.340, 0.374] | −0.020 [−0.042, +0.001] → **区別不能（CIが0を跨ぐ）** |
| （参考）旧 unit 移植版 | 0.350 | −0.013 [−0.034, +0.008]（区別不能） |
| （参考）旧 LS 移植版 | 0.103 | baseline未満 |

- 「LS は baseline 未満で失敗」は**和集合ゼロ埋め処理の産物**（同一定式化で
  共有117カテゴリに揃えると Python 移植と公式Rはビット一致 = v1.3.1 検証の
  B=C）。公式 LS は baseline を +0.185 [0.157, 0.213] 上回る。
- 公式では unit−LS = −0.060 [−0.086, −0.035]（脳では LS が unit より上）。
- 腎: unit 0.776 / LS 0.709（旧と同値; guided-PLS − unit = +0.003
  [−0.012, +0.016] 区別不能、guided-PLS − LS = +0.070 [0.054, 0.086]）。
- **Methods には両手法のカテゴリ処理の差を明記**（guided-PLS は194カテゴリの
  交差共分散をそのまま使う／aggrPCA は両側非空117カテゴリの класс平均。
  「同一の集約入力」とは書かない）。

### 1.3 有効ランク規則（腎臓 guided-PLS 3成分）

- 規則: 列標準化・近傍探索の**前に** r を有効ランク
  `sum(d_i/d_1 > 1e-8)` で打ち切る（既存規則は未規定だったため指示通り
  1e-8 を採用; 先頭特異値が0/非有限なら明示エラー）。
  実装: `src/Functions.R::kNNWarping`（guidedPLS オブジェクトは `$res$d`、
  直接 `$d` を持つ fit にも対応）と
  `reviewer_response/scripts/00_replicate_guidedpls.py::knn_warp(d=)`（02 の
  変種も同じ規則、各変種は固有の特異値で判定）。
- 腎 d = (575.75, 400.58, 320.24, 5.1e-13) → 有効ランク3。第4軸は数値ゼロで
  solver 依存（v1.3.1 検証: r=4 だと旧/SVD/QR で CC 0.7796/0.7822/0.7749 と
  揺れる; r=3 では3者とも 0.7788275995・近傍差0）。
- 本番出力: `reviewer_response/scripts/11_guidedpls_effrank.R` が保存済み
  fit（output/kidney/guidedpls/guidedpls.RData、無変更）から再ワープ →
  `reviewer_response/output/kidney/guidedpls_effrank/`。
  **CC = 0.7788275995**（検証値と 1e-9 以内で一致を assert）。
- 変種（Python連鎖）: replication 0.7788、class-balanced 0.731→**0.742**
  （いずれも有効ランク3; 旧4成分の cc は各ディレクトリの
  cc_pre_rankrule.csv に保存）。
- 脳は全変種で有効ランク ≥ 18（original 118 / classbalanced 102 / coarse 87、
  第18成分の d18/d1 ≥ 2.8e-6 > 1e-8）のため**不変・再実行なし**。
- 腎の結論は不変: guided-PLS 0.779 [0.762, 0.788] > baseline 0.631、
  対応差 +0.148 [0.125, 0.179]。
- 旧 r=4 の値 0.779576 は診断値として meta に記録。旧挙動の再現には
  kNNWarping のランクガードを外す（または閾値0）必要がある点に注意。

## 2. 入力と出典の一覧（集計は全てここから）

| 手法（表記） | 入力ファイル | 由来 |
|---|---|---|
| qgw（7ε） | `reviewer_response/output/{ds}/qgw_fixed/{ε}/{cc.csv,warped_markers.txt}` | 検証済み旧 plan + 行順復元（08） |
| frlc, lrgw, ir_*（6種） | `output/{ds}/{method}/.../{cc.csv,warped.txt}` | 公開パイプライン（無変更） |
| guidedpls（脳） | `output/251208/guidedpls/{cc.csv,warped.txt}` | 公開パイプライン（無変更; 有効ランク118≥18） |
| guidedpls（腎） | `reviewer_response/output/kidney/guidedpls_effrank/` | 保存fit + 有効ランク規則（11） |
| aggpca_official{,_ls} | `reviewer_response/output/{ds}/aggpca_official{,_ls}/` | 公式 aggrPCA 1.3.1（09→10） |
| aggpca{,_ls}（感度） | `reviewer_response/output/{ds}/aggpca{,_ls}/` | 和集合移植版（無変更） |
| metadata_baseline ほか変種 | `reviewer_response/output/{ds}/...` | 既存（腎の replication/classbalanced のみ r=3 で再計算） |

- 行順・スポット数は 04 が全手法で検査（n2 不一致は除外+表示）。
- 腎 lrgw は既知の退化（全rankでNaN出力・非ゼロ終了）のため表では NaN の
  まま（0 に置換しない）、bootstrap からは理由表示付きで除外。
- 脳の frlc(50)・ir_sum_sitk_rigid はほぼ定数出力で相関が未定義になる既知例
  （README 記載済み、変更なし）。

## 3. 再現コマンド

```bash
# 0) 行順バグの単体テスト（全19項目PASSが前提条件）
~/anaconda3/envs/pot_0.9.4/bin/python reviewer_response/scripts/07_qgw_roworder_test.py
# 1) qGW: 旧plan検証 + 修正出力（2組織）
~/anaconda3/envs/pot_0.9.4/bin/python reviewer_response/scripts/08_qgw_verify_fix.py 251208
~/anaconda3/envs/pot_0.9.4/bin/python reviewer_response/scripts/08_qgw_verify_fix.py kidney
# 2) 公式 aggrPCA（fit → 転送・評価）
~/anaconda3/envs/r-guidedpls/bin/Rscript reviewer_response/scripts/09_aggpca_official.R 251208
~/anaconda3/envs/r-guidedpls/bin/Rscript reviewer_response/scripts/09_aggpca_official.R kidney
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/10_aggpca_official_warp.py 251208
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/10_aggpca_official_warp.py kidney
# 3) 腎 guided-PLS 有効ランク + Python変種
~/anaconda3/envs/r-guidedpls/bin/Rscript reviewer_response/scripts/11_guidedpls_effrank.R
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/00_replicate_guidedpls.py kidney
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/02_guidedpls_variants.py kidney
# 4) 集計 → bootstrap → 図（両組織; 03→04→05 の順）
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/03_pairwise_cc_table.py {251208,kidney}
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/04_spatial_block_bootstrap.py {251208,kidney}
~/anaconda3/envs/pytorch/bin/python3 reviewer_response/scripts/05_figures.py {251208,kidney}
# 5) 論文パネル
~/anaconda3/envs/pytorch/bin/python3 src/render_method_comparison.py 17 60 07_qGW   # → main/figS2aへコピー
~/anaconda3/envs/pytorch/bin/python3 src/render_cc_barplot.py 251208 plot/Figures/main/Fig3b_brain_cc_summary.png plot/Figures/main/Fig3b_brain_cc_summary_legend.png
~/anaconda3/envs/pytorch/bin/python3 src/render_cc_barplot.py kidney plot/Figures/supplementary/figS2_kidney/FigS2b_kidney_cc_summary.png plot/Figures/supplementary/figS2_kidney/FigS2b_kidney_cc_summary_legend.png
```

実行環境: Linux 6.8.0、93GB RAM。R 4.5.1（conda r-guidedpls、OpenBLAS 0.3.30、
RANN 2.6.2、guidedPLS 1.3.1 は `reviewer_response/v1.3.1_check/Rlib` から
読み取り専用で使用し `find.package`/`packageVersion` を 09 のログ・meta に記録。
脳 guided-PLS 本体は再実行しておらず solver は旧結果のまま＝1.2.0 SVD 経路、
v1.3.1 の auto も SVD を選ぶことを v1.3.1_check で確認済み）。Python は
pot_0.9.4 環境（POT 0.9.4 / sklearn 1.5.1 / numpy 2.0.0、qGW 検証）と
pytorch 環境（sklearn 1.7.2 / numpy 1.26.4、集計・図）。
bootstrap は seed 20261208、B=2000、グリッド 6/10/14（主 10×10）、全手法で
同一ブロック再抽出（paired）。OT のパラメータは従来規則（ペア平均CC最大）を
修正後の値で再適用: 脳 qgw 1E+11（旧 1E+10）、腎 qgw 1E+10。CI は
「パラメータ選択後」の区間である旨をキャプションに記載すること。

## 4. テスト結果（すべて実施済み・PASS）

| テスト | 結果 |
|---|---|
| 07 行順単体テスト 19項目（恒等・密行列照合・誤修正検出・POT実地） | 全PASS |
| 08 plan検証: ブロック形状・周辺分布・旧方式再構成一致（14条件） | 全PASS（再構成 ≤1.3e-15） |
| 10 公式aggrPCA: 全ペアCCを独立検証値（v1.3.1条件C）と照合（≤1e-9） | PASS（≤8.3e-17） |
| 11 腎effrank: 有効ランク=3 assert、CC=0.7788275995 と 1e-9 で一致 | PASS |
| 保存ファイルからの独立CC再計算（qgw両組織best、腎effrank） | 一致 |
| 00_source パネルのバイト一致（レンダラ設定の同一性確認） | 一致 |
| `git diff --check` | 問題なし |

## 5. 図・表の対応（差し替え対象）

| 図 | ファイル | 変更 |
|---|---|---|
| Fig. 3a qGWパネル | `plot/Figures/main/Fig3a_brain_alignment_07_qGW.png` | 差し替え（縦縞アーティファクト消失; ε=1E+11）。他パネルは不変 |
| Fig. 3b CCバー | `plot/Figures/main/Fig3b_brain_cc_summary.png`（+PDF: `reviewer_response/figures/pdf/`） | qGW バーが −0.036±0.13 に（他は不変） |
| Fig. S2a qGWパネル | `plot/Figures/supplementary/figS2_kidney/FigS2a_kidney_alignment_07_qGW.png` | 差し替え（皮質/髄質構造が出現; ε=1E+10） |
| Fig. S2b CCバー | `...figS2_kidney/FigS2b_kidney_cc_summary.png`（+PDF） | qGW 0.475、guided-PLS 0.7788（視覚上は同じ高さ） |
| 回答書図 R1/R3 | `reviewer_response/figures/{ds}_R{1,3}_*.png` | 公式aggrPCA 2行を追加、qGW・腎guided-PLS更新 |
| 表 | `reviewer_response/tables/*`（cc_per_pair_*, bootstrap_*, qgw_roworder_check 等） | 全面更新 |

点群スライスパネル（4–18万点）はベクタ化すると巨大になるため従来通り
PNG（150dpi相当, 1200×1200px）のみ。バー図は PNG + PDF 両方を用意。
legend・cost_time・cost_memory・他の alignment パネルは**不変**
（cost パネルはベンチマーク由来で今回の修正と無関係、既に最新を確認済み）。

## 6. 原稿への最小差し替え案（英文）

**Methods (OT comparison):** after the sentence describing the quantized GW
transfer, add —
> "The transported signal was re-indexed from the solver's
> cluster-concatenated target order back to the original spot order before
> evaluation; a unit test with a known identity transport verifies this
> restoration (Supplementary Code)."

**Methods (aggregated PCA):** replace the description of the aggregated-PCA
baseline with —
> "As a label-aggregation baseline we used the official `aggrPCA()`
> implementation (guidedPLS ≥ 1.3.1) with unit-norm and least-squares
> projections, using the k = 18 (brain) / k = 3 (kidney) leading components.
> `aggrPCA()` aggregates only categories observed in both modalities
> (117 of 194 CCF regions for the brain pair); guided-PLS itself uses the
> full cross-covariance over all 194 categories, so the two methods consume
> the label information differently. All 39,891 target spots are retained in
> the evaluation. A variant that keeps the union of categories with
> zero-filled missing rows is reported as a sensitivity analysis."

**Methods (components):** add —
> "For signal transfer we used the leading components up to the numerical
> rank of the cross-covariance matrix (singular values with
> d_i / d_1 > 1e-8): 18 components for the brain pair and 3 for the kidney
> pair, whose fourth singular value is numerically zero and whose axis is
> therefore solver-dependent."

**Results (brain):** qGW numbers change sign but not conclusion —
> "All OT-based methods failed on the brain pair (mean CC between −0.05 and
> 0.01 across all regularisation settings)."
and the aggregated-PCA sentence —
> "Aggregated PCA with least-squares projection was statistically
> indistinguishable from guided-PLS (mean CC 0.357 vs 0.338; paired
> difference −0.020, 95% block-bootstrap CI −0.042 to +0.001), whereas the
> unit-norm projection was lower (0.297; paired difference +0.040,
> CI +0.028 to +0.052)."

**Results (kidney):** replace the OT sentence —
> "On the kidney pair, quantized GW recovered the cortico-medullary axis
> (CC 0.475, 95% CI 0.410–0.539) but remained well below both the
> metadata-only baseline (0.631) and guided-PLS (0.779; paired difference
> +0.303, CI 0.233–0.373)."
and the guided-PLS value 0.780 → 0.779 (three informative components).

**Figure captions:** Fig. 3b / S2b — add "OT parameters were selected by
mean CC; intervals are therefore post-selection." S2a — keep the LR-GW
absence note (degenerate output, no usable warp).

**Response to Reviewers（経緯メモ、回答書用）:** during revision we found and
fixed a row-ordering defect in our qGW post-processing (transported rows were
saved in the solver's cluster order); all stored transport plans were
verified block-by-block and re-used, only the final row order changed. This
improves qGW on the kidney pair (−0.03 → 0.475) and slightly lowers it on
the brain pair (+0.01 → −0.03); no conclusion about guided-PLS changes. We
also adopted the official `aggrPCA()` implementation (shared categories
only), which revises the aggregated-PCA LS result on the brain pair
(0.103 → 0.357): the earlier failure was caused by our union-category port,
not by the LS projection itself. We report both versions.

## 7. 再計算と再利用の範囲

- **再利用（検証の上）**: qGW の全14 plan.pkl（形状+周辺分布+再構成一致）、
  腎 guided-PLS の保存 fit（RData）、v1.3.1_check の入力キャッシュ
  （CSV とのビット一致記録あり）と Rlib、公開済み frlc/lrgw/ir/脳guidedpls/
  metadata_baseline/脳変種の出力。
- **再計算**: qGW の転送・評価（全14条件、plan から）、公式 aggrPCA
  （4 fit + 転送）、腎 guided-PLS 転送（r=3）、腎 Python 変種、03/04/05 の
  集計・bootstrap・図、Fig3a/3b・FigS2a/S2b の該当パネル。
- **実行せず**: OT/IR/前処理/ワークフローの再実行、脳 guided-PLS・脳変種の
  再計算（有効ランク≥18で不変）、guided-CCA・Multi-block PLS・他リポジトリ。
- 旧結果（output/ 以下、docs/revision_summary.md の記録値）は一切上書き
  していない。reviewer_response/output と cache は gitignore 下（従来通り、
  表とスクリプトから再生成可能）。commit / push / PR は行っていない。

## 8. 未解決・注意点

- `workflow/evaluation.smk` の qgw 評価ルールは旧 warped.txt を読む。
  パイプラインを将来フル再実行すれば修正済み `src/myqgw.py` が正しい行順で
  warped.txt を再生成し、同ルールのままで整合する（今回はディスク制約もあり
  再実行せず、検証済み plan からの修正出力で代替）。
- 図の最終合成（パネル結合）はリポジトリ外の作業（従来通り）。
- qGW 1E+10 の plan だけ他6条件と異なる（ε が最適化経路に影響した形跡は
  1条件のみ）。選択規則上の best が脳で 1E+10→1E+11 に変わった。
- kidney の 4 成分版・変種の旧 cc は `cc_pre_rankrule.csv` として各出力
  ディレクトリに保存（gitignore 下）。
