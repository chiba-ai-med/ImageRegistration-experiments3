# Revision 追加解析(空間ベンチマーク): 結果と考察(最終版)

> **2026-12-22:** superseded in part by `docs/final_revision_v131.md` (qGW row-order fix, official aggrPCA as main aggregated-PCA comparison, kidney effective-rank rule). Numbers below reflect the state at commit 397f9c5.

Bioinformatics BIOINF-2026-2613(Major Revision)の査読コメントに対応する、
このリポジトリ(ImageRegistration-experiments3 = 本文 Fig. 3 ブレイン +
Suppl. Fig. S 腎臓)での追加解析のまとめです。原稿と Response to Reviewers
の根拠資料として使います。シミュレーション側のまとめは
`guidedPLS-experiments-sim/docs/revision_simulation_summary.md` を参照。

- 追加解析の実行日: 2026-12-08〜09
- 実装・手順・詳細な数値: `reviewer_response/README.md`
- 数値の出典: `reviewer_response/tables/`(本書の CI は特記しない限り
  paired spatial block bootstrap、10×10 ブロック、B=2,000、シード 20261208 の
  95% percentile CI。本書の全数値は生成済みテーブルと機械照合済み)
- 統計の記述方針: **p 値・BH 調整・「有意 / significant」は使わない。**
  通常のブートストラップ分布は観測差を中心とし帰無分布ではないため、
  そこから得た符号割合は帰無 p 値にならない。95% CI が 0 をまたぐか
  どうかのみで記述する。

## 1. 要点

1. **guided-PLS はこの空間ベンチマークで機能する唯一の非自明なアライメント
   手法だが、Metadata-aggregated PCA(unit)と区別できなかった。** ブレインで
   guided-PLS 0.338 対 aggregated PCA 0.350(対応差 −0.013 [−0.034, +0.008]、
   CI が 0 をまたぐ)、腎臓で 0.780 対 0.776(+0.003 [−0.013, +0.018]、同)。
   sim リポジトリの結論(「ラベル集約が性能の大半を説明し、aggregated PCA は
   同等で安価なベースライン」)は実データでも成り立つ。この結果をそのまま
   採用する。
2. **メタデータのみのベースライン(カテゴリ平均の定数割当)だけで、全 IR /
   OT 手法を上回る。** ブレイン 0.173(IR 最良 0.132、OT ≈ 0)、腎臓 0.631
   (IR ≤ 0.011、OT ≤ 0)。ラベルがタスクの多くを担っていることは隠さず
   記載する。guided-PLS はそのベースラインをさらに上回る(ブレイン +0.165
   [0.139, 0.189]、腎臓 +0.148 [0.127, 0.178]、いずれも CI は 0 をまたがない)。
3. **粗いラベル(coarse)への感度: ブレインでは coarse の方が高かった。**
   0.364 対 0.338、対応差(coarse − original)+0.026 [+0.017, +0.036]。
   「粒度に鈍感」ではなく、この方向の事実をそのまま記載する(5 章)。
4. **aggregated PCA(LS)はブレインで失敗し(0.103、ベースライン未満)、
   腎臓では機能した(0.709、ベースライン超)。** sim(LS が最良)とブレインは
   逆方向。K 依存性(カテゴリ数 194 対 4)として両方の結果を記載する。
5. **Fig. 3B の CC 差は spatial block bootstrap の 95% CI で裏付けた。**
   guided-PLS 対 IR/OT の対応差の CI(ブレイン: IR に対し ≈ +0.21、OT に
   対し ≈ +0.32)はどのブロックサイズでも 0 をまたがない。素朴な
   spot 単位の Pearson p 値は擬似反復のため意図的に使わない。

## 2. 追加実験の目的と実験条件

既存パイプラインの出力(`output/{251208,kidney}/`)は一切変更・再計算せず、
追加分はすべて `reviewer_response/` に置いた。OT / IR の再実行はしていない。

| 実験 | 目的(対応コメント) | スクリプト |
|---|---|---|
| guided-PLS+kNNWarping の Python 完全複製 | 以後の変種の土台の検証(R1-3) | `00_replicate_guidedpls.py` |
| メタデータのみベースライン | 「ラベルだけで説明できるか」(R2-3) | `01_metadata_baseline.py` |
| class-balanced C / coarse ラベル変種、C の定量化 | C の不均衡・粒度感度(R2-1, R1-7) | `02_guidedpls_variants.py` |
| 全手法・全ペア CC 集計 | 評価の透明化(R1-4/R2-5) | `03_pairwise_cc_table.py` |
| paired spatial block bootstrap | CC 差の不確実性(R3) | `04_spatial_block_bootstrap.py` |
| 図 R1–R4 | 上記の可視化 | `05_figures.py` |
| Metadata-aggregated PCA(unit / LS) | ラベル誘導型競合手法(R2-3, R3; sim と同一定式化) | `06_aggpca.py` |

共通条件: ブレイン = 47,734 source spots × 173 脂質 / 39,891 target spots ×
1,120 遺伝子、アノテーション 194 union カテゴリ(共有 117、source のみ 47、
target のみ 30)、マーカー 40 ペア(HexCer 10 + SM 10 × {Mog, Sox10})。
腎臓 = 12,275 × 422 / 177,369 spots、4 カテゴリ(CO, ISMO, IM, OSMO、全共有)、
1 ペア(FA 22:6 × Slc27a2)。warping は全手法共通の kNNWarping(r=18 次元、
k=11、近傍の非加重平均; aggPCA のみ sim の評価に合わせ score の標準化なし)。

複製の検証: ブレイン max|ΔCC| = 0(warped 相関 1.0000)、腎臓 ΔCC = 0.0006
(相関 0.9651; 第 4 成分がほぼゼロ特異値で回転不定のため。許容済み)。

## 3. 比較手法と評価指標

- 比較手法: guided-PLS(published)、その複製、class-balanced 変種、coarse
  変種(ブレインのみ)、metadata-only baseline、aggPCA(unit)、aggPCA(LS)、
  IR 6 種(ANTsPy rigid/affine × sum/anatomy、SimpleITK rigid × sum/anatomy)、
  OT 3 種(qGW、FRLC、LR-GW; 各パラメータのうち平均 CC 最良のものを対応
  比較に使用: ブレイン qgw 1E+10 / frlc 50 / lrgw 20、腎臓 qgw 1E+10 /
  frlc 20 / lrgw 10)。
- 評価指標: warp した source マーカーと target 遺伝子マーカーの Pearson
  相関(CC)。published パイプラインと同一の target spots・マーカー・
  相関コードパス。
- 不確実性: target 空間を g×g グリッドのブロックに分割し、ブロックを
  復元抽出で再標本化(spot 単位ではない)。全手法に同一の再標本化ブロック
  を適用した対応比較。g = 6, 10, 14(ブレイン 35 / 95 / 179 ブロック、
  spots/block 中央値 1,257 / 438 / 229; 腎臓 35 / 91 / 173)。

## 4. 主要な結果

### 4.1 ブレイン(Fig. 3 データセット、40 ペア平均)

| 手法 | mean CC [95% CI] |
|---|---|
| guided-PLS(coarse ラベル、128 領域) | 0.364 |
| metadata-aggregated PCA(unit) | 0.350 [0.314, 0.385] |
| guided-PLS(original) | 0.338 [0.312, 0.359] |
| guided-PLS(class-balanced C) | 0.231 |
| metadata-only baseline | 0.173 |
| IR 最良(ANTsPy rigid, sum) | 0.132 |
| metadata-aggregated PCA(LS) | 0.103 |
| OT(qGW / FRLC / LR-GW) | −0.003 / 0.000 / −0.003 |

対応差(10×10; 6×6・14×14 でも方向は同じ):

| 比較 | 差 [95% CI] | CI と 0 |
|---|---|---|
| guided-PLS − baseline | +0.165 [+0.139, +0.189] | またがない |
| guided-PLS − IR 最良(ANTsPy rigid, sum) | +0.206 [+0.185, +0.228] | またがない |
| guided-PLS − qGW | +0.324 [+0.295, +0.351] | またがない |
| coarse − original | +0.026 [+0.017, +0.036] | またがない |
| guided-PLS − aggPCA(unit) | −0.013 [−0.034, +0.008] | **またぐ** |
| aggPCA(unit) − baseline | +0.179 [+0.147, +0.209] | またがない |
| class-balanced − baseline | +0.059 [+0.030, +0.084] | またがない |
| aggPCA(LS) − baseline | −0.069 [−0.096, −0.042] | またがない(負) |

C(cross-association)の定量化: 上位 10 領域が ‖C‖ 寄与の 56%、片側にしか
存在しない 77/194 カテゴリが 15.6% を占める。C の実効ランクは original 2.39、
class-balanced 1.07、coarse 2.10(`251208_variant_summary.csv`)。

### 4.2 腎臓(Suppl. データセット、1 ペア)

| 手法 | CC [95% CI] |
|---|---|
| guided-PLS | 0.780 [0.761, 0.790] |
| metadata-aggregated PCA(unit) | 0.776 [0.764, 0.787] |
| guided-PLS(class-balanced) | 0.731 |
| metadata-aggregated PCA(LS) | 0.709 [0.691, 0.724] |
| metadata-only baseline | 0.631 [0.584, 0.659] |
| IR 最良(ANTsPy affine, sum) | 0.011 |
| OT | qGW −0.033; FRLC・LR-GW は退化出力(CC 未定義/除外) |

対応差(10×10): guided-PLS − baseline +0.148 [+0.127, +0.178];
guided-PLS − aggPCA(unit) +0.003 [−0.013, +0.018](**0 をまたぐ**);
aggPCA(unit) − baseline +0.145 [+0.113, +0.188];
guided-PLS − aggPCA(LS) +0.070 [+0.053, +0.089];
aggPCA(LS) − baseline +0.078 [+0.047, +0.116](ブレインと異なり正)。

## 5. coarse 版と他の実験条件の違い

- **coarse 変種の定義**(`02_guidedpls_variants.py`): CCF の皮質層ラベル
  「…, layer X」サフィックスを正規表現で除去し親領域へ併合(194→128
  カテゴリ)。**CCF 階層のみを使い、恣意的な併合はしない。** 重み付けは
  original と同じ class-sum。ラベル以外(入力、r=18、k=11、評価)はすべて
  original と同一。
- 結果はブレインで coarse が高い(+0.026 [+0.017, +0.036])。ただしこれは
  このデータセット・マーカーセット・この 1 通りの CCF 粗化に限った結果で
  あり、「粗いラベルが一般に良い」ことは主張しない。
- 腎臓は 4 カテゴリで階層がないため granularity 解析はブレインのみ。
- class-balanced 変種は C を class-sum でなく class-mean で構成(各カテゴリ
  等重み)。original より低い(0.231 / 0.731)が baseline は上回る。
- aggPCA は guided-PLS と同じメタデータ・同じ warping を使うが、潜在空間の
  構成が異なる(カテゴリ平均行列の連結 SVD; 成分数は min(18, K−1)、
  score の標準化なし。sim リポジトリ `fit_aggpca` と同一定式化)。

## 6. 結果から支持される主張

1. guided-PLS は IR / OT の全手法と metadata-only baseline を、ブレイン・
   腎臓の両方で上回り、その差の 95% CI はどのブロックサイズでも 0 を
   またがない(Fig. 3B の差は空間自己相関を考慮しても意味がある)。
2. OT(qGW / FRLC / LR-GW)と IR はこの規模・モダリティギャップでは
   機能しない(CC ≈ 0〜0.13)。負例としての掲載は妥当。
3. guided-PLS の潜在構造は「ラベルをそのまま使う」以上の信号を加える
   (baseline に対して正の差、CI は 0 をまたがない)。
4. ラベル粒度・不均衡への応答は定量化済み(coarse / class-balanced / C の
   寄与分解・実効ランク)。
5. 結果は第 2 組織(腎臓)でも方向が再現する。

## 7. 結果から支持されない主張・限界

1. **「guided-PLS が最良」という主張は、aggregated PCA(unit)に対しては
   支持されない。** 両データセットで対応差の CI が 0 をまたぎ、ブレインでは
   点推定は aggPCA の方が高い(0.350 対 0.338)。aggPCA は同等で安価な
   ラベル誘導ベースラインとして記載する。
2. **metadata-only baseline 単独で全 IR / OT 手法を上回る。** タスクの
   かなりの部分はラベルで説明できる。この点は Response で明示する。
3. **aggPCA(LS)は sim と実データ(ブレイン)で逆方向。** sim では最良、
   ブレインでは baseline 未満(0.103)、腎臓では baseline 超(0.709)。
   K=194 の実ラベルでは逆 Gram 射影がノイズの多い loading 方向を増幅する
   という説明と整合するが、原因の確定はしていない。隠さず記載する。
4. **ブレインで coarse の方が高い。** original ラベルの優位は主張できない。
   一方で一般化(「粗い方が良い」)もこの 1 粗化からは主張できない。
5. 不確実性は単一切片ペア内の空間再標本化であり、切片間・個体間の再現性は
   評価していない(第 2 組織の腎臓が唯一の複製)。40 ペアは単一の
   ミエリン軸(HexCer/SM × Mog/Sox10)の相関した読み出しであり、独立な
   n=40 ではない。CI は比較ごとの無調整区間で、検定ではない。
6. coarse 変種は kNNWarping を通した下流 CC での評価のみで、ブートストラップ
   対応差以外の統計的裏付け(多重の粗化方法の比較など)はない。

## 8. 論文に掲載可能な図表

図(`reviewer_response/figures/`):

| ファイル | 内容 | 想定用途 |
|---|---|---|
| `251208_R1_method_comparison.png` | ブレイン: 手法別 mean CC + 95% CI + 40 ペアの点 | Fig. 3B の改訂版 or 補足 |
| `251208_R2_guidedpls_vs_baseline.png` | ブレイン: guided-PLS 対 baseline のペア散布(34/40 で上回る) | 補足 |
| `251208_R3_paired_differences.png` | ブレイン: 対応差フォレスト(3 ブロックサイズ) | 補足(不確実性) |
| `251208_R4_category_imbalance.png` | ブレイン: 領域サイズ / C への寄与 / スペクトル・実効ランク | 補足(R1-7, R2-1) |
| `kidney_R1_method_comparison.png` | 腎臓: 手法別 CC + 95% CI | Suppl. 改訂版 |
| `kidney_R3_paired_differences.png` | 腎臓: 対応差フォレスト | 補足 |
| `kidney_R4_category_imbalance.png` | 腎臓: 4 カテゴリの寄与 | 補足 |

(腎臓 R2 は 1 ペアのため作成せず。)

表(`reviewer_response/tables/`、ds ∈ {251208, kidney}):
`{ds}_cc_method_summary.csv`(手法別集計)、`{ds}_cc_per_pair_{long,wide}.csv`
(全手法・全ペア CC)、`{ds}_bootstrap_method_ci.csv` /
`{ds}_bootstrap_diff_ci.csv` / `{ds}_bootstrap_pair_ci_guidedpls.csv`
(95% CI)、`{ds}_category_stats.csv` / `{ds}_variant_summary.csv` /
`{ds}_singular_values.csv`(C の定量化)。

既存の論文図は `plot/Figures/`(main = Fig. 3 ブレイン 5 パネル、
supplementary = 腎臓ほか)。評価設定の一覧表は `reviewer_response/README.md`
の「Evaluation settings」節(そのまま本文 / 補足に転記可能)。

## 9. 対応する査読コメント

| コメント | 対応 |
|---|---|
| R1-3 スコア→空間マッピングの説明不足 | kNNWarping のコードトレースを文書化(README)。新規計算なし |
| R2-1 C は cross-covariance でない / 不均衡の明示 | 実装どおりの C の element-wise 形を文書化 + 寄与分解 + class-balanced 変種 |
| R2-3 自明なベースライン欠如・ラベル誘導競合手法 | metadata-only baseline + aggPCA(unit/LS)。guided-CCA は sim 側で除外(数値不安定・正則化依存・コスト; Response で説明)。multi-block PLS は paired サンプルが必要で、集約版は guided-PLS とほぼ等価のため実験せず(Response で説明) |
| R3 CC 差の統計的裏付けがない | paired spatial block bootstrap、95% CI(p 値は擬似反復のため不使用) |
| R1-4 / R2-5 評価設定の明示 | 設定表 + 全手法・全ペア CC 表 |
| R1-7 粒度・不均衡への感度 | coarse / class-balanced / C の実効ランク(本データセットについて) |
| R1-1/R1-2(定式化)、R1-6/R2-2/R2-4(Pamona・sc)、R3(NMF/JIVE/LMF/MOCSS、Fig. 4/5 エラーバー) | 本文・他リポジトリ(sim / sc / bulk)の担当。本リポジトリでは対応なし |

## 10. 未完了事項

このリポジトリでの追加解析は本版で完了。残りは原稿側:

- Response to Reviewers 本文の執筆(guided-CCA 除外理由、multi-block PLS
  不実施理由、aggPCA(LS)の sim / ブレイン / 腎臓の差の記載、本書 6–7 章の
  主張と限界の反映)。`reviewer_response/TODO.md` 2 章参照。
- 既知の件(解析への影響なし、対応不要と判断):
  - `output/kidney/lrgw/20/warped.txt` は存在しない(LR-GW は腎臓で退化・
    失敗。論文に記載済みの負例。Snakemake dry-run はこの 1 ジョブ
    [mem 1TB 要求] を未実行と報告するが、再実行しない)。
  - evaluation / plot ワークフローの dry-run は mtime 連鎖と
    `plot/kidney/ir_*/FINISH` センチネル欠損により再実行を提案するが、
    対象の cc.csv / 図はすべて存在し内容も有効(再計算不要)。

## 11. 再現方法

```bash
PY=/home/koki/anaconda3/envs/pytorch/bin/python3   # numpy/pandas/sklearn/matplotlib
for ds in 251208 kidney; do
  $PY reviewer_response/scripts/00_replicate_guidedpls.py $ds
  $PY reviewer_response/scripts/01_metadata_baseline.py  $ds
  $PY reviewer_response/scripts/06_aggpca.py             $ds
  $PY reviewer_response/scripts/02_guidedpls_variants.py $ds  # coarse は 251208 のみ
  $PY reviewer_response/scripts/03_pairwise_cc_table.py  $ds
  $PY reviewer_response/scripts/04_spatial_block_bootstrap.py $ds
  $PY reviewer_response/scripts/05_figures.py            $ds
done
```

`reviewer_response/{output,cache}/` は gitignore 対象。腎臓のフル warped
行列(各 ≈1.4 GB)は検証のうえマーカー列のみ(`warped_markers.txt`)に
トリム済みで、`04` はトリム済みファイルを直接読むため再生成不要。
published パイプライン(`output/`)の再実行は一切不要。
