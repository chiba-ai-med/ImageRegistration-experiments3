# Reviewer response analyses (Bioinformatics BIOINF-2026-2613, major revision)

Additional analyses for the spatial benchmark (this repo = Fig. 3 brain +
Suppl. kidney) addressing the referee comments that concern this repository.
Nothing here modifies or overwrites the published pipeline outputs under
`output/` or `plot/`; everything new lives in `reviewer_response/`.

> **Update 2026-12-22** (see `docs/final_revision_v131.md` for the full
> record). Three corrections now supersede some numbers below:
> 1. **qGW row order.** `src/myqgw.py` saved warped rows in
>    cluster-concatenated target order, not the original spot order
>    (proof + fix tests: `scripts/07_qgw_roworder_test.py`; verified plan
>    reuse + corrected outputs: `scripts/08_qgw_verify_fix.py` →
>    `reviewer_response/output/{ds}/qgw_fixed/`). Corrected mean CC: brain −0.034
>    (best ε=1E+11; was +0.014) — OT still fails on brain — but kidney
>    **+0.475 [0.410, 0.539]** (all ε; was −0.034): on kidney, qGW does
>    recover the cortex/medulla axis, though it stays well below the
>    metadata baseline 0.631 and guided-PLS 0.779
>    (paired guided-PLS − qGW: observed +0.304, 95% CI [0.233, 0.373]).
> 2. **Official `aggrPCA()` (guidedPLS 1.3.1) is now the main
>    aggregated-PCA comparison** (`scripts/09`–`10`, outputs
>    `aggpca_official{,_ls}`). It uses only categories present on both
>    sides (brain 117/194). Brain: unit 0.297 [0.271, 0.322]
>    (guided-PLS − unit: observed +0.041, 95% CI [0.028, 0.052], i.e. guided-PLS is higher),
>    LS 0.358 [0.340, 0.374] (guided-PLS − LS −0.020 [−0.042, +0.001],
>    CI spans 0). The earlier "LS fails below the baseline" was an artifact
>    of the union-category zero-fill port (kept below as sensitivity).
>    Kidney: unchanged (all 4 categories shared on both sides).
> 3. **Kidney guided-PLS uses the effective-rank rule** (d_i/d_1 > 1e-8 →
>    3 informative components; the 4th singular value is numerically zero
>    and its axis solver-dependent): CC 0.7788 [0.762, 0.788]
>    (was 0.7796 with the arbitrary 4th axis included). All kidney
>    conclusions are unchanged. Brain is unaffected (effective rank 118).

## Reviewer comments vs. status in this repo

| # | Comment (abridged) | Reviewer | Status here |
|---|---|---|---|
| 1 | How are latent scores turned into a spatial mapping / warped signal? | R1-3 | **Answered** — exact code trace below ("How guided-PLS maps source to target"); no new computation needed |
| 2 | C is a metadata-restricted cross-association, not a cross-covariance; class-size weighting / imbalance must be stated | R2-1 | **Answered + quantified** — exact element-wise form of the *implemented* C documented below; per-category contribution table + class-balanced variant (`02_guidedpls_variants.py`) |
| 3 | No metadata-only trivial baseline | R2-3 | **Implemented** — per-region source-mean baseline (`01_metadata_baseline.py`), evaluated with identical target spots / markers / correlation code |
| 3b | Label-guided competing methods (metadata-guided CCA / multi-block PLS suggested by R2; other integration methods by R3) | R2-3, R3 | **Metadata-aggregated PCA implemented** (`06_aggpca.py`, same formulation as guidedPLS-experiments-sim). Guided-CCA: examined in the sim repo, excluded there for numerical instability / regularisation dependence / cost — explain in Response, no spatial run. Multi-block PLS: needs paired samples; category-aggregated versions reduce to (near-)guided-PLS — explain in Response, no run. |
| 4 | Fig. 3 CC differences (~0 vs ~0.4) not shown to be statistically meaningful; no p-values | R3 | **Implemented** — paired spatial block bootstrap, 95% CIs for method means and paired differences, 3 block sizes (`04_spatial_block_bootstrap.py`); naive spot-level Pearson p-values deliberately NOT used (pseudo-replication) |
| 5 | Evaluation settings underspecified (k, dimensions, what is correlated, how methods compared) | R1-4/R2-5 | **Answered** — settings table below; per-pair CC table for every method (`03_pairwise_cc_table.py`) |
| — | Sensitivity to metadata granularity & imbalance (R1-7) | R1-7 | **Implemented for this dataset** — class-balanced C variant; coarse-label variant using the CCF layer hierarchy (194→128 regions, brain only); effective rank of C per variant |
| — | Formal derivation of guided-PLS vs PLS/CCA (R1-1), score definition (R1-2) | R1 | **Main text / guidedPLS package repo** — but note: the element-wise form implemented in guidedPLS 1.2.0 (below) should be what the Methods states |
| — | Pamona comparison, RNA/ATAC donor hold-out, Seurat/GAM discussion (R1-6, R2-2, R2-4) | R1/R2 | **Out of scope here** — single-cell benchmark lives in `chiba-ai-med/guidedPLS-experiments-sc` |
| — | Multi-omics NMF/JIVE/LMF/MOCSS baselines (R3) | R3 | **Main text / other repos** — those are vertical-integration methods; for this spatial benchmark the added metadata-only baseline addresses the "is it just the labels?" concern |
| — | Fig. 4/5 error bars (R3) | R3 | **Other repos** (sc / bulk) |

## How guided-PLS maps source to target (reviewer comment 1)

Verified against the running code, not the README text. Chain:
`src/guidedpls.R` → `guidedPLS()` (R package guidedPLS 1.2.0) →
`kNNWarping()` in `src/Functions.R:51-67`.

1. `guidedPLS(X1, X2, Y1, Y2)` with X1 = source expression (47,734 spots ×
   173 lipids), X2 = target expression (39,891 spots × 1,120 genes), Y1/Y2 =
   one-hot anatomy (spots × 194 union categories). Internally
   (`.initguidedPLS`): X and Y are **row-standardised** (each spot across its
   features/categories), `YX1 = Y1ᵀX1` (194×173) and `YX2 = Y2ᵀX2`
   (194×1,120) are formed and **column-standardised** (each feature across
   the 194 categories), then `M = YX1ᵀ YX2` (173×1,120) is decomposed by SVD,
   `M = U Σ Vᵀ`.
2. Sample-level embeddings are `scoreX1 = X1 U` (source spots × components)
   and `scoreX2 = X2 V` (target spots × components) — i.e. **individual spots
   are projected by the loading matrices**, answering R1-2: Z indexed by
   categories is only the guide-level score; spot-level embeddings are X·W.
3. `kNNWarping(out, X1, Y1, r=18, k=11)` (`src/Functions.R:51`):
   scores are column-standardised (R `scale()`), then for **each target spot**
   the k = 11 nearest **source spots** are found in the first r = 18 latent
   dimensions (Euclidean, exact kd-tree via `RANN::nn2`).
4. `warped_exp[target spot] = unweighted mean` of those 11 source spots'
   original expression rows (`colMeans`, `src/Functions.R:59-61`). The warped
   anatomy label is the majority label of the same 11 neighbours.
5. **Spatial coordinates are never used in the mapping.** Alignment happens
   purely in the shared latent space; target (x, y) are used only to draw the
   warped values at the target spot positions. There is no interpolation in
   coordinate space and no geometric transform.

The Python re-implementation of exactly this chain
(`00_replicate_guidedpls.py`) reproduces the archived R outputs to
max |ΔCC| < 1e-4 and per-column correlation 1.0000 with
`output/251208/guidedpls/warped.txt` — the trace above is the code that ran.
(Kidney: ΔCC = 0.0006, warped correlation 0.965 — not bit-exact because with
only 4 anatomy categories C has 3 informative singular values and the 4th,
near-zero component is numerically rotation-ambiguous; the kNN step then
picks slightly different neighbours. This does not affect any conclusion.)

## What C actually is (reviewer comment 2) and imbalance analysis

With one-hot Y and the normalisations above, the implemented matrix is

  M[j,l] = Σ_c  ỹx1[c,j] · ỹx2[c,l]

where ỹx1[c,·] is the **column-standardised class sum** of row-standardised
source expression over the spots in category c (and likewise ỹx2). So M is a
metadata-restricted cross-association accumulated over same-label
category pairs — the reviewers are right that it is not a covariance — and a
category's row norm grows with its spot count: **class sums, not class
means**. Findings on the brain data (`tables/251208_category_stats.csv`):

- 194 union categories: 117 shared, 47 source-only (present in Y1,
  empty on the Y2/target side), 30 target-only (present in Y2, empty on
  the Y1/source side) — verified against
  `tables/251208_category_stats.csv` spot counts.
  Class sizes span 0–2,214 source spots (median 141).
- Contribution of category c to M (Frobenius norm of its rank-1 term):
  top-10 regions (Field CA1, Caudoputamen, Piriform area, …) carry **56%**
  of the total; correlation with log(n1c·n2c) is 0.26 — the column
  standardisation partly damps, but does not remove, the class-size weighting.
- Categories empty in one modality (77 of 194, a by-product of the union-Y
  encoding) still contribute **15.6%** via identical constant rows of YX —
  worth stating in Methods as a known property of the union encoding.
- **Class-balanced variant** (class means instead of sums, i.e. category rows
  divided by class size): mean CC drops from 0.338 to 0.231 but remains far
  above all other method families — the ranking in Fig. 3B is not an artifact
  of the class-size weighting. Effective rank of M: 2.4 (original) vs 1.1
  (balanced); see `tables/251208_variant_summary.csv`, Fig R4c.
- **Granularity** (CCF hierarchy only: cortical ", layer X" labels merged
  into their parent area, 194→128 regions): the coarse-label variant reaches
  a *higher* mean CC than the original labels, 0.364 vs 0.338; the paired
  difference (coarse − original) is +0.026 with 95% CI [+0.017, +0.036]
  (10×10 blocks), i.e. the CI does not span 0, and the direction is the same
  at 6×6 and 14×14. This is a result for this dataset, marker set and one
  CCF-based coarsening only — it does not establish that coarser labels are
  generally better. No arbitrary merges were made; kidney has only 4
  categories and no hierarchy, so the granularity analysis is brain-only.

## Metadata-only baseline (reviewer comment 3)

`01_metadata_baseline.py`: for each anatomy category, the mean source
expression over all source spots of that category is assigned **as a constant**
to every target spot of the same category (the 30 target-only categories fall
back to the global source mean; 5,611 of 39,891 target spots). Evaluated with
the same 40 marker pairs, the same target spots, and the same Pearson code
path as every other method.

Brain result: mean CC 0.173 vs guided-PLS 0.338. guided-PLS is higher on
34/40 pairs (Fig R2) and the paired difference in mean CC is +0.165
[0.139, 0.189] (95% block-bootstrap CI, 10×10 blocks; stable at 6×6 and
14×14). Even the class-balanced guided-PLS variant beats the baseline
(+0.059 [0.030, 0.084]). So the latent structure adds signal beyond
"using the labels" — but note the baseline itself (0.173) already exceeds all
IR and OT methods, which reinforces how much of the task the labels carry.

## Metadata-aggregated PCA (policy update after the sim-repo experiments)

**Main comparison — official `guidedPLS::aggrPCA()` (v1.3.1)**
(`09_aggpca_official.R` + `10_aggpca_official_warp.py`, outputs
`aggpca_official{,_ls}`): the released implementation keeps only categories
that are non-empty on **both** sides (brain: 117 of the 194 union
categories; 47 are source-only, 30 target-only), fits k = 18 components
(matching guided-PLS), and projects spots by unit-norm loadings or least
squares. Warping follows the same kNN scheme as guided-PLS (k = 11
neighbours, unweighted mean) on the **raw** common-coordinate scores —
`aggrPCA()` applies no per-modality score standardisation, so none is added
here (unlike the guided-PLS chain, which column-standardises its scores
before kNN; the two chains are never mixed).

Brain (observed means; post-selection 95% paired block-bootstrap CIs of the
difference, main 10×10 grid):
- **unit scores 0.297** — guided-PLS (0.338) is higher; the difference
  is positive at all three block sizes; the quoted 95% CI
  [0.028, 0.052] (observed +0.041) is the main 10×10 grid — the 6×6 and
  14×14 CIs are [0.022, 0.054] and [0.031, 0.051].
- **LS scores 0.358** — on par with guided-PLS; the difference
  −0.020 [−0.042, +0.001] spans 0 at the main grid (and at 6×6), but at
  14×14 it is −0.020 [−0.036, −0.004], leaning toward LS. So the data do
  **not** support claiming guided-PLS is better than, equivalent to, or
  always ahead of official aggregated PCA (LS); they support "comparable,
  with a grid-dependent edge to LS". Both official variants clearly beat
  the metadata-only baseline (observed differences: unit +0.124, LS +0.185 [0.157, 0.213]).

**Sensitivity — union-category zero-fill port** (`06_aggpca.py`, ports
`fit_aggpca()` from guidedPLS-experiments-sim `src/revision/methods.R`
over all 194 union categories, zero-filling categories empty in one
modality): unit 0.350 [0.314, 0.385] (difference vs guided-PLS
−0.013 [−0.034, +0.008], spans 0); LS collapses to 0.103, below the
metadata-only baseline (−0.069 [−0.096, −0.042]). The earlier reading
"the LS variant fails on real data" was therefore an artifact of the
zero-filled union construction — the 77 one-sided categories inject rows
whose inverse-Gram projection amplifies noise — not a property of LS
scores per se: with the official shared-category construction, LS is the
best-performing aggregated-PCA variant. (Check: standardising the port's
LS scores as in kNNWarping changes brain mean CC only from 0.103 to
0.124 — the port's LS result is not an artifact of the standardisation
choice.)

## Uncertainty of the CC comparison (reviewer comment 4)

`04_spatial_block_bootstrap.py`, seed 20261208, B = 2,000.

- **Why not naive p-values:** spots are spatially autocorrelated; treating
  39,891 spots as independent observations makes any Pearson p-value
  meaninglessly small (pseudo-replication). We therefore do not report them.
- **What we do instead:** target spots are partitioned into contiguous square
  blocks (grid over the ST bounding box); bootstrap replicates resample
  *blocks* with replacement. Correlations are recomputed exactly from
  block-level sufficient statistics. The **same resampled blocks are applied
  to all methods**, so method differences are paired. Three block scales
  (6×6: 35 blocks, 10×10: 95, 14×14: 179; medians 1,257/438/229 spots per
  block) give near-identical CIs — the inference is not sensitive to block
  size within this range.
- **FRLC / LR-GW observed values (corrected):** the stored FRLC and
  LR-GW `cc.csv` files (written 2026-03) predate their regenerated
  `warped.txt` files (2026-05, the FRLC gamma-retry / LR-GW rerun) and
  are therefore STALE — they describe outputs that no longer exist. All
  FRLC/LR-GW/qGW candidates were re-verified pair by pair from the
  stored transfer values (`scripts/14_cc_observed_verify.py`:
  round-trip float parsing = R's strtod, a shift-then-centre stable
  Pearson, cross-checked against an fsum high-precision reference to
  ≤1e-9; old vs new per pair in `tables/{ds}_cc_observed_check.csv`).
  qGW values were confirmed unchanged (≤4e-16). The verified values
  replace the stale ones in every downstream table and figure
  (`cc_source` column in the long table); under the unchanged
  best-parameter rule the brain FRLC selection moves from rank 50 to
  rank 20 (verified mean CC 0.059 — rank 20 is the one FRLC setting
  with genuine signal; ranks 10/50 are constant to within a few float64
  ulps and rank 30 has only 49 distinct values). Brain LR-GW stays at
  rank 20 (0.003).
- **Numerical rules of the bootstrap:** the block-stat aggregation
  originally used uncentred sums of squares, which cancel
  catastrophically on a near-constant signal with a large mean — the
  earlier tables' FRLC bootstrap values (~1e-8, NaN at some grids) were
  that artifact, not a statement about the data. Columns are now shifted
  by their first value and centred before the block sums (mathematically
  identical for Pearson, numerically stable), an exactly constant column
  is NA everywhere — in the direct value, under identity weights and in
  every replicate whose selected blocks hold a single value (no fake
  variance from rounding) — and CIs (method, difference and per-pair
  alike) are reported only when at least half of the B=2000 replicates
  are valid, with `n_valid_reps` stored next to them; the observed value
  is kept whenever it is defined, and nothing is replaced by 0.
  Synthetic tests incl. a regression where the old formula fails:
  `scripts/13_bootstrap_stats_test.py`; machine cross-check that 03's
  wide means, 04's observed columns and the figure inputs are the same
  numbers: `scripts/14_cc_observed_verify.py --crosscheck`.
- **What is reported:** 95% percentile CIs of each method's mean CC and of
  the paired method differences. No p-values are reported: the ordinary
  bootstrap distribution is centred on the observed difference, not on a
  null hypothesis, so sign proportions from it are not null p-values. The
  CIs are per-comparison (no multiplicity adjustment) and should be read as
  uncertainty intervals, not as hypothesis tests.
- **Results:** guided-PLS mean CC 0.338 [0.312, 0.359]; the 95% paired
  block-bootstrap CIs of its differences vs IR (≈ +0.21), OT (+0.28 to
  +0.37; FRLC rank 20: observed +0.279 [0.251, 0.302]) and
  the metadata baseline (+0.165 [0.139, 0.189]) do not span 0 at any block
  size (`tables/251208_bootstrap_diff_ci.csv`). The exceptions are the
  aggregated-PCA comparisons: vs official aggrPCA (LS) the difference
  −0.020 [−0.042, +0.001] spans 0 at the main grid (at 14×14 it leans
  toward LS, [−0.036, −0.004]), and vs the union-port unit variant it
  spans 0 at every grid (see the aggregated-PCA section above).
- **Explicit limitations:** (i) this quantifies sampling uncertainty within a
  single section pair — it says nothing about replication across sections or
  animals; the kidney dataset is the only second-tissue replication available
  here. (ii) The 40 marker pairs are correlated read-outs of one myelin axis
  (HexCer/SM × Mog/Sox10), not independent biological replicates; we average
  over them and resample space, we do not pretend n = 40 independent tests.
  (iii) Block bootstrap assumes dependence is short-ranged relative to block
  size; the block-size sensitivity check is the diagnostic we can offer within
  one section.

## Kidney replication (Suppl. Fig. S2 dataset)

Same pipeline on the kidney data (12,275 source spots × 422 lipids;
177,369 target spots; 4 anatomy categories, all shared; 1 marker pair
FA 22:6 × Slc27a2):

- guided-PLS CC 0.779 [0.762, 0.788] (effective-rank rule, 3 informative
  components; see update above) > metadata-only baseline 0.631
  [0.584, 0.659]; the 95% CI of the paired difference, +0.148
  [0.125, 0.179], does not span 0, and is stable across the three block
  sizes.
- Class-balanced variant: 0.742 (3 components, same effective-rank rule) —
  again slightly below the original but far above the baseline
  (+0.111 [0.085, 0.146] over the baseline).
- Official aggregated PCA (`aggrPCA`, unit): 0.776 [0.764, 0.787] —
  indistinguishable from guided-PLS by this analysis (paired difference
  guided-PLS − aggPCA +0.003 [−0.012, +0.016], CI spans 0 at every block
  size) and clearly above the metadata-only baseline (+0.145
  [0.113, 0.188], CI not spanning 0). (On kidney the official and the
  union-port construction coincide: all 4 categories are shared.)
- Official aggregated PCA (LS): 0.709 — below guided-PLS here (paired
  difference +0.070 [0.054, 0.086] in guided-PLS's favour, CI not spanning
  0 at any block size) yet above the metadata-only baseline (+0.078
  [0.047, 0.116], CI not spanning 0). Note the tissue dependence runs the
  other way on the brain data, where LS is on par with guided-PLS (and
  unit is below it); which score projection is preferable is
  data-dependent, and neither aggregated-PCA variant beats guided-PLS on
  both tissues.
- Only 4 categories ⇒ effective rank of C is 2.9 and contribution follows
  class size closely (r_log = 0.86); no label hierarchy exists, so the
  granularity variant is skipped.
- OT-FRLC produces a near-constant warped signal on kidney; the stored
  cc.csv values were stale (see the brain section: evaluated against
  pre-rerun outputs). The verified observed CCs from the stored transfer
  values are negligible at every rank (best rank 20: 0.0006
  [-0.004, +0.005], all 2,000 replicates valid after the numerical fix;
  paired guided-PLS − FRLC observed +0.778 [0.762, 0.789]). OT-LR-GW's
  kidney output is degenerate at every rank (rank 20 has no warped file;
  ranks 10/30/50 are header-only stubs without the marker column —
  reasons recorded in `tables/kidney_cc_observed_summary.csv`), so it
  has no "best parameter" (NA in `tables/kidney_best_ot_params.txt`) and
  is excluded from the paired comparisons; the S2b bar is marked NA.

## Evaluation settings (reviewer comment 5)

| Setting | Value | Where in code |
|---|---|---|
| guided-PLS components used for warping (r) | r = min(18, effective rank of C by d_i/d_1 > 1e-8): brain 18 of 118 informative components; kidney 3 (of 3) | `src/guidedpls.R:31`, rank guard in `src/Functions.R::kNNWarping` |
| Score standardisation and order (guided-PLS chain) | scores column-standardised first, THEN rank-capped and kNN-searched; `aggrPCA` chain uses raw scores with no standardisation | `src/Functions.R:51-67`, `scripts/10_aggpca_official_warp.py` |
| kNN neighbours (k) | 11, Euclidean in standardised score space, exact search | `src/Functions.R:56-58` |
| Warped signal | unweighted mean of the k source spots' expression | `src/Functions.R:59-61` |
| Correlation | Pearson, warped source marker vs target gene marker, over all 39,891 target spots | `src/Functions.R:33-48`, `src/evaluate.R` |
| Marker pairs (brain) | 10 HexCer + 10 SM lipids × {Mog, Sox10} = 40 | `src/Functions.R:12-31` |
| Fig. 3B bars | mean ± SD over all (parameter, pair) combinations per method — a pooled descriptive summary, distinct from the post-selection bootstrap CIs in the R1/R3 figures | `src/render_cc_barplot.py` |
| OT parameter used for paired tests here | best valid mean-CC parameter over the VERIFIED observed values (see below): brain qGW 1E+11, FRLC rank 20, LR-GW rank 20; kidney qGW 1E+10, FRLC rank 20, LR-GW none (no rank has a valid CC → "NA") | `tables/{ds}_best_ot_params.txt` |

## Files

Scripts (`scripts/`, run in order; Python ≥3.10 with numpy/pandas/sklearn/matplotlib):

```bash
PY=python3   # any env with the libs above (we used a conda env with numpy 1.26 / pandas 2.3 / sklearn 1.7)
$PY reviewer_response/scripts/00_replicate_guidedpls.py 251208   # validation
$PY reviewer_response/scripts/01_metadata_baseline.py  251208
$PY reviewer_response/scripts/02_guidedpls_variants.py 251208
$PY reviewer_response/scripts/06_aggpca.py             251208   # before 03
# For a FRESH aggregation run (per tissue, in this order): 14 first builds
# the verified check/summary tables from the stored warped values (heavy
# reads); 03 refuses to run without them (stale-cc.csv guard).
$PY reviewer_response/scripts/14_cc_observed_verify.py 251208   # heavy; writes {ds}_cc_observed_{check,summary}.csv
$PY reviewer_response/scripts/03_pairwise_cc_table.py  251208
$PY reviewer_response/scripts/04_spatial_block_bootstrap.py 251208
$PY reviewer_response/scripts/14_cc_observed_verify.py 251208 --crosscheck  # light; re-checks 03/04/figure inputs agree
$PY reviewer_response/scripts/05_figures.py 251208
# same with "kidney" (coarse-label variant is skipped automatically: no hierarchy)
# To RE-CHECK existing tables only (no fresh aggregation), run just the
# --crosscheck step. qGW provenance: stored pre-fix plans go through
# 08_qgw_verify_fix.py ONCE; future post-fix myqgw outputs go through
# 12_qgw_ingest_fixed.py instead — never both on the same output.
```

Inputs used: `data/{251208,kidney}/{source,target}/*` and the **cached**
per-method outputs `output/{dataset}/{method}/.../{warped.txt,cc.csv}` from the
published pipeline — no OT/IR method was re-run.

Tables (`tables/`): `{ds}_cc_per_pair_long.csv` (every method/parameter/pair),
`{ds}_cc_per_pair_wide.csv` (40 pairs × methods), `{ds}_cc_method_summary.csv`,
`{ds}_bootstrap_method_ci.csv` (observed mean and bootstrap lo/median/hi in
separate columns + n of valid replicates), `{ds}_bootstrap_diff_ci.csv`
(observed difference + bootstrap quantiles + n of valid replicates),
`{ds}_bootstrap_pair_ci_guidedpls.csv` (incl. observed per-pair CC),
`{ds}_bootstrap_obs_check.csv` (per grid/method: max deviation of the
block-stat aggregation from the direct Pearson value on unresampled data —
the no-resampling cross-check), `{ds}_category_stats.csv`,
`{ds}_variant_summary.csv`, `{ds}_singular_values.csv`.

Figures (`figures/`): `{ds}_R1_method_comparison.png` (bar + 95% CI + all 40
pair dots, incl. baseline and variants), `{ds}_R2_guidedpls_vs_baseline.png`
(paired per-pair scatter), `{ds}_R3_paired_differences.png` (forest plot,
3 block sizes), `{ds}_R4_category_imbalance.png` (region sizes, contribution
to C, spectra/effective rank).

New method outputs (`output/{ds}/{metadata_baseline,guidedpls_classbalanced,
guidedpls_coarse,guidedpls_replication,aggpca,aggpca_ls}/{warped.txt,cc.csv}`)
use the same formats as the published methods and do not touch `output/` at
the repo root. **Disk note:** for kidney the full warped matrices (≈1.4 GB
each, 177,369 × 422) of all reviewer-response methods were trimmed to the
marker column (`warped_markers.txt`), with the extracted column verified
against the full matrix and the stored cc.csv before deletion.
`04_spatial_block_bootstrap.py` reads `warped_markers.txt` directly when
`warped.txt` is absent, so the kidney bootstrap remains rerunnable without
regenerating the full matrices.
