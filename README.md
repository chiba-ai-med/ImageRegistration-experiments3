# ImageRegistration-experiments3

[![DOI](https://zenodo.org/badge/github/1160452187.svg)](https://doi.org/10.5281/zenodo.25587072)

A reproducible Snakemake workflow that benchmarks cross-modal spatial alignment between lipid mass-spectrometry imaging (MSI, SL section 12) and spatial transcriptomics (ST section 32) on mouse brain tissue (dataset `251208`). Optimal-transport baselines (qGW, FRLC, LR-GW) and image-registration baselines are compared against **guided-PLS** and label-aggregation baselines: on this dataset no IR/OT method yields a useful signal transfer, while the label-guided methods (guided-PLS and metadata-aggregated PCA) do.

This repository is one of four sibling repositories that together support a single manuscript on guided-PLS:

- [`chiba-ai-med/guidedPLS-experiments-sim`](https://github.com/chiba-ai-med/guidedPLS-experiments-sim) — synthetic-data benchmark with known ground truth
- [`chiba-ai-med/guidedPLS-experiments-bulk`](https://github.com/chiba-ai-med/guidedPLS-experiments-bulk) — bulk multi-omics experiments
- [`chiba-ai-med/guidedPLS-experiments-sc`](https://github.com/chiba-ai-med/guidedPLS-experiments-sc) — single-cell multi-omics experiments
- [`chiba-ai-med/ImageRegistration-experiments3`](https://github.com/chiba-ai-med/ImageRegistration-experiments3) — **this repository** (cross-modal image-registration experiments)

## Workflow

The pipeline is split into five sub-workflows under `workflow/`, executed in order. Each is a standalone `.smk` file; no top-level `Snakefile` is used.

- **workflow/preprocess.smk**: Preprocessing of the source (MSI, 47,734 spots × 173 lipid features) and target (ST, 39,891 spots × 1,120 gene features) matrices from `data/251208/`.

![](https://github.com/chiba-ai-med/ImageRegistration-experiments3/blob/main/plot/preprocess.png?raw=true)

- **workflow/ot.smk**: Optimal-transport baselines — quantized GW (`qGW`), factor-relaxation low-rank GW (`FRLC`), and low-rank GW (`LR-GW`).

![](https://github.com/chiba-ai-med/ImageRegistration-experiments3/blob/main/plot/ot.png?raw=true)

- **workflow/guidedpls.smk**: Cross-modal alignment by `guidedPLS`, using CCF anatomical annotations as the guide.

![](https://github.com/chiba-ai-med/ImageRegistration-experiments3/blob/main/plot/guidedpls.png?raw=true)

- **workflow/evaluation.smk**: Quantitative evaluation against marker-pair correlations (HexCer/SM × Mog/Sox10, 40 pairs total).

![](https://github.com/chiba-ai-med/ImageRegistration-experiments3/blob/main/plot/evaluation.png?raw=true)

- **workflow/plot.smk**: Visualization of warped expressions and summary figures across all methods.

![](https://github.com/chiba-ai-med/ImageRegistration-experiments3/blob/main/plot/plot.png?raw=true)

Static HTML reports per sub-workflow are available under `report/` (regenerable via `bash workflow/report.sh`).

## Requirements

- Bash: GNU bash 4.0+
- Snakemake: 9.x
- Singularity (or Docker)
- Graphviz: any recent version (used by `workflow/dag.sh` to render the DAGs)

The recommended environment on the development machine is the `snakemake` conda env, which already bundles Snakemake and Graphviz:

```bash
conda activate snakemake
```

All rule-level dependencies are isolated in Singularity containers (`koki/ir-experiments*`, `koki/ot-experiments*`) and pulled automatically when `--use-singularity` is set.

## How to reproduce this workflow

### In Local Machine

```bash
snakemake -s workflow/preprocess.smk -j 4 --use-singularity
snakemake -s workflow/ot.smk -j 4 --use-singularity
snakemake -s workflow/guidedpls.smk -j 4 --use-singularity
snakemake -s workflow/evaluation.smk -j 4 --use-singularity
snakemake -s workflow/plot.smk -j 4 --use-singularity
```

### In Open Grid Engine

```bash
snakemake -s workflow/preprocess.smk -j 32 --cluster qsub --latency-wait 600 --use-singularity
snakemake -s workflow/ot.smk -j 32 --cluster qsub --latency-wait 600 --use-singularity
snakemake -s workflow/guidedpls.smk -j 32 --cluster qsub --latency-wait 600 --use-singularity
snakemake -s workflow/evaluation.smk -j 32 --cluster qsub --latency-wait 600 --use-singularity
snakemake -s workflow/plot.smk -j 32 --cluster qsub --latency-wait 600 --use-singularity
```

### In Slurm

```bash
snakemake -s workflow/preprocess.smk -j 32 --cluster sbatch --latency-wait 600 --use-singularity
snakemake -s workflow/ot.smk -j 32 --cluster sbatch --latency-wait 600 --use-singularity
snakemake -s workflow/guidedpls.smk -j 32 --cluster sbatch --latency-wait 600 --use-singularity
snakemake -s workflow/evaluation.smk -j 32 --cluster sbatch --latency-wait 600 --use-singularity
snakemake -s workflow/plot.smk -j 32 --cluster sbatch --latency-wait 600 --use-singularity
```

### Regenerate the DAGs and HTML reports

```bash
bash workflow/dag.sh      # -> plot/{preprocess,ot,guidedpls,evaluation,plot}.png
bash workflow/report.sh   # -> report/{preprocess,ot,guidedpls,evaluation,plot}.html
```

## Outputs

Raw data (`data/`, ~3.6 GB) and intermediate Snakemake outputs (`output/`, ~59 GB) are excluded from version control via `.gitignore` and must be regenerated by running the workflow.

The persistent, version-controlled outputs are:

- `plot/*.png` — Snakemake rule-graph DAGs for each sub-workflow (rendered by `workflow/dag.sh`, embedded above)
- `plot/Figures/` — manuscript-quality figures, hand-curated from `plot/251208/{guidedpls,qgw,frlc,lrgw,dataset,...}/`. This directory is the canonical source for figures included in the paper.
- `benchmarks/` — per-rule runtime / memory benchmarks emitted by Snakemake

## License

Copyright (c) 2026 Artificial Intelligence Medicine. Released under the [MIT License](LICENSE).

## Authors

- Koki Tsuyuzaki
