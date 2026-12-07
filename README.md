# SpatialOmics-Bench

**Can spatial RNA measurements predict regional protein intensity in ovarian tumor tissue?**

SpatialOmics-Bench pairs Stereo-seq RNA bins from a SPATCH ovarian tumor specimen with 16 CODEX protein channels from a registered adjacent section. The benchmark evaluates whether RNA-based models recover regional protein signals in spatially held-out areas of the same specimen.

![Two panels compare Ridge, MLP and FC-VAE on OV development validation, and Ridge and MLP on the previously inspected OV spatial test split.](ov-model-comparison.png)

## Findings

| Evaluation | Model | Median per-protein Spearman ↑ | Mean per-protein MAE ↓ |
| --- | --- | ---: | ---: |
| OV development validation, 2,057 bins | Ridge | 0.4033 | 2.8759 |
| OV development validation, 2,057 bins | MLP | 0.5421 | 2.3565 |
| OV development validation, 2,057 bins | FC-VAE, seed 42 | 0.5190 | 2.3356 |
| OV spatial test, 3,366 previously inspected bins | Training mean | — | 3.4766 |
| OV spatial test, 3,366 previously inspected bins | Ridge | 0.4553 | 3.0430 |
| OV spatial test, 3,366 previously inspected bins | MLP | 0.5815 | 2.5043 |

The frozen MLP reduced mean MAE by **17.7%** relative to Ridge on the same-specimen spatial test split. The split had already been inspected during the Ridge experiment, so this comparison is exploratory. FC-VAE was evaluated on development validation. Its five-seed paired ablation showed no consistent validation Spearman gain from the tested KL penalty.

An exploratory cross-platform check used one external Cervilla CytAssist section with 3,783 spots per channel. Both Ridge and MLP exceeded a same-gene RNA comparator on CD68, CD8 and CD3e among eight assessed channels. Three channels were planned and five were exploratory additions. The comparison used within-section ranks, with compatible inference for the frozen MLP.

## Benchmark design

1. Pair CODEX cells to RNA bins using registered coordinates and cell identifiers. Aggregate the mapped intensities into regional means. The final pairing covers 14,587 bins.
2. Assign whole spatial blocks to training, validation and test, then remove 589 boundary bins. The remaining splits contain 8,575, 2,057 and 3,366 bins, respectively.
3. Normalize each bin using its full RNA counts and apply `log1p`. Select 3,000 highly variable genes and fit feature scaling within training bins.
4. Compare the training mean, Ridge and MLP on the same features, targets and spatial assignments. Use development validation to select hyperparameters and checkpoints. Spearman measures ordering across bins. MAE measures error in stored CODEX intensity units.

The labels are regional averages from an adjacent tissue section. Registration error and changes in cell composition can alter the RNA–protein correspondence. The ovarian benchmark estimates within-specimen performance. Independent patients are needed to establish cross-patient generalization.

## Run the synthetic example

The standalone example recreates the evaluation pattern on generated counts and protein intensities. It illustrates buffered spatial splits, train-only feature selection and scaling, validation-only Ridge tuning, and a frozen test comparison. It uses a simple variance filter for the synthetic features. The research experiment used a Seurat-style normalized dispersion criterion.

With Python 3.12 in an isolated environment, run:

```bash
python -m pip install -r requirements.txt
python ridge_demo.py
```

The command prints the synthetic split sizes and test metrics. The research numbers above are published here as aggregate tables. Rebuilding them requires the separately managed research inputs, registrations and original pipeline.

## Data sources

- Ren et al. (2025), *Systematic benchmarking of high-throughput subcellular spatial transcriptomics platforms across human tumors*. [Paper](https://www.nature.com/articles/s41467-025-64292-3) · [SPATCH data portal](https://spatch.pku-genomics.org/)
- Cervilla et al. (2026), *A technical comparison of spatial transcriptomics platforms across six cancer types*. [Paper](https://doi.org/10.1186/s13059-026-03937-y) · [CytAssist data record](https://zenodo.org/records/17999961)

The public showcase contains aggregate results, a figure drawn from those aggregates and synthetic example code. Research data, cell coordinates, checkpoints and server configuration are managed separately.
