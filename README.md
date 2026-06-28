# RNA-seq Differential Expression Pipeline

A clean, reproducible Python pipeline for RNA-seq differential expression analysis using **PyDESeq2**, with publication-quality figures.

## What it does

| Step | Tool | Output |
|---|---|---|
| Quality control | matplotlib / seaborn | Count distributions, sample correlation heatmap |
| Low-count filtering | pandas | Filtered count matrix |
| Normalization + DE | PyDESeq2 | Full results table (LFC, p-value, padj) |
| Visualization | matplotlib / seaborn / scikit-learn | PCA, volcano plot, DE gene heatmap |

## Example outputs

| PCA | Volcano | Heatmap |
|---|---|---|
| Separates samples by condition | Highlights up/down regulated genes | Top 50 DE genes across samples |

## Quickstart

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Generate demo data (synthetic counts, 2000 genes × 8 samples)
python data/generate_demo_data.py

# 3. Run the pipeline
python pipeline.py \
  --counts   data/counts.csv \
  --metadata data/metadata.csv \
  --condition condition \
  --reference control \
  --outdir   results
```

## Input format

**counts.csv** — rows = genes, columns = samples, values = raw integer counts:

```
        ctrl_1  ctrl_2  treat_1  treat_2
BRCA1      142     198      512      489
TP53        88      91       90       87
```

**metadata.csv** — rows = samples (must match count column names):

```
         condition  batch
ctrl_1   control    A
ctrl_2   control    A
treat_1  treatment  B
treat_2  treatment  B
```

## Parameters

| Flag | Default | Description |
|---|---|---|
| `--condition` | required | Metadata column to test |
| `--reference` | required | Baseline condition level |
| `--lfc-thresh` | 1.0 | Log2 fold-change cutoff |
| `--padj-thresh` | 0.05 | Adjusted p-value cutoff |
| `--min-counts` | 10 | Min counts for gene filtering |
| `--min-samples` | 2 | Min samples a gene must pass filter in |

## Output

```
results/
├── deseq2_results.csv       # Full DE table (all genes)
├── size_factors.csv         # DESeq2 normalization factors
├── pca.png
├── volcano.png
├── heatmap_top_de_genes.png
└── qc/
    ├── qc_count_distributions.png
    └── qc_sample_correlation.png
```

## Tech stack

- [PyDESeq2](https://github.com/owkin/PyDESeq2) — Python implementation of DESeq2
- pandas / numpy — data wrangling
- scikit-learn — PCA
- matplotlib / seaborn — visualization

## Skills demonstrated

- NGS count data handling and QC
- Statistical DE analysis (negative binomial model, size factor normalization, Wald test, BH correction)
- Publication-ready figure generation
- Clean, modular Python code

---

*Available for RNA-seq, DNA-seq, and methylation analysis projects. Contact: tvikramadhithya22@gmail.com*
