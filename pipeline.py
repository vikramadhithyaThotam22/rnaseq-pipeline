"""
RNA-seq Differential Expression Pipeline
=========================================
Runs QC → filtering → DESeq2 → visualizations.

Usage:
    python pipeline.py --counts data/counts.csv \
                       --metadata data/metadata.csv \
                       --condition condition \
                       --reference control \
                       --outdir results

Input formats:
    counts.csv   : rows = genes, columns = samples, values = raw integer counts
    metadata.csv : rows = samples (matching count column names), columns = covariates
"""

import argparse
import pandas as pd
from pathlib import Path

from utils.qc import filter_low_counts, plot_count_distributions, plot_sample_correlation
from utils.deseq import run_deseq2
from utils.plots import plot_pca, plot_volcano, plot_heatmap


def parse_args():
    p = argparse.ArgumentParser(description="RNA-seq DE pipeline (PyDESeq2)")
    p.add_argument("--counts",     required=True, help="Path to counts matrix CSV (genes x samples)")
    p.add_argument("--metadata",   required=True, help="Path to metadata CSV (samples x covariates)")
    p.add_argument("--condition",  required=True, help="Column in metadata to test (e.g. 'condition')")
    p.add_argument("--reference",  required=True, help="Reference/baseline condition level (e.g. 'control')")
    p.add_argument("--outdir",     default="results", help="Output directory (default: results/)")
    p.add_argument("--min-counts", type=int, default=10, help="Min counts for gene filtering (default: 10)")
    p.add_argument("--min-samples",type=int, default=2,  help="Min samples for gene filtering (default: 2)")
    p.add_argument("--lfc-thresh", type=float, default=1.0, help="Log2FC threshold for significance (default: 1.0)")
    p.add_argument("--padj-thresh",type=float, default=0.05, help="Adjusted p-value threshold (default: 0.05)")
    return p.parse_args()


def validate_inputs(counts: pd.DataFrame, metadata: pd.DataFrame, condition: str, reference: str):
    missing = set(counts.columns) - set(metadata.index)
    if missing:
        raise ValueError(f"Samples in counts but not in metadata: {missing}")
    if condition not in metadata.columns:
        raise ValueError(f"Column '{condition}' not found in metadata. Available: {list(metadata.columns)}")
    if reference not in metadata[condition].unique():
        raise ValueError(f"Reference '{reference}' not found in condition column. Values: {list(metadata[condition].unique())}")


def main():
    args = parse_args()
    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 55)
    print("  RNA-seq Differential Expression Pipeline")
    print("=" * 55)

    # ── 1. Load data ──────────────────────────────────────────
    print("\n[1/5] Loading data...")
    counts   = pd.read_csv(args.counts,   index_col=0)
    metadata = pd.read_csv(args.metadata, index_col=0)

    # Align sample order
    shared = [s for s in counts.columns if s in metadata.index]
    counts   = counts[shared]
    metadata = metadata.loc[shared]

    validate_inputs(counts, metadata, args.condition, args.reference)
    print(f"      {counts.shape[0]} genes × {counts.shape[1]} samples loaded")

    # ── 2. QC ─────────────────────────────────────────────────
    print("\n[2/5] Running QC...")
    qc_dir = out_dir / "qc"
    plot_count_distributions(counts, qc_dir)
    plot_sample_correlation(counts, metadata, args.condition, qc_dir)

    # ── 3. Filter low-count genes ─────────────────────────────
    print("\n[3/5] Filtering low-count genes...")
    counts_filt = filter_low_counts(counts, args.min_counts, args.min_samples)

    # ── 4. DESeq2 ─────────────────────────────────────────────
    print("\n[4/5] Running DESeq2...")
    results = run_deseq2(
        counts_filt, metadata,
        condition_col=args.condition,
        reference=args.reference,
        out_dir=out_dir,
    )

    # ── 5. Visualizations ─────────────────────────────────────
    print("\n[5/5] Generating figures...")
    plot_pca(counts_filt, metadata, args.condition, out_dir)
    plot_volcano(results, out_dir, args.lfc_thresh, args.padj_thresh)
    plot_heatmap(counts_filt, results, metadata, args.condition, out_dir,
                 padj_thresh=args.padj_thresh, lfc_thresh=args.lfc_thresh)

    print("\n" + "=" * 55)
    print(f"  Done. All outputs saved to: {out_dir.resolve()}")
    print("=" * 55)


if __name__ == "__main__":
    main()
