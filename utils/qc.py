import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path


def filter_low_counts(counts: pd.DataFrame, min_counts: int = 10, min_samples: int = 2) -> pd.DataFrame:
    """Keep genes with >= min_counts in at least min_samples samples."""
    mask = (counts >= min_counts).sum(axis=1) >= min_samples
    kept = mask.sum()
    print(f"QC filter: {kept}/{len(counts)} genes retained (min_counts={min_counts}, min_samples={min_samples})")
    return counts[mask]


def plot_count_distributions(counts: pd.DataFrame, out_dir: Path, log_transform: bool = True):
    out_dir.mkdir(parents=True, exist_ok=True)
    data = np.log2(counts + 1) if log_transform else counts
    label = "log2(counts + 1)" if log_transform else "raw counts"

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    # Boxplot per sample
    axes[0].boxplot(data.values, tick_labels=data.columns, vert=True, patch_artist=True,
                    boxprops=dict(facecolor="#4C72B0", alpha=0.7))
    axes[0].set_xticklabels(data.columns, rotation=45, ha="right", fontsize=8)
    axes[0].set_ylabel(label)
    axes[0].set_title("Per-sample count distribution")

    # Density plot
    for col in data.columns:
        axes[1].hist(data[col], bins=60, alpha=0.4, density=True, label=col)
    axes[1].set_xlabel(label)
    axes[1].set_ylabel("density")
    axes[1].set_title("Count density per sample")
    axes[1].legend(fontsize=7, ncol=2)

    plt.tight_layout()
    path = out_dir / "qc_count_distributions.png"
    plt.savefig(path, dpi=150)
    plt.close()
    print(f"Saved: {path}")


def plot_sample_correlation(counts: pd.DataFrame, metadata: pd.DataFrame,
                            condition_col: str, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    log_counts = np.log2(counts + 1)
    corr = log_counts.corr()

    # Build color sidebar from condition
    conditions = metadata[condition_col].unique()
    palette = sns.color_palette("Set2", len(conditions))
    color_map = dict(zip(conditions, palette))
    row_colors = metadata.loc[corr.index, condition_col].map(color_map)

    g = sns.clustermap(corr, row_colors=row_colors, col_colors=row_colors,
                       cmap="RdYlBu_r", vmin=0.85, vmax=1.0,
                       figsize=(8, 8), annot=False)
    g.fig.suptitle("Sample-to-sample correlation (log2 counts)", y=1.02)

    # Legend
    handles = [plt.Rectangle((0, 0), 1, 1, color=c, label=l) for l, c in color_map.items()]
    g.ax_heatmap.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.3, 1.1), title=condition_col)

    path = out_dir / "qc_sample_correlation.png"
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {path}")
