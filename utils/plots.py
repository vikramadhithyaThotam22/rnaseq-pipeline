import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
from sklearn.decomposition import PCA
from pathlib import Path


def plot_pca(counts: pd.DataFrame, metadata: pd.DataFrame,
             condition_col: str, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    log_counts = np.log2(counts + 1).T  # samples x genes

    pca = PCA(n_components=2)
    coords = pca.fit_transform(log_counts)
    var = pca.explained_variance_ratio_ * 100

    df = pd.DataFrame(coords, index=log_counts.index, columns=["PC1", "PC2"])
    df[condition_col] = metadata.loc[df.index, condition_col].values

    conditions = df[condition_col].unique()
    palette = sns.color_palette("Set2", len(conditions))
    color_map = dict(zip(conditions, palette))

    fig, ax = plt.subplots(figsize=(7, 6))
    for cond, grp in df.groupby(condition_col):
        ax.scatter(grp["PC1"], grp["PC2"], label=cond, color=color_map[cond],
                   s=80, edgecolors="black", linewidths=0.5, alpha=0.9)
        for _, row in grp.iterrows():
            ax.annotate(row.name, (row["PC1"], row["PC2"]),
                        textcoords="offset points", xytext=(6, 3), fontsize=7)

    ax.set_xlabel(f"PC1 ({var[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var[1]:.1f}% variance)")
    ax.set_title("PCA of normalized counts")
    ax.legend(title=condition_col)
    plt.tight_layout()

    path = out_dir / "pca.png"
    plt.savefig(path, dpi=150)
    plt.close()
    print(f"Saved: {path}")


def plot_volcano(results: pd.DataFrame, out_dir: Path,
                 lfc_thresh: float = 1.0, padj_thresh: float = 0.05,
                 top_n_labels: int = 15):
    out_dir.mkdir(parents=True, exist_ok=True)
    df = results.dropna(subset=["log2FoldChange", "padj"]).copy()
    df["-log10(padj)"] = -np.log10(df["padj"].clip(lower=1e-300))

    def _category(row):
        sig = row["padj"] < padj_thresh
        up = row["log2FoldChange"] > lfc_thresh
        dn = row["log2FoldChange"] < -lfc_thresh
        if sig and up:
            return "Up"
        if sig and dn:
            return "Down"
        return "NS"

    df["category"] = df.apply(_category, axis=1)
    colors = {"Up": "#E64B35", "Down": "#4DBBD5", "NS": "#B0B0B0"}
    sizes = {"Up": 18, "Down": 18, "NS": 8}
    alphas = {"Up": 0.8, "Down": 0.8, "NS": 0.3}

    fig, ax = plt.subplots(figsize=(8, 7))
    for cat, grp in df.groupby("category"):
        ax.scatter(grp["log2FoldChange"], grp["-log10(padj)"],
                   c=colors[cat], s=sizes[cat], alpha=alphas[cat], label=cat, linewidths=0)

    # Threshold lines
    ax.axhline(-np.log10(padj_thresh), color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(lfc_thresh, color="gray", linestyle="--", linewidth=0.8)
    ax.axvline(-lfc_thresh, color="gray", linestyle="--", linewidth=0.8)

    # Label top significant genes
    sig_df = df[df["category"] != "NS"].copy()
    sig_df["score"] = sig_df["-log10(padj)"].abs() + sig_df["log2FoldChange"].abs()
    top = sig_df.nlargest(top_n_labels, "score")
    for gene, row in top.iterrows():
        ax.text(row["log2FoldChange"], row["-log10(padj)"], gene,
                fontsize=6.5, ha="left", va="bottom", color="black")

    counts = df["category"].value_counts()
    ax.set_xlabel("log2 Fold Change", fontsize=12)
    ax.set_ylabel("-log10(adjusted p-value)", fontsize=12)
    ax.set_title(
        f"Volcano plot  |  Up: {counts.get('Up', 0)}  Down: {counts.get('Down', 0)}  NS: {counts.get('NS', 0)}",
        fontsize=11
    )
    ax.legend(title="Regulation", markerscale=1.5)
    plt.tight_layout()

    path = out_dir / "volcano.png"
    plt.savefig(path, dpi=150)
    plt.close()
    print(f"Saved: {path}")


def plot_heatmap(counts: pd.DataFrame, results: pd.DataFrame,
                 metadata: pd.DataFrame, condition_col: str,
                 out_dir: Path, top_n: int = 50,
                 padj_thresh: float = 0.05, lfc_thresh: float = 1.0):
    out_dir.mkdir(parents=True, exist_ok=True)

    sig = results.dropna(subset=["padj", "log2FoldChange"])
    sig = sig[(sig["padj"] < padj_thresh) & (sig["log2FoldChange"].abs() > lfc_thresh)]
    sig = sig.nsmallest(top_n, "padj")

    if sig.empty:
        print("No significant genes for heatmap — skipping.")
        return

    mat = np.log2(counts.loc[sig.index] + 1)
    mat = mat.subtract(mat.mean(axis=1), axis=0).divide(mat.std(axis=1) + 1e-9, axis=0)

    conditions = metadata[condition_col].unique()
    col_colors_palette = dict(zip(conditions, sns.color_palette("Set2", len(conditions))))
    col_colors = metadata.loc[mat.columns, condition_col].map(col_colors_palette)

    g = sns.clustermap(mat, col_colors=col_colors, cmap="RdBu_r",
                       yticklabels=True, xticklabels=True,
                       figsize=(10, min(2 + len(sig) * 0.22, 20)),
                       dendrogram_ratio=(0.12, 0.05), cbar_pos=(0.02, 0.8, 0.03, 0.15))
    g.ax_heatmap.set_xlabel("Sample")
    g.ax_heatmap.set_ylabel("Gene")
    g.fig.suptitle(f"Top {len(sig)} DE genes (z-scored log2 counts)", y=1.01)

    handles = [mpatches.Patch(color=c, label=l) for l, c in col_colors_palette.items()]
    g.ax_heatmap.legend(handles=handles, loc="upper left",
                        bbox_to_anchor=(1.15, 1.05), title=condition_col)

    path = out_dir / "heatmap_top_de_genes.png"
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {path}")
