import pandas as pd
import numpy as np
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pathlib import Path


def run_deseq2(counts: pd.DataFrame, metadata: pd.DataFrame,
               condition_col: str, reference: str,
               out_dir: Path) -> pd.DataFrame:
    """
    Run PyDESeq2 differential expression analysis.

    counts     : genes x samples DataFrame (raw integer counts)
    metadata   : samples x covariates DataFrame (index = sample names)
    condition_col : column in metadata with the condition labels
    reference  : the baseline condition level
    """
    out_dir.mkdir(parents=True, exist_ok=True)

    # PyDESeq2 expects samples x genes
    counts_t = counts.T.astype(int)

    dds = DeseqDataSet(
        counts=counts_t,
        metadata=metadata,
        design_factors=condition_col,
        ref_level=[condition_col, reference],
        refit_cooks=True,
        n_cpus=4,
    )
    dds.deseq2()

    # Derive test level (the non-reference condition)
    levels = metadata[condition_col].unique().tolist()
    test_level = next(l for l in levels if l != reference)

    stat_res = DeseqStats(
        dds,
        contrast=[condition_col, test_level, reference],
        alpha=0.05,
        cooks_filter=True,
        independent_filter=True,
    )
    stat_res.summary()

    results = stat_res.results_df.copy()
    results = results.sort_values("padj")

    path = out_dir / "deseq2_results.csv"
    results.to_csv(path)
    print(f"Saved: {path}  ({(results['padj'] < 0.05).sum()} genes padj < 0.05)")

    # Save size factors (attribute path varies by PyDESeq2 version)
    try:
        sf_values = dds.obsm["size_factors"]
    except KeyError:
        sf_values = dds.obs.get("size_factors", dds.obs.iloc[:, 0])
    sf = pd.Series(sf_values, index=counts.columns, name="size_factor")
    sf.to_csv(out_dir / "size_factors.csv")

    return results


def load_results(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, index_col=0)
