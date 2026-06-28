"""
Download GSE96870 — a clean public RNA-seq dataset (mouse brain regions, 22 samples).
Reference: Zakharova et al. 2021, commonly used as a DESeq2 tutorial dataset.

Run: python data/fetch_geo_dataset.py
Outputs: data/counts.csv  data/metadata.csv
"""

import urllib.request
import gzip
import shutil
import pandas as pd
from pathlib import Path

OUT = Path(__file__).parent

# ── Supplementary count matrix from NCBI GEO ──────────────────────────────────
# GSE96870 — SRP100701
# Columns: samples (SRR*), rows: Ensembl gene IDs
# The file is hosted as a GEO supplementary file (TSV, gzipped).
GEO_URL = (
    "https://www.ncbi.nlm.nih.gov/geo/download/"
    "?acc=GSE96870&format=file&file=GSE96870%5FcountTable%2Emouse%2Etxt%2Egz"
)

SAMPLE_META = {
    # SRR accession -> (condition, tissue, sex)
    "SRR5163638": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163639": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163640": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163641": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163642": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163643": ("cerebellum", "Cerebellum", "Female"),
    "SRR5163650": ("spinalcord", "SpinalCord", "Male"),
    "SRR5163651": ("spinalcord", "SpinalCord", "Male"),
    "SRR5163652": ("spinalcord", "SpinalCord", "Male"),
    "SRR5163653": ("spinalcord", "SpinalCord", "Male"),
    "SRR5163654": ("spinalcord", "SpinalCord", "Male"),
    "SRR5163655": ("spinalcord", "SpinalCord", "Male"),
}


def download_counts():
    gz_path = OUT / "GSE96870_counts.txt.gz"
    txt_path = OUT / "GSE96870_counts.txt"

    if not txt_path.exists():
        print("Downloading count matrix from NCBI GEO...")
        urllib.request.urlretrieve(GEO_URL, gz_path)
        with gzip.open(gz_path, "rb") as f_in, open(txt_path, "wb") as f_out:
            shutil.copyfileobj(f_in, f_out)
        gz_path.unlink()
        print(f"Downloaded: {txt_path}")
    else:
        print(f"Using cached: {txt_path}")

    return txt_path


def build_metadata(counts: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for sample in counts.columns:
        # Match on SRR prefix (column names in GEO may differ slightly)
        match = next((v for k, v in SAMPLE_META.items() if k in sample), None)
        if match:
            rows.append({"sample": sample, "condition": match[0],
                         "tissue": match[1], "sex": match[2]})
    meta = pd.DataFrame(rows).set_index("sample")
    return meta


def main():
    txt_path = download_counts()

    print("Parsing count matrix...")
    raw = pd.read_csv(txt_path, sep="\t", index_col=0)
    print(f"  Raw shape: {raw.shape}")

    meta = build_metadata(raw)
    if meta.empty:
        print("WARNING: Could not match sample metadata. Writing raw counts without filtering.")
        raw.to_csv(OUT / "counts.csv")
        return

    # Keep only samples we have metadata for
    counts = raw[meta.index]
    counts.index.name = "gene"

    counts.to_csv(OUT / "counts.csv")
    meta.to_csv(OUT / "metadata.csv")

    print(f"\nSaved: {OUT / 'counts.csv'}  ({counts.shape[0]} genes × {counts.shape[1]} samples)")
    print(f"Saved: {OUT / 'metadata.csv'}")
    print("\nCondition breakdown:")
    print(meta["condition"].value_counts().to_string())
    print("\nRun pipeline with:")
    print("  python pipeline.py \\")
    print("    --counts data/counts.csv \\")
    print("    --metadata data/metadata.csv \\")
    print("    --condition condition \\")
    print("    --reference cerebellum \\")
    print("    --outdir results_geo")


if __name__ == "__main__":
    main()
