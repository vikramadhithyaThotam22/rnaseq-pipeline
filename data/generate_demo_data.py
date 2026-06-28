"""
Generate synthetic RNA-seq count data for pipeline demo/testing.
Run: python data/generate_demo_data.py
"""

import numpy as np
import pandas as pd
from pathlib import Path

rng = np.random.default_rng(42)

N_GENES   = 2000
N_CONTROL = 4
N_TREAT   = 4
N_DE      = 200   # truly DE genes

genes   = [f"GENE_{i:04d}" for i in range(N_GENES)]
samples = ([f"ctrl_{i+1}" for i in range(N_CONTROL)] +
           [f"treat_{i+1}" for i in range(N_TREAT)])

# Baseline counts (negative binomial)
base_means = rng.lognormal(mean=5, sigma=1.5, size=N_GENES)
base_disp  = rng.uniform(0.05, 0.5, size=N_GENES)

def nbinom_counts(means, dispersions, n_samples):
    r = 1.0 / dispersions
    p = r / (r + means)
    return rng.negative_binomial(r[:, None], p[:, None], size=(len(means), n_samples))

ctrl_counts  = nbinom_counts(base_means, base_disp, N_CONTROL)

# Apply DE: half up, half down
de_idx  = rng.choice(N_GENES, N_DE, replace=False)
lfc     = np.zeros(N_GENES)
lfc[de_idx[:N_DE//2]]  =  rng.uniform(1.5, 4.0, N_DE//2)   # up
lfc[de_idx[N_DE//2:]]  = -rng.uniform(1.5, 4.0, N_DE//2)   # down

treat_means   = base_means * (2 ** lfc)
treat_counts  = nbinom_counts(treat_means, base_disp, N_TREAT)

counts = np.hstack([ctrl_counts, treat_counts])
counts_df = pd.DataFrame(counts.astype(int), index=genes, columns=samples)

metadata_df = pd.DataFrame({
    "condition": ["control"] * N_CONTROL + ["treatment"] * N_TREAT,
    "batch":     ["A", "A", "B", "B"] * 2,
}, index=samples)

out = Path(__file__).parent
counts_df.to_csv(out / "counts.csv")
metadata_df.to_csv(out / "metadata.csv")

print(f"Generated: {out / 'counts.csv'}  ({N_GENES} genes × {len(samples)} samples)")
print(f"Generated: {out / 'metadata.csv'}")
print(f"True DE genes injected: {N_DE}  (up: {N_DE//2}, down: {N_DE//2})")
