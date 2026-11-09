## PACBIO_PCA_TOP-1M_CPGS.py ##
# Used in: Downstream_analysis/wdl/PACBIO_PCA.wdl, Step II (selection)
# Removing CpGs that fall inside SNP-CpG droplist intervals, selecting the 1M CpGs with the highest variance,
# plotting the per-CpG SD distribution with the top-1M cutoff, and writing per-chromosome lists of the selected CpGs
# Replace the bucket paths with your own

import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

GP = os.environ.get("GOOGLE_PROJECT") or os.environ.get("GOOGLE_CLOUD_PROJECT")
so = {"requester_pays": True, "project": GP}
chroms = [f"chr{i}" for i in range(1, 23)]

VAR_DIR = "gs://<your-bucket>/<pca-variance-tables>"          # <chr>.var.tsv.gz from Step I
DROP_DIR = "gs://<your-bucket>/<snp-cpg-droplists>"           # <chr>_cpgs_to_drop.bed from PACBIO_QC_PIPELINE Step III
PLOT_DIR = "gs://<your-bucket>/<plots>"

# removing CpGs whose start falls inside any droplist interval

filtered_var_tables = []
for c in chroms:
    var_df = pd.read_csv(f"{VAR_DIR}/{c}.var.tsv.gz", sep="\t", storage_options=so)
    drop_df = pd.read_csv(f"{DROP_DIR}/{c}_cpgs_to_drop.bed", sep="\t", header=None, names=["chr", "start", "end"], storage_options=so)
    o = np.argsort(drop_df["start"].values); ds, de = drop_df["start"].values[o], drop_df["end"].values[o]
    idx = np.clip(np.searchsorted(ds, var_df["start"].values, side="right") - 1, 0, len(ds) - 1)
    in_drop = (var_df["start"].values >= ds[idx]) & (var_df["start"].values < de[idx])
    filtered_var_tables.append(var_df[~in_drop])
genome_var = pd.concat(filtered_var_tables, ignore_index=True)

# top 1M CpGs by variance

top_1m = genome_var.sort_values("var", ascending=False).head(1_000_000)
print("genome_var:", len(genome_var), "| top-1M min var:", round(top_1m["var"].min(), 3))

# per-CpG SD distribution with the top-1M cutoff

sd_all = np.sqrt(genome_var["var"].to_numpy())
sd_cutoff = np.sqrt(top_1m["var"].min())
xmax = np.quantile(sd_all, 0.9995) * 1.05

fig, ax = plt.subplots(figsize=(9, 6))
ax.hist(sd_all[sd_all <= xmax], bins=200, color="#4C72B0", alpha=0.8)
ax.axvline(sd_cutoff, color="red", linestyle="--", lw=2.5, label=f"Top-1M cutoff\n(SD = {sd_cutoff:.2f})")
ax.set_xlim(0, xmax); ax.set_ylim(0, ax.get_ylim()[1] * 1.05)
ax.set_xlabel("Per-CpG SD", fontsize=18); ax.set_ylabel("CpG Counts", fontsize=18)
ax.tick_params(labelsize=15)
ax.legend(fontsize=14, loc="upper right", bbox_to_anchor=(0.995, 0.98), handlelength=1.5, handletextpad=0.5, frameon=False)
for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")
plt.tight_layout(); plt.savefig("/tmp/sd_distribution.png", dpi=300, bbox_inches="tight")
subprocess.run(["gcloud", "storage", "cp", "/tmp/sd_distribution.png", f"{PLOT_DIR}/sd_distribution.png"], check=True)

# per-chromosome lists of the selected CpGs (input to Step III)

top_1m.to_csv("/tmp/top_1M_cpgs.tsv", sep="\t", index=False)
top_1m_by_chr = pd.read_csv("/tmp/top_1M_cpgs.tsv", sep="\t")
for c in chroms:
    sub = top_1m_by_chr[top_1m_by_chr["chr"] == c]
    sub.to_csv(f"/tmp/{c}_top_cpgs.tsv", sep="\t", index=False)
    print(c, len(sub), "CpGs")
