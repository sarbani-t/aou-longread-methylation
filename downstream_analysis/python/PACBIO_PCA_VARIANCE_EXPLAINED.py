## PACBIO_PCA_VARIANCE_EXPLAINED.py ##
# Used in: Downstream_analysis/wdl/PACBIO_PCA.wdl, Step VI (variance explained)
# Elbow plot of the top 50 PCs; each PC's variance is shown as a percentage of the total variance of the top 50 PCs
# Replace the bucket paths with your own

import subprocess
import pandas as pd
import matplotlib.pyplot as plt

PCA_OUT = "gs://<your-bucket>/<pca-outputs>"     # outputs of Step V
PLOT_DIR = "gs://<your-bucket>/<plots>"

subprocess.run(f"gcloud storage cp {PCA_OUT}/variance_explained.csv /tmp/variance_explained.csv", shell=True, check=True)

df = pd.read_csv("/tmp/variance_explained.csv")
df.columns = ["PC", "sdev"]

# percent of the top-50 PC variance explained by each PC
variance = df["sdev"] ** 2
pct_variance = 100 * variance / variance.sum()

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(range(1, len(pct_variance) + 1), pct_variance, marker="o", markersize=4)
ax.set_xlabel("Principal Components")
ax.set_ylabel("% Variance Explained (of top 50 PCs)")
ax.set_title("Elbow Plot - Top 50 PCs")
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig("/tmp/elbow_plot.png", dpi=150)
subprocess.run(["gcloud", "storage", "cp", "/tmp/elbow_plot.png", f"{PLOT_DIR}/elbow_plot.png"], check=True)
