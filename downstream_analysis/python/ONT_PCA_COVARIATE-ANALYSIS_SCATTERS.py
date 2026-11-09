## Sources of variation in the ONT methylation PCs ##
# Restricted to ONT samples with white blood cell (WBC) counts available in the EHR.
# Step I   - data assembly: merging PC scores (top 1M CpGs) with covariates, age and WBC proportions
# Step II  - WBC correlation heatmap: |Pearson r| between the five WBC proportions
# Step III - joint model: regressing each of the top 10 PCs on all covariates together; for each covariate,
#            partial R2 = R2(full model) - R2(model without that covariate), tested with an F-test of the two nested models.
#            Neutrophil and lymphocyte proportions are almost perfectly inversely correlated, so lymphocyte proportion
#            is left out of the model.
# Step IV  - heatmap of partial R2 (PCs x covariates)
# Step V   - scatter plots of selected PC pairs coloured by the covariates most associated with them
# Groups with 1-20 participants are combined into "Other" in plots, following the All of Us Data and Statistics Dissemination Policy
# Replace the bucket paths with your own

import subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

PCA_DIR = "gs://<your-bucket>/<ont-pca>/1M_ONT_PCA"                          # pc_scores.tsv from ONT_PCA.R
COV_FILE = "gs://<your-bucket>/<ont-pca>/ONT_2029_covariates.tsv"            # sample, center, platform, extraction_method, caller, coverage, sex_karyotype, ancestry_pred
AGE_FILE = "gs://<your-bucket>/<ont-covariates>/ont_covs_all.tsv"            # person_id, age
WBC_FILE = "gs://<your-bucket>/<ont-covariates>/wbc_prop_ont.tsv"            # research_id, wbc_prop_* from EHR complete blood counts
PLOT_DIR = "gs://<your-bucket>/<plots>"

SCALE = 100                                     # PC scores divided by 100 in scatter plots for readable axes
cells = ["Basophil", "Eosinophil", "Lymphocyte", "Monocyte", "Neutrophil"]

#########################################################################################
## Step I: joining the covariates ##
#########################################################################################

for src, dst in [(f"{PCA_DIR}/pc_scores.tsv", "/tmp/pc_scores.tsv"), (COV_FILE, "/tmp/cov.tsv"),
                 (AGE_FILE, "/tmp/age.tsv"), (WBC_FILE, "/tmp/wbc.tsv")]:
    subprocess.run(["gcloud", "storage", "cp", src, dst], check=True)

# covariates; samples called with more than one model or version grouped as mixed

cov = pd.read_csv("/tmp/cov.tsv", sep="\t", dtype={"sample": str})
cov.loc[cov.caller.str.contains(";"), "caller"] = "mixed"

# age

age = pd.read_csv("/tmp/age.tsv", sep="\t", dtype={"person_id": str})
cov = cov.drop(columns=["age"] + cells, errors="ignore").merge(
    age[["person_id", "age"]].rename(columns={"person_id": "sample"}), on="sample", how="left", validate="1:1")

# WBC proportions, renamed to cell names

wbc = pd.read_csv("/tmp/wbc.tsv", sep="\t")
w = wbc.astype({"research_id": str}).rename(columns=lambda c: "sample" if c == "research_id" else c.replace("wbc_prop_", "").capitalize())
cov = cov.merge(w, on="sample", how="left", validate="1:1")

# PC scores with covariates; keeping samples with WBC counts

pcs = pd.read_csv("/tmp/pc_scores.tsv", sep="\t", dtype={"sample": str})
d_all = pcs.merge(cov, on="sample", how="left", validate="1:1")
d = d_all[d_all[cells].notna().any(axis=1)].copy()
print("ONT samples with WBC counts:", len(d))

#########################################################################################
## Step II: correlation between WBC proportions ##
#########################################################################################

def save_fig(fig, fname, extra=None):
    # saving at 300 dpi and copying to the plot folder
    path = f"/tmp/{fname}.png"
    fig.savefig(path, dpi=300, bbox_inches="tight", bbox_extra_artists=extra)
    subprocess.run(["gcloud", "storage", "cp", path, f"{PLOT_DIR}/{fname}.png"], check=True)
    plt.close(fig)


C = d[cells].dropna().corr().abs()
fig, ax = plt.subplots(figsize=(7.5, 6))
im = ax.imshow(C.values, cmap="GnBu", vmin=0, vmax=1)
for (i, j), v in np.ndenumerate(C.values):
    ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=10, color="white" if v > 0.5 else "#2b2b2b")
ax.set_xticks(range(5), cells, rotation=90); ax.set_yticks(range(5), cells)
for sp in ax.spines.values(): sp.set_visible(True)
fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label="Association Strength")
save_fig(fig, "ONT_WBC_correlation_heatmap")

#########################################################################################
## Step III: joint model (all covariates, WBC proportions excluding lymphocytes) ##
#########################################################################################

covariates = {"center": "Centers", "platform": "Platforms", "extraction_method": "DNA Extraction Methods",
              "caller": "ONT Methylation Callers", "coverage": "Coverages",
              "sex_karyotype": "Genetically Determined Sex", "ancestry_pred": "Predicted Ancestries", "age": "Ages",
              "Basophil": "Basophil", "Eosinophil": "Eosinophil", "Monocyte": "Monocyte", "Neutrophil": "Neutrophil"}

def blk(m, c):
    # dummy variables for categorical covariates (first level as reference), raw values for continuous
    return pd.get_dummies(m[c], drop_first=True, dtype=float).values if m[c].dtype == object else m[[c]].values

def fit(X, y):
    # residual sum of squares and rank of the design matrix
    e = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    return (e ** 2).sum(), np.linalg.matrix_rank(X)

def partial(m, lab):
    # partial R2 and F-test p-value for each covariate, for each of the top 10 PCs
  
    m = m.dropna(subset=list(lab))
    B = {c: blk(m, c) for c in lab}
    one = np.ones((len(m), 1))
    Xf = np.hstack([one] + list(B.values()))
    R, P = {}, {}
    for i in range(1, 11):
        y = m[f"PC{i}"].values
        sst = ((y - y.mean()) ** 2).sum()
        sf, rf = fit(Xf, y)
        for c in lab:
            sr, rr = fit(np.hstack([one] + [B[k] for k in lab if k != c]), y)
            df = rf - rr
          
            # R2(full) - R2(reduced) = (SSR_reduced - SSR_full) / SST; NA if the covariate adds no columns (collinear)
          
            R[(f"PC{i}", lab[c])] = (sr - sf) / sst if df > 0 else np.nan
            P[(f"PC{i}", lab[c])] = stats.f.sf((sr - sf) / df / (sf / (len(m) - rf)), df, len(m) - rf) if df > 0 else np.nan
    idx = [f"PC{i}" for i in range(1, 11)]
    cols = list(lab.values())
    return pd.Series(R).unstack().loc[idx, cols], pd.Series(P).unstack().loc[idx, cols], len(m)

r2, pvals, n_model = partial(d, covariates)
print("samples in joint model:", n_model)

#########################################################################################
## Step IV: partial R2 heatmap ##
#########################################################################################

star = lambda p: "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""

fig, ax = plt.subplots(figsize=(1.15 * r2.shape[1] + 2.5, 7.5))
im = ax.imshow(r2.fillna(0).values, cmap="GnBu", vmin=0, vmax=1, aspect="auto")

# partial R2 and significance stars in each cell

for (i, j), v in np.ndenumerate(r2.values):
    ax.text(j, i, "–" if np.isnan(v) else f"{v:.2f}{star(pvals.values[i, j])}", ha="center", va="center",
            fontsize=8.5, color="white" if v > 0.5 else "#2b2b2b")
ax.set_xticks(range(r2.shape[1]), r2.columns, rotation=90); ax.set_yticks(range(10), r2.index)
for sp in ax.spines.values(): sp.set_visible(True)

# brackets grouping technical, biological and WBC covariates under the x-axis

tr = ax.get_xaxis_transform()
for x0, x1, t in [(0, 4, "Technical Covariates"), (5, 7, "Biological Covariates"), (8, 11, "WBC Proportions (excl. Lymphocyte)")]:
    ax.plot([x0 - .4, x0 - .4, x1 + .4, x1 + .4], [-.38, -.41, -.41, -.38], color="black", lw=1, transform=tr, clip_on=False)
    ax.text((x0 + x1) / 2, -.44, t, ha="center", va="top", fontsize=11, transform=tr)
ax.text(.5, -.53, "*** p<0.001   ** p<0.01   * p<0.05", ha="center", va="top", transform=ax.transAxes,
        bbox=dict(boxstyle="round", fc="white", ec="black"))
fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03, label="Partial R²")
save_fig(fig, "ONT_1M_partialR2_exclLymphocyte")

#########################################################################################
## Step V: PC scatter plots ##
#########################################################################################

S2 = plt.cm.Set2.colors
ANC_COLORS = {"afr": S2[0], "amr": S2[1], "eas": S2[2], "eur": S2[3], "mid": S2[4], "sas": S2[5], "Other": "#b0b0b0"}
ONT_CALLER_COLORS = {"guppy_6.3.9": "#41667f", "dorado_7.2.13": "#c4785a", "dorado_v0.4.2": "#6e9e78", "guppy_7.1.4": "#b48cc8",
                     "guppy_6.3.8": "#d4aa3a", "dorado_7.1.4": "#8fa8cc", "dorado_6.5.7": "#8c8c8c", "Other": "#b0b0b0"}

def style(ax, x, y):
    ax.set_xlabel(x, fontsize=18); ax.set_ylabel(y, fontsize=18); ax.tick_params(labelsize=15)
    ax.grid(True, color="lightgray", alpha=0.4); ax.set_axisbelow(True)
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")

def cat_plot(x, y, col, title, fname, colors=None, ncol=None):
    # points coloured by a categorical covariate; groups with 1-20 participants combined into "Other"
    sub = d[d[col].notna()]
    g = sub[col].astype(str); n = g.value_counts()
    g = g.where(~g.isin(n[n <= 20].index), "Other"); n = g.value_counts()
    levels = sorted(k for k in n.index if k != "Other") + (["Other"] if "Other" in n.index else [])

    fig, ax = plt.subplots(figsize=(10, 7.5))
    for i, k in enumerate(levels):
        m = g == k
        c = colors.get(k, "#888888") if colors else ("#b0b0b0" if k == "Other" else S2[i])
        ax.scatter(sub.loc[m, x] / SCALE, sub.loc[m, y] / SCALE, label=f"{k} (n={n[k]:,})", alpha=0.7, s=18, color=c)
    style(ax, x, y)
    leg = ax.legend(title=title, fontsize=13, title_fontsize=15, markerscale=2.2, loc="upper center", bbox_to_anchor=(0.5, -0.12),
                    ncol=ncol or len(levels), frameon=True, columnspacing=1.0, handletextpad=0.3)
    save_fig(fig, fname, extra=[leg])

def cont_plot(x, y, col, label, fname, vmin=None, vmax=None):
    # points coloured by a continuous covariate
    fig, ax = plt.subplots(figsize=(10, 7))
    sc = ax.scatter(d[x] / SCALE, d[y] / SCALE, c=d[col], cmap="YlGnBu", alpha=0.85, s=18, vmin=vmin, vmax=vmax)
    cb = plt.colorbar(sc); cb.set_label(label, fontsize=16); cb.ax.tick_params(labelsize=14)
    style(ax, x, y)
    save_fig(fig, fname)

cat_plot("PC1", "PC2", "caller", "ONT Methylation Callers", "ONT_1M_PC1_PC2_caller", ONT_CALLER_COLORS, ncol=3)   # PC1-PC2: methylation caller
cont_plot("PC2", "PC3", "Neutrophil", "Neutrophil Proportions", "ONT_1M_PC2_PC3_neutrophil", 0, 100)              # PC2-PC3: neutrophil proportion
cat_plot("PC6", "PC3", "ancestry_pred", "Predicted Ancestries", "ONT_1M_PC6_PC3_ancestry", ANC_COLORS, ncol=3)    # PC6-PC3: predicted ancestry
cat_plot("PC4", "PC9", "platform", "ONT Platforms", "ONT_1M_PC4_PC9_platform")                                    # PC4-PC9: pore chemistry/platform
cat_plot("PC7", "PC10", "sex_karyotype", "Genetically Determined Sex", "ONT_1M_PC7_PC10_sex")                     # PC7-PC10: genetically determined sex
cont_plot("PC5", "PC3", "age", "Ages", "ONT_1M_PC5_PC3_age")                                                      # PC5-PC3: age
