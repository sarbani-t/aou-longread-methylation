## Sources of variation in the PacBio methylation PCs ##
# We restricted to samples with white blood cell (WBC) counts available in the EHR.
# Step I   - data assembly: merging PC scores with technical covariates obtained from All of Us long-read auxiliary (aux) file, 
#            biological covariates and WBC proportions from EHR
# Step II  - joint model: regressing each of the top 10 PCs on all covariates together; for each covariate,
#            partial R2 = R2(full model) - R2(model without that covariate), tested with an F-test of the two nested models.
#            Neutrophil and lymphocyte proportions are almost perfectly inversely correlated, so lymphocyte proportion
#            is left out of the model to avoid collinearity.
# Step III - heatmap of partial R2 (PCs x covariates)
# Step IV  - scatter plots of selected PC pairs coloured by the covariates most associated with them
# Groups with 1-20 participants are combined into "Other" in plots, following the All of Us Data and Statistics Dissemination Policy
# Replace YOUR_GOOGLE_PROJECT and the bucket paths with your own

import os
import subprocess
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.api as sm
from scipy import stats

GOOGLE_PROJECT = os.environ.get("GOOGLE_PROJECT") or os.environ.get("GOOGLE_CLOUD_PROJECT")

PCA_OUT = "gs://<your-bucket>/<pca-outputs>"                                          # pc_scores.csv from PACBIO_PCA.wdl Step V
COV_FILE = "gs://<your-bucket>/<covariates>/covariates_final_PB-PCA.csv"              # age, sex, ancestry, center, platform, coverage
DNA_FILE = "gs://<AoU-CDR-v9-long-read-folder>/lr_dna_extraction_method_cdrv9.tsv"    # AoU long-read DNA extraction methods
AUX_FILE = "gs://<your-bucket>/<auxiliary>/pacbio_aux_dedup.csv"                      # one row per participant, with PacBio methylation caller (made from the All of Us provide auxiliary long-read file)
WBC_FILE = "gs://<your-bucket>/<wbc>/wbc_prop.tsv"                                    # WBC proportions from EHR complete blood counts
PLOT_DIR = "gs://<your-bucket>/<plots>"

SCALE = 100                                     # PC scores divided by 100 in scatter plots for readable axes
pc_list = [f"PC{i}" for i in range(1, 11)]

#########################################################################################
## Step I: data assembly ##
#########################################################################################

for src, dst in [(f"{PCA_OUT}/pc_scores.csv", "/tmp/pc_scores.csv"), (COV_FILE, "/tmp/covariates.csv"),
                 (AUX_FILE, "/tmp/aux.csv"), (WBC_FILE, "/tmp/wbc_prop.tsv")]:
    subprocess.run(["gcloud", "storage", "cp", src, dst], check=True)
subprocess.run(["gcloud", "storage", "cp", f"--billing-project={GOOGLE_PROJECT}", DNA_FILE, "/tmp/dna_extraction.tsv"], check=True)

# PC scores, with sample column names converted to participant IDs

pcs = pd.read_csv("/tmp/pc_scores.csv", index_col=0)
pcs.index = pcs.index.str.replace("_mod_score", "", regex=False)
pcs.index.name = "person_id"
pcs = pcs.reset_index()
pcs.columns = ["person_id"] + [f"PC{i}" for i in range(1, pcs.shape[1])]
pcs["person_id"] = pcs["person_id"].astype(str)

# covariates

cov = pd.read_csv("/tmp/covariates.csv")
cov["person_id"] = cov["person_id"].astype(str)
final = pcs.merge(cov, on="person_id", how="inner")

# DNA extraction method

dna = pd.read_csv("/tmp/dna_extraction.tsv", sep="\t", usecols=["research_id", "extraction_method"])
dna["research_id"] = dna["research_id"].astype(str)
dna = dna.rename(columns={"research_id": "person_id"})
final = final.merge(dna, on="person_id", how="left")

# PacBio methylation caller

aux_pb_dedup = pd.read_csv("/tmp/aux.csv")
aux_pb_dedup["person_id"] = aux_pb_dedup["person_id"].astype(str)
final = final.merge(aux_pb_dedup[["person_id", "PacBio methylation caller"]], on="person_id", how="left")
final = final.rename(columns={"PacBio methylation caller": "meth_caller"})

# WBC proportions; keeping only samples with WBC counts

wbc = pd.read_csv("/tmp/wbc_prop.tsv", sep="\t")
wbc["person_id"] = wbc["person_id"].astype(str)
final_wbc = final.merge(wbc, on="person_id", how="inner")
assert len(final_wbc) == 3840, f"expected 3,840 samples with WBC counts, found {len(final_wbc)}"

#########################################################################################
## Step II: joint model (all covariates, WBC proportions excluding lymphocytes) ##
#########################################################################################

base_covariates = {
    "center": ("Centers", "categorical"),
    "platform": ("Platforms", "categorical"),
    "karyotype": ("Genetically Determined Sex", "categorical"),
    "ancestry_pred": ("Predicted Ancestries", "categorical"),
    "extraction_method": ("DNA Extraction Methods", "categorical"),
    "meth_caller": ("PacBio Methylation Callers", "categorical"),
    "coverage": ("Coverages", "continuous"),
    "age": ("Ages", "continuous"),
}
wbc_covariates = {
    "wbc_prop_basophil": ("Basophil", "continuous"),
    "wbc_prop_eosinophil": ("Eosinophil", "continuous"),
    "wbc_prop_monocyte": ("Monocyte", "continuous"),
    "wbc_prop_neutrophil": ("Neutrophil", "continuous"),
}
covariates = {**base_covariates, **wbc_covariates}

def build_X(df, covs):
    # design matrix: dummy variables for categorical covariates (first level is set as reference) and raw values for continuous

    parts = []
    for cov, (label, kind) in covs.items():
        if kind == "categorical":
            parts.append(pd.get_dummies(df[cov], drop_first=True))
        else:
            parts.append(df[[cov]])
    return pd.concat(parts, axis=1).astype(float)


def joint_partial(covs_dict, df):
    # partial R2 and F-test p-value for each covariate, for each PC

    labels = [v[0] for v in covs_dict.values()]
    r2_df = pd.DataFrame(index=pc_list, columns=labels, dtype=float)
    p_df = pd.DataFrame(index=pc_list, columns=labels, dtype=float)

    for pc in pc_list:
        sub = df[[pc] + list(covs_dict.keys())].dropna()
        X_full = sm.add_constant(build_X(sub, covs_dict))
        full_model = sm.OLS(sub[pc].astype(float), X_full).fit()

        for cov, (label, kind) in covs_dict.items():
            reduced = {k: v for k, v in covs_dict.items() if k != cov}
            X_reduced = sm.add_constant(build_X(sub, reduced))
            reduced_model = sm.OLS(sub[pc].astype(float), X_reduced).fit()

            df_diff = full_model.df_model - reduced_model.df_model
            f_stat = ((reduced_model.ssr - full_model.ssr) / df_diff) / (full_model.ssr / full_model.df_resid)
            p_val = 1 - stats.f.cdf(f_stat, df_diff, full_model.df_resid)

            r2_df.loc[pc, label] = full_model.rsquared - reduced_model.rsquared
            p_df.loc[pc, label] = p_val

    # small negative partial R2 values from rounding are set to 0

    return r2_df.clip(lower=0), p_df

r2, pvals = joint_partial(covariates, final_wbc)

#########################################################################################
## Step III: partial R2 heatmap ##
#########################################################################################

def sig_stars(p):
    if pd.isna(p): return ""
    if p < 0.001: return "***"
    elif p < 0.01: return "**"
    elif p < 0.05: return "*"
    return ""

def save_fig(fig, fname, extra=None):
    # saving at 300 dpi and copying to the plot folder

    path = f"/tmp/{fname}.png"
    fig.savefig(path, dpi=300, bbox_inches="tight", bbox_extra_artists=extra)
    subprocess.run(["gcloud", "storage", "cp", path, f"{PLOT_DIR}/{fname}.png"], check=True)
    plt.close(fig)

tech_cols = ["Centers", "Platforms", "DNA Extraction Methods", "PacBio Methylation Callers", "Coverages"]
bio_cols = ["Genetically Determined Sex", "Predicted Ancestries", "Ages"]
wbc_cols = ["Basophil", "Eosinophil", "Monocyte", "Neutrophil"]
order = tech_cols + bio_cols + wbc_cols

r2_o = r2[order]
p_o = pvals[order]

fig, ax = plt.subplots(figsize=(12, 10))
vals = r2_o.values.astype(float)
im = ax.imshow(vals, cmap="GnBu", aspect="auto", vmin=0, vmax=1)
ax.set_xticks(range(len(order)))
ax.set_xticklabels(order, rotation=90, ha="center")
ax.set_yticks(range(len(pc_list)))
ax.set_yticklabels(pc_list)
plt.colorbar(im, label="Partial R²")

# partial R2 and significance stars in each cell

for i in range(vals.shape[0]):
    for j in range(vals.shape[1]):
        val = vals[i, j]
        ax.text(j, i, f"{val:.2f}{sig_stars(p_o.values[i, j])}", ha="center", va="center",
                color="white" if val > 0.55 else "black", fontsize=8)

# brackets grouping technical, biological and WBC covariates under the x-axis

fig.subplots_adjust(bottom=0.40)
pos = ax.get_position()
bax = fig.add_axes([pos.x0, pos.y0 - 0.25, pos.width, 0.07])
bax.set_xlim(ax.get_xlim())
bax.set_ylim(0, 1)
bax.axis("off")


def bracket(x1, x2, label, cx):
    bax.plot([x1, x1, x2, x2], [0.7, 0.4, 0.4, 0.7], color="black", lw=1, clip_on=False)
    bax.text(cx, 0.0, label, ha="center", fontsize=10)


bracket(-0.2, 4.3, "Technical Covariates", 2.0)
bracket(4.7, 7.3, "Biological Covariates", 6.0)
bracket(7.7, 11.5, "WBC Proportions (excl. Lymphocyte)", 9.6)
bax.text(6, -0.6, "*** p<0.001   ** p<0.01   * p<0.05",
         ha="center", fontsize=9, bbox=dict(boxstyle="round", facecolor="white", edgecolor="black"))

save_fig(fig, "joint_no_lymphocyte_heatmap")

#########################################################################################
## Step IV: PC scatter plots ##
#########################################################################################

def style_axes(ax, pc_x, pc_y):
    ax.set_xlabel(pc_x, fontsize=18); ax.set_ylabel(pc_y, fontsize=18); ax.tick_params(labelsize=15)
    ax.grid(True, color="lightgray", alpha=0.4); ax.set_axisbelow(True)
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")


def scatter_continuous(pc_x, pc_y, col, label, fname, vmin=None, vmax=None):
    # points coloured by a continuous covariate

    fig, ax = plt.subplots(figsize=(10, 7))
    sc = ax.scatter(final_wbc[pc_x] / SCALE, final_wbc[pc_y] / SCALE, c=final_wbc[col],
                    cmap="YlGnBu", alpha=0.6, s=12, vmin=vmin, vmax=vmax)
    cb = plt.colorbar(sc); cb.set_label(label, fontsize=16); cb.ax.tick_params(labelsize=14)
    style_axes(ax, pc_x, pc_y)
    save_fig(fig, fname)

def scatter_categorical(pc_x, pc_y, col, legend_title, fname):
    # points coloured by a categorical covariate; groups with 1-20 participants combined into "Other"
    sub = final_wbc[final_wbc[col].notna()]
    g = sub[col].astype(str); n = g.value_counts()
    g = g.where(~g.isin(n[n <= 20].index), "Other"); n = g.value_counts()
    levels = sorted(k for k in n.index if k != "Other") + (["Other"] if "Other" in n.index else [])

    fig, ax = plt.subplots(figsize=(11, 7.5))
    for i, k in enumerate(levels):
        m = g == k
        ax.scatter(sub.loc[m, pc_x] / SCALE, sub.loc[m, pc_y] / SCALE, label=f"{k} (n={n[k]:,})",
                   alpha=0.6, s=12, color="#b0b0b0" if k == "Other" else plt.cm.Set2.colors[i])
    style_axes(ax, pc_x, pc_y)
    leg = ax.legend(title=legend_title, fontsize=13, title_fontsize=15, markerscale=2.5,
                    loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=len(levels), frameon=True,
                    columnspacing=1.0, handletextpad=0.3)
    save_fig(fig, fname, extra=[leg])


scatter_categorical("PC1", "PC2", "meth_caller", "PacBio Methylation Callers", "pc1_pc2_methcaller")             # PC1-PC2: methylation caller
scatter_continuous("PC2", "PC3", "wbc_prop_neutrophil", "Neutrophil Proportions", "pc2_pc3_neutrophil", 0, 100)  # PC2-PC3: neutrophil proportion
scatter_continuous("PC2", "PC3", "wbc_prop_lymphocyte", "Lymphocyte Proportions", "pc2_pc3_lymphocyte", 0, 100)  # PC2-PC3: lymphocyte proportion (mirror of neutrophil)
scatter_categorical("PC5", "PC9", "ancestry_pred", "Predicted Ancestries", "pc5_pc9_ancestry")                   # PC5-PC9: predicted ancestry
scatter_continuous("PC3", "PC10", "coverage", "Coverage", "pc3_pc10_coverage")                                   # PC3-PC10: sequencing coverage
scatter_categorical("PC9", "PC10", "karyotype", "Genetically Determined Sex", "pc9_pc10_sex")                    # PC9-PC10: genetically determined sex
scatter_continuous("PC4", "PC7", "age", "Age", "pc4_pc7_age")                                                    # PC4-PC7: age
