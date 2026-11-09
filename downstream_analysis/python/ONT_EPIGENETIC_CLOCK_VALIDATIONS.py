## Epigenetic age from ONT methylation using array-trained clocks (pyaging) ##
# Clocks: Horvath 2013 pan-tissue, Horvath 2018 skin & blood, Zhang 2019 elastic net blood clock, AltumAge
# Analyses include all ONT samples with recorded age:
# Step I   - extraction: pulling clock CpGs (CLOCK_CPGS_IDS.txt from PACBIO_EPIGENETIC_CLOCK_VALIDATIONS.py Step I) from the imputed ONT matrices
# Step II  - combining: joining chromosomes and keeping samples with recorded age
# Step III - clock inputs: mapping matched CpGs to array probe IDs and rescaling methylation from 0-100 to 0-1
# Step IV  - prediction: running each clock in pyaging (clock CpGs absent from the data are filled by pyaging, and each clock's own preprocessing and postprocessing are applied)
# Step V   - performance: Pearson r and mean absolute error (MAE) between predicted and chronological age
# Step VI  - plots (ggplot2): predicted vs chronological age for each clock
# Replace the bucket paths with your own

import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
import pyaging as pya

IMP_DIR = "gs://<your-bucket>/<ont-after-imputation>"       # chr<N>.mod_score.imputed.matrix.tsv.gz from ONT_QC-PIPELINE.py
AGE_FILE = "ont_covs_all.tsv"                               # person_id, age, ancestry_pred
CLOCK_IDS = "clock_work/CLOCK_CPGS_IDS.txt"                  # clock CpG IDs (chr_start_end) from PACBIO_EPIGENETIC_CLOCK_VALIDATIONS.py
WORK = "ont_clock_work"                                     # local folder for intermediate files
OUTDIR = "plots"                                            # local folder for figures
os.makedirs(WORK, exist_ok=True)
os.makedirs(OUTDIR, exist_ok=True)

# clock name in pyaging -> (GRCh38 coefficient file, CpG ID column, output column, plot file name, plot title, colour)
CLOCKS = {
    "horvath2013":  ("horvath_hg38.csv",   "CpG_id_ewas", "epi_age_horvath13", "horvath13", "Horvath 2013 Pan-Tissue Based Clock",   "#2166ac"),
    "skinandblood": ("skinblood_hg38.csv", "CpG_id",      "epi_age_horvath18", "horvath18", "Horvath 2018 Skin & Blood Based Clock", "#2ca25f"),
    "zhangen":      ("zhang_hg38.csv",     "CpG_id_ewas", "epi_age_zhang",     "zhang",     "Zhang Blood-Based Clock",               "#d6604d"),
    "altumage":     ("altum_hg38.csv",     "CpG_id",      "altumage",          "altumage",  "AltumAge Deep Learning Clock",          "#7b68b5"),
}
chroms = [f"chr{i}" for i in range(1, 23)]

#########################################################################################
## Step I: extracting clock CpGs from each chromosome's imputed matrix ##
#########################################################################################

def extract_chrom(ch):
    # keeping the header and rows whose chr_start_end ID is a clock CpG
    cmd = (
        f'gsutil cat "{IMP_DIR}/{ch}.mod_score.imputed.matrix.tsv.gz" | zcat | '
        f"awk -F'\\t' 'NR==FNR{{ids[$1]=1;next}} FNR==1{{print;next}} (($1\"_\"$2\"_\"$3) in ids)' "
        f'"{CLOCK_IDS}" - > "{WORK}/{ch}_ONT_clock.tsv"'
    )
    subprocess.run(cmd, shell=True, check=True)

with ThreadPoolExecutor(max_workers=4) as ex:
    list(ex.map(extract_chrom, chroms))

#########################################################################################
## Step II: combining chromosomes and keeping samples with recorded age ##
#########################################################################################

dt = pd.concat([pd.read_csv(f"{WORK}/{ch}_ONT_clock.tsv", sep="\t") for ch in chroms], ignore_index=True)
dt["CpG_id"] = dt["chr"] + "_" + dt["start"].astype(str) + "_" + dt["end"].astype(str)

cov = pd.read_csv(AGE_FILE, sep="\t", dtype={"person_id": str})
cov = cov[cov["age"].notna()]
sample_cols = [s for s in cov["person_id"] if s in dt.columns]
dt = dt[["CpG_id"] + sample_cols]
print("ONT samples with recorded age:", len(sample_cols))

#########################################################################################
## Step III: clock inputs (samples x array probe IDs, methylation 0-1) ##
#########################################################################################

def clock_input(clock_file, id_col):
    clk = pd.read_csv(clock_file)
    # probe ID column = the text column whose values are mostly array probe names (cg...)
    probe_col = next(c for c in clk.columns
                     if clk[c].dtype == object and clk[c].astype(str).str.startswith("cg").mean() > 0.9)
    mapping = clk[[id_col, probe_col]].rename(columns={id_col: "CpG_id", probe_col: "probe"}).drop_duplicates()
    m = dt.merge(mapping, on="CpG_id")
    X = m.set_index("probe")[sample_cols].T / 100
    X.index.name = "sample_id"
    return X, clk[probe_col].nunique()

#########################################################################################
## Step IV: pyaging predictions ##
#########################################################################################

results = pd.DataFrame({"person_id": sample_cols})
labels = []

for clock, (clock_file, id_col, out_col, name, title, color) in CLOCKS.items():
    X, n_total = clock_input(clock_file, id_col)
    adata = pya.pp.df_to_adata(X, imputer_strategy="mean")
    pya.pred.predict_age(adata, [clock])

    n_detected = n_total - len(adata.uns[f"{clock}_missing_features"])
    pred = adata.obs[[clock]].reset_index()
    pred.columns = ["person_id", out_col]
    pred["person_id"] = pred["person_id"].astype(str)
    results = results.merge(pred, on="person_id")
    labels.append({"var": out_col, "name": name, "title": title,
                   "subtitle": f"Detected={n_detected}/{n_total} CpGs", "color": color})

#########################################################################################
## Step V: performance ##
#########################################################################################

results = results.merge(cov[["person_id", "age", "ancestry_pred"]], on="person_id")
for lab in labels:
    v = lab["var"]
    r = results[v].corr(results["age"])
    mae = (results[v] - results["age"]).abs().mean()
    dev = (results[v] - results["age"]).mean()
    print(f"{lab['title']}: r = {r:.3f}, MAE = {mae:.1f} years, mean deviation = {dev:+.1f} years")

results.to_csv(f"{WORK}/ont_epigenetic_age_predictions.csv", index=False)
pd.DataFrame(labels).to_csv(f"{WORK}/clock_labels.csv", index=False)

#########################################################################################
## Step VI: plots ##
#########################################################################################

r_code = r"""
library(data.table); library(ggplot2)
res <- fread("__PRED__"); lab <- fread("__LABELS__"); outdir <- "__OUT__"

# predicted vs chronological age (red dashed = identity line, black = linear fit)
make_panel <- function(yvar, title, subtitle, color) {
  r <- round(cor(res[[yvar]], res$age), 3); mae <- round(mean(abs(res[[yvar]] - res$age)), 1)
  ggplot(res, aes(x = age, y = .data[[yvar]])) +
    geom_point(alpha = 0.25, size = 0.8, color = color) +
    geom_abline(slope = 1, intercept = 0, color = "red", linetype = "dashed", linewidth = 0.8) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.8) +
    annotate("text", x = min(res$age), y = max(res[[yvar]]) * 0.95,
             label = paste0("r = ", r, "\nMAE = ", mae, " years"), hjust = 0, size = 4) +
    labs(title = title, subtitle = subtitle,
         x = "Chronological Ages (in years)", y = "Predicted Epigenetic Ages (in years)") +
    theme_classic(base_size = 12)
}
for (i in seq_len(nrow(lab))) {
  ggsave(file.path(outdir, paste0("ONT_", lab$name[i], "_predicted_vs_chronological_age.png")),
         make_panel(lab$var[i], lab$title[i], lab$subtitle[i], lab$color[i]), width = 6, height = 5.5, dpi = 300)
}
"""
r_code = (r_code.replace("__PRED__", f"{WORK}/ont_epigenetic_age_predictions.csv")
                .replace("__LABELS__", f"{WORK}/clock_labels.csv")
                .replace("__OUT__", OUTDIR))
subprocess.run(["Rscript", "-e", r_code], check=True)
