## Epigenetic clock performance by sequencing coverage, PacBio vs ONT ##
# Samples on each platform are divided into equal-sized bins of mean coverage (10 bins for PacBio, 5 for ONT).
# Within each bin, Pearson r and mean absolute error (MAE) between predicted and chronological age are calculated for each clock and plotted at the bin's median coverage.
# Inputs: prediction files from PACBIO_EPIGENETIC_CLOCK_VALIDATIONS.py and ONT_EPIGENETIC_CLOCK_VALIDATIONS.py, and each platform's covariates
# Replace the file paths with your own

import pandas as pd
import matplotlib.pyplot as plt

PB_PRED = "clock_work/pb_epigenetic_age_predictions.csv"       # from PACBIO_EPIGENETIC_CLOCK_VALIDATIONS.py
ONT_PRED = "ont_clock_work/ont_epigenetic_age_predictions.csv" # from ONT_EPIGENETIC_CLOCK_VALIDATIONS.py
PB_COV = "covariates_final_PB-PCA.csv"                          # person_id, coverage
ONT_COV = "ONT_2029_covariates.tsv"                             # sample, coverage
OUTDIR = "plots"

clocks = {"Horvath 2013": "epi_age_horvath13", "Horvath 2018": "epi_age_horvath18",
          "Zhang": "epi_age_zhang", "AltumAge": "altumage"}

# predictions with mean coverage

pb = pd.read_csv(PB_PRED, dtype={"person_id": str}).merge(
     pd.read_csv(PB_COV, dtype={"person_id": str})[["person_id", "coverage"]], on="person_id")
on = pd.read_csv(ONT_PRED, dtype={"person_id": str}).merge(
     pd.read_csv(ONT_COV, sep="\t", dtype={"sample": str})[["sample", "coverage"]].rename(columns={"sample": "person_id"}), on="person_id")

# r and MAE within each coverage bin

rows = []
for plat, df, nb in [("PacBio", pb, 10), ("ONT", on, 5)]:
    df = df.assign(bin=pd.qcut(df.coverage, nb, labels=False, duplicates="drop"))
    for b, g in df.groupby("bin"):
        for c, col in clocks.items():
            p = g[col]
            rows.append({"platform": plat, "bin": b, "clock": c, "n": len(g), "cov_median": g.coverage.median(),
                         "r": p.corr(g.age), "MAE": (p - g.age).abs().mean()})
st = pd.DataFrame(rows)
st.to_csv(f"{OUTDIR}/clock_by_coverage_bins.csv", index=False)

# r (top row) and MAE (bottom row) against median bin coverage, one column per clock

col = {"PacBio": "#f0a05a", "ONT": "#2166ac"}
fig, axes = plt.subplots(2, 4, figsize=(17, 8), sharex=True)
for j, c in enumerate(clocks):
    for i, m in enumerate(["r", "MAE"]):
        ax = axes[i, j]
        for plat in ["PacBio", "ONT"]:
            s = st[(st.clock == c) & (st.platform == plat)].sort_values("cov_median")
            ax.plot(s.cov_median, s[m], "-o", color=col[plat], label=plat, ms=5)
            if i == 0:
                # number of samples in each bin
                for _, rw in s.iterrows():
                    ax.annotate(f"{rw.n}", (rw.cov_median, rw[m]), textcoords="offset points", xytext=(0, 6),
                                ha="center", fontsize=7, color=col[plat])
        ax.set_title(c if i == 0 else "", fontweight="bold"); ax.grid(alpha=0.3)
        if j == 0: ax.set_ylabel("Pearson r (predicted vs chronological ages)" if m == "r" else "MAE (in years)")
        if i == 1: ax.set_xlabel("Median coverage of bin (x)")
axes[0, 0].legend(frameon=False)
fig.suptitle("Clock performance by sequencing coverage", fontsize=13)
fig.tight_layout()
fig.savefig(f"{OUTDIR}/clock_by_coverage_bins.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# r per coverage bin, by platform and clock
print(st.pivot_table(index=["platform", "bin"], columns="clock", values="r").round(2))
