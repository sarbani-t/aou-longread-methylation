# %%
## Figure 5: cross-platform concordance in 835 individuals sequenced on both PacBio and ONT ##
# Step-I    - overlap: participants present in both the final PacBio and the QC'd ONT matrices
# Step-II   - PacBio non-imputed values (WDL): final PacBio CpGs for the overlapping participants, taken from the
#             merged (non-imputed) matrices, so that both platforms are compared without imputation
# Step-III  - per-sample and per-CpG concordance: Pearson r per person across shared CpGs; per CpG, means,
#             variances and Pearson r across people
# Step-IV   - mean-centered concordance: Pearson r per person after subtracting each CpG's mean on each platform
# Step-V    - coverage and sequencing center for each person on each platform (AoU long-read auxiliary file)
# Step-VI   - Fig. 5: per-person r, plain and mean-centered
# Step-VII  - Fig. 5: Bland-Altman of per-CpG mean methylation (ONT - PacBio)
# Step-VIII - Fig. 5: per-CpG r across people by decile of between-person variance
# Step-IX   - Fig. 5: per-person mean-centered r against each platform's mean coverage (LOWESS)
# Groups with 1-20 participants are labelled "n ≤ 20", following the All of Us Data and Statistics Dissemination Policy
# Replace YOUR_GOOGLE_PROJECT placeholders and bucket paths with your own

import os, gzip, subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from multiprocessing import Pool
from statsmodels.nonparametric.smoothers_lowess import lowess

GP = os.environ.get("GOOGLE_PROJECT") or os.environ["GOOGLE_CLOUD_PROJECT"]
so = {"requester_pays": True, "project": GP}

PB_FINAL = "gs://<your-bucket>/<pacbio-final-matrices>"       # chr<N>.mod_score.final_filtered_v2.matrix.tsv.gz
PB_MERGED = "gs://<your-bucket>/<pacbio-merged-matrices>"     # chr<N>.mod_score.merged.matrix.tsv.gz (non-imputed)
ONT_QC = "gs://<your-bucket>/<ont-before-imputation>"         # chr<N>.mod_score.qc_filtered.matrix.tsv.gz (non-imputed)
AUX = "gs://<AoU-CDR-v9-bucket>/v9/wgs/long_read/longreads.auxiliary_data.tsv"
CODE = "gs://<your-bucket>/<code>"
PB_835 = "gs://<your-bucket>/<pb-overlap-outputs>"            # Step-II outputs
GOUT = "gs://<your-bucket>/<concordance-outputs>"
LOC = os.path.expanduser("~/concordance"); os.makedirs(LOC, exist_ok=True)

sh = lambda c: subprocess.run(c, shell=True, capture_output=True, text=True, check=True).stdout

def save(fig, name):
    # saving at 300 dpi and copying to the output folder
    f = f"{LOC}/{name}.png"
    fig.savefig(f, dpi=300, bbox_inches="tight"); plt.close(fig)
    subprocess.run(["gsutil", "-u", GP, "cp", f, f"{GOUT}/"], check=True)


# %%
#########################################################################################
## Step-I: participants on both platforms ##
#########################################################################################

hdr = lambda p: {c.replace("_mod_score", "") for c in sh(f'gsutil -u {GP} cat "{p}" | zcat | head -1').strip().split("\t")[3:]}
pb_ids = hdr(f"{PB_FINAL}/chr21.mod_score.final_filtered_v2.matrix.tsv.gz")
ont_ids = hdr(f"{ONT_QC}/chr21.mod_score.qc_filtered.matrix.tsv.gz")
ids = [i for i in sorted(pb_ids & ont_ids, key=int) if i not in EXCLUDE]
print("participants on both platforms:", len(ids))

open(f"{LOC}/overlap_ids.txt", "w").write("\n".join(ids) + "\n")
subprocess.run(["gsutil", "-u", GP, "cp", f"{LOC}/overlap_ids.txt", f"{CODE}/overlap_ids.txt"], check=True)


# %%
#########################################################################################
## Step-II: PacBio non-imputed values at final CpGs for the overlapping participants (WDL) ##
#########################################################################################
# per chromosome: final CpG list from the final matrix; from the merged matrix, the overlapping participants'
# non-imputed values at those CpGs, plus the 90%-presence CpG list and per-sample missingness at retained CpGs

overlap_awk = r'''BEGIN { FS = OFS = "\t" }
FNR == 1 { f++ }
# file 1: final CpGs (chr, start, end)
f == 1 { keep[$1 "_" $2 "_" $3] = 1; nk++; next }
# file 2: overlapping participant IDs
f == 2 { want[$1] = 1; next }
# file 3 header: columns of the overlapping participants
f == 3 && FNR == 1 {
  n = NF - 3; hdr = "chr" OFS "start" OFS "end"
  for (i = 4; i <= NF; i++) { id = $i; sub(/_mod_score$/, "", id); sid[i] = id; if (id in want) { k++; col[k] = i; hdr = hdr OFS id } }
  c835 = "gzip -c > " out835; cret = "gzip -c > " outret
  print hdr | c835; next
}
# file 3 rows: 90%-presence CpGs and per-sample counts; overlapping participants' values at final CpGs
{
  tot++; na = 0
  for (i = 4; i <= NF; i++) if ($i == "NA") na++
  if (na / n <= 0.10) {
    ret++; print $1, $2, $3 | cret
    for (i = 4; i <= NF; i++) { T[i]++; if ($i != "NA") C[i]++ }
  }
  if (($1 "_" $2 "_" $3) in keep) {
    m++; line = $1 OFS $2 OFS $3
    for (j = 1; j <= k; j++) line = line OFS $(col[j])
    print line | c835
  }
}
END {
  close(c835); close(cret)
  for (i = 4; i <= n + 3; i++) print sid[i], C[i] + 0, T[i] + 0 > outmiss
  print pfx "," tot "," ret "," nk "," m "," k > outcount
}
'''

overlap_wdl = '''version 1.0

workflow pb_overlap_missingness {
  input {
    Array[String] chroms
    String final_dir          # final PacBio matrices
    String merged_dir         # merged (non-imputed) PacBio matrices
    File   ids                # overlapping participant IDs
    File   awk_script         # pb_overlap_missingness.awk
    String out_dir
    String project            # Google billing project
  }
  scatter (c in chroms) {
    call per_chrom {
      input:
        chrom = c,
        final_path  = final_dir  + "/" + c + ".mod_score.final_filtered_v2.matrix.tsv.gz",
        merged_path = merged_dir + "/" + c + ".mod_score.merged.matrix.tsv.gz",
        ids = ids, awk_script = awk_script, out_dir = out_dir, project = project
    }
  }
  call gather { input: counts = per_chrom.counts, out_dir = out_dir, project = project }
  output { File summary = gather.summary }
}

# one chromosome: final CpG list, then the awk pass over the merged matrix
task per_chrom {
  input {
    String chrom
    String final_path
    String merged_path
    File   ids
    File   awk_script
    String out_dir
    String project
  }
  command {
    set -euo pipefail
    gsutil -u ${project} cat "${final_path}" | zcat | tail -n +2 | cut -f1-3 > final.txt
    gzip -c final.txt > ${chrom}_final_qc_cpgs.tsv.gz
    gsutil -u ${project} cat "${merged_path}" | zcat | awk \\
      -v out835=${chrom}_835_unimputed.tsv.gz -v outret=${chrom}_retained90_cpgs.tsv.gz \\
      -v outmiss=${chrom}_sample_missing_retained.tsv -v outcount=${chrom}_counts.txt -v pfx=${chrom} \\
      -f ${awk_script} final.txt ${ids} -
    gsutil -u ${project} cp ${chrom}_final_qc_cpgs.tsv.gz ${chrom}_retained90_cpgs.tsv.gz ${chrom}_835_unimputed.tsv.gz ${chrom}_sample_missing_retained.tsv ${chrom}_counts.txt "${out_dir}/"
  }
  output { File counts = "${chrom}_counts.txt" }
  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 8
    memory: "32 GB"
    disks: "local-disk 300 HDD"
    preemptible: 0
    maxRetries: 1
  }
}

# per-chromosome counts in one table
task gather {
  input {
    Array[File] counts
    String out_dir
    String project
  }
  command {
    set -euo pipefail
    echo "chrom,total_cpgs,retained90,final_listed,final_found,n835_cols" > summary.csv
    cat ${sep=" " counts} >> summary.csv
    gsutil -u ${project} cp summary.csv "${out_dir}/summary.csv"
  }
  output { File summary = "summary.csv" }
  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 2
    memory: "8 GB"
    disks: "local-disk 50 HDD"
    preemptible: 0
  }
}
'''

for name, text in [("pb_overlap_missingness.awk", overlap_awk), ("pb_overlap_missingness.wdl", overlap_wdl)]:
    open(f"{LOC}/{name}", "w").write(text)
    subprocess.run(["gsutil", "-u", GP, "cp", f"{LOC}/{name}", f"{CODE}/{name}"], check=True)
# submit pb_overlap_missingness.wdl through the Workbench workflow app with out_dir = PB_835

# check: final_listed should equal final_found on every chromosome
s = pd.read_csv(f"{PB_835}/summary.csv", storage_options=so)
print(s[["total_cpgs", "retained90", "final_listed", "final_found"]].sum())


# %%
#########################################################################################
## Step-III: per-sample and per-CpG concordance ##
#########################################################################################

PB = PB_835 + "/chr{}_835_unimputed.tsv.gz"
ONT = ONT_QC + "/chr{}.mod_score.qc_filtered.matrix.tsv.gz"
ORDER = [1, 2, 3, 4, 5, 6, 7, 11, 10, 12, 8, 9, 17, 16, 19, 13, 14, 15, 20, 18, 22, 21]   # larger chromosomes first
CHUNK = 100_000
CPG = ["chr", "start", "end", "n_pairs", "pb_mean", "ont_mean", "pb_var", "ont_var", "r"]
SUM = ["n", "sum_pb", "sum_ont", "sum_pb2", "sum_ont2", "sum_pb_ont", "sum_absdiff"]

def read_matrix(path):
    # CpG start positions, values (float32) and column order matching ids
    header = sh(f'gsutil -u {GP} cat "{path}" | zcat | head -1').rstrip("\n").split("\t")
    col = {h.replace("_mod_score", ""): h for h in header[3:]}
    miss = [i for i in ids if i not in col]
    if miss: raise ValueError(f"{path}: {len(miss)} participants missing")
    keep = [col[i] for i in ids]
    p = subprocess.Popen(f'gsutil -u {GP} cat "{path}" | zcat', shell=True, stdout=subprocess.PIPE)
    df = pd.read_csv(p.stdout, sep="\t", usecols=["start"] + keep, dtype={"start": np.int64, **{k: np.float32 for k in keep}})
    p.wait()
    start = df.pop("start").to_numpy()
    if len(np.unique(start)) != len(start): raise ValueError(f"{path}: duplicate positions")
    order = [list(df.columns).index(k) for k in keep]
    return start, df.to_numpy(np.float32), np.array(order)

def run_plain(c):
    # per CpG: means, variances and r across people (r needs >= 3 pairs); per person: running sums across CpGs
    ps, pv, pi = read_matrix(PB.format(c))
    os_, ov, oi = read_matrix(ONT.format(c))
    com, ip, io = np.intersect1d(ps, os_, assume_unique=True, return_indices=True)
    S = np.zeros((7, len(ids)))
    with gzip.open(f"{LOC}/chr{c}_cpg_concordance.tsv.gz", "wt", compresslevel=4) as fh:
        for s in range(0, len(com), CHUNK):
            x = pv[ip[s:s+CHUNK]][:, pi].astype(np.float64); y = ov[io[s:s+CHUNK]][:, oi].astype(np.float64)
            m = ~(np.isnan(x) | np.isnan(y)); x[~m] = 0; y[~m] = 0
            n = m.sum(1); sx, sy = x.sum(1), y.sum(1); sxx, syy, sxy = (x*x).sum(1), (y*y).sum(1), (x*y).sum(1)
            with np.errstate(all="ignore"):
                den = np.sqrt((n*sxx - sx*sx) * (n*syy - sy*sy))
                r = np.where((n >= 3) & (den > 0), (n*sxy - sx*sy) / den, np.nan)
                out = pd.DataFrame({"chr": f"chr{c}", "start": com[s:s+CHUNK], "end": com[s:s+CHUNK] + 1, "n_pairs": n,
                                    "pb_mean": sx/n, "ont_mean": sy/n, "pb_var": (sxx - sx*sx/n)/(n-1), "ont_var": (syy - sy*sy/n)/(n-1), "r": r})
            out.to_csv(fh, sep="\t", header=False, index=False, float_format="%.6g")
            S += np.vstack([m.sum(0), x.sum(0), y.sum(0), (x*x).sum(0), (y*y).sum(0), (x*y).sum(0), np.abs(x - y).sum(0)])
    pd.DataFrame(S.T, columns=SUM).assign(sample=ids)[["sample"] + SUM].to_csv(f"{LOC}/chr{c}_sample_sums.tsv", sep="\t", index=False)
    open(f"{LOC}/chr{c}_counts.txt", "w").write(f"chr{c}\t{len(ps)}\t{len(os_)}\t{len(com)}\n")
    return f"chr{c}: shared {len(com):,}"

with Pool(2, maxtasksperchild=1) as pool:
    for msg in pool.imap_unordered(run_plain, ORDER): print(msg, flush=True)

# per-person r across all shared CpGs, summed over chromosomes
tot = sum(pd.read_csv(f"{LOC}/chr{c}_sample_sums.tsv", sep="\t", dtype={"sample": str}).set_index("sample")[SUM] for c in range(1, 23))
n = tot.n
r = (n*tot.sum_pb_ont - tot.sum_pb*tot.sum_ont) / np.sqrt((n*tot.sum_pb2 - tot.sum_pb**2) * (n*tot.sum_ont2 - tot.sum_ont**2))
per_sample = pd.DataFrame({"sample": tot.index, "n_cpgs": n.values, "r": r.values, "mean_abs_diff": (tot.sum_absdiff/n).values})

# genome-wide per-CpG table
with gzip.open(f"{LOC}/_header.tsv.gz", "wt") as fh: fh.write("\t".join(CPG) + "\n")
sh(f'cat "{LOC}/_header.tsv.gz" ' + " ".join(f'"{LOC}/chr{c}_cpg_concordance.tsv.gz"' for c in range(1, 23)) + f' > "{LOC}/cpg_concordance_genomewide.tsv.gz"')


# %%
#########################################################################################
## Step-IV: mean-centered per-sample concordance ##
#########################################################################################

MINPAIRS = 10       # CpGs with fewer valid pairs are skipped (unstable CpG mean)
COLS = ["n", "sx", "sy", "sxx", "syy", "sxy"]


def run_centered(c):
    pb_pos, pb_val, pb_ord = read_matrix(PB.format(c))
    on_pos, on_val, on_ord = read_matrix(ONT.format(c))
    shared, pb_i, on_i = np.intersect1d(pb_pos, on_pos, assume_unique=True, return_indices=True)
    sums = np.zeros((6, len(ids)))
    for s in range(0, len(shared), CHUNK):
        x = pb_val[pb_i[s:s+CHUNK]][:, pb_ord].astype(np.float64)   # rows = CpGs, columns = people
        y = on_val[on_i[s:s+CHUNK]][:, on_ord].astype(np.float64)
        valid = ~np.isnan(x) & ~np.isnan(y)
        ok = valid.sum(1) >= MINPAIRS
        x, y, valid = x[ok], y[ok], valid[ok]
        # centering each CpG on its own mean over valid pairs, separately for each platform
        nn = valid.sum(1, keepdims=True)
        xc = np.where(valid, x - np.where(valid, x, 0).sum(1, keepdims=True) / nn, 0.0)
        yc = np.where(valid, y - np.where(valid, y, 0).sum(1, keepdims=True) / nn, 0.0)
        sums += [valid.sum(0), xc.sum(0), yc.sum(0), (xc*xc).sum(0), (yc*yc).sum(0), (xc*yc).sum(0)]
    pd.DataFrame(sums.T, columns=COLS, index=ids).to_csv(f"{LOC}/chr{c}_centered_sums.tsv", sep="\t", index_label="sample")
    return f"chr{c} centered done"


with Pool(2, maxtasksperchild=1) as pool:
    for msg in pool.imap_unordered(run_centered, ORDER): print(msg, flush=True)

t = sum(pd.read_csv(f"{LOC}/chr{c}_centered_sums.tsv", sep="\t", index_col="sample", dtype={"sample": str}) for c in range(1, 23))
per_sample = per_sample.set_index("sample")
per_sample["r_centered"] = (t.n*t.sxy - t.sx*t.sy) / np.sqrt((t.n*t.sxx - t.sx**2) * (t.n*t.syy - t.sy**2))
per_sample = per_sample.reset_index()
per_sample.to_csv(f"{LOC}/per_sample_concordance.tsv", sep="\t", index=False)


# %%
#########################################################################################
## Step-V: coverage and sequencing center per platform ##
#########################################################################################

aux = pd.read_csv(AUX, sep="\t", dtype=str, usecols=["participant", "platform", "coverage", "center"], storage_options=so)
aux["coverage"] = pd.to_numeric(aux.coverage, errors="coerce")
best = lambda d: d.sort_values("coverage", ascending=False).drop_duplicates("participant")   # highest-coverage row per participant
pb_aux = best(aux[aux.platform.isin(["revio", "sequel2e"])]).rename(
    columns={"participant": "sample", "coverage": "pb_cov", "center": "pb_center"})[["sample", "pb_cov", "pb_center"]]
ont_aux = best(aux[aux.platform.str.startswith("ont")]).rename(
    columns={"participant": "sample", "coverage": "ont_cov", "center": "ont_center"})[["sample", "ont_cov", "ont_center"]]
d = per_sample.merge(pb_aux, on="sample", how="left").merge(ont_aux, on="sample", how="left")


# %%
#########################################################################################
## Step-VI: Fig. 5, per-person r (plain and mean-centered) ##
#########################################################################################

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, col, color, title in [(axes[0], "r", "#6a8caf", "Plain r"), (axes[1], "r_centered", "#d6604d", "Mean-centered r")]:
    med = d[col].median()
    ax.hist(d[col], bins=50, color=color, alpha=0.85)
    ax.axvline(med, color="black", ls="--", lw=1)
    ax.text(0.97, 0.95, f"median = {med:.2f}\nn = {len(d)}", transform=ax.transAxes, ha="right", va="top", fontsize=10)
    ax.set_title(title); ax.set_xlabel("Per-individual correlation (r), PacBio vs ONT"); ax.set_ylabel("Number of individuals")
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")
plt.tight_layout()
save(fig, "fig5_per_sample_concordance_plain_vs_centered")


# %%
#########################################################################################
## Step-VII: Fig. 5, Bland-Altman of per-CpG mean methylation ##
#########################################################################################

cg = pd.read_csv(f"{LOC}/cpg_concordance_genomewide.tsv.gz", sep="\t", usecols=["pb_mean", "ont_mean"], dtype=np.float32)
mean_m = (cg.pb_mean.to_numpy() + cg.ont_mean.to_numpy()) / 2
diff = cg.ont_mean.to_numpy() - cg.pb_mean.to_numpy()

# bias = mean difference; limits of agreement = bias ± 1.96 SD of the differences

bias = float(np.mean(diff)); sd = float(np.std(diff, ddof=1))
lower, upper = bias - 1.96 * sd, bias + 1.96 * sd

H, xe, ye = np.histogram2d(mean_m, diff, bins=[250, 250], range=[[0, 100], [-100, 100]])
fig, ax = plt.subplots(figsize=(8, 5.5))
mesh = ax.pcolormesh(xe, ye, H.T, norm=LogNorm(vmin=1, vmax=max(2, H.max())), cmap="viridis", shading="auto")
fig.colorbar(mesh, ax=ax, label="Number of CpGs (log scale)")
ax.axhline(0, color="gray", ls=":", lw=1)
ax.axhline(bias, color="red", lw=1.7, label=f"Mean bias = {bias:+.2f} pp")
ax.axhline(upper, color="black", ls="--", lw=1.3, label=f"Upper LoA = {upper:+.2f} pp")
ax.axhline(lower, color="black", ls="--", lw=1.3, label=f"Lower LoA = {lower:+.2f} pp")
ax.set_xlabel("Mean Methylation of PacBio and ONT (%)", fontsize=12); ax.set_ylabel("ONT − PacBio (percentage points)", fontsize=12)
ax.set_title("Bland–Altman: Per-CpG Platform Agreement", fontsize=13)
ax.legend(frameon=False, fontsize=9, loc="lower left"); ax.spines[["top", "right"]].set_visible(False)
plt.tight_layout()
save(fig, "fig5_bland_altman")


# %%
#########################################################################################
## Step-VIII: Fig. 5, per-CpG r by decile of between-person variance ##
#########################################################################################

cg = pd.read_csv(f"{LOC}/cpg_concordance_genomewide.tsv.gz", sep="\t", usecols=["n_pairs", "pb_var", "ont_var", "r"], dtype="float32")
cg = cg[(cg.n_pairs >= 100) & cg.r.notna()].copy()                  # CpGs with at least 100 valid pairs
cg["var"] = (cg.pb_var + cg.ont_var) / 2                            # between-person variance, averaged over platforms
cg["decile"] = pd.qcut(cg["var"], 10, labels=False) + 1
dec = cg.groupby("decile").agg(median_var=("var", "median"), q25=("r", lambda s: s.quantile(.25)),
                               median_r=("r", "median"), q75=("r", lambda s: s.quantile(.75)), n=("r", "size"))
dec.to_csv(f"{LOC}/fig5_per_cpg_concordance_by_variance_deciles.csv")

fig, ax = plt.subplots(figsize=(6, 4.8))
ax.fill_between(dec.index, dec.q25, dec.q75, color="#2166ac", alpha=0.2)
ax.plot(dec.index, dec.median_r, "-o", color="#2166ac")
ax.set_xticks(dec.index); ax.set_xlabel("Between-person variance decile (1 = least variable)"); ax.set_ylabel("Per-CpG r (median, IQR)")
for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")
plt.tight_layout()
save(fig, "fig5_per_cpg_concordance_by_variance")


# %%
#########################################################################################
## Step-IX: Fig. 5, mean-centered r vs mean coverage on each platform ##
#########################################################################################

col = {"BCM": "#1f77b4", "BI": "#ff7f0e", "HA": "#2ca02c", "JHU": "#9467bd", "UW": "#d62728"}
lab = lambda c, n: f"{c} (n{' ≤ 20' if n <= 20 else f'={n:,}'})"

fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
for ax, x, cen, xl in [(axes[0], "pb_cov", "pb_center", "PacBio mean coverage (×)"), (axes[1], "ont_cov", "ont_center", "ONT mean coverage (×)")]:
    for c, g in d.groupby(cen):
        ax.scatter(g[x], g.r_centered, s=10, alpha=0.5, color=col.get(c, "#888"), label=lab(c, len(g)))
    # LOWESS over all participants, drawn up to the 99th percentile of coverage
    f = lowess(d.r_centered, d[x], frac=0.5); f = f[f[:, 0] <= d[x].quantile(0.99)]
    ax.plot(f[:, 0], f[:, 1], color="black", lw=2, label="LOWESS (all)")
    ax.set_xlabel(xl); ax.legend(frameon=False, fontsize=9, title="Sequencing center", title_fontsize=9)
    for sp in ax.spines.values(): sp.set_visible(True); sp.set_color("black")
axes[0].set_ylabel("Per-person mean-centered r (PacBio vs ONT)")
plt.tight_layout()
save(fig, "fig5_centered_r_vs_platform_coverage")
