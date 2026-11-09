# %%
## Sensitivity analysis: comparison with AoU haplotype-resolved PacBio methylation files ##
# Step-I    - sample selection: 100 participants (seed 42) with our BED file, an AoU folder and a column in our final matrices
# Step-II   - sample characteristics of the 100 participants (Additional file)
# Step-III  - bash scripts used below
# Step-IV   - AoU aggregation: hap1 + hap2 -> one estimate per CpG (summed coverage, coverage-weighted mean methylation)
# Step-V    - matrices: per-chromosome methylation and coverage matrices for each set, built the same way
# Step-VI   - QC: 90% presence, dark regions and SNP-CpG removal applied to both sets; CpGs left after each filter
# Step-VII  - agreement at shared CpGs (non-imputed): per-CpG mean methylation, per-sample r, per-CpG r
# Step-VIII - plots: per-sample r coloured by coverage, per-CpG mean methylation, per-CpG r by SD decile
# Replace the bucket paths with your own

import os, time, shutil, subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor, as_completed

bp = os.environ["GOOGLE_CLOUD_PROJECT"]
so = {"requester_pays": True, "project": bp}

OUT = "gs://<your-bucket>/<sensitivity>"                                  # all outputs
LR = "gs://<AoU-CDR-v9-bucket>/v9/wgs/long_read"                          # AoU long-read folder
AOU = f"{LR}/methylation"                                                 # AoU haplotype-resolved BED files
OUR_BEDS = "gs://<your-bucket>/<pacbio-bed-files>"                        # our per-sample combined BEDs (pb-CpG-tools v2.3.2)
FIN = "gs://<your-bucket>/<pacbio-final-matrices>/chr21.mod_score.final_filtered_v2.matrix.tsv.gz"
AF = "gs://<your-bucket>/<afreq>"                                         # chr<N>.afreq allele frequency files
DARK = "gs://<your-bucket>/<dark-regions>/PacBio.PacBio.All1KG.HG38_v107_no_alt.dark-merged.bed"
PB_SCRIPTS = "pacbio/scripts"                                             # PAD_CPG.awk, PARSE_VARIANTS.awk

H = os.path.expanduser("~/sens"); os.makedirs(H, exist_ok=True)
CHR = [f"chr{i}" for i in range(1, 23)]
PB = ["revio", "sequel2e", "sequel2"]
MAF, WIN = 0.01, 5                                                        # same as the main SNP-CpG filter

sh = lambda c: subprocess.run(c, shell=True, capture_output=True, text=True).stdout
log = lambda m: print(time.strftime("%H:%M:%S"), m, flush=True)

def bash(cmd):
    p = subprocess.run(["bash", "-c", "set -eo pipefail; " + cmd], capture_output=True, text=True)
    if p.returncode: raise RuntimeError(p.stderr.strip()[-400:])
    return p.stdout

nrow = lambda f: int(bash(f"wc -l < {f}").strip())


# %%
#########################################################################################
## Step-I: sample selection ##
#########################################################################################

aou_ids = set(pd.Series(sh(f'gcloud storage ls --billing-project={bp} "{AOU}/"').split()).str.rstrip("/").str.split("/").str[-1])
v = pd.Series(sh(f'gcloud storage ls --billing-project={bp} "{OUR_BEDS}/**"').split())
v = v[v.str.endswith("combined.bed")]
final_ids = {x.replace("_mod_score", "") for x in sh(f'gcloud storage cat --billing-project={bp} "{FIN}" | zcat | head -1').strip().split("\t")[3:]}

# participants with our BED, an AoU folder and a column in our final matrices; 100 chosen at random

pool = pd.DataFrame({"research_id": v.str.extract(r"/(\d+)\.GRCh38")[0], "v_bed": v}).dropna()
pool = pool[pool.research_id.isin(aou_ids & final_ids)].sort_values("research_id")
s = pool.sample(100, random_state=42).reset_index(drop=True)
s["aou_hap1"] = AOU + "/" + s.research_id + "/" + s.research_id + ".hap1.bed.gz"
s["aou_hap2"] = AOU + "/" + s.research_id + "/" + s.research_id + ".hap2.bed.gz"
s.to_csv(f"{H}/sens_100_samples.csv", index=False)
sh(f'gcloud storage cp --billing-project={bp} {H}/sens_100_samples.csv "{OUT}/inputs/sens_100_samples.csv"')
ids = list(s.research_id)       # column order of every matrix, same in both sets


# %%
#########################################################################################
## Step-II: sample characteristics (Additional file) ##
#########################################################################################

aux = pd.read_csv(f"{LR}/longreads.auxiliary_data.tsv", sep="\t", dtype={"participant": str}, storage_options=so)
a = aux[aux.platform.isin(PB)].drop(columns="Unnamed: 0", errors="ignore").drop_duplicates("participant")
t = s[["research_id"]].merge(a, left_on="research_id", right_on="participant", how="left")

num = ["coverage", "read-length median", "Read error rate (HG38)"]
cat = ["center", "platform", "PacBio methylation caller", "coverage-based inferred sex karyotype"]
summary = pd.concat([t[num].describe().round(2).T.assign(type="numeric")] +
                    [t[c].value_counts(dropna=False).rename_axis("level").reset_index().assign(variable=c, type="categorical") for c in cat])
summary.to_csv(f"{H}/sens_100_summary.csv")
sh(f'gcloud storage cp --billing-project={bp} {H}/sens_100_summary.csv "{OUT}/outputs/samples/"')


# %%
#########################################################################################
## Step-III: bash scripts ##
#########################################################################################

# AoU hap1 + hap2 -> one BED per sample: chr, start, end, mod_score, cov
# cov = cov1 + cov2; mod = (mod1*cov1 + mod2*cov2) / (cov1 + cov2); CpGs on one haplotype only are kept as they are

agg_aou_sh = r'''#!/bin/bash
set -eo pipefail
id=$1; h1=$2; h2=$3; gout=$4; bp=$5
d=~/sens/tmp_agg/$id; rm -rf $d; mkdir -p $d
for c in $(seq 1 22); do : > $d/chr$c.hap1; : > $d/chr$c.hap2; done

# splitting each haplotype file by autosome, keeping start, mod_score and cov

for h in hap1 hap2; do
  f=$([ $h = hap1 ] && echo $h1 || echo $h2)
  gcloud storage cat --billing-project=$bp "$f" | zcat | \
    awk -F'\t' -v OFS='\t' -v d=$d -v h=$h '!/^#/ && $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {print $2,$4,$6 > d"/"$1"."h}'
done

# merging the two haplotypes by position

for c in $(seq 1 22); do
  LC_ALL=C sort -m -k1,1n $d/chr$c.hap1 $d/chr$c.hap2 | \
    awk -F'\t' -v c=chr$c '
      $1!=p && NR>1 {printf "%s\t%d\t%d\t%.1f\t%d\n", c, p, p+1, w/n, n}
      $1!=p {p=$1; w=0; n=0}
      {w+=$2*$3; n+=$3}
      END {if (NR) printf "%s\t%d\t%d\t%.1f\t%d\n", c, p, p+1, w/n, n}'
  rm $d/chr$c.hap1 $d/chr$c.hap2
done | gzip > $d/$id.aou_agg.bed.gz

gcloud storage cp -q --billing-project=$bp $d/$id.aou_agg.bed.gz "$gout/"
rm -rf $d
'''

# one BED -> per-chromosome files: start, sample index, mod_score, cov (cc = coverage column)

SPLIT_awk = r'''BEGIN { FS = OFS = "\t" }
/^#/ { next }
$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ { print $2, i, $4, $cc > (d "/" $1 ".tsv") }
'''

# position-sorted stream (start, idx, mod, cov) -> one row per CpG in both matrices, NA where a sample has no call

MERGE_MATRIX_awk = r'''BEGIN {
  FS = OFS = "\t"
  mcmd = "gzip > " mo; ccmd = "gzip > " co
  getline h < hf; print h | mcmd; print h | ccmd
}
function flush(   j, rm, rc) {
  rm = c "\t" p "\t" sprintf("%d", p + 1); rc = rm
  for (j = 0; j < n; j++) {
    rm = rm "\t" ((j in m) ? m[j] : "NA")
    rc = rc "\t" ((j in v) ? v[j] : "NA")
  }
  print rm | mcmd; print rc | ccmd
  rows++; delete m; delete v
}
NR > 1 && $1 != p { flush() }
{ p = $1; m[$2] = $3; v[$2] = $4 }
END { if (NR) flush(); print rows + 0 > rf; close(mcmd); close(ccmd) }
'''

# 90% presence: dropping CpGs missing in more than 10% of samples (header written to hf)

MISS_awk = r'''BEGIN { FS = OFS = "\t" }
NR == 1 { print > hf; next }
{
  na = 0
  for (i = 4; i <= NF; i++) if ($i == "NA") na++
  if (na / (NF - 3) <= 0.10) print
}
'''

# keeping the header and coverage rows whose start is in the QC'd CpG list

KEEP_ROWS_awk = r'''BEGIN { FS = OFS = "\t" }
NR == FNR { k[$2] = 1; next }
FNR == 1 || ($2 in k)
'''

for name, text in [("AGG_AOU.sh", AGG_AOU_sh), ("SPLIT.awk", SPLIT_awk), ("MERGE_MATRIX.awk", MERGE_MATRIX_awk),
                   ("MISS.awk", MISS_awk), ("KEEP_ROWS.awk", KEEP_ROWS_awk)]:
    open(f"{H}/{name}", "w").write(text)


# %%
#########################################################################################
## Step-IV: aggregating AoU haplotypes ##
#########################################################################################

def run_agg(r):
    p = subprocess.run(["bash", f"{H}/agg_aou.sh", r.research_id, r.aou_hap1, r.aou_hap2, f"{OUT}/outputs/aou_agg", bp],
                       capture_output=True, text=True)
    return f"{r.research_id}\t{'OK' if p.returncode == 0 else 'FAIL ' + p.stderr.strip()[-300:]}"

with ThreadPoolExecutor(10) as ex:
    for f in as_completed([ex.submit(run_agg, r) for r in s.itertuples()]): log(f.result())


# %%
#########################################################################################
## Step-V: per-chromosome matrices for each set ##
#########################################################################################

W = f"{H}/merge"
# set -> (BED paths in ids order, coverage column); mod_score is column 4 in both

SETS = {"ours": (list(s.v_bed), 6),
        "aou": ([f"{OUT}/outputs/aou_agg/{i}.aou_agg.bed.gz" for i in ids], 5)}

def split(k, i, rid, path, cc):
    # reading one BED once and writing 22 position-sorted pieces tagged with its column index
  
    d = f"{W}/{k}/{rid}"; os.makedirs(d, exist_ok=True)
    for c in CHR: open(f"{d}/{c}.tsv", "w").close()
    rd = "| zcat " if path.endswith(".gz") else ""
    bash(f'gcloud storage cat --billing-project={bp} "{path}" {rd}| awk -v i={i} -v cc={cc} -v d={d} -f {H}/SPLIT.awk')
    bash(f"for c in {' '.join(CHR)}; do LC_ALL=C sort -k1,1n -S 500M -o {d}/$c.tsv {d}/$c.tsv; done")

def merge(k, c):
    # merging the 100 pieces of one chromosome into the methylation and coverage matrices
  
    files = [f"{W}/{k}/{rid}/{c}.tsv" for rid in ids]
    o = f"{W}/out_{k}"; os.makedirs(o, exist_ok=True)
    hf, rf = f"{o}/{c}.header", f"{o}/{c}.rows"
    mo, co = f"{o}/{c}.mod_score.matrix.tsv.gz", f"{o}/{c}.coverage.matrix.tsv.gz"
    open(hf, "w").write("chr\tstart\tend\t" + "\t".join(ids) + "\n")
    bash(f"LC_ALL=C sort -m -k1,1n --batch-size=128 -T {o} {' '.join(files)} | "
         f"awk -v n={len(ids)} -v c={c} -v hf={hf} -v rf={rf} -v mo={mo} -v co={co} -f {H}/MERGE_MATRIX.awk")
    bash(f'gcloud storage cp -q --billing-project={bp} {mo} {co} "{OUT}/outputs/matrices_{k}/"')
    n = int(open(rf).read().strip())
    for f in files + [mo, co, hf, rf]: os.remove(f)
    return k, c, n

shutil.rmtree(W, ignore_errors=True)
with ThreadPoolExecutor(10) as ex:
    list(ex.map(lambda j: split(*j), [(k, i, rid, paths[i], cc) for k, (paths, cc) in SETS.items() for i, rid in enumerate(ids)]))

rows = {k: {} for k in SETS}
with ThreadPoolExecutor(6) as ex:
    for f in as_completed([ex.submit(merge, k, c) for c in CHR for k in SETS]):
        k, c, n = f.result(); rows[k][c] = n
for k in SETS:
    pd.Series(rows[k], name="n_cpgs").reindex(CHR).to_csv(f"{W}/summary_rows_{k}.tsv", sep="\t", index_label="chr")
    bash(f'gcloud storage cp -q --billing-project={bp} {W}/summary_rows_{k}.tsv "{OUT}/outputs/matrices_{k}/summary_rows.tsv"')


# %%
#########################################################################################
## Step-VI: QC of both sets ##
#########################################################################################

Q = f"{H}/qc"
shutil.rmtree(Q, ignore_errors=True); os.makedirs(f"{Q}/var")
bash(f'gcloud storage cp -q --billing-project={bp} "{DARK}" {Q}/dark.bed')

def variants(c):
    # common-variant BED per chromosome, built once for both sets
    bash(f'gcloud storage cat --billing-project={bp} "{AF}/{c}.afreq" | zcat -f | tail -n +2 | '
         f'awk -v maf={MAF} -f {PB_SCRIPTS}/PARSE_VARIANTS.awk | sort -k1,1 -k2,2n > {Q}/var/{c}.bed')

def qc(k, c):
    d, src, dst = f"{Q}/{k}_{c}", f"{OUT}/outputs/matrices_{k}", f"{OUT}/outputs/qc_{k}"
    os.makedirs(d, exist_ok=True)
    total = rows[k][c]

    # 1. 90% sample-presence
    bash(f'gcloud storage cat --billing-project={bp} "{src}/{c}.mod_score.matrix.tsv.gz" | zcat | awk -v hf={d}/header -f {H}/MISS.awk > {d}/p1.tsv')
  
    # 2. dark regions overlap removal
    bash(f"bedtools intersect -a {d}/p1.tsv -b {Q}/dark.bed -v > {d}/p2.tsv")
  
    # 3. SNP-CpG: CpGs padded by WIN bp that overlap a common variant are removed
    bash(f"cut -f1-3 {d}/p2.tsv | awk -v w={WIN} -f {PB_SCRIPTS}/PAD_CPG.awk | sort -k1,1 -k2,2n > {d}/pad.bed && "
         f"bedtools intersect -a {d}/pad.bed -b {Q}/var/{c}.bed -u > {d}/drop.bed && "
         f"bedtools intersect -a {d}/p2.tsv -b {d}/drop.bed -v > {d}/p3.tsv")

    # QC'd methylation matrix, and coverage rows for the same CpGs
    mo, co = f"{d}/{c}.mod_score.qc.matrix.tsv.gz", f"{d}/{c}.coverage.qc.matrix.tsv.gz"
    bash(f"cat {d}/header {d}/p3.tsv | gzip > {mo}")
    bash(f"cut -f1-3 {d}/p3.tsv > {d}/keep.bed && "
         f'gcloud storage cat --billing-project={bp} "{src}/{c}.coverage.matrix.tsv.gz" | zcat | '
         f"awk -f {H}/KEEP_ROWS.awk {d}/keep.bed - | gzip > {co}")
    bash(f'gcloud storage cp -q --billing-project={bp} {mo} {co} "{dst}/"')
    r = [k, c, total, nrow(f"{d}/p1.tsv"), nrow(f"{d}/p2.tsv"), nrow(f"{d}/p3.tsv")]
    shutil.rmtree(d)
    return r

with ThreadPoolExecutor(8) as ex: list(ex.map(variants, CHR))
res = []
with ThreadPoolExecutor(6) as ex:
    for f in as_completed([ex.submit(qc, k, c) for c in CHR for k in SETS]): res.append(f.result())

# CpGs left after each filter, per set 
funnel = pd.DataFrame(res, columns=["set", "chr", "total", "after_presence90", "after_dark", "after_snp"])
tab = funnel.groupby("set")[["total", "after_presence90", "after_dark", "after_snp"]].sum().T
for k in SETS: tab[f"{k} %"] = (100 * tab[k] / tab.loc["total", k]).round(1)
tab.to_csv(f"{H}/qc_funnel.csv")
bash(f'gcloud storage cp -q --billing-project={bp} {H}/qc_funnel.csv "{OUT}/outputs/"')


# %%
#########################################################################################
## Step-VII: agreement at shared CpGs ##
#########################################################################################

A = f"{H}/agree"; os.makedirs(A, exist_ok=True)
STEP = 200_000
SUMS = ["n", "sx", "sy", "sxx", "syy", "sxy", "sabs", "scx", "scy"]

def load(k, c, what):
    d = pd.read_csv(f"{OUT}/outputs/qc_{k}/{c}.{what}.qc.matrix.tsv.gz", sep="\t", index_col="start", na_values="NA", storage_options=so)
    return d.drop(columns=["chr", "end"]).astype("float32")

def agree(c):
    mo, ma = load("ours", c, "mod_score"), load("aou", c, "mod_score")
    co, ca = load("ours", c, "coverage"), load("aou", c, "coverage")
    assert list(mo.columns) == list(ma.columns), f"{c}: sample order differs"
    shared = mo.index.intersection(ma.index)
    X, Y, CX, CY = mo.loc[shared].values, ma.loc[shared].values, co.loc[shared].values, ca.loc[shared].values

    acc, out = {k: np.zeros(X.shape[1]) for k in SUMS}, []
    for i in range(0, len(shared), STEP):
        x, y = X[i:i+STEP].astype("float64"), Y[i:i+STEP].astype("float64")
        cx, cy = CX[i:i+STEP].astype("float64"), CY[i:i+STEP].astype("float64")
        ok = ~np.isnan(x) & ~np.isnan(y)                     # pairs with a call in both sets
        x, y, cx, cy = (np.where(ok, a, 0) for a in (x, y, cx, cy))
        dd = y - x
        # per sample: running sums, combined across chromosomes below
        for k, a in zip(SUMS, [ok, x, y, x*x, y*y, x*y, np.abs(dd), cx, cy]): acc[k] += a.sum(0)
        # per CpG: mean, SD and r across the 100 samples
        n = ok.sum(1)
        with np.errstate(invalid="ignore", divide="ignore"):
            mx, my = x.sum(1) / n, y.sum(1) / n
            vx, vy = (x*x).sum(1) / n - mx**2, (y*y).sum(1) / n - my**2
            cv = (x*y).sum(1) / n - mx * my
            r = np.where((n >= 3) & (vx > 0) & (vy > 0), cv / np.sqrt(vx * vy), np.nan)
        out.append(pd.DataFrame({"mean_ours": mx, "mean_aou": my, "sd_ours": np.sqrt(np.clip(vx, 0, None)), "r": r}).astype("float32"))
    pd.concat(out, ignore_index=True).to_parquet(f"{A}/percpg_{c}.parquet", index=False)
    return acc, list(mo.columns)

with ProcessPoolExecutor(4) as ex:
    results = list(ex.map(agree, CHR))

# per-sample r across all shared CpGs
a = {k: sum(r[0][k] for r in results) for k in SUMS}
n = a["n"]
ps = pd.DataFrame({"research_id": results[0][1], "n_pairs": n.astype(int),
                   "r": (n*a["sxy"] - a["sx"]*a["sy"]) / np.sqrt((n*a["sxx"] - a["sx"]**2) * (n*a["syy"] - a["sy"]**2))})
ps.to_csv(f"{A}/persample.tsv", sep="\t", index=False)
pc = pd.concat(pd.read_parquet(f"{A}/percpg_{c}.parquet") for c in CHR)


# %%
#########################################################################################
## Step-VIII: plots ##
#########################################################################################

plt.rcParams.update({"font.size": 15, "axes.labelsize": 18, "axes.titlesize": 18, "xtick.labelsize": 15, "ytick.labelsize": 15})

def save(fig, name):
    f = f"{H}/{name}.png"
    fig.savefig(f, dpi=300, bbox_inches="tight"); plt.close(fig)
    subprocess.run(f'gcloud storage cp -q --billing-project={bp} {f} "{OUT}/outputs/plots/"', shell=True, check=True)

# per-sample r, points coloured by each sample's mean coverage (highest-coverage PacBio row per participant)

cov = aux[aux.platform.str.lower().isin(PB)].assign(cov=lambda x: pd.to_numeric(x.coverage, errors="coerce"))
cov = cov.sort_values("cov", ascending=False).drop_duplicates("participant")[["participant", "cov"]].rename(columns={"participant": "research_id"})
ps = ps.merge(cov, on="research_id", how="left")
fig, ax = plt.subplots(figsize=(6, 5))
ax.boxplot(ps.r, widths=0.5, patch_artist=True, showfliers=False, zorder=1,
           boxprops=dict(facecolor="#E8EDF2", edgecolor="grey", alpha=0.5), medianprops=dict(color="#3D5A80", lw=2),
           whiskerprops=dict(color="grey"), capprops=dict(color="grey"))
sc = ax.scatter(1 + np.random.default_rng(1).uniform(-0.15, 0.15, len(ps)), ps.r, c=ps["cov"], cmap="viridis", s=26, alpha=0.9, edgecolor="none", zorder=3)
fig.colorbar(sc, ax=ax).set_label("Mean coverage")
ax.set_xticks([]); ax.set_xlabel("Samples"); ax.set_ylabel("Pearson r"); ax.set_title("Per sample agreement")
ax.text(0.5, -0.1, f"Median r = {ps.r.median():.3f}   Range {ps.r.min():.3f} to {ps.r.max():.3f}   n = {len(ps)}",
        transform=ax.transAxes, ha="center", va="top", fontsize=14)
save(fig, "sens_sample_r")

# per-CpG mean methylation across the 100 samples, ours vs AoU

m = pc.dropna(subset=["mean_ours", "mean_aou"])
fig, ax = plt.subplots(figsize=(6.5, 5.5))
hb = ax.hexbin(m.mean_ours, m.mean_aou, gridsize=100, bins="log", cmap="Blues", mincnt=1, extent=(0, 100, 0, 100))
ax.plot([0, 100], [0, 100], ls="--", lw=1, color="grey")
fig.colorbar(hb, ax=ax).set_label("CpGs")
ax.text(0.04, 0.96, f"r = {m.mean_ours.corr(m.mean_aou):.3f}\nn = {len(m) / 1e6:.1f}M CpGs", transform=ax.transAxes, va="top", fontsize=14)
ax.set_xlabel("Our mean methylation"); ax.set_ylabel("AoU mean methylation"); ax.set_title("Per CpG mean methylation")
save(fig, "sens_cpg_mean_hexbin")

# per-CpG r across the 100 samples, by decile of between-person SD in our set

box = dict(patch_artist=True, showfliers=False, boxprops=dict(facecolor="#8DA9C4", alpha=0.6, edgecolor="grey"),
           medianprops=dict(color="#3D5A80", lw=2), whiskerprops=dict(color="grey"), capprops=dict(color="grey"))
dd = pc.dropna(subset=["r"]).copy()
dd["dec"] = pd.qcut(dd.sd_ours.rank(method="first"), 10, labels=range(1, 11))
fig, ax = plt.subplots(figsize=(8, 5))
ax.boxplot([g.values for _, g in dd.groupby("dec", observed=True).r], **box)
ax.axhline(0, ls="--", lw=1, color="grey")
ax.set_xlabel("SD decile of our methylation"); ax.set_ylabel("Pearson r"); ax.set_title("Per CpG agreement across samples")
save(fig, "sens_cpg_r_sd_decile")
