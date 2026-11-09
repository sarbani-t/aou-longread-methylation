# %%
## Sensitivity analysis: chr21 dark-region pilot to check how many of the dark-region overlapping CpGs are removed by the preceeding 90% sample-presence filter  (PacBio) ##
# Using all chr21 CpGs in the merged (non-imputed) PacBio matrix:
# Step-I   - percent of samples missing at each CpG
# Step-II  - CpGs overlapping a long-read dark region
# Step-III - of those, how many would pass the 90% sample-presence filter, i.e. would be removed only by the dark-region filter
# Replace the bucket paths with your own

import os, subprocess

bp = os.environ["GOOGLE_CLOUD_PROJECT"]
MERGED_CHR21 = "gs://<your-bucket>/<pacbio-merged-matrices>/chr21.mod_score.merged.matrix.tsv.gz"
DARK = "gs://<your-bucket>/<dark-regions>/PacBio.PacBio.All1KG.HG38_v107_no_alt.dark-merged.bed"
P = os.path.expanduser("~/sens/chr21_pilot"); os.makedirs(P, exist_ok=True)

def bash(cmd):
    p = subprocess.run(["bash", "-c", "set -eo pipefail; " + cmd], capture_output=True, text=True)
    if p.returncode: raise RuntimeError(p.stderr.strip()[-400:])
    return p.stdout

nrow = lambda f: int(bash(f"wc -l < {f}").strip())

# chr21 dark regions
bash(f'gcloud storage cp -q --billing-project={bp} "{DARK}" {P}/dark.bed')
bash(f"grep '^chr21' {P}/dark.bed | sort -k1,1 -k2,2n > {P}/chr21_dark.bed")

# %%
#########################################################################################
## Step-I: percent of samples missing at each chr21 CpG ##
#########################################################################################

bash(f'gsutil -u {bp} cat "{MERGED_CHR21}" | zcat | perl -F\'\\t\' -lane \''
     'next if $. == 1; my $n = $#F - 2; my $na = grep { $_ eq "NA" } @F[3..$#F]; '
     f'print "$F[0]\\t$F[1]\\t$F[2]\\t" . 100 * $na / $n;\' | sort -k1,1 -k2,2n > {P}/chr21_missingness.bed')

# %%
#########################################################################################
## Step-II and Step-III: dark-region overlap and the 90% sample-presence filter ##
#########################################################################################

# all chr21 CpGs overlapping a dark region

bash(f"bedtools intersect -a {P}/chr21_missingness.bed -b {P}/chr21_dark.bed -u > {P}/chr21_in_dark.bed")
# of those, CpGs missing in fewer than 10% of samples (would pass the 90% sample-presence filter)

bash(f"awk -F'\\t' '$4 < 10' {P}/chr21_in_dark.bed > {P}/chr21_in_dark_would_pass.bed")

n_total, n_dark, n_pass = nrow(f"{P}/chr21_missingness.bed"), nrow(f"{P}/chr21_in_dark.bed"), nrow(f"{P}/chr21_in_dark_would_pass.bed")
print(f"chr21 CpGs: {n_total:,} | in dark regions: {n_dark:,} ({100 * n_dark / n_total:.2f}%)")
print(f"of those, already removed by 90% presence: {n_dark - n_pass:,} ({100 * (n_dark - n_pass) / n_dark:.1f}%)")
print(f"removed only by the dark-region filter: {n_pass:,} ({100 * n_pass / n_dark:.1f}%)")
