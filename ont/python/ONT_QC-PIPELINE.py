## CpG quality control and imputation for the ONT methylation matrices ##
# Runs per chromosome (chr1-chr22) in three steps:
# Step I   - missingness: percent of samples missing at each CpG, mean methylation per CpG, and percent of CpGs missing per sample
# Step II  - filters, applied in order:
#            1. strand bias >= 0.2 or fraction of reliable reads <= 0.5 (from ont/wdl/ONT_SB-FRR_CALCULATIONS.wdl)
#            2. missing in more than 10% of samples (keeping CpGs present in at least 90%)
#            3. overlapping ONT long-read dark regions (ONT.ONT_1KG.HG38_noAlt.dark-merged.bed, Ebbert lab)
#            4. within 5 bp of a common variant (allele frequency > 1%), using the same AoU short-read allele frequency files and threshold as PacBio
# Step III - imputation: filling remaining missing values with the CpG's median across samples
# Final matrices: chr<N>.mod_score.imputed.matrix.tsv.gz
# Uses five awk scripts, kept in ont/scripts/: MISS_ALL.awk, PAD_VAR.awk, PAD5.awk, FILTER.awk, IMPUTE.awk
# Replace YOUR_GOOGLE_PROJECT and the bucket paths with your own

import os
import subprocess
import pandas as pd
from concurrent.futures import ThreadPoolExecutor

GOOGLE_PROJECT = os.environ.get("GOOGLE_PROJECT") or os.environ.get("GOOGLE_CLOUD_PROJECT")

SCRIPTS = "ont/scripts"                                             # folder with the awk scripts
MERGED_DIR = "gs://<your-bucket>/<ont-merged-matrices>"             # chr<N>.mod_score.merged.matrix.tsv.gz from ONT_MERGED-MATRICES.wdl
MISS_DIR = "gs://<your-bucket>/<ont-missingness>"                   # Step I output
SBFRR_PATH = "gs://<your-bucket>/<ont-sb-frr>/sb_frr_pooled.tsv.gz" # from ONT_SB-FRR_CALCULATIONS.wdl
DARK_BED_GS = "gs://<your-bucket>/<dark-regions>/ONT.ONT_1KG.HG38_noAlt.dark-merged.bed"
AFREQ_DIR = "gs://<your-bucket>/<afreq>"                            # chr<N>.afreq allele frequency files (same as PacBio)
QC_DIR = "gs://<your-bucket>/<ont-before-imputation>"               # Step II output
IMPUTED_DIR = "gs://<your-bucket>/<ont-after-imputation>"           # Step III output
DARK_SORTED = "/tmp/dark_sorted.bed"

MAF = 0.01                                                          # allele frequency threshold for the SNP-CpG filter
CHROMS = list(range(1, 23))

#########################################################################################
## Step I: missingness per-CpG and per-sample ##
#########################################################################################

def run_missingness(chrom):
    log = open(f"/tmp/ont_miss_chr{chrom}.log", "w")
    matrix = f"{MERGED_DIR}/chr{chrom}.mod_score.merged.matrix.tsv.gz"
    cpgout = f"/tmp/chr{chrom}_cpg_missingness_meth.txt"
    sampout = f"/tmp/chr{chrom}_sample_missingness.txt"

    # streaming the matrix through MISS_ALL.awk (writes per-CpG and per-sample files)
  
    cmd = f"gsutil -u {GOOGLE_PROJECT} cat '{matrix}' | zcat | awk -F'\\t' -v cpgout='{cpgout}' -v sampout='{sampout}' -f {SCRIPTS}/MISS_ALL.awk"
    subprocess.run(cmd, shell=True, check=True, stdout=log, stderr=log)

    subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", cpgout, f"{MISS_DIR}/"], stdout=log, stderr=log, check=True)
    subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", sampout, f"{MISS_DIR}/"], stdout=log, stderr=log, check=True)
    os.remove(cpgout)
    os.remove(sampout)
    log.write(f"chr{chrom} DONE\n")
    log.close()

#########################################################################################
## Step II: SB/FRR, 90% sample-presence, dark-region overlap and SNP-CpG overlap filters ##
#########################################################################################

def run_qc(chrom):
    log = open(f"/tmp/ont_qc_chr{chrom}.log", "w")
    try:
        matrix = f"{MERGED_DIR}/chr{chrom}.mod_score.merged.matrix.tsv.gz"
        p = f"/tmp/c{chrom}_"

        # per-CpG missingness from Step I
      
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", f"{MISS_DIR}/chr{chrom}_cpg_missingness_meth.txt", p + "miss.txt"], check=True, stdout=log, stderr=log)
        df = pd.read_csv(p + "miss.txt", sep="\t", header=None, names=["chrom", "start", "end", "missingness", "avg_meth"])
        total = len(df)

        # SB and FRR for this chromosome, joined by CpG start position
      
        subprocess.run(f"gsutil -u {GOOGLE_PROJECT} cat '{SBFRR_PATH}' | zcat | awk -F'\\t' '$1==\"chr{chrom}\"' > {p}sbfrr.tsv", shell=True, check=True, stdout=log, stderr=log)
        sbfrr = pd.read_csv(p + "sbfrr.tsv", sep="\t", header=None, names=["chrom", "start", "strand_bias", "frr"])
        df = df.merge(sbfrr[["start", "strand_bias", "frr"]], on="start", how="left")

        # filter 1: strand bias and fraction of reliable reads #
        # CpGs without SB/FRR values (not observed in the 500 stranded samples) are not removed here
      
        fail_sbfrr = (df["strand_bias"] >= 0.2) | (df["frr"] <= 0.5)
        n_sbfrr = int(fail_sbfrr.sum())
        s1 = df[~fail_sbfrr]

        # filter 2: missing in more than 10% of samples #
      
        fail_ret = s1["missingness"] > 10
        n_ret = int(fail_ret.sum())
        s2 = s1[~fail_ret]

        # filter 3: dark regions overlap removal#
      
        s2[["chrom", "start", "end"]].sort_values("start").to_csv(p + "s2.bed", sep="\t", header=False, index=False)
        subprocess.run(f"bedtools intersect -a {p}s2.bed -b {DARK_SORTED} -v > {p}s3.bed", shell=True, check=True, stdout=log, stderr=log)
        n_s3 = int(subprocess.run(f"wc -l < {p}s3.bed", shell=True, capture_output=True, text=True).stdout.strip())
        n_dark = len(s2) - n_s3

        # filter 4: SNP-CpG overlap with variants above the allele frequency threshold, using CpGs padded by 5 bp #
        # the keep list holds original CpG start positions
      
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", f"{AFREQ_DIR}/chr{chrom}.afreq", p + "pb.afreq"], check=True, stdout=log, stderr=log)
        subprocess.run(f"awk -F'\\t' -v maf={MAF} -f {SCRIPTS}/PAD_VAR.awk {p}pb.afreq | sort -k1,1 -k2,2n > {p}pbvar.bed", shell=True, check=True, stdout=log, stderr=log)
        subprocess.run(f"awk -F'\\t' -f {SCRIPTS}/PAD5.awk {p}s3.bed | sort -k1,1 -k2,2n > {p}s3_padded.bed", shell=True, check=True, stdout=log, stderr=log)
        subprocess.run(f"bedtools intersect -a {p}s3_padded.bed -b {p}pbvar.bed -v | cut -f4 > {p}keeplist.txt", shell=True, check=True, stdout=log, stderr=log)
        n_kept = int(subprocess.run(f"wc -l < {p}keeplist.txt", shell=True, capture_output=True, text=True).stdout.strip())
        n_snp = n_s3 - n_kept

        # keeping only CpGs in the keep list
      
        outfile = p + "qc_filtered.matrix.tsv.gz"
        cmd = f"gsutil -u {GOOGLE_PROJECT} cat '{matrix}' | zcat | awk -F'\\t' -v OFS='\\t' -v keepfile='{p}keeplist.txt' -f {SCRIPTS}/FILTER.awk | gzip > {outfile}"
        subprocess.run(cmd, shell=True, check=True, stdout=log, stderr=log)
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", outfile, f"{QC_DIR}/chr{chrom}.mod_score.qc_filtered.matrix.tsv.gz"], check=True, stdout=log, stderr=log)

        # CpGs removed at each filter
      
        with open(p + "summary.csv", "w") as f:
            f.write(f"chr{chrom},{total},{n_sbfrr},{n_ret},{n_dark},{n_snp},{n_kept}\n")
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", p + "summary.csv", f"{QC_DIR}/chr{chrom}_summary.csv"], check=True, stdout=log, stderr=log)

        # removing temporary files
      
        for suffix in ["miss.txt", "sbfrr.tsv", "s2.bed", "s3.bed", "pb.afreq", "pbvar.bed", "s3_padded.bed", "keeplist.txt", "qc_filtered.matrix.tsv.gz", "summary.csv"]:
            fp = p + suffix
            if os.path.exists(fp):
                os.remove(fp)

        log.write(f"chr{chrom} DONE total={total} sbfrr={n_sbfrr} ret={n_ret} dark={n_dark} snp={n_snp} kept={n_kept}\n")
    except Exception as e:
        log.write(f"chr{chrom} FAILED: {e}\n")
        raise
    finally:
        log.close()


def combine_qc_summaries():
    # one CSV with CpGs removed at each filter, per chromosome
    
    subprocess.run("echo 'chrom,total_cpgs,dropped_sbfrr,dropped_retention,dropped_dark,dropped_snp,final_kept' > /tmp/ont_qc_summary_all.csv", shell=True, check=True)
    for c in CHROMS:
        local = f"/tmp/chr{c}_sumcheck.csv"
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", f"{QC_DIR}/chr{c}_summary.csv", local], check=True)
        subprocess.run(f"cat {local} >> /tmp/ont_qc_summary_all.csv", shell=True, check=True)
        os.remove(local)
    subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", "/tmp/ont_qc_summary_all.csv", f"{QC_DIR}/"], check=True)

#########################################################################################
## Step III: median imputation ##
#########################################################################################

def run_impute(chrom):
    log = open(f"/tmp/ont_impute_chr{chrom}.log", "w")
    try:
        infile = f"{QC_DIR}/chr{chrom}.mod_score.qc_filtered.matrix.tsv.gz"
        outfile = f"/tmp/c{chrom}_imputed.matrix.tsv.gz"

        # replacing NA with each CpG's median across samples
      
        cmd = f"gsutil -u {GOOGLE_PROJECT} cat '{infile}' | zcat | awk -F'\\t' -v OFS='\\t' -f {SCRIPTS}/IMPUTE.awk | gzip > {outfile}"
        subprocess.run(cmd, shell=True, check=True, stdout=log, stderr=log)
        subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", outfile, f"{IMPUTED_DIR}/chr{chrom}.mod_score.imputed.matrix.tsv.gz"], check=True, stdout=log, stderr=log)
        os.remove(outfile)
        log.write(f"chr{chrom} DONE\n")
    except Exception as e:
        log.write(f"chr{chrom} FAILED: {e}\n")
        raise
    finally:
        log.close()


if __name__ == "__main__":
    # sorted ONT dark regions, shared by all chromosomes
  
    subprocess.run(["gsutil", "-u", GOOGLE_PROJECT, "cp", DARK_BED_GS, "/tmp/dark.bed"], check=True)
    subprocess.run(f"sort -k1,1 -k2,2n /tmp/dark.bed > {DARK_SORTED}", shell=True, check=True)

    # each step runs 7 chromosomes at a time
    with ThreadPoolExecutor(max_workers=7) as ex:
        list(ex.map(run_missingness, CHROMS))
    with ThreadPoolExecutor(max_workers=7) as ex:
        list(ex.map(run_qc, CHROMS))
    combine_qc_summaries()
    with ThreadPoolExecutor(max_workers=7) as ex:
        list(ex.map(run_impute, CHROMS))
