#!/bin/bash
# ONT_PCA_VARIANCE.sh
# ONT PCA Step I: per-CpG variance across all ONT samples, per chromosome, from the imputed matrices
# Replace the bucket paths with your own

IMP_DIR="gs://<your-bucket>/<ont-after-imputation>"     # chr<N>.mod_score.imputed.matrix.tsv.gz from ont/python/ONT_QC_PIPELINE.py
OUT_DIR="gs://<your-bucket>/<ont-variance>"
SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
WORK=~/ont_imp

# copying the imputed matrices locally

mkdir -p $WORK/var
gcloud storage cp --billing-project=$GOOGLE_CLOUD_PROJECT "$IMP_DIR/chr*.mod_score.imputed.matrix.tsv.gz" $WORK/
cp "$SCRIPTS/../scripts/ONT_VARIANCE.awk" $WORK/VAR.awk
cd $WORK

# variance per CpG, 8 chromosomes at a time

ls chr*.gz | xargs -P 8 -I{} sh -c 'zcat {} | awk -F"\t" -v OFS="\t" -f var.awk > var/$(basename {} .mod_score.imputed.matrix.tsv.gz).var.tsv'
gcloud storage cp --billing-project=$GOOGLE_CLOUD_PROJECT var/*.var.tsv "$OUT_DIR/"
