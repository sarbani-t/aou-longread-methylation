#!/bin/bash
# ONT_PCA_EXTRACT.sh
# ONT PCA Step III: building one matrix of the top 1M CpGs (rows, in rank order) x all ONT samples (columns)
# Replace the bucket path with your own

OUT_DIR="gs://<your-bucket>/<ont-pca>"
SCRIPTS="$(cd "$(dirname "$0")" && pwd)"
WORK=~/ont_imp

cp "$SCRIPTS/../scripts/ONT_EXTRACT_TOP-CPGS.awk" $WORK/ext.awk
cd $WORK && mkdir -p ext tmp

# checking that every chromosome has the same sample header (should print 1)

for f in chr*.gz; do zcat $f | head -1 | md5sum; done | sort -u | wc -l > ext/hdr_check.txt

# sample order, taken from one chromosome's header

zcat chr22.mod_score.imputed.matrix.tsv.gz | head -1 | cut -f4- | tr '\t' '\n' > samples.txt

# extracting the top CpGs from each chromosome, then sorting all rows by rank

ls chr*.gz | xargs -P 8 -I{} sh -c 'zcat {} | awk -F"\t" -f ext.awk top_1M_cpgs.tsv - > ext/$(basename {} .mod_score.imputed.matrix.tsv.gz).tsv'
cat ext/chr*.tsv | sort -t$'\t' -k1,1n -S 20G --parallel=8 -T tmp > top1M_ranked.tsv

gcloud storage cp --billing-project=$GOOGLE_CLOUD_PROJECT top1M_ranked.tsv samples.txt "$OUT_DIR/"
