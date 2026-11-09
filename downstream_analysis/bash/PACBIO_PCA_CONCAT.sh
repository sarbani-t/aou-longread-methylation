#!/bin/bash
# PACBIO_PCA_CONCAT.sh
# Used in: downstream_analysis/wdl/PACBIO_PCA.wdl, Step IV (concatenation)
# Joining the 22 per-chromosome pieces from Step III into one matrix (one header, then all rows)
# Replace job_dir with the folder holding the Step III outputs (shard-0 = chr1 ... shard-21 = chr22)

job_dir="gs://<your-bucket>/<extract-matrix-outputs>/call-extract_matrix"

declare -A shard_map=( [0]=chr1 [1]=chr2 [2]=chr3 [3]=chr4 [4]=chr5 [5]=chr6 [6]=chr7 [7]=chr8 [8]=chr9 [9]=chr10 [10]=chr11 [11]=chr12 [12]=chr13 [13]=chr14 [14]=chr15 [15]=chr16 [16]=chr17 [17]=chr18 [18]=chr19 [19]=chr20 [20]=chr21 [21]=chr22 )

# header from the first piece

gcloud storage cat "$job_dir/shard-0/chr1.top1m.tsv.gz" | zcat | head -1 > /tmp/full_matrix.tsv

# rows from every piece, without their headers

for i in "${!shard_map[@]}"; do
  c="${shard_map[$i]}"
  gcloud storage cat "$job_dir/shard-$i/$c.top1m.tsv.gz" | zcat | tail -n +2 >> /tmp/full_matrix.tsv
done

gzip /tmp/full_matrix.tsv
