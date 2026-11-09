## PAD5.awk ##
# Used in: ONT/scripts/ONT_QC-PIPELINE.py, Step II (SNP-CpG filter), function run_qc
# Widening each CpG by 5 bp on each side (start cannot go below 0); the original start is kept in column 4
# so CpGs that pass can be matched back to the matrix

BEGIN{OFS="\t"}{s=$2-5; if(s<0)s=0; print $1,s,$3+1+5,$2}
