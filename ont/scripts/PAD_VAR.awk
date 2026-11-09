## PAD_VAR.awk ##
# Used in: ONT/scripts/ONT_QC-PIPELINE.py, Step II (SNP-CpG filter), function run_qc
# Converting .afreq rows into one-base BED intervals at the variant position (from the ID, chr:pos:ref:alt)
# Keeping biallelic variants and passed in from the Python script (0.01)

NR>1 && $4!~/,/ && $6>maf{split($2,id,":"); print $1"\t"id[2]-1"\t"id[2]}
