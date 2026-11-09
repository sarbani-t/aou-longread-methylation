## FILTER.awk ##
# Used in: ONT/scripts/ONT_QC-PIPELINE.py, Step II (writing the filtered matrix), function run_qc
# Keeping the header and every matrix row whose start position is in the keep list (keepfile, passed in)

BEGIN{while((getline line < keepfile) > 0) keep[line]=1}
NR==1{print; next}
($2 in keep){print}
