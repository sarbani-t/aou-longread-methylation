# ONT_EXTRACT_TOP-CPGS.awk
# Used in: downstream_analysis/awk/ONT_PCA_EXTRACT.sh (ONT PCA Step III)
# Keeping the top 1M CpGs from one imputed matrix and replacing chr, start, end with rank and CpG ID
# Input: first file = top_1M_cpgs.tsv (chr, start, end, var, rank); second file = imputed matrix
# Output (no header): rank, chr_start_end, then one value per sample

NR==FNR { if(FNR>1) r[$1":"$2]=$5; next }
FNR>1 { k=$1":"$2; if(k in r){ line=$0; sub(/^[^\t]+\t[^\t]+\t[^\t]+/, r[k]"\t"$1"_"$2"_"$3, line); print line } }
