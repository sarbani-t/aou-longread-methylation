## ONT_VARIANCE.awk ##
# Used in: Downstream_analysis/scripts/ONT_PCA_VARIANCE.sh (ONT PCA Step I)
# Calculating each CpG's sample variance across all ONT samples from one imputed matrix
# Input: imputed methylation matrix (header + rows: chr, start, end, then one column per sample)
# Output: chr, start, end, variance, number of missing values (checking as it should be 0 after imputation)

NR>1 { s=ss=m=na=0
  for(i=4;i<=NF;i++){ if($i==""||$i=="NA"){na++; continue}; s+=$i; ss+=$i*$i; m++ }
  print $1,$2,$3,(ss-s*s/m)/(m-1),na }
