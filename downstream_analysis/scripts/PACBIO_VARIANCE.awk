## PACBIO_VARIANCE.awk ##
# Used in: downstream_analysis/wdl/PACBIO_PCA.wdl, Step I (variance), task compute_variance
# Calculating each CpG's sample variance across the selected samples only
# Input: one methylation matrix (header + rows); idxfile lists the column numbers of the selected samples, one per line
# Output: chr, start, end, var

BEGIN {
  FS=OFS="\t"
  while ((getline line < idxfile) > 0) { cols[++n] = line }
}
NR==1 { print "chr","start","end","var"; next }
{
  sum=0; sumsq=0
  for (i=1; i<=n; i++) { v = $(cols[i]); sum += v; sumsq += v*v }
  var = (sumsq - sum*sum/n) / (n-1)
  print $1, $2, $3, var
}
