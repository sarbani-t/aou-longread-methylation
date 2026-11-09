## PACBIO_EXTRACT_TOP-CPGS.awk ##
# Used in: downstream_analysis/wdl/PACBIO_PCA.wdl, Step III (extraction), task extract_matrix
# Keeping the selected CpGs (rows) and selected samples (columns) from one chromosome's matrix
# Input: methylation matrix; idxfile = column numbers of selected samples; coordfile = selected CpGs (chr, start, end, var)
# Output: start, then one column per selected sample (header row holds sample names)

BEGIN {
  FS=OFS="\t"
  while ((getline line < idxfile) > 0) { cols[++n] = line }
  while ((getline line < coordfile) > 0) { split(line,a,"\t"); keep[a[2]] = 1 }
}
NR==1 {
  out = "start"
  for (i=1; i<=n; i++) out = out OFS $(cols[i])
  print out
  next
}
($2 in keep) {
  out = $2
  for (i=1; i<=n; i++) out = out OFS $(cols[i])
  print out
}
