## MISS_ALL.awk ##
# Used in: ONT/scripts/ONT_QC-PIPELINE.py, Step I (missingness), function run_missingness
# Input: one merged methylation matrix (header + rows); output file names passed in as "cpgout" and "sampout"
# Output:
#   cpgout:  chr, start, end, percent of samples missing, mean methylation across non-missing samples
#   sampout: sample ID, percent of CpGs missing

NR==1{
  n=NF-3
  for(i=4;i<=NF;i++) samp_name[i]=$i
  next
}
{
  na=0; sum=0; cnt=0
  for(i=4;i<=NF;i++){
    if($i=="NA"){na++; samp_na[i]++}
    else{sum+=$i; cnt++}
  }
  avg = cnt>0 ? sum/cnt : "NA"
  print $1"\t"$2"\t"$3"\t"100*na/n"\t"avg > cpgout
  total++
}
END{
  for(i=4;i<=n+3;i++) print samp_name[i]"\t"100*samp_na[i]/total > sampout
}
