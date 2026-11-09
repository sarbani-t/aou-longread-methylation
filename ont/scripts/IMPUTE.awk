## IMPUTE.awk ##
# Used in: ONT/scripts/ONT_QC-PIPELINE.py, Step III (imputation), function run_impute
# Replacing NA with the CpG's median across non-missing samples

function med_sort(arr, n,    i, j, tmp) {
  for(i=2;i<=n;i++){
    tmp=arr[i]; j=i-1
    while(j>=1 && arr[j]>tmp){arr[j+1]=arr[j]; j--}
    arr[j+1]=tmp
  }
}
NR==1{print; next}
{
  n=NF-3
  na=0
  for(i=4;i<=NF;i++) if($i=="NA") na++
  if(na==0){print; next}
  cnt=0
  for(i=4;i<=NF;i++) if($i!="NA"){cnt++; vals[cnt]=$i+0}
  med_sort(vals, cnt)
  if(cnt%2==1) med=vals[int(cnt/2)+1]
  else med=(vals[cnt/2]+vals[cnt/2+1])/2
  med=sprintf("%.1f", med)
  out=$1"\t"$2"\t"$3
  for(i=4;i<=NF;i++) out=out"\t"($i=="NA"?med:$i)
  print out
  delete vals
}
