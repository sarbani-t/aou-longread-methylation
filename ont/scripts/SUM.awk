## SUM.awk ##
# Used in: aou-longread-methylation/ont/wdl/ONT_SB-FRR_CALCULATIONS, Step II (batching sums), task sum_batch
# Adding up strand-level counts at each CpG across the samples in one batch
# Input: per-sample output of PAIR.awk (chrom, start, valid+, 5mC+, failed+, valid-, 5mC-, failed-)
# Output: header + summed counts per CpG

BEGIN{OFS="\t"}
{
  k=$1 OFS $2
  vp[k]+=$3; mp[k]+=$4; fp[k]+=$5
  vm[k]+=$6; mm[k]+=$7; fm[k]+=$8
}
END{
  print "chrom","start","sum_vp","sum_mp","sum_fp","sum_vm","sum_mm","sum_fm"
  for (k in vp) {
    print k, vp[k], mp[k], fp[k], vm[k], mm[k], fm[k]
  }
}
