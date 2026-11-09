## COMBINE_SUMS.awk ##
# Used in: aou-longread-methylation/ont/scripts/ONT_SB-FRR_CALCULATIONS, Step III (combining), task combine
# Adding up batch totals at each CpG and calculating strand bias and fraction of reliable reads
# Input: per-batch output of SUM.awk
# Output: chrom, start, strand_bias, frr
#   strand_bias = |5mC+/valid+ - 5mC-/valid-|; NA if either strand has no valid calls
#   frr = (valid+ + valid-) / (valid+ + valid- + failed+ + failed-); NA if there are no calls

BEGIN{OFS="\t"}
{
  k=$1 OFS $2
  vp[k]+=$3; mp[k]+=$4; fp[k]+=$5
  vm[k]+=$6; mm[k]+=$7; fm[k]+=$8
}
END{
  print "chrom","start","strand_bias","frr"
  for (k in vp) {
    rp = (vp[k]>0)? mp[k]/vp[k] : -1
    rm = (vm[k]>0)? mm[k]/vm[k] : -1
    sb = (rp>=0 && rm>=0)? ((rp>rm)? rp-rm : rm-rp) : "NA"
    tot = vp[k]+vm[k]+fp[k]+fm[k]
    frr = (tot>0)? (vp[k]+vm[k])/tot : "NA"
    print k, sb, frr
  }
}
