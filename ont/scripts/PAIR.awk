## PAIR.awk ##
# We use this in aou-longread-methylation/ont/wdl/ONT_SB-FRR_CALCULATIONS.wdl, Step I (per-sample pairing), task per_sample
# Pairing forward- and reverse-strand records of the same CpG within one sample
# Input: stranded modkit bedMethyl; column 6 = strand, 10 = valid calls, 12 = 5mC calls, 16 = failed calls
# The reverse-strand C of a CpG sits one base after the forward-strand C, so reverse start - 1 = forward start
# Output: chrom, start, then valid, 5mC and failed calls for the forward strand, then the same for the reverse strand

BEGIN{OFS="\t"}
$6=="+" {p[$1 OFS $2]=$10 OFS $12 OFS $16}
$6=="-" {m[$1 OFS ($2-1)]=$10 OFS $12 OFS $16}
END{
  for (k in p) if (k in m) {
    split(p[k],a,OFS); split(m[k],b,OFS)
    print k,a[1],a[2],a[3],b[1],b[2],b[3]
  }
}
