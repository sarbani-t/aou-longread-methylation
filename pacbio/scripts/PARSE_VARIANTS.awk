## PARSE_VARIANTS.awk ##
# Used in: pacbio/wdl/PACBIO_QC-PIPELINE.wdl, Step III (SNP-CpG overlap removal), task generate_droplist
# Converting common variants from a plink2 .afreq file into BED intervals
# Input: .afreq rows (header removed); maf is passed in from the WDL as maf_threshold (0.01)
#   variants are kept if the allele frequency is above maf
#   position is taken from the variant ID (chr:pos:ref:alt)
# Output: one BED interval per variant
#   SNVs and insertions: the single base at the variant position
#   deletions: the deleted bases

BEGIN{OFS="\t"}
{
    split($2, id, ":")
    p = id[2]
    r = $3
    a = $4
    if ($6 > maf) {
        if (length(r) == 1 && length(a) == 1) {
            print $1, p-1, p
        } else if (length(r) > length(a)) {
            print $1, p+length(a)-1, p+length(r)-1
        } else {
            print $1, p-1, p
        }
    }
}
