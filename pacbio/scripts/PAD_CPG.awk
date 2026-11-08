## PAD_CPG.awk ##
# Used in: pacbio/wdl/PACBIO_QC-PIPELINE.wdl, Step III (SNP-CpG overlap removal), task generate_droplist
# Widening each CpG by w bp on each side so variants within w bp of the CpG are caught by the overlap check
# Input: CpG coordinates from the matrix (chr, start, end); w is passed in from the WDL as window_bp (5)
# Output: padded intervals (chr, start - w, end + 1 + w); start cannot go below 0

BEGIN{OFS="\t"}
{
    s = $2 - w
    if (s < 0) s = 0
    print $1, s, $3+1+w
}
