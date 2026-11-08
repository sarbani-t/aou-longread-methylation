## FILTER_ROWS.awk ##
# Used in: pacbio/wdl/PACBIO_QC-PIPELINE.wdl, Step III (SNP-CpG overlap removal), task filter_matrix
# Removing droplist CpGs from the methylation matrix
# Input: first file = droplist (chr, start, end); second file = methylation matrix (read from stdin)
# Output: the matrix header and every row whose chr_start_end key is not in the droplist

NR==FNR {
    drop[$1"_"$2"_"$3] = 1
    next
}
FNR==1 {
    print
    next
}
{
    if (($1"_"$2"_"$3) in drop) next
    print
}
