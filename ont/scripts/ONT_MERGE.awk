## ONT_MERGE.awk ##
# Used in: ONT/wdl/ONT_MERGED-MATRICES.wdl, Step II (final merge), task merge_chr
# Streaming merge of all samples' per-chromosome files into one methylation and one coverage matrix
# Input: local_names.txt: "replace with your manifest file names".txt, listing per-sample files (chr, start, end, methylation, coverage) in manifest order 
# Output: ms.tsv (methylation) and cov.tsv (coverage), without headers; NA where a sample has no value at a CpG
# Files are read line by line in genomic order, so memory use stays constant regardless of the number of samples

BEGIN {
    OFS = "\t"

    # reading the list of sample files and opening a reader for each

    while ((getline fname < ""replace with your manifest file names".txt") > 0) {
        n++
        files[n] = fname
        cmd[n] = "cat " fname
    }

    # reading the first CpG from each sample file

    for (i = 1; i <= n; i++) {
        if ((cmd[i] | getline line) > 0) {
            split(line, f, "\t")
            cur_chr[i]=f[1]; cur_start[i]=f[2]+0; cur_end[i]=f[3]; cur_ms[i]=f[4]; cur_cov[i]=f[5]
            active[i]=1
        } else active[i]=0
    }
    while (1) {
        # finding the smallest CpG start position across all samples and stopping when every file is finished

        min_start=""
        for (i=1;i<=n;i++) if (active[i] && (min_start=="" || cur_start[i]<min_start)) min_start=cur_start[i]
        if (min_start=="") break

        # building one row for that CpG: the sample's value if it has this CpG, otherwise NA

        chrom_name=""; row_end=""; ms_line=""; cov_line=""
        for (i=1;i<=n;i++) {
            if (active[i] && cur_start[i]==min_start) {
                if (chrom_name=="") chrom_name=cur_chr[i]
                row_end=cur_end[i]
                ms_line=ms_line OFS cur_ms[i]
                cov_line=cov_line OFS cur_cov[i]

                # moving this sample to its next CpG, or closing its file when finished

                if ((cmd[i] | getline line) > 0) {
                    split(line, f, "\t")
                    cur_chr[i]=f[1]; cur_start[i]=f[2]+0; cur_end[i]=f[3]; cur_ms[i]=f[4]; cur_cov[i]=f[5]
                } else { active[i]=0; close(cmd[i]) }
            } else { ms_line=ms_line OFS "NA"; cov_line=cov_line OFS "NA" }
        }

        # writing the row to the methylation and coverage outputs

        print chrom_name OFS min_start OFS row_end ms_line > "ms.tsv"
        print chrom_name OFS min_start OFS row_end cov_line > "cov.tsv"
    }
    for (i=1;i<=n;i++) close(cmd[i])
}
