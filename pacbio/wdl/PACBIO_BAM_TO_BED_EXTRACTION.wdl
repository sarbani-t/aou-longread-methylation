version 1.0

# CpG methylation extraction from PacBio HiFi BAMs (All of Us v9)
# Running pb-CpG-tools (v2.3.2) on each aligned, unphased BAM and writing one combined (both strands) CpG methylation BED per sample
# Inputs: two text files listing BAM and BAI paths, one per line, in the same order
# Outputs: .bed and .bw files per sample

workflow aou_pb_cpg_v9_GRCh38 {
  input {
    File bam_list            # one BAM path per line
    File bai_list            # matching BAI paths, same order as bam_list
    String output_prefix_gs  # not using inside the workflow but kept for submission bookkeeping
    Int threads = 16         # cpu
    Int min_mapq = 10        # mapping quality    
    Int min_coverage = 4     # total coverage - unphased
    Int disk_gb = 200        # disk space
  }

  Array[String] bam_paths = read_lines(bam_list)
  Array[String] bai_paths = read_lines(bai_list)

  # running one task per sample (scatter) #

  scatter (i in range(length(bam_paths))) {
    File bam = bam_paths[i]
    File bai = bai_paths[i]

    # sample ID = BAM file name without the folder and the .bam extension

    String bam_file = sub(bam_paths[i], "^.*/", "")
    String sample_id = sub(bam_file, "\\.[Bb][Aa][Mm]$", "")

    call pb_cpg_one {
      input:
        sample_id = sample_id, bam = bam, bai = bai,
        threads = threads, min_mapq = min_mapq,
        min_cov = min_coverage, disk_gb = disk_gb
    }
  }

  output {
    Array[File] combined_bed = pb_cpg_one.combined_bed
    Array[File] combined_bw  = pb_cpg_one.combined_bw
    Array[File] run_log      = pb_cpg_one.run_log
  }
}

# per-sample pb-CpG-tools run #

task pb_cpg_one {
  input {
    String sample_id
    File bam
    File bai
    Int threads
    Int min_mapq
    Int min_cov
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    set -x

    # linking the BAM and index under a clean sample name
    # (index linked under both .bam.bai and .bai so the tool finds it either way)

    ln -sf "~{bam}" "~{sample_id}.bam"
    ln -sf "~{bai}" "~{sample_id}.bam.bai" || true
    ln -sf "~{bai}" "~{sample_id}.bai" || true

    # model-based pileup, de novo CpG sites, both strands combined

    aligned_bam_to_cpg_scores \
      --bam "~{sample_id}.bam" \
      --output-prefix "~{sample_id}.GRCh38" \
      --model "/opt/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite" \
      --threads ~{threads} \
      --min-mapq ~{min_mapq} \
      --min-coverage ~{min_cov} \
      --pileup-mode model \
      --modsites-mode denovo \
      2>&1 | tee "~{sample_id}.pb_cpg.log"

    # listing of outputs in the log
    ls -lh *.bed *.bw *.log
  >>>

  output {
    File combined_bed = "~{sample_id}.GRCh38.combined.bed"       # output .bed file per-sample
    File combined_bw  = "~{sample_id}.GRCh38.combined.bw"        # output .bw file per-sample
    File run_log      = "~{sample_id}.pb_cpg.log"                # output .log file per-sample
  }

  runtime {
    docker: "mgibio/pb-cpg-tools:2.3.2"        # pb-CpG-tools version 2.3.2 docker
    cpu: threads
    memory: "32G"
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 3                             # attempts on preemptible machines before switching to a standard one
  }
}
