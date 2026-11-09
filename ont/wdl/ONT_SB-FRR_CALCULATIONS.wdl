## Strand bias (SB) and fraction of reliable reads (FRR) for ONT CpGs ##
# We calculate them using the 500 BEDs we regenerated using modkit by retaining strand information and counts are pooled across samples at each CpG.
# Step I  - per-sample pairing: matching each CpG's forward- and reverse-strand records within each sample
# Step II - batching sums: adding up strand-level counts across samples in batches
# Step III  - combining: adding up batch totals and calculating SB and FRR at each CpG
# SB  = |forward methylation rate - reverse methylation rate|, where each rate = 5mC calls / valid calls on that strand
# FRR = valid calls / (valid calls + failed calls), across both strands
# Output: sb_frr_pooled.tsv.gz (chrom, start, strand_bias, frr), used by ONT/scripts/ONT_QC-PIPELINE.py
# Uses three awk scripts per-step, kept in ONT/scripts/: PAIR.awk, SUM.awk, COMBINE_SUMS.awk
# WDL allows one workflow per file. To run the WDL, save each step as its own .wdl file and pass the awk scripts as inputs

version 1.0

#########################################################################################
## Step I: pairing forward- and reverse-strand records per sample ##
#########################################################################################

workflow ont_sb_frr {
  input {
    File manifest                   # paths to the 500 stranded BEDs, one per line
    String out_gs_dir               # output folder
    File pair_awk                   # ONT/scripts/PAIR.awk
  }

  Array[String] beds = read_lines(manifest)

  # one task per sample

  scatter (bed_gs in beds) {
    call per_sample { input: bed_gs = bed_gs, pair_awk = pair_awk, out_gs_dir = out_gs_dir }
  }

  output {
    Array[File] paired = per_sample.out   # per-sample paired strand counts
  }
}

# pairing strands for one sample: valid, 5mC and failed calls on each strand

task per_sample {
  input {
    String bed_gs
    File pair_awk
    String out_gs_dir
  }

  command {
    gsutil cp "~{bed_gs}" in.bed.gz
    zcat in.bed.gz | awk -f ~{pair_awk} > out.tsv
    gsutil cp out.tsv "~{out_gs_dir}/persample/$(basename ~{bed_gs} .5mC.stranded.bed.gz).tsv"
  }

  output { File out = "out.tsv" }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 2
    memory: "32G"
    disks: "local-disk 100 SSD"
    preemptible: 2
  }
}

#########################################################################################
## Step II: summing strand counts across samples in batches ##
#########################################################################################

workflow ont_sb_frr_batches {
  input {
    Array[Array[File]] batches      # per-sample files from Step I, grouped into batches
    File sum_awk                    # ONT/scripts/SUM.awk
    String out_gs_dir               # output folder
  }

  # one task per batch
  scatter (i in range(length(batches))) {
    call sum_batch {
      input:
        files = batches[i],
        batch_num = i,
        sum_awk = sum_awk,
        out_gs_dir = out_gs_dir
    }
  }

  output {
    Array[File] partial_sums = sum_batch.partial_sums   # per-batch summed counts
  }
}

# adding up counts at each CpG for one batch of samples

task sum_batch {
  input {
    Array[File] files
    Int batch_num
    File sum_awk
    String out_gs_dir
  }

  command {
    cat ~{sep=" " files} | awk -f ~{sum_awk} > batch_~{batch_num}_partial.tsv
    gsutil cp batch_~{batch_num}_partial.tsv "~{out_gs_dir}/batches/batch_~{batch_num}_partial.tsv"
  }

  output {
    File partial_sums = "batch_~{batch_num}_partial.tsv"
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 4
    memory: "70G"
    disks: "local-disk 300 SSD"
    preemptible: 1
  }
}

#########################################################################################
## Step III: combining batches and calculating SB and FRR ##
#########################################################################################

workflow ont_sb_frr_combine {
  input {
    Array[File] batch_partials      # per-batch sums from Step II
    File combine_awk                # ONT/scripts/COMBINE_SUMS.awk
    String out_gs_dir               # output folder
  }

  call combine {
    input: files = batch_partials, combine_awk = combine_awk, out_gs_dir = out_gs_dir
  }

  output { File result = combine.final_table }   # sb_frr_pooled.tsv.gz
}

# adding up all batches and writing SB and FRR per CpG
task combine {
  input {
    Array[File] files
    File combine_awk
    String out_gs_dir
  }

  command {
    cat ~{sep=" " files} | awk -f ~{combine_awk} > sb_frr_pooled.tsv
    gzip sb_frr_pooled.tsv
    gsutil cp sb_frr_pooled.tsv.gz "~{out_gs_dir}/sb_frr_pooled.tsv.gz"
  }

  output { File final_table = "sb_frr_pooled.tsv.gz" }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 4
    memory: "70G"
    disks: "local-disk 300 SSD"
    preemptible: 1
  }
}
