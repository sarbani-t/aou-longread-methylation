## CpG methylation extraction from ONT BAMs (All of Us v9) ##
# Running modkit (v0.6.4) pileup on each aligned BAM and writing one CpG methylation BED (bedMethyl) and bigWig per sample
# Samples are split into two groups by basecalling model:
#   5mC group: BAMs basecalled with 5mC-only models
#   5hmC group: BAMs basecalled with joint 5mC + 5hmC models
# Calls are restricted to reference CpG sites, with both strands combined into one record per CpG
# modkit's default confidence filtering is used (lowest-confidence calls, estimated per sample, are not counted)
# Inputs: matching lists of BAMs, BAM indexes and sample IDs for each group, and the GRCh38 no-alt reference
# Outputs: .bed.gz and .bw files per sample

version 1.0

workflow ont_modkit_bed_bw_full {
  input {
    Array[File] bams_5mc            # BAMs basecalled with 5mC-only models
    Array[File] bais_5mc            # matching indexes, same order
    Array[String] ids_5mc           # matching sample IDs, same order
    Array[File] bams_5hmc           # BAMs basecalled with joint 5mC + 5hmC models
    Array[File] bais_5hmc           # matching indexes, same order
    Array[String] ids_5hmc          # matching sample IDs, same order
    File reference_fasta            # GRCh38 no-alt reference
    File reference_fasta_fai        # reference index
  }

  # modkit pileup for the 5mC-only group, one task per sample.
  # Inputs: ONT BAM file with 5mC tags only and 5mC+5hmC tags together
  # Outputs: ONT BED files with methylation levels recorded from 5mC only
  scatter (i in range(length(bams_5mc))) {
    call modkit_pileup as mc_pileup {
      input:
        bam = bams_5mc[i],
        bai = bais_5mc[i],
        sample_id = ids_5mc[i],
        mod_code = "5mC",
        mod_tag = "5mC",            # restricting to extracting 5mC tags only from all files and not reading in 5hmC tags
        reference = reference_fasta,
        reference_fai = reference_fasta_fai
    }
  }

  # modkit pileup for the joint 5mC + 5hmC group, one task per sample
  # Inputs: ONT BAM files with only 5mC+5hmC tags together
  # Outputs: ONT BED files with methylation levels recorded from 5hmC only
  scatter (i in range(length(bams_5hmc))) {
    call modkit_pileup as hmc_pileup {
      input:
        bam = bams_5hmc[i],
        bai = bais_5hmc[i],
        sample_id = ids_5hmc[i],
        mod_code = "5hmC",
        mod_tag = "5hmC",         # restricting to extracting 5hmC tags only from all files and not reading in 5mC tags
        reference = reference_fasta,
        reference_fai = reference_fasta_fai
    }
  }

  # converting each BED to a bigWig for genome browser viewing
  scatter (bed in mc_pileup.bed) {
    call tobigwig as mc_bw {
      input: bed = bed, mod_code = "m", reference_fai = reference_fasta_fai
    }
  }
  scatter (bed in hmc_pileup.bed) {
    call tobigwig as hmc_bw {
      input: bed = bed, mod_code = "h", reference_fai = reference_fasta_fai
    }
  }

  output {
    Array[File] beds_5mc = mc_pileup.bed        # per-sample BEDs, 5mC-only group
    Array[File] beds_5hmc = hmc_pileup.bed      # per-sample BEDs, 5hmC-only group
    Array[File] bw_5mc = mc_bw.bw               # per-sample bigWigs, 5mC-only group
    Array[File] bw_5hmc = hmc_bw.bw             # per-sample bigWigs, 5hmC-only group
  }
}

# per-sample modkit pileup
task modkit_pileup {
  input {
    File bam
    File bai
    String sample_id
    String mod_code                 # modified base passed to --modified-bases
    String mod_tag                  # label used in output file names
    File reference
    File reference_fai
  }

  # CpG sites only (--cpg), both strands combined (--combine-strands), bgzip-compressed output
  command {
    modkit pileup ~{bam} ~{sample_id}.~{mod_tag}.bed.gz --modified-bases ~{mod_code} --cpg --combine-strands --reference ~{reference} --log ~{sample_id}.~{mod_tag}.log --bgzf
  }

  runtime {
    docker: "ontresearch/modkit"
    memory: "32 GB"
    cpu: 16
    disks: "local-disk 300 SSD"
    preemptible: 1                  # attempts on preemptible machines before switching to a standard one
  }

  output {
    File bed = "~{sample_id}.~{mod_tag}.bed.gz"   # output .bed.gz file per sample
  }
}

# per-sample bigWig conversion
task tobigwig {
  input {
    File bed
    String mod_code                 # single-letter modification code: m = 5mC, h = 5hmC
    File reference_fai
  }

  String out_name = basename(bed, ".bed.gz") + ".bw"

  command {
    modkit bedmethyl tobigwig ~{bed} ~{out_name} --mod-code ~{mod_code} -g ~{reference_fai} --negative-strand-values
  }

  runtime {
    docker: "ontresearch/modkit"
    memory: "12 GB"
    cpu: 4
    disks: "local-disk 250 SSD"
    preemptible: 2
  }

  output {
    File bw = "~{out_name}"         # output .bw file per sample
  }
}
