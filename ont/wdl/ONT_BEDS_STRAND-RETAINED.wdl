## Re-running modkit (v0.6.4) without combining strands on 500 randomly selected ONT samples (selected with ONT/scripts/SELECT_SBFRR_SAMPLES.py) ##
# We need these strand-level counts to calculate Strand bias (SB) and Fraction of Reliable Reads (FRR) for ONT CpGs as the main ONT BEDs combine both strands.

# Extraction of ONT-BED files with strand information retained using modkit pileup on each of the 500 BAMs, one record per CpG per strand

version 1.0

workflow ont_modkit_bed_5mc_stranded {
  input {
    Array[File] bams_5mc            # BAMs of the 500 selected samples
    Array[File] bais_5mc            # matching indexes, same order
    Array[String] ids_5mc           # matching sample IDs, same order
    File reference_fasta            # GRCh38 no-alt reference
    File reference_fasta_fai        # reference index
  }

  # one task per sample
  scatter (i in range(length(bams_5mc))) {
    call modkit_pileup {
      input:
        bam = bams_5mc[i],
        bai = bais_5mc[i],
        sample_id = ids_5mc[i],
        reference = reference_fasta,
        reference_fai = reference_fasta_fai
    }
  }

  output {
    Array[File] beds_5mc = modkit_pileup.bed     # per-sample stranded BEDs
  }
}

# per-sample modkit pileup at CpG sites, strands kept separate (no --combine-strands)
task modkit_pileup {
  input {
    File bam
    File bai
    String sample_id
    File reference
    File reference_fai
  }

  command {
    modkit pileup ~{bam} ~{sample_id}.5mC.stranded.bed.gz --modified-bases 5mC --cpg --reference ~{reference} --log ~{sample_id}.5mC.log --bgzf
  }

  runtime {
    docker: "ontresearch/modkit"
    memory: "64 GB"
    cpu: 16
    disks: "local-disk 500 SSD"
    preemptible: 1                  # attempts on preemptible machines before switching to a standard one
  }

  output {
    File bed = "~{sample_id}.5mC.stranded.bed.gz"   # output stranded .bed.gz per sample
  }
}
