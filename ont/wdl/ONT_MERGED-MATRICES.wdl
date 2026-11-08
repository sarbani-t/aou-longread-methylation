## Building CpG x sample matrices from per-sample ONT BEDs ##
# Merging is done in two steps:
# Step I  - split: each sample's 5mC BED is split by chromosome, keeping methylation (bedMethyl column 11, percent of valid calls that are 5mC)
#           and coverage (bedMethyl column 10, number of valid calls)
# Step II - merge: for each chromosome, all samples' files are merged into one methylation matrix and one coverage matrix,
#           with NA where a sample has no value at a CpG
# Final matrices: <chrom>.mod_score.merged.matrix.tsv.gz (methylation) and <chrom>.coverage.merged.matrix.tsv.gz (coverage)
# Step II uses one awk script, kept in ONT/scripts/: ONT_MERGE.awk
# WDL allows one workflow per file. To run the WDL, save each step as its own .wdl file and pass the awk script as an input

version 1.0

#########################################################################################
## Step I: splitting per-sample BEDs by chromosome ##
#########################################################################################

workflow ont_merge_5mc_by_chrom {
  input {
    String bed_base_gs            # folder with per-sample *.5mC.bed.gz files from modkit
    String out_gs_dir             # output folder for matrices
    Array[String] chroms = ["chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19","chr20","chr21","chr22"]
    Int disk_scatter_gb = 450     # disk space per split task
    Int disk_merge_gb = 3000      # disk space per merge task
    String mem_scatter = "8G"
    String mem_merge = "96G"
  }

  # listing all 5mC BEDs in the folder

  call list_beds { input: bed_base_gs = bed_base_gs }
  Array[String] beds = read_lines(list_beds.bed_paths)

  # for each chromosome: splitting every sample, then merging

  scatter (chrom in chroms) {
    scatter (i in range(length(beds))) {
      # sample ID = BED file name without the folder and the .5mC.bed.gz suffix
      String bed_gs = beds[i]
      String bed_file = sub(bed_gs, "^.*/", "")
      String sample_id = sub(bed_file, "\\.5mC\\.bed\\.gz$", "")
      call chr_one_sample {
        input:
          bed_gs = bed_gs,
          sample_id = sample_id,
          chrom = chrom,
          disk_gb = disk_scatter_gb,
          memory = mem_scatter
      }
    }
    call merge_chr {
      input:
        chrom = chrom,
        sample_ids = chr_one_sample.sample_id_out,
        files = chr_one_sample.chrom_tsv,
        out_gs_dir = out_gs_dir,
        disk_gb = disk_merge_gb,
        memory = mem_merge
    }
  }

  output {
    Array[File] modscore_matrices = merge_chr.modscore_tsv_gz    # methylation matrices
    Array[File] coverage_matrices = merge_chr.coverage_tsv_gz    # coverage matrices
  }
}

# listing per-sample 5mC BED paths
task list_beds {
  input { String bed_base_gs }
  command <<<
    set -euo pipefail
    gsutil ls "~{bed_base_gs}/*.5mC.bed.gz" | sort -u > bed_paths.txt
  >>>
  output { File bed_paths = "bed_paths.txt" }
  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 1
    memory: "4G"
    disks: "local-disk 20 HDD"
    preemptible: 2                # attempts on preemptible machines before switching to a standard one
  }
}

# keeping one chromosome from one sample's BED: chr, start, end, methylation (column 11), coverage (column 10)
task chr_one_sample {
  input {
    String bed_gs
    String sample_id
    String chrom
    Int disk_gb
    String memory
  }
  command <<<
    set -euo pipefail
    gsutil cp "~{bed_gs}" in.bed.gz
    zcat in.bed.gz | awk -v CHR="~{chrom}" 'BEGIN{OFS="\t"} $1==CHR {print $1,$2,$3,$11,$10}' > "~{sample_id}.~{chrom}.tsv"
  >>>
  output {
    File chrom_tsv = "~{sample_id}.~{chrom}.tsv"    # per-sample, per-chromosome file
    String sample_id_out = sample_id
  }
  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 1
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 2
  }
}

#########################################################################################
## Step II: merging per-chromosome files into final matrices ##
#########################################################################################

workflow ont_final_merge_5mc {
  input {
    Array[String] chroms
    Array[File] manifests         # one per chromosome: paths to that chromosome's per-sample files from Step I
    Array[String] sample_ids      # sample IDs for the header, in the same order as the files in each manifest
    String out_gs_dir             # output folder for final matrices
    File merge_awk                # ONT/scripts/ONT_MERGE.awk
  }

  # one merge per chromosome
  scatter (i in range(length(chroms))) {
    call merge_chr {
      input:
        chrom = chroms[i],
        manifest = manifests[i],
        sample_ids = sample_ids,
        out_gs_dir = out_gs_dir,
        merge_awk = merge_awk
    }
  }

  output {
    Array[File] modscore_matrices = merge_chr.modscore_tsv_gz    # final methylation matrices
    Array[File] coverage_matrices = merge_chr.coverage_tsv_gz    # final coverage matrices
  }
}

# merging all samples' files for one chromosome
task merge_chr {
  input {
    String chrom
    File manifest
    Array[String] sample_ids
    String out_gs_dir
    File merge_awk
  }
  command {
    set -euo pipefail

    # raising the open-file limit so all sample files can be read at once
    ulimit -n 4096

    # copying each sample's file and recording local names in manifest order
    while read -r f; do gsutil cp "$f" .; basename "$f" >> local_names.txt; done < ~{manifest}

    # stopping if any file failed to copy
    n_expected=$(wc -l < ~{manifest})
    n_downloaded=$(wc -l < local_names.txt)
    if [ "$n_downloaded" -ne "$n_expected" ]; then
      echo "ERROR: expected $n_expected files, only got $n_downloaded" >&2
      exit 1
    fi

    # streaming merge (writes ms.tsv and cov.tsv)
    awk -f ~{merge_awk}

    # header: chr, start, end, then sample IDs
    printf 'chr\tstart\tend' > header.txt
    for s in ~{sep=" " sample_ids}; do printf '\t%s' "$s" >> header.txt; done
    printf '\n' >> header.txt

    cat header.txt ms.tsv | gzip -c > "~{chrom}.mod_score.merged.matrix.tsv.gz"
    cat header.txt cov.tsv | gzip -c > "~{chrom}.coverage.merged.matrix.tsv.gz"
    gsutil cp "~{chrom}.mod_score.merged.matrix.tsv.gz" "~{chrom}.coverage.merged.matrix.tsv.gz" "~{out_gs_dir}/"
  }
  output {
    File modscore_tsv_gz = "~{chrom}.mod_score.merged.matrix.tsv.gz"    # final methylation matrix
    File coverage_tsv_gz = "~{chrom}.coverage.merged.matrix.tsv.gz"     # final coverage matrix
  }
  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 4
    memory: "250G"
    disks: "local-disk 800 SSD"
    preemptible: 0
  }
}
