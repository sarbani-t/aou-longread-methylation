## Merging per-sample BEDs into CpG x sample matrices (PacBio) ##
# pb-CpG-tools writes one methylation BED per sample, but analyses need one table per chromosome with CpGs as rows and samples as columns.
# Building that table directly from all PacBio genome-wide files is too large for one machine, so it is done in three steps:
# Step I   - split: each sample's BED is split by chromosome into a methylation file and a coverage file, so each chromosome can be processed separately.
# Step II  - batch merge: for each chromosome, samples are grouped into batches of 1,000 and each batch is merged into one matrix, keeping each job small.
# Step III - final merge: for each chromosome, all batch matrices are merged into one matrix across all samples, with NA where a sample has no value at a CpG.
# Methylation and coverage are handled in parallel at every step, generating two matching matrices per chromosome:
# <chrom>.mod_score.merged.matrix.tsv.gz (methylation) and <chrom>.coverage.merged.matrix.tsv.gz (coverage)

version 1.0

#########################################################################################
## STEP-I: Splitting per-sample CpG methylation BEDs into per-chromosome bedgraphs (PacBio) ##
#########################################################################################

# Each combined BED from pb-CpG-tools is split by autosome (chr1-22) into two bedgraphs:
# 1. mod_score: methylation estimate (BED column 4 in .bed, model-based, 0-100)
# 2. coverage:  read coverage (BED column 6 in .bed)
# Inputs: a text file listing combined BED paths, one per line, and two output folders
# Outputs: sorted bedgraphs in <bedgraph_dir>/{mod_score,coverage}/<chrom>/ and a sample manifest used by the merge step (actual path appears in AoU Controlled-Tier Workspace)
# Replace YOUR_GOOGLE_PROJECT with your Google billing project

workflow pb_split_bedgraphs {
  input {
    File   bed_manifest          # one combined BED path per line
    String bedgraph_dir          # output folder for per-chromosome bedgraphs
    String manifest_out_dir      # output folder for the sample manifest

    Int    split_disk_gb = 60    # disk space
    String split_mem     = "6 GB" # memory
  }

  Array[String] beds = read_lines(bed_manifest)

  # running one task per sample (scatter)

  scatter (bed_gs in beds) {
    # sample ID = BED file name without the folder and the .GRCh38.combined.bed suffix
    String bed_file  = sub(bed_gs, "^.*/", "")
    String sample_id = sub(bed_file, "\\.GRCh38\\.combined\\.bed$", "")

    call split_one {
      input:
        bed_gs       = bed_gs,
        sample_id    = sample_id,
        bedgraph_dir = bedgraph_dir,
        disk_gb      = split_disk_gb,
        memory       = split_mem
    }
  }

  # writing the list of split samples once all samples are done
  call write_manifest {
    input:
      sample_ids = split_one.sample_id_out,
      out_dir    = manifest_out_dir
  }

  output {
    String sample_manifest = write_manifest.manifest_gs              # path to the sample manifest
    Int    n_samples_split = length(split_one.sample_id_out)         # number of samples split
  }
}

# splitting one sample's BED by chromosome and metric
task split_one {
  input {
    String bed_gs
    String sample_id
    String bedgraph_dir
    Int disk_gb
    String memory
  }

  command <<<
    set -euo pipefail

    # copying the sample's BED into the task
    gsutil -u YOUR_GOOGLE_PROJECT cp "~{bed_gs}" input.bed

    # making one folder per chromosome for each metric
    mkdir -p mod_score coverage

    all_chroms="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22"

    for chrom in ${all_chroms}; do
      mkdir -p "mod_score/${chrom}" "coverage/${chrom}"
    done

    # keeping autosomes and rows with valid coordinates only
    # writing methylation (column 4) and coverage (column 6) to separate files per chromosome

    awk '
      BEGIN { OFS = "\t" }
      $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
      $2 ~ /^[0-9]+$/ &&
      $3 ~ /^[0-9]+$/ {
        print $1, $2, $3, $4 > ($1 ".mod_score.bg")
        print $1, $2, $3, $6 > ($1 ".coverage.bg")
      }
    ' input.bed

    # sorting each file by position and moving it into its folder
    # an empty file is created if a chromosome has no CpGs, so every sample has all 22 files

    for chrom in ${all_chroms}; do
      for tag in mod_score coverage; do
        f="${chrom}.${tag}.bg"
        if [[ ! -f "${f}" ]]; then touch "${f}"; fi
        if [[ -s "${f}" ]]; then
          LC_ALL=C sort -k1,1 -k2,2n -k3,3n "${f}" -o "${f}"
        fi
        mv "${f}" "${tag}/${chrom}/~{sample_id}.${chrom}.bedgraph"
      done
    done

    # copying bedgraphs back to the bucket
    gsutil -u YOUR_GOOGLE_PROJECT -m cp -r mod_score "~{bedgraph_dir}/"
    gsutil -u YOUR_GOOGLE_PROJECT -m cp -r coverage  "~{bedgraph_dir}/"

    # marking the task as complete
    printf 'completed\n' > done.txt
  >>>

  output {
    String sample_id_out = sample_id                 # sample ID passed on to the manifest
    String done = read_string("done.txt")            # completion flag
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 1
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 2                                   # attempts on preemptible machines before switching to a standard one
    maxRetries: 1                                    # number of retries if the task fails
  }
}

# writing the sample manifest (input to the merge step)
task write_manifest {
  input {
    Array[String] sample_ids
    String out_dir
  }

  File manifest_file = write_lines(sample_ids)

  command <<<
    set -euo pipefail
    gsutil -u YOUR_GOOGLE_PROJECT cp ~{manifest_file} ~{out_dir}/sample_manifest.txt
    echo "~{out_dir}/sample_manifest.txt"
  >>>

  output {
    String manifest_gs = read_string(stdout())       # manifest path in the bucket
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 1
    memory: "2 GB"
    disks: "local-disk 10 HDD"
    preemptible: 2
    maxRetries: 1
  }
}

#########################################################################################

# Merging per-chromosome bedgraphs into CpG x sample matrices (PacBio)
# Two workflows run one after the other:
##   Step II (pb_gather_and_union_by_chrom): for each chromosome, splitting samples into batches of 1,000 and merging each batch into a batch-level matrix  ##
##   Step III (pb_merge_by_chrom): for each chromosome, merging all batch-level matrices into one matrix across all samples  ##
# Methylation and coverage are kept as separate matrices throughout:
#   methylation matrices: <chrom>.mod_score.merged.matrix.tsv.gz
#   coverage matrices:    <chrom>.coverage.merged.matrix.tsv.gz
# Rows are CpGs (chr, start, end), columns are samples, and CpGs not observed in a sample are NA
# WDL allows one workflow per file, so to run, save each step as its own .wdl file
# Replace YOUR_GOOGLE_PROJECT with your Google billing project

#########################################################################################
## Step II: batch-level matrices per chromosome ##
#########################################################################################

workflow pb_gather_and_union_by_chrom {
  input {
    File   sample_manifest       # sample IDs, one per line (from pb_split_bedgraphs)
    String bedgraph_dir          # folder with {mod_score,coverage}/<chrom>/ bedgraphs

    Array[String] chroms = [
      "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10",
      "chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19",
      "chr20","chr21","chr22"
    ]

    Int batch_size = 1000        # samples per batch

    Int    gather_disk_gb = 300   # disk space
    String gather_mem     = "16 GB"
    Int    gather_cpu     = 2

    Int    union_disk_gb = 120
    String union_mem     = "40 GB"
    Int    union_cpu     = 4
  }

  # splitting the sample manifest into batches
  call prepare_batches {
    input:
      sample_manifest = sample_manifest,
      batch_size      = batch_size
  }

  # for each chromosome and each batch: copying the batch's bedgraphs, then merging them into one matrix
  scatter (chrom in chroms) {

    scatter (batch_manifest in prepare_batches.batch_manifests) {
      call gather_batch {
        input:
          chrom          = chrom,
          batch_manifest = batch_manifest,
          bedgraph_dir   = bedgraph_dir,
          disk_gb        = gather_disk_gb,
          memory         = gather_mem,
          cpu            = gather_cpu
      }

      call union_files {
        input:
          chrom          = chrom,
          modscore_files = gather_batch.modscore_files,
          coverage_files = gather_batch.coverage_files,
          batch_tag      = gather_batch.batch_tag,
          disk_gb        = union_disk_gb,
          memory         = union_mem,
          cpu            = union_cpu
      }
    }
  }

  output {
    # outer index = chromosome (same order as chroms), inner index = batch
    # these resolved paths are used to build the input for step III
    Array[Array[File]] modscore_batch_matrices = union_files.modscore_batch_matrix   # methylation batch matrices
    Array[Array[File]] coverage_batch_matrices = union_files.coverage_batch_matrix   # coverage batch matrices
    Array[String]      chroms_out              = chroms
  }
}

# splitting the sample manifest into files of batch_size samples each
task prepare_batches {
  input {
    File sample_manifest
    Int  batch_size
  }

  command <<<
    set -euo pipefail
    split -l ~{batch_size} -d -a 4 --additional-suffix=.txt ~{sample_manifest} batch_
  >>>

  output {
    Array[File] batch_manifests = glob("batch_*.txt")
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 1
    memory: "2 GB"
    disks: "local-disk 10 HDD"
    preemptible: 2
    maxRetries: 1
  }
}

# copying one batch's bedgraphs for one chromosome, for both metrics
task gather_batch {
  input {
    String chrom
    File   batch_manifest
    String bedgraph_dir
    Int    disk_gb
    String memory
    Int    cpu
  }

  command <<<
    set -euo pipefail

    n_manifest=$(wc -l < ~{batch_manifest})
    echo "batch_manifest line count: ${n_manifest}"

    for metric in mod_score coverage; do
      mkdir -p "bg_${metric}"

      # building the bedgraph path for each sample in the batch
      awk -v dir="~{bedgraph_dir}/${metric}/~{chrom}" '{print dir"/"$1".~{chrom}.bedgraph"}' \
        ~{batch_manifest} > "paths_${metric}.txt"

      n_paths=$(wc -l < "paths_${metric}.txt")
      echo "${metric}: paths_${metric}.txt has ${n_paths} lines (expected ${n_manifest})"

      mapfile -t src_files < "paths_${metric}.txt"
      echo "${metric}: array has ${#src_files[@]} entries"

      gsutil -u YOUR_GOOGLE_PROJECT -m cp "${src_files[@]}" "bg_${metric}/"

      # stopping if any sample's bedgraph is missing
      n_expected=${n_manifest}
      n_found=$(ls "bg_${metric}" | wc -l)
      echo "${metric}: expected ${n_expected}, found ${n_found}"

      if [[ "${n_found}" -ne "${n_expected}" ]]; then
        echo "ERROR: ${metric}: expected ${n_expected}, found ${n_found}" >&2
        exit 1
      fi
    done
  >>>

  output {
    Array[File] modscore_files = glob("bg_mod_score/*.bedgraph")   # methylation bedgraphs
    Array[File] coverage_files = glob("bg_coverage/*.bedgraph")    # coverage bedgraphs
    String       batch_tag     = basename(batch_manifest, ".txt")
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: cpu
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 2
    maxRetries: 2
  }
}

# merging one batch's bedgraphs into a matrix with bedtools unionbedg, separately for methylation and coverage
task union_files {
  input {
    String chrom
    Array[File] modscore_files
    Array[File] coverage_files
    String batch_tag
    Int    disk_gb
    String memory
    Int    cpu
  }

  command <<<
    set -euo pipefail

    build_matrix() {
      local metric="$1"
      shift
      local files=("$@")

      # header: chr, start, end, then one column per sample (<sample_id>_<metric>)
      printf 'chr\tstart\tend' > "header_${metric}.tsv"
      for f in "${files[@]}"; do
        bn=$(basename "${f}")
        sid="${bn%.~{chrom}.bedgraph}"
        printf '\t%s_%s' "${sid}" "${metric}" >> "header_${metric}.tsv"
      done
      printf '\n' >> "header_${metric}.tsv"

      # union of all CpGs in the batch; NA where a sample has no value
      bedtools unionbedg -filler NA -i "${files[@]}" > "body_${metric}.tsv"

      { cat "header_${metric}.tsv"; cat "body_${metric}.tsv"; } | \
        gzip -c > "~{chrom}.~{batch_tag}.${metric}.matrix.tsv.gz"
    }

    ms_files=(~{sep=" " modscore_files})
    cov_files=(~{sep=" " coverage_files})

    build_matrix "mod_score" "${ms_files[@]}"     # methylation matrix
    build_matrix "coverage" "${cov_files[@]}"     # coverage matrix
  >>>

  output {
    File modscore_batch_matrix = "~{chrom}.~{batch_tag}.mod_score.matrix.tsv.gz"   # methylation batch matrix
    File coverage_batch_matrix = "~{chrom}.~{batch_tag}.coverage.matrix.tsv.gz"    # coverage batch matrix
  }

  runtime {
    docker: "staphb/bedtools:2.31.1"
    cpu: cpu
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 2
    maxRetries: 2
  }
}

#########################################################################################
## Step III: merging batch-level matrices into one matrix per chromosome ##
#########################################################################################

workflow pb_merge_by_chrom {
  input {
    Array[String] chroms
    Map[String, Array[File]] modscore_batches_by_chrom   # chromosome -> methylation batch matrices from step II
    Map[String, Array[File]] coverage_batches_by_chrom   # chromosome -> coverage batch matrices from step II
    String out_gs_dir                                    # output folder for final matrices

    Int    merge_disk_gb = 600
    String merge_mem     = "32 GB"
    Int    merge_cpu     = 4
  }

  # running one merge per chromosome
  scatter (chrom in chroms) {
    call merge_chr_batches {
      input:
        chrom            = chrom,
        modscore_batches = modscore_batches_by_chrom[chrom],
        coverage_batches = coverage_batches_by_chrom[chrom],
        out_gs_dir       = out_gs_dir,
        cpu              = merge_cpu,
        memory           = merge_mem,
        disk_gb          = merge_disk_gb
    }
  }

  output {
    Array[File] modscore_matrices = merge_chr_batches.modscore_tsv_gz   # final methylation matrices
    Array[File] coverage_matrices = merge_chr_batches.coverage_tsv_gz   # final coverage matrices
  }
}

# merging all batch matrices for one chromosome
task merge_chr_batches {
  input {
    String chrom
    Array[File] modscore_batches
    Array[File] coverage_batches
    String out_gs_dir
    Int    cpu
    String memory
    Int    disk_gb
  }

  command <<<
    set -euo pipefail

    # streaming merge: reading all batch matrices line by line in genomic order, writing each CpG once with values from every batch and NA for batches without that CpG
    # memory use stays constant regardless of the number of samples
    cat > merge.awk << 'AWKEOF'
BEGIN {
    OFS = "\t"
    n = ARGC - 1
    for (i = 1; i <= n; i++) {
        cmd[i] = "zcat " ARGV[i]
    }

    # combined header: chr, start, end, then sample columns from each batch in order
    out_header = "chr\tstart\tend"
    for (i = 1; i <= n; i++) {
        if ((cmd[i] | getline hdr) <= 0) {
            print "ERROR: cannot read header from " ARGV[i] > "/dev/stderr"
            exit 1
        }
        ncol = split(hdr, hcols, "\t")
        ncols_per_file[i] = ncol - 3
        for (j = 4; j <= ncol; j++) out_header = out_header OFS hcols[j]
    }
    print out_header

    # reading the first CpG from each batch
    for (i = 1; i <= n; i++) {
        if ((cmd[i] | getline line) > 0) {
            t1 = index(line, "\t")
            t2 = index(substr(line, t1 + 1), "\t") + t1
            t3 = index(substr(line, t2 + 1), "\t") + t2
            cur_chr[i] = substr(line, 1, t1 - 1)
            cur_start[i] = substr(line, t1 + 1, t2 - t1 - 1) + 0
            cur_end[i] = substr(line, t2 + 1, t3 - t2 - 1)
            cur_val[i] = substr(line, t3 + 1)
            active[i] = 1
        } else {
            active[i] = 0
        }
    }

    # writing the smallest start position across batches, then advancing those batches
    chrom_name = ""
    n_rows = 0
    while (1) {
        min_start = ""
        for (i = 1; i <= n; i++) {
            if (active[i] && (min_start == "" || cur_start[i] < min_start)) min_start = cur_start[i]
        }
        if (min_start == "") break

        row_end = ""
        out_line = ""
        for (i = 1; i <= n; i++) {
            if (active[i] && cur_start[i] == min_start) {
                if (chrom_name == "") chrom_name = cur_chr[i]
                row_end = cur_end[i]
                out_line = out_line OFS cur_val[i]

                if ((cmd[i] | getline line) > 0) {
                    t1 = index(line, "\t")
                    t2 = index(substr(line, t1 + 1), "\t") + t1
                    t3 = index(substr(line, t2 + 1), "\t") + t2
                    cur_chr[i] = substr(line, 1, t1 - 1)
                    cur_start[i] = substr(line, t1 + 1, t2 - t1 - 1) + 0
                    cur_end[i] = substr(line, t2 + 1, t3 - t2 - 1)
                    cur_val[i] = substr(line, t3 + 1)
                } else {
                    active[i] = 0
                    close(cmd[i])
                }
            } else {
                # batch has no value at this CpG: filling its sample columns with NA
                na_block = ""
                for (k = 1; k <= ncols_per_file[i]; k++) na_block = na_block OFS "NA"
                out_line = out_line na_block
            }
        }
        print chrom_name OFS min_start OFS row_end out_line
        n_rows++
        if (n_rows % 500000 == 0) print "progress: " n_rows " rows" > "/dev/stderr"
    }

    for (i = 1; i <= n; i++) close(cmd[i])
    print "DONE: wrote " n_rows " rows" > "/dev/stderr"
    exit 0
}
AWKEOF

    ms_files=(~{sep=" " modscore_batches})
    cov_files=(~{sep=" " coverage_batches})

    # methylation matrix
    echo "Starting mod_score merge for ~{chrom}..."
    awk -f merge.awk "${ms_files[@]}" 2> ms_progress.log | gzip -c > "~{chrom}.mod_score.merged.matrix.tsv.gz"
    cat ms_progress.log

    # coverage matrix
    echo "Starting coverage merge for ~{chrom}..."
    awk -f merge.awk "${cov_files[@]}" 2> cov_progress.log | gzip -c > "~{chrom}.coverage.merged.matrix.tsv.gz"
    cat cov_progress.log

    # copying final matrices to the bucket
    gsutil -u YOUR_GOOGLE_PROJECT cp "~{chrom}.mod_score.merged.matrix.tsv.gz" "~{out_gs_dir}/~{chrom}.mod_score.merged.matrix.tsv.gz"
    gsutil -u YOUR_GOOGLE_PROJECT cp "~{chrom}.coverage.merged.matrix.tsv.gz" "~{out_gs_dir}/~{chrom}.coverage.merged.matrix.tsv.gz"
  >>>

  output {
    File modscore_tsv_gz = "~{chrom}.mod_score.merged.matrix.tsv.gz"    # final methylation matrix
    File coverage_tsv_gz = "~{chrom}.coverage.merged.matrix.tsv.gz"     # final coverage matrix
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: cpu
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 0                                    # standard machines only (as this is a long-running merge)
    maxRetries: 1
  }
}
