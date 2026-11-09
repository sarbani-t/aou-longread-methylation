## Principal component analysis (PCA) of the PacBio methylation matrices ##
# PCA is run on the 1 million CpGs with the highest variance across samples with complete age and ancestry data.
# Step I   - variance (WDL): per-CpG variance across the selected samples, per chromosome
# Step II  - selection (Downstream_analysis/python/PACBIO_PCA_TOP-1M-CPGS.py): removing SNP-CpG CpGs, choosing the
#            top 1M CpGs by variance, plotting the per-CpG SD distribution, and writing per-chromosome coordinate lists
# Step III - extraction (WDL): pulling the top 1M CpGs for the selected samples from each chromosome's matrix
# Step IV  - concatenation (Downstream_analysis/bash/PACBIO_PCA_CONCAT.sh): joining the 22 extracted pieces into one matrix
# Step V   - PCA (WDL + Downstream_analysis/R/PACBIO_PCA.R): centering each CpG on its mean and computing the top 50 PCs
#            from the sample x sample cross-product matrix (equivalent to prcomp, but feasible for this many samples)
# Step VI  - variance explained (Downstream_analysis/python/PACBIO_PCA_VARIANCE_EXPLAINED.py): elbow plot of the top 50 PCs
# Uses two awk scripts, kept in Downstream_analysis/scripts/: PACBIO_VARIANCE.awk, PACBIO_EXTRACT_TOP-CPGS.awk
# WDL allows one workflow per file. To run the WDL, save each step as its own .wdl file and pass the scripts as inputs

version 1.0

#########################################################################################
## Step I: per-CpG variance across selected samples ##
#########################################################################################

workflow compute_variance_wf {
  input {
    Array[File] matrix_files        # per-chromosome imputed methylation matrices
    Array[String] chr_names         # chromosome names, same order as matrix_files
    File awk_script                 # Downstream_analysis/scripts/PB_VARIANCE.awk
    File col_idx                    # column numbers of the selected samples, one per line
  }

  # one task per chromosome

  scatter (i in range(length(matrix_files))) {
    call compute_variance {
      input: matrix_file = matrix_files[i], awk_script = awk_script, col_idx = col_idx, chr_name = chr_names[i]
    }
  }

  output {
    Array[File] variance_tables = compute_variance.var_table   # chr, start, end, variance per CpG
  }
}

# variance of each CpG across the selected samples for one chromosome

task compute_variance {
  input {
    File matrix_file
    File awk_script
    File col_idx
    String chr_name
  }

  command {
    zcat ~{matrix_file} | awk -v idxfile=~{col_idx} -f ~{awk_script} | gzip > ~{chr_name}.var.tsv.gz
  }

  output {
    File var_table = "~{chr_name}.var.tsv.gz"
  }

  runtime {
    docker: "ubuntu:22.04"
    memory: "8 GB"
    cpu: 2
    disks: "local-disk 500 SSD"
  }
}

#########################################################################################
## Step III: extracting the top 1M CpGs for the selected samples ##
#########################################################################################

workflow extract_matrix_wf {
  input {
    Array[File] matrix_files        # per-chromosome imputed methylation matrices
    Array[File] coord_files         # per-chromosome lists of top CpGs from Step II, same order
    Array[String] chr_names         # chromosome names, same order
    File awk_script                 # Downstream_analysis/scripts/PACBIO_EXTRACT_TOP_CPGS.awk
    File col_idx                    # column numbers of the selected samples (same file as Step I)
  }

  # one task per chromosome

  scatter (i in range(length(matrix_files))) {
    call extract_matrix {
      input: matrix_file = matrix_files[i], awk_script = awk_script,
             col_idx = col_idx, coord_file = coord_files[i], chr_name = chr_names[i]
    }
  }

  output {
    Array[File] slices = extract_matrix.slice    # per-chromosome matrices of the top CpGs
  }
}

# keeping the top CpGs and selected sample columns for one chromosome

task extract_matrix {
  input {
    File matrix_file
    File awk_script
    File col_idx
    File coord_file
    String chr_name
  }

  command {
    zcat ~{matrix_file} | awk -v idxfile=~{col_idx} -v coordfile=~{coord_file} -f ~{awk_script} | gzip > ~{chr_name}.top1m.tsv.gz
  }

  output {
    File slice = "~{chr_name}.top1m.tsv.gz"
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 2
    memory: "8 GB"
    disks: "local-disk 500 HDD"
  }
}

#########################################################################################
## Step V: PCA on the top 1M CpGs ##
#########################################################################################

workflow pca_only_wf {
  input {
    File matrix_file                # top 1M CpG matrix from Step IV
    File pca_script                 # Downstream_analysis/R/PB_PCA.R
    File pkg_archive                # R packages (data.table, sva) installed into one folder and archived as .tar.gz
  }

  call run_pca { input: matrix_file = matrix_file, pca_script = pca_script, pkg_archive = pkg_archive }

  output {
    File pc_scores = run_pca.pc_scores                     # samples x 50 PC scores
    File loadings = run_pca.loadings                       # CpGs x 50 loadings
    File variance_explained = run_pca.variance_explained   # standard deviation of each of the 50 PCs
    File matrix_rds = run_pca.matrix_rds                   # uncentered matrix saved as .rds for later use
  }
}

# running the PCA script on one machine with enough memory for the full matrix

task run_pca {
  input {
    File matrix_file
    File pca_script
    File pkg_archive
  }

  command {
    mkdir -p /tmp/rlibs
    tar -xzf ~{pkg_archive} -C /tmp/rlibs
    zcat ~{matrix_file} > matrix.tsv
    Rscript ~{pca_script} matrix.tsv
  }

  output {
    File pc_scores = "pc_scores.csv"
    File loadings = "loadings.csv"
    File variance_explained = "variance_explained.csv"
    File matrix_rds = "matrix_for_numsv.rds"
  }

  runtime {
    docker: "rocker/r-ver:4.5.3"
    memory: "600 GB"
    cpu: 48
    disks: "local-disk 1000 HDD"
  }
}
