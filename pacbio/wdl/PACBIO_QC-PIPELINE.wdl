## CpG quality control pipeline for the PacBio methylation matrices ##
# The merged matrices contain every CpG seen in any sample, including CpGs observed in few samples.
# Our QC pipeline works in three steps, each run per chromosome:
# Step I   - missingness summary: counting missing (NA) values per sample and per chromosome in the
#            methylation and coverage matrices. No CpGs are removed; this describes the data before filtering.
# Step II  - 90% sample-presence filter, dark-region overlap filter and imputation: removing CpGs missing in more than 10% of
#            samples (i.e. keeping CpGs present in at least 90%), then removing CpGs inside long-read dark
#            regions, then filling remaining missing values with the CpG's median across samples.
#            Dark regions: PacBio.PacBio.All1KG.HG38_v107_no_alt.dark-merged.bed (Ebbert lab), regions with
#            coverage below 5x or where at least 90% of reads have mapping quality below 10.
# Step III - SNP-CpG filter: removing CpGs within 5 bp of a common variant in AoU short-read data,
#            since a SNP can create or destroy a CpG and distort its methylation.

# Imputation (Step II) ran before the SNP-CpG filter (Step III). Imputation uses only each CpG's own values,
# so removing CpGs afterwards does not change values at the CpGs that remain.
# Final methylation matrices: <chrom>.mod_score.final_filtered.matrix.tsv.gz
# Step III uses three awk scripts, kept in pacbio/scripts/: pad_cpg.awk, parse_variants.awk, filter_rows.awk
# WDL allows one workflow per file. To run the WDL, save each step as its own .wdl file and pass the awk scripts as inputs
# Replace YOUR_GOOGLE_PROJECT with your Google billing project

version 1.0

#########################################################################################
## Step I: calculating missingness of CpGs among samples to generate the input for the 90% sample-presence filter step ##
#########################################################################################

workflow pb_missingness_qc {
  input {
    Array[String] chroms = [
      "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10",
      "chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19",
      "chr20","chr21","chr22"
    ]

    String matrices_dir          # folder with merged methylation and coverage matrices
    String out_gs_dir            # output folder 

    Int    chrom_disk_gb = 300   # disk space
    String chrom_mem     = "16 GB"
    Int    chrom_cpu     = 2
  }

  # counting missing values per chromosome
  scatter (chrom in chroms) {
    call chrom_missingness {
      input:
        chrom           = chrom,
        modscore_matrix = matrices_dir + "/" + chrom + ".mod_score.merged.matrix.tsv.gz",
        coverage_matrix = matrices_dir + "/" + chrom + ".coverage.merged.matrix.tsv.gz",
        disk_gb         = chrom_disk_gb,
        memory          = chrom_mem,
        cpu             = chrom_cpu
    }
  }

  # adding up the per-chromosome counts into genome-wide totals
  call aggregate_missingness {
    input:
      chrom_pickles = chrom_missingness.chrom_pickle,
      out_gs_dir    = out_gs_dir
  }

  output {
    File        genome_wide_pickle = aggregate_missingness.final_pickle   # genome-wide and per-sample missingness
    Array[File] per_chrom_pickles  = chrom_missingness.chrom_pickle       # per-chromosome missingness
  }
}

# counting NA values per sample and overall for one chromosome
task chrom_missingness {
  input {
    String chrom
    File   modscore_matrix
    File   coverage_matrix
    Int    disk_gb
    String memory
    Int    cpu
  }

  command <<<
    set -euo pipefail

    # methylation matrix: NA count and total per sample column, plus overall (run in background)
    (
      zcat "~{modscore_matrix}" | perl -F'\t' -lane '
        if ($. == 1) { for my $i (3..$#F) { $header[$i] = $F[$i] } next }
        for my $i (3..$#F) {
          $tot[$i]++;
          $total++;
          if ($F[$i] eq "NA") { $na[$i]++; $naall++ }
        }
        END {
          print "OVERALL $naall $total";
          for my $i (3..$#header) {
            print "COL $header[$i] " . ($na[$i]+0) . " " . ($tot[$i]+0);
          }
        }
      ' > raw_mod_score.txt
    ) &

    # coverage matrix: same counts (run in parallel)
    (
      zcat "~{coverage_matrix}" | perl -F'\t' -lane '
        if ($. == 1) { for my $i (3..$#F) { $header[$i] = $F[$i] } next }
        for my $i (3..$#F) {
          $tot[$i]++;
          $total++;
          if ($F[$i] eq "NA") { $na[$i]++; $naall++ }
        }
        END {
          print "OVERALL $naall $total";
          for my $i (3..$#header) {
            print "COL $header[$i] " . ($na[$i]+0) . " " . ($tot[$i]+0);
          }
        }
      ' > raw_coverage.txt
    ) &

    wait

    # saving both sets of counts for this chromosome
    python3 - << 'PYEOF'
import pickle

def parse(path):
    overall = None
    per_sample = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split(" ")
            if parts[0] == "OVERALL":
                overall = (int(parts[1]), int(parts[2]))
            elif parts[0] == "COL":
                per_sample[parts[1]] = (int(parts[2]), int(parts[3]))
    return overall, per_sample

ms_overall, ms_per_sample = parse("raw_mod_score.txt")
cov_overall, cov_per_sample = parse("raw_coverage.txt")

result = {
    "chrom": "~{chrom}",
    "mod_score": {"overall": ms_overall, "per_sample": ms_per_sample},
    "coverage": {"overall": cov_overall, "per_sample": cov_per_sample},
}

with open("~{chrom}_missingness.pkl", "wb") as f:
    pickle.dump(result, f)

print(f"~{chrom}: mod_score overall={ms_overall}, coverage overall={cov_overall}")
PYEOF
  >>>

  output {
    File chrom_pickle = "~{chrom}_missingness.pkl"
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: cpu
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 0                                   # standard machines only
    maxRetries: 1                                    # number of retries if the task fails
  }
}

# combining per-chromosome counts into genome-wide and per-sample totals
task aggregate_missingness {
  input {
    Array[File] chrom_pickles
    String out_gs_dir
  }

  command <<<
    set -euo pipefail

    python3 - << 'PYEOF'
import pickle

pickle_paths = "~{sep="," chrom_pickles}".split(",")

per_chrom = {}
ms_overall_na = 0
ms_overall_total = 0
cov_overall_na = 0
cov_overall_total = 0
ms_sample_totals = {}
cov_sample_totals = {}

for p in pickle_paths:
    with open(p, "rb") as f:
        d = pickle.load(f)
    chrom = d["chrom"]
    per_chrom[chrom] = d

    ms_overall_na += d["mod_score"]["overall"][0]
    ms_overall_total += d["mod_score"]["overall"][1]
    cov_overall_na += d["coverage"]["overall"][0]
    cov_overall_total += d["coverage"]["overall"][1]

    # summing each sample's counts across chromosomes
    for col, (na, tot) in d["mod_score"]["per_sample"].items():
        sample_id = col.replace("_mod_score", "")
        cur = ms_sample_totals.setdefault(sample_id, [0, 0])
        cur[0] += na
        cur[1] += tot

    for col, (na, tot) in d["coverage"]["per_sample"].items():
        sample_id = col.replace("_coverage", "")
        cur = cov_sample_totals.setdefault(sample_id, [0, 0])
        cur[0] += na
        cur[1] += tot

result = {
    "per_chrom": per_chrom,
    "mod_score": {
        "overall": (ms_overall_na, ms_overall_total),
        "per_sample": ms_sample_totals,
    },
    "coverage": {
        "overall": (cov_overall_na, cov_overall_total),
        "per_sample": cov_sample_totals,
    },
}

with open("genome_wide_missingness.pkl", "wb") as f:
    pickle.dump(result, f)

ms_pct = 100 * ms_overall_na / ms_overall_total if ms_overall_total else 0
cov_pct = 100 * cov_overall_na / cov_overall_total if cov_overall_total else 0
print(f"mod_score genome-wide: {ms_overall_na}/{ms_overall_total} NA ({ms_pct:.3f}%)")
print(f"coverage genome-wide: {cov_overall_na}/{cov_overall_total} NA ({cov_pct:.3f}%)")
print(f"Samples tracked: mod_score={len(ms_sample_totals)}, coverage={len(cov_sample_totals)}")
PYEOF

    gsutil -u YOUR_GOOGLE_PROJECT cp genome_wide_missingness.pkl "~{out_gs_dir}/genome_wide_missingness.pkl"
  >>>

  output {
    File final_pickle = "genome_wide_missingness.pkl"
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: 2
    memory: "16 GB"
    disks: "local-disk 50 HDD"
    preemptible: 0
    maxRetries: 1
  }
}

#########################################################################################
## Step II: 90% sample-presence filter, dark-region overlap filter and median imputation ##
#########################################################################################

workflow pb_retain_darkfilter_impute {
  input {
    Array[String] chroms = [
      "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8","chr9","chr10",
      "chr11","chr12","chr13","chr14","chr15","chr16","chr17","chr18","chr19",
      "chr20","chr21","chr22"
    ]

    String matrices_dir          # folder with merged methylation matrices
    File   dark_regions_bed      # long-read dark regions (Ebbert lab, PacBio, GRCh38)
    String out_gs_dir            # output folder for imputed matrices and summary
    String progress_gs_dir       # folder for per-chromosome progress logs

    Int    disk_gb = 250         # disk space
    String memory  = "24 GB"
    Int    cpu     = 4           # also the number of parallel chunks per chromosome
  }

  # filtering and imputing each chromosome
  scatter (chrom in chroms) {
    call process_chrom {
      input:
        chrom             = chrom,
        modscore_matrix   = matrices_dir + "/" + chrom + ".mod_score.merged.matrix.tsv.gz",
        dark_regions_bed  = dark_regions_bed,
        out_gs_dir        = out_gs_dir,
        progress_gs_dir   = progress_gs_dir,
        disk_gb           = disk_gb,
        memory            = memory,
        cpu               = cpu
    }
  }

  # combining per-chromosome CpG counts into one table
  call gather_summary {
    input:
      summary_lines = process_chrom.summary_line,
      out_gs_dir    = out_gs_dir
  }

  output {
    Array[File] imputed_matrices = process_chrom.imputed_tsv_gz   # filtered and imputed methylation matrices
    File        summary_csv      = gather_summary.summary_csv     # CpGs removed at each filter, per chromosome
  }
}

# filtering and imputing one chromosome's methylation matrix
task process_chrom {
  input {
    String chrom
    File   modscore_matrix
    File   dark_regions_bed
    String out_gs_dir
    String progress_gs_dir
    Int    disk_gb
    String memory
    Int    cpu
  }

  command <<<
    set -euo pipefail

    # progress log copied to the bucket at start, halfway and finish
    PROGRESS_LOG="~{chrom}_progress.log"
    echo "$(date -u '+%Y-%m-%d %H:%M:%S') ~{chrom} STARTED" > "$PROGRESS_LOG"
    gsutil -u YOUR_GOOGLE_PROJECT cp "$PROGRESS_LOG" "~{progress_gs_dir}/~{chrom}.log" || true

    # keeping dark regions on this chromosome only
    grep -P "^~{chrom}\t" "~{dark_regions_bed}" > chrom_dark.bed || touch chrom_dark.bed

    # splitting the matrix rows into one chunk per CPU so chunks can be processed in parallel
    mkdir -p chunks
    zcat "~{modscore_matrix}" > decompressed.tsv
    head -1 decompressed.tsv > header.tsv
    TOTAL_ROWS=$(( $(wc -l < decompressed.tsv) - 1 ))
    CHUNK_SIZE=$(( (TOTAL_ROWS / ~{cpu}) + 1 ))
    tail -n +2 decompressed.tsv | split -l "$CHUNK_SIZE" -d -a 3 - chunks/rows_
    rm -f decompressed.tsv

    NUM_CHUNKS=$(ls chunks/rows_* | wc -l)

    # per-chunk worker: 90% sample-presence filter, then dark-region overlap filter, then median imputation
    cat > merge_worker.pl << 'PERLEOF'
#!/usr/bin/perl
use strict;
use warnings;

# reading dark-region start and end positions for this chromosome
my $dark_file = shift @ARGV;
my @dark;
open(my $fh, "<", $dark_file) or die "Cannot open $dark_file: $!";
while (<$fh>) {
    chomp;
    my ($c, $s, $e) = split /\t/;
    push @dark, [$s, $e];
}
close($fh);

my $total = 0;
my $dropped_missing = 0;
my $dropped_dark = 0;
my $imputed_count = 0;
my $remaining_na = 0;

while (my $line = <>) {
    chomp $line;
    my @F = split /\t/, $line;
    $total++;

    # 90% sample-presence filter: dropping CpGs missing in more than 10% of samples
    my $n = $#F - 2;
    my $na = 0;
    for my $i (3..$#F) { $na++ if $F[$i] eq "NA"; }
    my $pct = $na / $n;

    if ($pct > 0.10) { $dropped_missing++; next; }

    # dark-region overlap filter: only CpGs that passed the presence filter reach this point,
    # so $dropped_dark counts CpGs that passed the presence filter but sit in a dark region
    my $pos = $F[1];
    my $in_dark = 0;
    for my $d (@dark) {
        if ($pos >= $d->[0] && $pos < $d->[1]) { $in_dark = 1; last; }
    }
    if ($in_dark) { $dropped_dark++; next; }

    # imputation: replacing NA with the CpG's median across samples 
    my @vals = @F[3..$#F];
    if ($na > 0) {
        $imputed_count++;
        my @real = sort { $a <=> $b } grep { $_ ne "NA" } @vals;
        my $m = scalar(@real);
        my $median = ($m % 2 == 1) ? $real[int($m/2)] : ($real[$m/2 - 1] + $real[$m/2]) / 2;
        $median = sprintf("%.1f", $median);
        @vals = map { $_ eq "NA" ? $median : $_ } @vals;
    }
    my $still_na = grep { $_ eq "NA" } @vals;
    $remaining_na += $still_na;

    print join("\t", $F[0], $F[1], $F[2], @vals) . "\n";
}

print STDERR "COUNTS\t$total\t$dropped_missing\t$dropped_dark\t$imputed_count\t$remaining_na\n";
PERLEOF

    # running all chunks in parallel
    for chunk in chunks/rows_*; do
      perl merge_worker.pl chrom_dark.bed "$chunk" > "${chunk}.out" 2> "${chunk}.counts" &
    done
    WORKER_PIDS=$!

    # background monitor: logging HALFWAY once half the chunks are done
    (
      HALF=$(( (NUM_CHUNKS + 1) / 2 ))
      LOGGED_HALF=0
      for i in $(seq 1 200); do
        DONE_COUNT=$(ls chunks/*.out 2>/dev/null | wc -l)
        if [ "$DONE_COUNT" -ge "$HALF" ] && [ "$LOGGED_HALF" -eq 0 ]; then
          echo "$(date -u '+%Y-%m-%d %H:%M:%S') ~{chrom} HALFWAY ($DONE_COUNT/$NUM_CHUNKS chunks done)" >> "$PROGRESS_LOG"
          gsutil -u YOUR_GOOGLE_PROJECT cp "$PROGRESS_LOG" "~{progress_gs_dir}/~{chrom}.log" || true
          LOGGED_HALF=1
        fi
        if [ "$DONE_COUNT" -ge "$NUM_CHUNKS" ]; then
          break
        fi
        sleep 20
      done
    ) &
    MONITOR_PID=$!

    wait
    kill "$MONITOR_PID" 2>/dev/null || true

    echo "$(date -u '+%Y-%m-%d %H:%M:%S') ~{chrom} FINISHED" >> "$PROGRESS_LOG"
    gsutil -u YOUR_GOOGLE_PROJECT cp "$PROGRESS_LOG" "~{progress_gs_dir}/~{chrom}.log" || true

    # joining chunks back into one matrix (chunks are in genomic order)
    cat header.tsv chunks/rows_*.out | gzip -c > "~{chrom}.mod_score.imputed.matrix.tsv.gz"

    gsutil -u YOUR_GOOGLE_PROJECT cp "~{chrom}.mod_score.imputed.matrix.tsv.gz" \
      "~{out_gs_dir}/~{chrom}.mod_score.imputed.matrix.tsv.gz"

    # summing per-chunk counts into chromosome totals
    python3 -c "
import glob
total = dropped_missing = dropped_dark = imputed = remaining_na = 0
for f in glob.glob('chunks/*.counts'):
    with open(f) as fh:
        for line in fh:
            if line.startswith('COUNTS'):
                parts = line.strip().split('\t')
                total += int(parts[1])
                dropped_missing += int(parts[2])
                dropped_dark += int(parts[3])
                imputed += int(parts[4])
                remaining_na += int(parts[5])
retained_after_retention = total - dropped_missing
final_kept = retained_after_retention - dropped_dark
with open('~{chrom}_summary.txt', 'w') as out:
    out.write(f'~{chrom},{total},{dropped_missing},{dropped_dark},{final_kept},{remaining_na}\n')
print(open('~{chrom}_summary.txt').read())
"
  >>>

  output {
    File   imputed_tsv_gz = "~{chrom}.mod_score.imputed.matrix.tsv.gz"   # filtered and imputed methylation matrix
    String summary_line   = read_string("~{chrom}_summary.txt")           # CpG counts for this chromosome
  }

  runtime {
    docker: "gcr.io/google.com/cloudsdktool/cloud-sdk:slim"
    cpu: cpu
    memory: memory
    disks: "local-disk ~{disk_gb} HDD"
    preemptible: 0
    maxRetries: 1
  }
}

#########################################################################################
## Step III: SNP-CpG overlap removal ##
#########################################################################################

workflow snp_cpg_full_pipeline {
    input {
        Array[String] chromosomes
        Map[String, File] matrix_files        # chromosome -> imputed methylation matrix from Step II
        Map[String, File] afreq_files         # chromosome -> plink2 .afreq allele frequencies (AoU short-read)
        Int disk_size_gb
        Float maf_threshold                   # 0.01; compared against the allele frequency of .afreq
        Int window_bp                         # 5; bp added on each side of a CpG before checking for overlap
        File pad_cpg_script                   # pacbio/scripts/pad_cpg.awk
        File parse_variants_script            # pacbio/scripts/parse_variants.awk
        File filter_rows_script               # pacbio/scripts/filter_rows.awk
    }

    # for each chromosome: finding CpGs near common variants, then removing them from the matrix
    scatter (chrom in chromosomes) {
        call generate_droplist {
            input:
                chrom = chrom,
                matrix_file = matrix_files[chrom],
                afreq_file = afreq_files[chrom],
                disk_gb = disk_size_gb,
                maf_threshold = maf_threshold,
                window_bp = window_bp,
                pad_cpg_script = pad_cpg_script,
                parse_variants_script = parse_variants_script
        }
        call filter_matrix {
            input:
                chrom = chrom,
                matrix_file = matrix_files[chrom],
                droplist_file = generate_droplist.droplist,
                disk_gb = disk_size_gb,
                filter_rows_script = filter_rows_script
        }
    }

    # combining per-chromosome counts into one table
    call combine_summary {
        input:
            summary_lines = generate_droplist.summary_line
    }

    output {
        Array[File] droplists = generate_droplist.droplist                # padded CpG intervals overlapping a common variant, per chromosome (BED)
        Array[File] filtered_matrices = filter_matrix.filtered_matrix     # final methylation matrices
        File summary_csv = combine_summary.summary_csv                    # CpGs, variants and CpGs dropped, per chromosome
    }
}

# listing CpGs whose padded interval overlaps a common variant
task generate_droplist {
    input {
        String chrom
        File matrix_file
        File afreq_file
        Int disk_gb
        Float maf_threshold
        Int window_bp
        File pad_cpg_script
        File parse_variants_script
    }

    command {
        set -euo pipefail

        # CpG coordinates from the matrix, padded by window_bp on each side
        zcat ${matrix_file} | tail -n +2 | cut -f1-3 > cpg.bed
        awk -v w=${window_bp} -f ${pad_cpg_script} cpg.bed > cpg_padded.bed

        # common variants as BED intervals
        zcat -f ${afreq_file} | tail -n +2 | awk -v maf=${maf_threshold} -f ${parse_variants_script} > variants.bed

        # padded CpG intervals that overlap any common variant (written as padded intervals)
        sort -k1,1 -k2,2n cpg_padded.bed > cpg_sorted.bed
        sort -k1,1 -k2,2n variants.bed > variants_sorted.bed
        bedtools intersect -a cpg_sorted.bed -b variants_sorted.bed -u > ${chrom}_cpgs_to_drop.bed

        CPG_COUNT=$(wc -l < cpg.bed)
        VARIANT_COUNT=$(wc -l < variants.bed)
        DROP_COUNT=$(wc -l < ${chrom}_cpgs_to_drop.bed)
        echo "${chrom},$CPG_COUNT,$VARIANT_COUNT,$DROP_COUNT" > ${chrom}_summary.csv
    }

    runtime {
        docker: "staphb/bedtools:2.31.1"
        cpu: 4
        memory: "8 GB"
        disks: "local-disk ${disk_gb} HDD"
        preemptible: 2                               # attempts on preemptible machines before switching to a standard one
    }

    output {
        File droplist = "${chrom}_cpgs_to_drop.bed"         # padded CpG intervals to drop
        File summary_line = "${chrom}_summary.csv"
    }
}

# removing the droplist CpGs from the matrix
task filter_matrix {
    input {
        String chrom
        File matrix_file
        File droplist_file
        Int disk_gb
        File filter_rows_script
    }

    command {
        set -euo pipefail

        # keeping the header and every row not listed in the padded droplist
        zcat ${matrix_file} | awk -f ${filter_rows_script} ${droplist_file} - | gzip > ${chrom}.mod_score.final_filtered.matrix.tsv.gz
    }

    runtime {
        docker: "staphb/bedtools:2.31.1"
        cpu: 4
        memory: "8 GB"
        disks: "local-disk ${disk_gb} HDD"
        preemptible: 2
    }

    output {
        File filtered_matrix = "${chrom}.mod_score.final_filtered.matrix.tsv.gz"   # final methylation matrix
    }
}
