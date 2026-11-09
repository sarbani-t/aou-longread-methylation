## SELECT_SBFRR_SAMPLES.py ##
# We use this to randomly select 500 ONT samples (seed 42) for strand retained BED extraction, and building matching BAM, BAI and ID lists
# This script generates the input for the WDL in aou-longread-methylation/ont/wdl/ONT_SB-FRR_CALCULATIONS.wdl
# Replace YOUR_GOOGLE_PROJECT and the bucket paths with your own

import os
import random
import pandas as pd

billing_project = "YOUR_GOOGLE_PROJECT"
storage_opts = {"requester_pays": True, "project": billing_project}

# list of all ONT BAM paths, one per line

ont_5mc_paths = pd.read_csv(
    "gs://<your-bucket>/<manifests>/v9_ONT_5mC_bam_paths.txt",
    header=None, names=["bam_path"], dtype=str, storage_options=storage_opts
)

bams_5mc_full = ont_5mc_paths["bam_path"].tolist()
bais_5mc_full = [p + ".bai" for p in bams_5mc_full]
ids_5mc_full = [os.path.basename(p).replace(".bam", "") for p in bams_5mc_full]

# random selection of 500 samples

random.seed(42)
sampled_ids_5mc = random.sample(ids_5mc_full, 500)

# keeping BAM and BAI lists in the same order as the selected IDs

id_to_idx = {i: idx for idx, i in enumerate(ids_5mc_full)}
sampled_bams = [bams_5mc_full[id_to_idx[i]] for i in sampled_ids_5mc]
sampled_bais = [bais_5mc_full[id_to_idx[i]] for i in sampled_ids_5mc]

# saving the selected IDs (contains participant IDs; keep inside the Workbench)
with open("ont_5mc_500_sample_ids.txt", "w") as f:
    f.write("\n".join(sampled_ids_5mc))
