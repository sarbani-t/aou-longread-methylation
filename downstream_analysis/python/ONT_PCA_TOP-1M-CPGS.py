# ONT_PCA_TOP-1M-CPGS.py
# ONT PCA Step II: selecting the 1M CpGs with the highest variance across all ONT samples
# SNP-CpG overlaps were already removed during ONT QC, so no further filtering is needed here
# Output: top_1M_cpgs.tsv (chr, start, end, var, rank), with rank 1 = highest variance

import glob
import os
import pandas as pd

WORK = os.path.expanduser("~/ont_imp")

v = pd.concat(pd.read_csv(f, sep="\t", header=None, names=["chr", "start", "end", "var"], usecols=[0, 1, 2, 3])
              for f in glob.glob(f"{WORK}/var/chr*.var.tsv"))
top = v.nlargest(1_000_000, "var").reset_index(drop=True)
top["rank"] = top.index + 1
top.to_csv(f"{WORK}/top_1M_cpgs.tsv", sep="\t", index=False)
