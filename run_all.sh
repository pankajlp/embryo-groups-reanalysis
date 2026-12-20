#!/bin/bash
# Full reanalysis. Needs limma and edgeR; set R_LIBS_USER if they live in a local library.
set -euo pipefail
cd "$(dirname "$0")"
[ -f data/GSE245780_rsem_gene_counts.tsv.gz ] || ./get_data.sh
Rscript reproduce.R
Rscript distinct_signatures.R
Rscript power_and_selection.R
Rscript cross_stage.R
Rscript dev_axis.R
echo "Done. Logs and tables are in out/."
