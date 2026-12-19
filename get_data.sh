#!/bin/bash
# Download the deposited RSEM counts and sample metadata from GEO.
set -euo pipefail
mkdir -p data && cd data
base=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE245nnn
for u in GSE245780/suppl/GSE245780_logCPM_for_plotting.xlsx \
         GSE245780/suppl/GSE245780_rsem_gene_counts.tsv.gz \
         GSE245781/suppl/GSE245781_logCPM_for_plotting.csv.gz \
         GSE245781/suppl/GSE245781_rsem_gene_counts.tsv.gz; do
  curl -sSL --retry 3 -o "$(basename "$u")" "$base/$u"
done
for g in GSE245780 GSE245781; do
  curl -sS "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=$g&targ=gsm&form=text&view=brief" \
    | grep -E '^\^SAMPLE|^!Sample_(title|characteristics_ch1|description)' > ${g}_samples.txt
done
# open-access full text, for checking the claims against the paper
curl -sSL -o paper_PMC10794468.xml \
  "https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&identifier=oai:pubmedcentral.nih.gov:10794468&metadataPrefix=pmc"
