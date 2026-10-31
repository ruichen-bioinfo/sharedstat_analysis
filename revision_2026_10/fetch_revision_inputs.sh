#!/usr/bin/env bash
# Downloads the two GEO inputs that only the revision scripts read, into data/, and checks their sha256.
# The other inputs are those of the record (run ../fetch_inputs.sh first).
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p data/gse108736 data/gse260591
g=https://ftp.ncbi.nlm.nih.gov/geo/series
curl -fsSL --retry 3 -o data/gse108736/GSE108736_msn24_RNA_C_HS_1NM.txt.gz  $g/GSE108nnn/GSE108736/suppl/GSE108736_msn24_RNA_C_HS_1NM.txt.gz
curl -fsSL --retry 3 -o data/gse108736/GSE108736_tpk123_RNA_C_HS_1NM.txt.gz $g/GSE108nnn/GSE108736/suppl/GSE108736_tpk123_RNA_C_HS_1NM.txt.gz
curl -fsSL --retry 3 -o data/GSE260591_RAW.tar $g/GSE260nnn/GSE260591/suppl/GSE260591_RAW.tar
sha256sum -c INPUTS.sha256
tar -xf data/GSE260591_RAW.tar -C data/gse260591 && rm data/GSE260591_RAW.tar
echo "revision inputs ok"
