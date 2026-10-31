#!/usr/bin/env bash
# Reruns the analyses added for the revised P1 and P2 and compares every table with expected/.
# Needs: ../fetch_inputs.sh (record inputs), ./fetch_revision_inputs.sh, R with data.table and edgeR, python3.
# sharedstat 0.2.0 is installed from the tarball here into a temporary library.
set -euo pipefail
cd "$(dirname "$0")"; mkdir -p out figures/p1 figures/p2
LIB=$(mktemp -d); R CMD INSTALL -l "$LIB" sharedstat_0.2.0.tar.gz > out/install.log 2>&1; export R_LIBS="$LIB${R_LIBS:+:$R_LIBS}"
for s in p1_table1_onescale.R p1_compensation_correction.R; do echo "== $s"; Rscript code/$s > out/${s%.R}.log 2>&1; done
python3 code/p1_derived_residuals.py > out/p1_derived_residuals.log
for s in p2_ncr.R p2_condvar.R p2_external_msn.R p2_external_split.R p2_rp_check.R; do echo "== $s"; Rscript code/$s > out/${s%.R}.log 2>&1; done
Rscript code/p1_figures.R > out/p1_figures.log 2>&1; Rscript code/p2_fig5.R > out/p2_fig5.log 2>&1
rc=0; for f in expected/*.tsv; do b=$(basename $f); if cmp -s $f out/$b; then echo "identical  $b"; else echo "DIFFERS    $b"; rc=1; fi; done
for f in P1_Figure1 P1_Figure5; do cmp -s <(pdftotext expected/$f.pdf -) <(pdftotext figures/p1/$f.pdf -) && echo "text-identical $f.pdf" || echo "text differs $f.pdf"; done
cmp -s <(pdftotext expected/P2_Figure5.pdf -) <(pdftotext figures/p2/P2_Figure5.pdf -) && echo "text-identical P2_Figure5.pdf" || echo "text differs P2_Figure5.pdf"
[ $rc -eq 0 ] && echo "REVISION RERUN: all tables identical" || echo "REVISION RERUN: differences"; exit $rc
