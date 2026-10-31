# Analyses added for the revised P1 and P2 (release 1.1.0)

| script | writes | manuscript item |
|---|---|---|
| `code/p1_table1_onescale.R` | `out/p1_table1_onescale.tsv` | P1 Table 3 (two-direction readout; sharedstat 0.2.0 `two_direction()`, `kappa_from_blocks()`; 1,000 draws over 125 GO-slim modules, seed 20261030) |
| `code/p1_derived_residuals.py` | `out/p1_derived_residuals.tsv` | P1 Results 5 (residuals naive − instrumented × h compared with κ) |
| `code/p1_fay_blocks_loader.R`, `code/p1_compensation_correction.R` | `out/p1_compensation_correction.tsv` | P1 Results 6 (replicate-split correlation and its reliability correction, 4,284 genes) |
| `code/p1_figures.R` | `figures/p1/P1_Figure1.pdf`, `P1_Figure5.pdf` | P1 Figures 1 and 5 |
| `code/p2_ncr.R` (rule `rules/RULE_P2_NCR.md`, sha256 in `rules/RULE_P2_NCR.sha256`) | `out/p2_ncr_class_scores.tsv`, `out/p2_ncr_gene_sets.tsv` | P2 drug-specific readouts and the GSE260591 calibration |
| `code/p2_condvar.R` | `out/p2_condvar.tsv` | P2 intervals with a condition-specific variance |
| `code/p2_external_msn.R`, `code/p2_external_split.R` | `out/p2_external_msn*.tsv`, `out/p2_external_split.tsv` | P2 external Msn2/4 class (GSE108736) and its split by heat class |
| `code/p2_rp_check.R` | `out/p2_rp_library_scores.tsv` | P2 per-library RP scores (Figure 5a, RP text) |
| `code/p2_fig5.R` | `figures/p2/P2_Figure5.pdf` | P2 Figure 5 |

`data/fay_heat15.rda` is the 15-min Fay et al. (2023) block array of the R package diallelid 0.3.0 (MIT;
doi:10.5281/zenodo.23781088), copied here unchanged. The Fay counts, the GSE179258 count matrix, the P2 gene classes,
YEASTRACT and the Ensembl annotation are the inputs of this record (`../manifests/EXTERNAL_INPUTS.tsv`).

## Rerun

    ../fetch_inputs.sh                 # record inputs (YEASTRACT+ by hand, see ../README.md)
    ./fetch_revision_inputs.sh         # GSE108736 (two files) and GSE260591_RAW.tar, checked against INPUTS.sha256
    ./run.sh                           # installs sharedstat_0.2.0.tar.gz into a temporary library, reruns, compares

On 31 October 2026, in an empty copy of this record with the inputs in place, `run.sh` printed
"REVISION RERUN: all tables identical" (10 tables byte-identical to `expected/`; the three figures text-identical).

## Code as archived

The scripts are those that produced the reported values. Absolute paths of the analysis machine were replaced by
paths relative to this folder; `p2_external_split.R` and `p2_rp_check.R` gained the lines that write their tables,
which had been printed to the console; the rerun showed both tables byte-identical to the reported ones. The P2 rule
was written before `p2_ncr.R` was run once.
