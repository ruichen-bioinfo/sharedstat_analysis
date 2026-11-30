# Analysis Archive for `sharedstat` (BMC Bioinformatics) and Hsf1 × Msn2/4 Heat-Shock Reanalysis (G3) — Release `1.2.0`

**Author:** Rui Chen, Institut für Informatik, Ludwig-Maximilians-Universität München; TUM School of Computation, Information and Technology (CIT), Technical University of Munich (`Rui.Chen@campus.lmu.de`)  
**License:** MIT (`LICENSE`)  
**Zenodo Concept DOI:** `10.5281/zenodo.23362006` (resolves to the latest version)  
**Companion R Package:** `sharedstat` `0.2.0` (`doi:10.5281/zenodo.23825771`; concept `doi:10.5281/zenodo.22693747`)

## Scope of Release `1.2.0`

This archive holds the analysis scripts, Lean 4 formal proofs, derived numerical tables, consolidated Excel workbooks, and vector figures reproducing all reported results for two companion studies:

1. **Software Manuscript (`BMC Bioinformatics`)**: *sharedstat: diagnosing reused-reference bias in allele-paired expression gains, with a known-gain validation*
2. **Research Manuscript (`G3: Genes|Genomes|Genetics`)**: *Sustained Msn2/4-dependent expression and interpretive limits after combined Hsf1 anchor-away and rapamycin at 37 °C: a computational reanalysis of Saccharomyces cerevisiae heat-shock RNA-seq*

*Note on the mitotype hybrid forensic audit manuscript (`NAR Genomics and Bioinformatics`)*: That study analyses independent *S. cerevisiae* × *S. uvarum* datasets (`E-MTAB-7922` / `E-MTAB-8900`) and is packaged in its own standalone reproducibility archive (`mitotype_forensic_audit` `1.0.0`). An earlier exploratory draft included in releases `1.0.x–1.1.0` was withdrawn and removed in `1.2.0`.

## Directory Structure

- `analysis_p1/`: Complete `sharedstat` validation and benchmark scripts (`scripts/01..04`: SEQC shared-baseline `kappa > 0` and `log2(CPM + 1)` thinning, Poisson-lognormal count simulations, 108-stratum `kappa`, eight-estimator head-to-head and runtime benchmarks, per-timepoint `h`/`kappa`, 25-cluster *k*-means sensitivity, and three-zone practitioner counts), derived tables (`results/`), consolidated 11-sheet workbook (`P1_Additional_file_4.xlsx`), and vector figures (`figures/`).
- `analysis_p2/`: Complete Hsf1 × Msn2/4 reanalysis scripts (`scripts/01..04`: closed-form compositional dilution law `Delta_I_comp`, eight-severity multinomial sweep, bidirectional heat-neutral references, 60-library count-matrix genotype check, `RP`/`RiBi` rapamycin calibration against `GSE260591`, continuous 5,053-gene `GSE108736` PKA-as association, and two-arm decomposition `I = (D - M) - (H - W)`), derived tables (`results/`), consolidated 12-sheet workbook (`P2_Supplementary_Tables.xlsx`), and vector figures (`figures/`).
- `proofs/lean/`: Lean 4 (Mathlib) machine-checked algebraic derivations (`Propositions 1–6, 9, and 12` of Additional file 2).
- `scripts/`, `data/`, `revision_2026_10/`: Core DESeq2/edgeR/limma-voom preprocessing, SEQC thinning, two-replicate Keyport Kik control, 96-design simulation grid, co-pooled-partner-excluded single-direction fits, joint cluster bootstraps (`k = 50, 100, 200`, genes), and external input checksums (`fetch_inputs.sh`, `manifests/EXTERNAL_INPUTS.tsv`).
- `ENVIRONMENT/`: Recorded R package versions and session metadata.

## Integrity Verification

```bash
sha256sum -c SHA256SUMS.txt
```
