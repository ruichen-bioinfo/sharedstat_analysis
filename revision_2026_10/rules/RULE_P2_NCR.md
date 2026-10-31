# RULE_P2_NCR — drug-specific readout for the P2 rapamycin confound (fixed 2026-10-30 before any estimate)

Purpose: bound or detect a residual TORC1-inhibition response in the two rapamycin-treated genotypes of GSE179258.

## Gene sets (systematic names; YEASTRACT 2019 flat file in the P2 analysis tree, `data/03_reference/yeastract2019-flat-file.tsv`)
- **NCR (primary)**: targets with ≥1 row of evidence type `Direct` for GLN3 or GAT1, AND ≥1 row of evidence type `Indirect` for GLN3 or GAT1 in environment `Nitrogen source quality/availability` with regulation `Positive` or `N/A`.
  The literature sets of Godard et al. 2007 (MCB 27:3065, PMID 17308034) and Scherens et al. 2006 (FEMS Yeast Res 6:777, PMID 16879428) were intended, but their tables are not in YEASTRACT 2019 and were not obtained; this is declared as a departure.
- **NCR-noheat (primary for inference)**: NCR genes whose consensus P2 class (three methods agree) is `not_induced`. Heat-induced NCR genes are excluded because heat would enter their score.
- **RTG**: targets with ≥1 `Direct` row for RTG3 and ≥1 row of any type for RTG1, not in the heat-induced classes.
- **RP**: genes whose standard name matches `^RP[LS][0-9]` (as in P2 script 103b).
- **Reference**: P2 consensus `not_induced` genes minus NCR, RTG and RP.

## Score (as P2 script 107)
Library score z = median log-CPM over the set − median log-CPM over the reference (edgeR TMM, filterByExpr, prior count 0.5).
Per condition c ∈ {25_0, 37_10, 37_30, 42_10, 42_30}:
D_c = mean z(HSF1.KD) − mean z(Wildtype); D'_c = mean z(Double.KDKO) − mean z(MSN24.KO); r_c = (D_c + D'_c)/2.
Intervals: pooled-variance t over the 60 libraries (df = 40), as in 107.

## Calibration
GSE260591 (Ded1 study, PMID 34946015), mRNA libraries of WT Ded1 ± rapamycin 200 ng/ml for 2 h, YPD 30 °C, triplicates; strain assumed TOR-sensitive (no rapamycin-resistance alleles stated in the GEO record).
R_full(set) = mean z(rap) − mean z(untreated) with the same score definition (reference = same reference genes).
φ_set,c = r_c / R_full(set). Interval from the r_c interval divided by R_full (R_full uncertainty declared, not propagated).

## Reading rules (fixed)
- If the upper 95% limit of φ_NCR-noheat is < 0.10 in all five conditions: "residual TORC1 inhibition by this readout below one tenth of a full rapamycin response". H2 constrained, not excluded.
- If r_c for NCR-noheat at 37_30 has a lower limit > 0: H2 supported; goes into the abstract.
- Otherwise: unresolved, report the interval.
Caveats fixed in advance: 2 h vs 45 min + heat; YPD 30 °C vs the P2 medium and temperature; state dependence of drug effect.
