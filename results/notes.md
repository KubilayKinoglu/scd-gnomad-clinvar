# Analysis notes (2026-12-01)

## Mixed-MOI genes (KCNQ1, CASQ2, TNNI3, JPH2, ALPK3)
- KCNQ1-JLNS (AR, Hearing Loss GCEP) added to 01; KCNQ1 moved out of the dominant analysis (rule A).
- Dominant genes: 9 too common (MYBPC3 7, DSG2 1, TTR 1). Mixed-MOI: 13 too common for dominant, 0 for recessive.
- 10/13 mixed-MOI flags are LoF: consistent with recessive alleles; not sufficient for dominant diagnosis in carriers.

## VUS arm
- ClinVar VUS: 59,162; in gnomAD v4.1: 34,275; tested: 30,566.
- Too common: dominant 833/28,170 (3.0%) vs P/LP 9/2,609 (0.34%); mixed 236/2,396 vs 13/394.
- Robust (thresholds x4): VUS 198 + 58; P/LP 2 + 2. VUS/P/LP difference preserved (~9x in dominant genes).
- Over half of flagged VUS from RYR2 (CPVT) and SLC4A3 (SQTS): strictest thresholds; SLC4A3 threshold likely too strict.
- 3,709 VUS in AR-only / unmapped genes not yet tested. Absence from gnomAD not treated as evidence of rarity (no AN).

## Robust P/LP (still too common at x4)
- TTR p.Val142Ile (V122I): wrong disease model (amyloidosis, not HCM).
- MYBPC3 c.3330+5G>C: non-canonical splice; possibly low-penetrance allele.
- CASQ2 p.Trp343Ter, p.Pro308Leu: recessive CPVT alleles.

Full write-up: Claude doc 'SCD gnomAD-ClinVar Projesi: Bastan Bugune Ozet'

## AR-only genes (2026-12-01)
- 16 AR-only genes; FXN excluded (Friedreich ataxia mostly GAA expansions, absent from gnomAD short-variant data).
- Recessive test (permissive): P/LP 1/153, VUS 0/2,687 too common.
- RPL3L c.244C>G p.Pro82Ala (P/LP, 1 star): East Asian AF 1.18% (527/44,828); too common even for permissive
  recessive DCM threshold; strongest reclassification candidate. To check: gnomAD homozygote count.
- VUS tested in total: 33,253 of 34,275 in gnomAD; ~1,000 untested (FXN, unmapped genes such as HCN4).
- Script fix: section 15 removed (depended on terminal objects); section 17 runs and saves all results.

## ClinVar review stars (dominant genes)
- Too common rises with stars: VUS 1-star 1.9% vs 2-star 4.1% (p = 1.4e-27); P/LP numbers too small (9 in total).
- Likely selection bias: frequently observed variants accrue more independent submissions (more stars).
- 2-star VUS = priority group for reclassification; 3 expert-panel (3-star) VUS flagged -> VCEP comparison target.

## Middle Eastern (mid), dominant genes
- VUS: 42 rare in main populations but too common in mid (>=3 alleles); 17 too common in both.
- P/LP: DSG2 c.1319_1320del p.Val440fs (2 stars, LoF) mid-specific (3/5,686); TTR V122I concordant.
- 98.5% of P/LP and 93% of VUS not observed in mid: gnomAD Middle Eastern representation is limited.

## Cross-check with gnomAD grpmax FAF95 (sample, dominant genes)
- FAF only returned by the single-variant query (empty in the gene query); max 20 variants/request (query cost limit 25).
- Sample of 99 (all 9 flagged P/LP + 30 per other group, seed 2026): agreement 95/99 (96%).
- 4 discordant (MYBPC3 11-47335120-G-A, 3 RYR2 VUS) flagged only by us; FAF95 at 80-96% of threshold
  -> combined exome+genome counts give more power than gnomAD's separate FAFs. No discordance in the other direction.

## Supplementary tables (2026-12-02)
- S1 (all tested variants): 36,409 rows = 3,156 P/LP + 33,253 VUS.
  P/LP by model: Dominant 2,609 / Mixed MOI 394 / Recessive only 153.
  VUS by model: Dominant 28,170 / Mixed MOI 2,396 / Recessive only 2,687.
- S2 (too common, dominant or recessive threshold): 1,092 rows = 23 P/LP + 1,069 VUS.
- No variant appears twice within a class (no overlapping-gene duplicates).
- Logicals exported as Yes/No; untested cells left blank.
- Files: results/tables/supplementary_table_S1.csv, _S2.csv, supplementary_tables.xlsx
