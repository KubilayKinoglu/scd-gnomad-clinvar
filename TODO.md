# TODO (from scd-panel-whiffin, 2026-11-24)
- KCNQ1 has an AR curation (JLNS, Hearing Loss GCEP): apply rule A -> mixed-MOI category; re-check the 4 KCNQ1 too-common variants
- SCN5A-related cardiac rhythm disorder (HCVD) -> map to BOTH BrS and LQTS
- Use extra_map (GCEP + DISEASE.LABEL) approach from panel project 03_analysis.R
- Add MOI-aware gene-disease matching for the mixed-MOI genes
- KCNE1 variants may be listed under KCNE1B in gnomAD (GRCh38 duplication): check both loci
- Cross-check our Poisson results against gnomAD grpmax FAF95 (same framework); list discordant variants
- Compare with ClinGen expert panel (VCEP) frequency criteria (Evidence Repository) for overlapping variants

- [ ] Add explicit excluded_genes table (FXN, LAMP2, HCN4) + stopifnot guard against silent gene drops in 04_analysis.R (code is in the 2026-12-02 chat). Do this before any re-run with updated ClinVar/ClinGen.

- [ ] If a reviewer asks 'why x4?': add graded sensitivity (x2, x4, x10) via run_whiffin(scale = ...) and report counts per scale.

- [ ] 03: in get_gnomad_gene, stop with a message if the GraphQL response contains 'errors' (gnomAD can return HTTP 200 with errors). Verified 2026-12-04 that no gene was silently lost.

- [ ] 04 cleanup before GitHub: derive too_common_variants.csv and mixed_moi_variants.csv from r_plp (remove duplicate sections 8-13); add library(writexl) and dir.create('results/tables'); renumber sections; update header comment (P/LP, VUS, CIP).
