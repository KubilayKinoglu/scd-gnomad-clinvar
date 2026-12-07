# Population allele frequencies of ClinVar variants in sudden cardiac death genes

Code for the study "Population allele frequencies of pathogenic, uncertain and conflicting ClinVar variants in sudden cardiac death genes".

The analysis compares gnomAD v4.1 allele frequencies of ClinVar pathogenic/likely pathogenic (P/LP), uncertain significance (VUS) and conflicting (CIP) variants in 63 ClinGen-curated sudden cardiac death genes with disease-specific maximum credible allele frequencies (Whiffin et al., Genet Med 2017), using a Poisson test and thresholds adapted to the mode of inheritance.

## Data sources (all public)

- ClinGen Gene-Disease Validity curations: https://search.clinicalgenome.org
- ClinVar variant summary: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/
- gnomAD v4.1, queried through the GraphQL API: https://gnomad.broadinstitute.org

Raw and processed data are not stored in this repository; the scripts download and regenerate them. Database releases change over time, so a re-run may give slightly different numbers.

## Requirements

R 4.6.2 with the packages data.table, httr2, ggplot2 and writexl.

## How to run

Run the scripts in order from the project folder:

| Script | What it does |
| --- | --- |
| `scripts/01_gene_list.R` | Builds the gene list and inheritance models from ClinGen curations |
| `scripts/02_clinvar.R` | Filters ClinVar records into P/LP, VUS and CIP sets |
| `scripts/03_gnomad.R` | Queries gnomAD v4.1 gene by gene (slow: several hours) |
| `scripts/04_analysis.R` | Applies thresholds and the Poisson test; writes all tables |
| `scripts/05_faf.R` | Cross-check against gnomAD filtering allele frequency (FAF95) |
| `scripts/06_figures.R` | Draws Figures 2 and 3 |

Outputs are written to `results/tables/` and `results/figures/`. Supplementary Tables S1-S3 are in `results/tables/supplementary_tables.xlsx`.

## Use of AI tools

A large language model (Claude, Anthropic) assisted with code development and language editing. The author reviewed and verified all code and results.

## Author

Kubilay Kınoğlu
