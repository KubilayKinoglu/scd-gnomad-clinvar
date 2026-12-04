# ===================
# 02_clinvar.R
# Purpose: Download ClinVar variant summary data from NCBI
# Input: ClinVar variant_summary.txt.gz(online)
# Output: Raw ClinVar file in data/raw/
# ===================
library(data.table)
library(R.utils)

# ---- 1. Download ClinVar variant summary ----
clinvar_url<- "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
options(timeout = 600)
clinvar_file<- "data/raw/variant_summary.txt.gz"
if (!file.exists(clinvar_file)){
download.file(clinvar_url, destfile= clinvar_file, mode="wb" )
}

# ----2. Read selected columns from Clinvar ----
clinvar_cols <- c("VariationID", "Type", "Name", "GeneSymbol",
                  "ClinicalSignificance", "ClinSigSimple", "ReviewStatus", "NumberSubmitters",
                  "PhenotypeList", "OriginSimple", "Assembly",
                  "Chromosome", "PositionVCF",
                  "ReferenceAlleleVCF", "AlternateAlleleVCF")
clinvar<- fread(clinvar_file, select=clinvar_cols)

# ----3. Keep GRCh38 only (gnomAD V4 uses GRCh38) ----
clinvar<- clinvar[Assembly == "GRCh38"]

# ----4. Keep variants in SCD genes ----
scd_genes<- unique(fread("data/processed/scd_gene_disease.csv")$gene)
clinvar<- clinvar[GeneSymbol %in% scd_genes]

# ---- 5. Keep germline variants ----
clinvar <- clinvar[OriginSimple %in% c("germline", "germline/somatic")]

# ---- 6. Add ClinVar review stars ----
clinvar[, stars := fcase(ReviewStatus == "practice guideline", 4,
                         ReviewStatus == "reviewed by expert panel",3,
                         ReviewStatus == "criteria provided, multiple submitters, no conflicts",2, 
                         ReviewStatus == "criteria provided, single submitter",1, 
                         ReviewStatus == "criteria provided, conflicting classifications", 1,
                         default = 0)]

# ---- 7. Build gnomAD variant IDs (chrom-pos-ref-alt) ----
clinvar[, gnomad_id := paste(Chromosome, PositionVCF, ReferenceAlleleVCF, AlternateAlleleVCF, sep ="-")]
clinvar <- clinvar[!grepl("na", gnomad_id)]

# ---- 8. Split into P/LP and VUS, and save ----
plp_classes <- c("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")
plp <- clinvar[ClinicalSignificance %in% plp_classes]
vus <- clinvar [ClinicalSignificance == "Uncertain significance"]

fwrite(plp, "data/processed/clinvar_scd_plp.csv")
fwrite(vus, "data/processed/clinvar_scd_vus.csv")
cip <- clinvar[ClinicalSignificance == "Conflicting classifications of pathogenicity"]
fwrite(cip, "data/processed/clinvar_scd_cip.csv")