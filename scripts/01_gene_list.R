# =======================
# 01_gene_list.R
# Purpose: Download genes associated with sudden cardiac death from ClinGen
# Input: ClinGen Gene-Disease Validity data (online)
# Output: Gene list in data/raw/
# =======================

# --- 1. Download ClinGen gene-disease validity data ---
clingen_url<- "https://search.clinicalgenome.org/kb/gene-validity/download"
clingen_file<- "data/raw/clingen_gene_validity.csv"
options(timeout = 600)
if (!file.exists(clingen_file)){
download.file(clingen_url,destfile= clingen_file)
}


# --- 2. Read ClinGen data ---
clingen<- read.csv(clingen_file, skip=4)
clingen<- clingen[-1,]

# ---3. Select Sudden Cardiac Death (SCD) Panels ---
scd_panels<- c("Arrhythmogenic Right Ventricular Cardiomyopathy Gene Curation Expert Panel",
  "Brugada Syndrome Gene Curation Expert Panel",
  "Catecholaminergic Polymorphic Ventricular Tachycardia Gene Curation Expert Panel",
  "Dilated Cardiomyopathy Gene Curation Expert Panel",
  "Hypertrophic Cardiomyopathy Gene Curation Expert Panel",
  "Long QT syndrome Gene Curation Expert Panel",
  "Short QT syndrome Gene Curation Expert Panel")
scd<- clingen[clingen$GCEP %in% scd_panels, ]

# --- 3b. Add relevant curations from the general cardiovascular panel ---
hcvd_diseases <- c(
  "hypertrophic cardiomyopathy",
  "PRKAG2-related cardiomyopathy",
  "ACTN2-related cardiac and skeletal myopathy",
  "SCN5A-related cardiac rhythm disorder",
  "Timothy syndrome",
  "sick sinus syndrome 2, autosomal dominant"
)
hcvd <- clingen[clingen$GCEP == "Hereditary Cardiovascular Disease Gene Curation Expert Panel" &
                clingen$DISEASE.LABEL %in% hcvd_diseases &
                clingen$GENE.SYMBOL != "MT-TI", ]
scd<- rbind(scd,hcvd)
jlns <- clingen[clingen$GCEP == "Hearing Loss Gene Curation Expert Panel" &
                clingen$DISEASE.LABEL == "Jervell and Lange-Nielsen syndrome", ]
scd <- rbind(scd,jlns)
# ---4. Keep Definitive, Strong, Moderate curations ---
scd_levels<-c("Definitive","Strong","Moderate")
scd<- scd[scd$CLASSIFICATION %in% scd_levels, ]

# --- 5. Clean Column Names ----
names(scd) <- c("gene","hgnc_id","disease","mondo_id","moi","sop","classification","report_url","classification_date","gcep")

# --- 6. Save SCD gene-diseasse list ---
write.csv(scd, "data/processed/scd_gene_disease.csv", row.names=FALSE)
