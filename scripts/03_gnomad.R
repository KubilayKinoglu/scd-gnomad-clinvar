# =========================================================
# 03_gnomad.R
# Purpose: Retrieve gnomAD v4.1 allele frequencies for SCD gene variants via the gnomAD GraphQL API
# Input: data/processed/scd_gene_disease.csv
# Output: gnomAD variant frequencies in data/raw/
# =========================================================
library(data.table)
library(httr2)

# ----1. gnomAD API settings ----
gnomad_api <- "https://gnomad.broadinstitute.org/api"

gene_query <- '
query GeneVariants($gene: String!) {
  gene(gene_symbol: $gene, reference_genome: GRCh38) {
    variants(dataset: gnomad_r4) {
      variant_id
      exome {
        ac
        an
        populations { id ac an }
      }
      genome {
        ac
        an
        populations { id ac an }
      }
    }
  }
}'
plp_ids   <- fread("data/processed/clinvar_scd_plp.csv")$gnomad_id
vus_ids   <- fread("data/processed/clinvar_scd_vus.csv")$gnomad_id
scd_genes <- unique(fread("data/processed/scd_gene_disease.csv")$gene)

# --- 2. Function: get gnomAD frequencies of selected variants in one gene ---
get_gnomad_gene <- function(gene_name, keep_ids) {

  # 1. Send the query (timeout + retry, lesson from the panel project)
  resp <- request(gnomad_api) |>
    req_body_json(list(query = gene_query, variables = list(gene = gene_name))) |>
    req_timeout (300) |>
    req_retry(max_tries=3, retry_on_failure=TRUE) |>
    req_perform()

  # 2. Read the JSON response
  v <- resp_body_json(resp, simplifyVector = TRUE)$data$gene$variants
  if (is.null(v) || nrow(v) == 0) return(NULL)
  
  # 3. Keep only requested ClinVar variants (P/LP and VUS)
  v <- v[v$variant_id %in% keep_ids, ]
  if (nrow(v) == 0) return(NULL)

  # 4. Helper: build a long table for one data source ("exome" or "genome")
  make_long <- function(src) {
    d <- v[[src]]
    totals <- data.table(variant_id = v$variant_id, id = "all", ac = d$ac, an = d$an)
    pops   <- rbindlist(setNames(d$populations, v$variant_id), idcol = "variant_id")
    out    <- rbindlist(list(totals, pops), use.names = TRUE)
    setnames(out, "id", "pop")
    out[, source := src]
    out[!is.na(an)]
  }

  # 5. Combine exome and genome, add gene name
  res <- rbindlist(list(make_long("exome"), make_long("genome")))
  res[, gene := gene_name]
  res
}

# --- 3. Query all SCD genes (skip if already saved) ---
gnomad_file <- "data/raw/gnomad_scd_plp.csv"

if(!file.exists(gnomad_file)) {
  results<- list()
  for (g in scd_genes) {
    if (!is.null(results[[g]])) next
    message("Querying", g, "...")
    results[[g]] <- get_gnomad_gene(g, plp_ids)
    Sys.sleep(2)
  }
  gnomad <- rbindlist(results)
  fwrite(gnomad, gnomad_file)
}
# --- 3b. Query all SCD genes for ClinVar VUS (skip if already saved) ---
gnomad_vus_file <- "data/raw/gnomad_scd_vus.csv"

if (!file.exists(gnomad_vus_file)) {
  if (!exists("results_vus")) results_vus <- list()
  for (g in scd_genes) {
    if (!is.null(results_vus[[g]])) next
    message("Querying ", g, " (VUS) ...")
    results_vus[[g]] <- get_gnomad_gene(g, vus_ids)
    Sys.sleep(2)
  }
  gnomad_vus <- rbindlist(results_vus)
  fwrite(gnomad_vus, gnomad_vus_file)
}
gnomad_vus <- fread(gnomad_vus_file)

# --- 3c. Query all SCD genes for ClinVar CIP (skip if already saved) ---
cip_ids <- fread("data/processed/clinvar_scd_cip.csv")$gnomad_id
gnomad_cip_file <- "data/raw/gnomad_scd_cip.csv"

if (!file.exists(gnomad_cip_file)) {
  if (!exists("results_cip")) results_cip <- list()
  for (g in scd_genes) {
    if (!is.null(results_cip[[g]])) next
    message("Querying ", g, " (CIP) ...")
    results_cip[[g]] <- get_gnomad_gene(g, cip_ids)
    Sys.sleep(2)
  }
  gnomad_cip <- rbindlist(results_cip)
  fwrite(gnomad_cip, gnomad_cip_file)
}
gnomad_cip <- fread(gnomad_cip_file)

# ----4. Load saved gnomAD results ----
gnomad <- fread(gnomad_file)
