# ============================================================
# 05_faf.R
# Purpose: Get gnomAD v4.1 grpmax filtering allele frequency (FAF95)
#          for ClinVar P/LP and VUS variants in SCD genes
# Input:   data/processed/clinvar_scd_plp.csv, clinvar_scd_vus.csv
#          data/processed/scd_gene_disease.csv
# Output:  data/raw/gnomad_faf.csv
# Note:    the API returns grpmax FAF95 under the legacy name "popmax",
#          separately for exomes and genomes
# ============================================================

library(data.table)
library(httr2)

# ---- 1. Sample: all flagged P/LŞ + 30 from each other group ----
plp_dom <- fread("results/tables/plp_dominant_whiffin.csv")
vus_dom <- fread("results/tables/vus_dominant_whiffin.csv")
set.seed(2026)
query_ids<- unique(c(
  plp_dom[too_common == TRUE, variant_id],
  plp_dom[too_common == FALSE][sample(.N,30), variant_id],
  vus_dom[too_common == TRUE][sample(.N,30), variant_id],
  vus_dom[too_common == FALSE][sample(.N,30), variant_id]
))

# ============================================================
# 05_faf.R
# Purpose: Cross-check the Poisson test against gnomAD v4.1 grpmax
#          filtering allele frequency (FAF95) in a sample of variants
#          from dominant genes
# Input:   results/tables/plp_dominant_whiffin.csv, vus_dominant_whiffin.csv
# Output:  data/raw/gnomad_faf_sample.csv
# Note:    FAF is only returned by the single-variant query (not the gene
#          query), as "popmax" (legacy name), separately for exomes/genomes
# ============================================================

library(data.table)
library(httr2)

gnomad_api <- "https://gnomad.broadinstitute.org/api"

# --- 1. Sample: all flagged P/LP + 30 from each other group ---
plp_dom <- fread("results/tables/plp_dominant_whiffin.csv")
vus_dom <- fread("results/tables/vus_dominant_whiffin.csv")
set.seed(2026)
query_ids <- unique(c(
  plp_dom[too_common == TRUE, variant_id],
  plp_dom[too_common == FALSE][sample(.N, 30), variant_id],
  vus_dom[too_common == TRUE][sample(.N, 30), variant_id],
  vus_dom[too_common == FALSE][sample(.N, 30), variant_id]
))

# --- 2. Functions: one request = up to 50 variants via GraphQL aliases ---
faf_batch_query <- function(ids) {
  parts <- paste0("v", seq_along(ids), ': variant(variantId: "', ids, '", dataset: gnomad_r4) {',
                  ' variant_id exome { faf95 { popmax } } genome { faf95 { popmax } } }')
  paste0("{ ", paste(parts, collapse = " "), " }")
}
get_popmax <- function(x, src) {
  p <- x[[src]][["faf95"]][["popmax"]]
  if (is.null(p)) NA_real_ else p
}
get_faf_batch <- function(ids) {
  resp <- request(gnomad_api) |>
    req_body_json(list(query = faf_batch_query(ids))) |>
    req_timeout(300) |>
    req_retry(max_tries = 3, retry_on_failure = TRUE) |>
    req_perform()
  d <- resp_body_json(resp)$data
  rbindlist(lapply(d, function(x) {
    if (is.null(x)) return(NULL)
    data.table(variant_id = x$variant_id,
               faf_exome  = get_popmax(x, "exome"),
               faf_genome = get_popmax(x, "genome"))
  }))
}

# --- 3. Query in batches (skip if already saved) ---
faf_file <- "data/raw/gnomad_faf_sample.csv"
if (!file.exists(faf_file)) {
  batches <- split(query_ids, ceiling(seq_along(query_ids) / 20))
  if (!exists("faf_results")) faf_results <- list()
  for (i in seq_along(batches)) {
    if (!is.null(faf_results[[as.character(i)]])) next
    message("FAF batch ", i, " / ", length(batches))
    faf_results[[as.character(i)]] <- get_faf_batch(batches[[i]])
    Sys.sleep(1)
  }
  fwrite(rbindlist(faf_results), faf_file)
}
faf <- fread(faf_file)