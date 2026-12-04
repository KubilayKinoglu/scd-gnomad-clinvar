# =======================================================================
# 04. Analysis.R
# Purpose: Compare gnomAD allele frequencies of Clinvar P/LP variants with disease-specific 
#          maximum credible allele frequencies (Whiffin et al.,2017)
# Input: data/raw/gnomad_scd_plp.csv
#        data/processed/scd_gene_disease.csv
#        data/processed/clinvar_scd_plp.csv
#Output: Results table in results/tables/
# =======================================================================

# ---- Packages ----
library(data.table)

# ---- 1. Read data ----
gnomad<- fread("data/raw/gnomad_scd_plp.csv")

# ----2. Combine exome and genome counts ----
comb <- gnomad[, .(ac = sum(ac), an= sum(an)), by = .(variant_id, gene,pop)]

# ----3. Allele frequency per population ----
comb[, af:= ifelse(an>0, ac/an, NA)]

# ----4. Popmax across main (non-founfer) populations ----
main_pops <- c("afr","amr","eas","nfe","sas")
popmax<- comb[pop %in% main_pops & !is.na(af), .(popmax_af=max(af)), by= .(variant_id,gene)]

# ---- 5. Disease parameters (Whiffin et al. 2017, Genet Med, doi:10.1038/gim.2017.26) ----
# HCM, DCM, ARVC, LQTS, BrS: Table 1 (prevalence; HCM max allelic = upper 95% CI of MYBPC3 c.1504C>T)
# CPVT: Table 2; other cardiac conditions: max allelic 0.1 (upper CI of PKP2 c.2146-1G>C, rounded up)
# SQTS: not in Whiffin; prevalence set equal to CPVT (1/10,000), max allelic 0.1
params <- data.table(
  disease_group = c("HCM", "DCM", "ARVC", "LQTS",  "BrS", "CPVT", "SQTS"),
  prevalence    = c(1/500,   1/250,   1/1000,   1/2000,   1/1000,   1/10000,   1/10000),
  max_allelic   = c(0.02,   0.10,    0.10,     0.10,     0.10,     0.10,      0.10),
  penetrance    = c(0.5,     0.5,     0.5,      0.5,      0.5,      0.5,       0.5)
)
params[, max_af:= 0.5 * prevalence * max_allelic/penetrance]

# --- 6. Map gene-disease curations to disease groups ---
genes <- fread("data/processed/scd_gene_disease.csv")

genes[, disease_group := fcase(
  grepl("Arrhythmogenic", gcep),     "ARVC",
  grepl("Brugada", gcep),            "BrS",
  grepl("Catecholaminergic", gcep),  "CPVT",
  grepl("Dilated", gcep),            "DCM",
  grepl("Hypertrophic", gcep),       "HCM",
  grepl("Long QT", gcep),            "LQTS",
  grepl("Short QT", gcep),           "SQTS",
  disease %in% c("hypertrophic cardiomyopathy",
                 "PRKAG2-related cardiomyopathy",
                 "ACTN2-related cardiac and skeletal myopathy"), "HCM",
  disease == "Timothy syndrome",                         "LQTS",
  disease == "SCN5A-related cardiac rhythm disorder",    "BrS",
  default = NA_character_
)]

  # SCN5A-related cardiac rhythm disorder covers both BrS and LQT3: add an LQTS copy
genes <- rbind(genes, genes[disease == "SCN5A-related cardiac rhythm disorder"][, disease_group := "LQTS"])

# ----7. Gene-level thresholds (dominant curations only) ----
ar_genes <- genes[moi == "AR", unique(gene)]
dom<- genes[moi %in%  c("AD","SD") & !is.na(disease_group) & !(gene %in% ar_genes)]
dom <- merge (dom, params[, .(disease_group, max_af)], by= "disease_group")
gene_thr<- dom[, .(max_af = max(max_af), 
                 groups = paste(sort(unique(disease_group)),collapse = ";")) , by= gene]

# ---- 8. Compare popmax AF with gene theresholds ----
res <- merge(popmax, gene_thr, by ="gene") 

# ----9. Whiffin statistical test(Poisson upper 95% bound) ----
stat <- merge(comb[pop %in% main_pops], gene_thr[, .(gene,max_af)], by="gene")
stat[, max_ac := pmax(qpois(0.95, an * max_af), 1)]
stat[, exceeds := ac> max_ac]
too_common <- stat[, .(too_common = any(exceeds)), by = variant_id]
res <- merge(res, too_common, by ="variant_id")

#---- 10. Save too-common variants ----
too_common_tab <- res[too_common == TRUE][order(gene, -popmax_af)]
fwrite(too_common_tab, "results/tables/too_common_variants.csv")

#---- 11. Mixed-MOI genes: recessive thresholds ----
# max AF = sqrt(prevalence * allelic * genetic/penetrance); deliberately permissive
mixed_genes <- c("KCNQ1","CASQ2","TNNI3","JPH2","ALPK3")
stopifnot(setequal(mixed_genes, intersect(genes[moi != "AR", gene], ar_genes)))
rec_params <- data.table(
  gene = mixed_genes,
  rec_disease =c("JLNS","CPVT (AR)", "DCM (AR)", "DCM (AR)", "HCM (AR)"),
  prevalence = c(1/200000, 1/10000,
                 params[disease_group =="DCM", prevalence],
                 params[disease_group =="DCM", prevalence],
                 params[disease_group =="HCM", prevalence]),
genetic = c(1, 0.1, 0.01, 0.01, 0.01), 
allelic = 1,
penetrance = 0.5        
)
rec_params[, rec_max_af := sqrt(prevalence * allelic *genetic/penetrance)]

#---- 12.Mixed-MOI genes: dominant thresholds ----
mixed_dom <- genes[gene %in% mixed_genes & moi %in% c("AD", "SD") & !is.na(disease_group)]
mixed_dom <- merge(mixed_dom, params[, .(disease_group, max_af)], by="disease_group")
mixed_thr <- mixed_dom[, .(dom_max_af = max(max_af),
                           dom_groups = paste(sort(unique(disease_group)), collapse = ";")), by="gene"]
mixed_thr <- merge(mixed_thr, rec_params[, .(gene,rec_disease,rec_max_af)], by="gene")

#----13. Mixed-MOI genes: Dominant and recessive Poisson tests ----
mixed_stat <- merge(comb[pop %in% main_pops & gene %in% mixed_genes],
                    mixed_thr[, .(gene, dom_max_af, rec_max_af)], by="gene")
                    mixed_stat[, ":=" (dom_exceeds = ac > pmax(qpois(0.95, an * dom_max_af), 1),
                                       rec_exceeds = ac > pmax(qpois(0.95, an * rec_max_af), 1))]
mixed_res <- mixed_stat[, .(too_common_dom = any(dom_exceeds),
                            too_common_rec = any(rec_exceeds)),
                           by=.(variant_id,gene)]
mixed_tab <- merge(mixed_res,
                   fread("data/processed/clinvar_scd_plp.csv")[, .(variant_id=gnomad_id, Name, PhenotypeList,stars)],
                   by = "variant_id")
fwrite(mixed_tab, "results/tables/mixed_moi_variants.csv")

#---- 14.Whiffin test as a function (works for P/LP and VUS)
run_whiffin <- function(gnomad_dt, scale = 1) {
  cmb <- gnomad_dt[, .(ac = sum(ac), an = sum(an)), by = .(variant_id, gene, pop)]
  cmb <- cmb[pop %in% main_pops]

  # Dominant-only genes
  st <- merge(cmb, gene_thr[, .(gene, max_af)], by = "gene")
  st[, exceeds := ac > pmax(qpois(0.95, an * max_af * scale), 1)]
  dom <- st[, .(too_common = any(exceeds)), by = .(variant_id, gene)]

  # Mixed-MOI genes: dominant and recessive thresholds
  ms <- merge(cmb, mixed_thr[, .(gene, dom_max_af, rec_max_af)], by = "gene")
  ms[, `:=`(dom_exceeds = ac > pmax(qpois(0.95, an * dom_max_af * scale), 1),
            rec_exceeds = ac > pmax(qpois(0.95, an * rec_max_af), 1))]
  mix <- ms[, .(too_common_dom = any(dom_exceeds),
                too_common_rec = any(rec_exceeds)),
            by = .(variant_id, gene)]

  # AR-only genes: recessive threshold only
  ar <- merge(cmb, ar_params[, .(gene, rec_max_af)], by = "gene")
  ar[, exceeds := ac > pmax(qpois(0.95, an * rec_max_af), 1)]
  rec <- ar[, .(too_common_rec = any(exceeds)), by = .(variant_id, gene)]

  list(dominant = dom, mixed = mix, recessive = rec)
}
# --- 15. AR-only genes: recessive thresholds (FXN excluded: mostly GAA repeat expansions) ---
ar_params <- data.table(
  gene      = c("BAG5", "FLII", "LDB3", "LMOD2", "MYZAP", "NRAP", "PLEKHM2", "PPA2", "RPL3L",
                "KLHL24", "TRIM63", "PPP1R13L", "TECRL", "TRDN", "SLC25A4"),
  rec_group = c(rep("DCM", 9), rep("HCM", 2), "ARVC", rep("CPVT", 2), "MTDPS12B")
)
ar_params[, prevalence := fcase(
  rec_group == "DCM",      params[disease_group == "DCM", prevalence],
  rec_group == "HCM",      params[disease_group == "HCM", prevalence],
  rec_group == "ARVC",     params[disease_group == "ARVC", prevalence],
  rec_group == "CPVT",     1/10000,
  rec_group == "MTDPS12B", 1/100000)]
ar_params[, genetic := fcase(rec_group %in% c("DCM", "HCM", "ARVC"), 0.01,
                             rec_group == "CPVT", 0.1,
                             rec_group == "MTDPS12B", 1)]
ar_params[, rec_max_af := sqrt(prevalence * 1 * genetic / 0.5)]
stopifnot(setequal(ar_params$gene, setdiff(setdiff(ar_genes, mixed_genes), "FXN")))

# --- 17. Run the Whiffin test on both arms and save ---
r_plp <- run_whiffin(gnomad)
r_vus <- run_whiffin(fread("data/raw/gnomad_scd_vus.csv"))

vus_info <- fread("data/processed/clinvar_scd_vus.csv")[, .(variant_id = gnomad_id, Name, PhenotypeList, stars)]
fwrite(merge(r_vus$dominant,  vus_info, by = "variant_id"), "results/tables/vus_dominant_whiffin.csv")
fwrite(merge(r_vus$mixed,     vus_info, by = "variant_id"), "results/tables/vus_mixed_whiffin.csv")
fwrite(merge(r_vus$recessive, vus_info, by = "variant_id"), "results/tables/vus_recessive_whiffin.csv")
fwrite(r_plp$dominant, "results/tables/plp_dominant_whiffin.csv")
# --- 18. ClinVar review stars vs Whiffin result (dominant genes) ---
stars_tab <- function(res_dom, info_file) {
  s <- fread(info_file)[, .(variant_id = gnomad_id, stars)]
  merge(res_dom, s, by = "variant_id")[, .(n = .N, too_common = sum(too_common),
                                           pct = round(100 * mean(too_common), 2)), by = stars][order(stars)]
}
plp_by_stars <- stars_tab(r_plp$dominant, "data/processed/clinvar_scd_plp.csv")
vus_by_stars <- stars_tab(r_vus$dominant, "data/processed/clinvar_scd_vus.csv")
fwrite(plp_by_stars, "results/tables/plp_by_stars.csv")
fwrite(vus_by_stars, "results/tables/vus_by_stars.csv")

# 1-star vs 2-star VUS
vus_star_test <- vus_by_stars[stars %in% 1:2, prop.test(too_common, n)]

# --- 19. Middle Eastern (mid) secondary analysis, dominant genes ---
# Same thresholds; counts <= 2 treated as uninformative (mid AN ~6,000)
run_mid <- function(gnomad_dt, main_dom) {
  m <- gnomad_dt[pop == "mid", .(ac = sum(ac), an = sum(an)), by = .(variant_id, gene)]
  m <- merge(m, gene_thr[, .(gene, max_af)], by = "gene")
  m[, mid_flag := fcase(ac == 0,                           "not observed",
                        ac <= qpois(0.95, an * max_af),    "compatible",
                        ac <= 2,                           "exceeds, low count",
                        default =                          "exceeds")]
  merge(m, main_dom[, .(variant_id, too_common)], by = "variant_id", all.x = TRUE)
}
mid_plp <- run_mid(gnomad, r_plp$dominant)
mid_vus <- run_mid(fread("data/raw/gnomad_scd_vus.csv"), r_vus$dominant)
fwrite(mid_plp, "results/tables/mid_plp.csv")
fwrite(mid_vus, "results/tables/mid_vus.csv")

# ----19. Cross-check with gnomAD grpmax FAF95 (sample of dominant-gene variants, see 05) ----
faf_s <- fread("data/raw/gnomad_faf_sample.csv")
faf_s[, faf := pmax(faf_exome, faf_genome, na.rm=TRUE)]
faf_s[is.na(faf), faf := 0] # no FAF created by gnomAD: variant too rare
ours <- rbind(r_plp$dominant[, .(variant_id, gene, too_common, class ="P/LP")],
              r_vus$dominant[, .(variant_id, gene, too_common, class ="VUS")])
cmp <- merge (faf_s, ours, by="variant_id")
cmp <- merge(cmp, gene_thr[, .(gene, max_af)], by ="gene")
cmp[, faf_too_common := faf> max_af]
fwrite (cmp, "results/tables/faf_crosscheck_sample.csv")

# --- 21. Summary table for Figure 2: too-common rate by class, gene group and scenario ---
r_plp4 <-run_whiffin(gnomad, scale = 4)
r_vus4<- run_whiffin(fread("data/raw/gnomad_scd_vus.csv"), scale = 4)
summarise_run <- function(r, cls, scen) {
  rbind(r$dominant[, .(group = "Dominant genes",  n =.N, too_common = sum(too_common))],
        r$mixed[,    .(group = "Mixed-MOI genes", n = .N, too_common = sum(too_common_dom))]
  )[, `:=`(class = cls, scenario = scen)]
}
summary_main <- rbind(summarise_run(r_plp,  "P/LP", "Base"),
                      summarise_run(r_plp4, "P/LP", "Permissive (x4)"),
                      summarise_run(r_vus,  "VUS",  "Base"),
                      summarise_run(r_vus4, "VUS",  "Permissive (x4)"))
summary_main[, pct := 100 * too_common / n]
fwrite(summary_main, "results/tables/summary_main.csv")

# ---- 22. Gene-level summary for Figure 3: VUS too-common rate by gene and threshold ----
vus_gene_summary<- merge(
    r_vus$dominant[, .(n=.N, too_common= sum(too_common)), by = gene],
    gene_thr[, .(gene, max_af,groups)], by="gene")
vus_gene_summary[, pct:=100*too_common/n]
fwrite(vus_gene_summary[order(-too_common)], "results/tables/vus_gene_summary.csv")

# ---- 23. CIP arm: Whiffin test, split by whether any submitter called it P/LP ----
gnomad_cip <- fread("data/raw/gnomad_scd_cip.csv")
cip_info <- fread("data/processed/clinvar_scd_cip.csv")[, .(variant_id = gnomad_id, plp_submitted = ClinSigSimple == 1)]
r_cip  <- run_whiffin(gnomad_cip)
r_cip4 <- run_whiffin(gnomad_cip, scale = 4)
cip_tab <- function(res, col) {
  merge(res, cip_info, by = "variant_id")[, .(n = .N, too_common = sum(get(col)),
                                               pct = round(100 * mean(get(col)), 2)), by = plp_submitted]
}
cip_summary <- rbindlist(list(
  cbind(model = "Dominant",                   scenario = "Base", cip_tab(r_cip$dominant,  "too_common")),
  cbind(model = "Dominant",                   scenario = "x4",   cip_tab(r_cip4$dominant, "too_common")),
  cbind(model = "Mixed MOI (dominant thr.)",  scenario = "Base", cip_tab(r_cip$mixed,     "too_common_dom")),
  cbind(model = "Mixed MOI (dominant thr.)",  scenario = "x4",   cip_tab(r_cip4$mixed,    "too_common_dom")),
  cbind(model = "Mixed MOI (recessive thr.)", scenario = "Base", cip_tab(r_cip$mixed,     "too_common_rec")),
  cbind(model = "Recessive only",             scenario = "Base", cip_tab(r_cip$recessive, "too_common_rec"))))
setorder(cip_summary, model, scenario, -plp_submitted)
fwrite(cip_summary, "results/tables/cip_summary.csv")
mid_cip <- run_mid(gnomad_cip, r_cip$dominant)
fwrite(mid_cip, "results/tables/mid_cip.csv")
# Add CIP subgroups to the Figure 2 summary
cip_yes <- cip_info[plp_submitted == TRUE, variant_id]
cip_no  <- cip_info[plp_submitted == FALSE, variant_id]
sub_run <- function(r, ids) lapply(r, function(x) x[variant_id %in% ids])
summary_main <- rbind(summary_main,
  summarise_run(sub_run(r_cip,  cip_yes), "CIP (any P/LP)", "Base"),
  summarise_run(sub_run(r_cip4, cip_yes), "CIP (any P/LP)", "Permissive (x4)"),
  summarise_run(sub_run(r_cip,  cip_no),  "CIP (no P/LP)",  "Base"),
  summarise_run(sub_run(r_cip4, cip_no),  "CIP (no P/LP)",  "Permissive (x4)"),
  fill = TRUE)
summary_main[, pct := 100 * too_common / n]
fwrite(summary_main, "results/tables/summary_main.csv")
# Gene-level summary of CIP with any P/LP submission (Figure 3B)
cip_gene_summary <- merge(
  merge(r_cip$dominant, cip_info, by = "variant_id")[plp_submitted == TRUE,
                                                      .(n = .N, too_common = sum(too_common)), by = gene],
  gene_thr[, .(gene, max_af, groups)], by = "gene")
cip_gene_summary[, pct := 100 * too_common / n]
fwrite(cip_gene_summary[order(-too_common)], "results/tables/cip_plp_gene_summary.csv")

# ---- 24. Supplementary tables S1 (all tested variants) and S2 (too common) ----
build_supp <- function(r, r4, mid_tab, gnomad_dt, info_file, cls) {
  info <- fread(info_file)[, .(VariationID = paste(unique(VariationID), collapse = ";"),
                               Name = first(Name), stars = max(stars),
                               any_plp_submission = max(ClinSigSimple)), by = .(variant_id = gnomad_id)]
  gn <- gnomad_dt[pop == "all", .(gnomad_ac = sum(ac), gnomad_an = sum(an)), by = variant_id]

  dom <- r$dominant[, .(variant_id, gene, model = "Dominant", too_common_dominant = too_common)]
  dom <- merge(dom, r4$dominant[, .(variant_id, robust_x4 = too_common)], by = "variant_id")
  dom <- merge(dom, gene_thr[, .(gene, threshold_dominant = max_af)], by = "gene")

  mix <- r$mixed[, .(variant_id, gene, model = "Mixed MOI",
                     too_common_dominant = too_common_dom, too_common_recessive = too_common_rec)]
  mix <- merge(mix, r4$mixed[, .(variant_id, robust_x4 = too_common_dom)], by = "variant_id")
  mix <- merge(mix, mixed_thr[, .(gene, threshold_dominant = dom_max_af,
                                  threshold_recessive = rec_max_af)], by = "gene")

  rec <- r$recessive[, .(variant_id, gene, model = "Recessive only", too_common_recessive = too_common_rec)]
  rec <- merge(rec, ar_params[, .(gene, threshold_recessive = rec_max_af)], by = "gene")

  out <- rbindlist(list(dom, mix, rec), use.names = TRUE, fill = TRUE)
  out <- merge(out, gn, by = "variant_id", all.x = TRUE)
  out <- merge(out, mid_tab[, .(variant_id, mid_ac = ac, mid_an = an, mid_flag)], by = "variant_id", all.x = TRUE)
  out <- merge(out, info, by = "variant_id", all.x = TRUE)
  out[, clinvar_class := cls]
  out
}

supp_s1 <- rbind(
  build_supp(r_plp, r_plp4, mid_plp, gnomad, "data/processed/clinvar_scd_plp.csv", "P/LP"),
  build_supp(r_vus, r_vus4, mid_vus, fread("data/raw/gnomad_scd_vus.csv"),
             "data/processed/clinvar_scd_vus.csv", "VUS"),
  build_supp(r_cip, r_cip4, mid_cip, gnomad_cip, "data/processed/clinvar_scd_cip.csv", "CIP"))

# Readable labels instead of TRUE/FALSE or 0/1 (Excel localises logicals)
for (col in c("too_common_dominant", "too_common_recessive", "robust_x4")) {
  set(supp_s1, j = col, value = fifelse(supp_s1[[col]], "Yes", "No", na = ""))
}
supp_s1[, any_plp_submission := fifelse(any_plp_submission == 1, "Yes", "No", na = "")]
supp_s1[, clinvar_class := factor(clinvar_class, levels = c("P/LP", "VUS", "CIP"))]
setcolorder(supp_s1, c("clinvar_class", "gene", "variant_id", "Name", "VariationID", "stars",
                       "any_plp_submission", "model", "gnomad_ac", "gnomad_an",
                       "threshold_dominant", "too_common_dominant", "robust_x4",
                       "threshold_recessive", "too_common_recessive", "mid_ac", "mid_an", "mid_flag"))
setorder(supp_s1, clinvar_class, gene, variant_id)
supp_s2 <- supp_s1[too_common_dominant == "Yes" | too_common_recessive == "Yes"]
supp_s3 <- supp_s1[clinvar_class == "CIP" & any_plp_submission == "Yes" & robust_x4 == "Yes"]

fwrite(supp_s1, "results/tables/supplementary_table_S1.csv")
fwrite(supp_s2, "results/tables/supplementary_table_S2.csv")
fwrite(supp_s3, "results/tables/supplementary_table_S3.csv")
writexl::write_xlsx(list(S1_all_tested = supp_s1, S2_too_common = supp_s2,
                         S3_CIP_PLP_robust = supp_s3),
                    "results/tables/supplementary_tables.xlsx")
