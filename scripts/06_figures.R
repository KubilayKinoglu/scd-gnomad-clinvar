# ======================================================================
# 06_figures.R
# Purpose: Manuscript figures
# Input:  results/tables/summary_main.csv(from 04, section 21)
# Output: results/figures/fig2_main.png/.pdf
# ======================================================================

library(data.table)
library(ggplot2)
# ---- Figure 2: too-common rate by ClinVar class, base vs permissive ----
s <- fread("results/tables/summary_main.csv")
s[, class := factor(class, levels = c("P/LP", "VUS", "CIP (any P/LP)", "CIP (no P/LP)"),
                    labels = c("P/LP", "VUS", "CIP\n(any P/LP)", "CIP\n(no P/LP)"))]
s[, scenario := factor(scenario, levels = c("Base", "Permissive (x4)"),
                        labels = c("Base parameters", "Permissive parameters (thresholds \u00d74)"))]
s[, label := paste0(scales::comma(too_common), "/", scales::comma(n))]
fig2 <- ggplot(s, aes(class, pct, fill = scenario)) +
        geom_col(position = position_dodge(width = 0.75), width = 0.7) +
        geom_text(aes(label = label), position = position_dodge(width = 0.75),
                  angle = 90, hjust = -0.1, size = 2.3, colour = "#666666") +
        facet_wrap(~group) +
        scale_fill_manual(values = c("#84b9f3", "#1b64be"), name = NULL) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.30)),
                           labels = function(x) paste0(x, "%")) +
        labs(x = NULL, y = "Variants too common for disease (%)") +
        theme_minimal(base_size = 11) +
        theme(panel.grid.major.x = element_blank(),
              panel.grid.minor = element_blank(),
              legend.position = "top",
              strip.text = element_text(face = "bold"),
              axis.text = element_text(colour = "#666666"))

dir.create("results/figures", showWarnings = FALSE)
ggsave("results/figures/fig2_main.png", fig2, width=7, height=4.2, dpi=300,bg="white")
ggsave("results/figures/fig2_main.pdf", fig2, width=7, height = 4.2)

# ---- Figure 3: too-common rate by gene, (A) VUS top 15, (B) CIP with any P/LP submission top 10 (by number too common) ----
a <- fread("results/tables/vus_gene_summary.csv")[1:15][, panel := "A. VUS"]
b <- fread("results/tables/cip_plp_gene_summary.csv")[1:10][, panel := "B. CIP with any P/LP submission"]
g <- rbind(a, b, fill = TRUE)

thr_levels <- c("1\u00d710\u207b\u2075 (CPVT, SQTS)", "4\u20135\u00d710\u207b\u2075 (HCM, LQTS)",
                "1\u00d710\u207b\u2074 (ARVC, BrS)", "4\u00d710\u207b\u2074 (DCM)")
g[, thr := factor(fcase(max_af <= 1e-5, thr_levels[1],
                        max_af <= 5e-5, thr_levels[2],
                        max_af <= 1e-4, thr_levels[3],
                        default =       thr_levels[4]), levels = thr_levels)]
g[, label := paste0(scales::comma(too_common), "/", scales::comma(n))]

# Order genes by pct within each panel
g[, key := paste0(gene, "___", panel)]
setorder(g, panel, pct)
g[, key := factor(key, levels = unique(key))]

fig3 <- ggplot(g, aes(x = pct, y = key, colour = thr)) +
  geom_segment(aes(x = 0, xend = pct, yend = key), linewidth = 1) +
  geom_point(size = 3) +
  geom_text(aes(label = label), hjust = -0.25, size = 2.6, colour = "#666666") +
  facet_wrap(~panel, scales = "free_y", ncol = 2) +
  scale_y_discrete(labels = function(x) sub("___.*", "", x)) +
  scale_colour_manual(values = c("#0f4a96", "#2370cd", "#519ced", "#84b9f3"),
                      name = "Disease threshold", drop = FALSE) +
  guides(colour = guide_legend(nrow = 2, title.position = "top")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.3)),
                     labels = function(x) paste0(x, "%")) +
  labs(x = "Variants too common for disease (%)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        axis.text          = element_text(colour = "#666666"),
        strip.text         = element_text(face = "bold", hjust = 0),
        legend.position    = "bottom")

ggsave("results/figures/fig3_genes.png", fig3, width = 8, height = 5, dpi = 300, bg = "white")
ggsave("results/figures/fig3_genes.pdf", fig3, width = 8, height = 5, device = cairo_pdf)