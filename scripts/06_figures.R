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

# --- Figure 3: VUS too-common rate by gene (top 15), coloured by disease threshold ---
g <- fread("results/tables/vus_gene_summary.csv")[1:15]
thr_levels <- c("1\u00d710\u207b\u2075 (CPVT, SQTS)", "~5\u00d710\u207b\u2075 (HCM, LQTS)",
                "1\u00d710\u207b\u2074 (ARVC)", "4.5\u00d710\u207b\u2074 (DCM)")
g[, thr := factor(fcase(max_af <= 1e-5, thr_levels[1],
                        max_af <= 5e-5, thr_levels[2],
                        max_af <= 1e-4, thr_levels[3],
                        default =       thr_levels[4]), levels = thr_levels)]
g[, label := paste0(scales::comma(too_common), "/", scales::comma(n))]

fig3 <- ggplot(g, aes(x = pct, y = reorder(gene, pct), colour = thr)) +
  geom_segment(aes(x = 0, xend = pct, yend = reorder(gene, pct)), linewidth = 1) +
  geom_point(size = 3) +
  geom_text(aes(label = label), hjust = -0.25, size = 2.8, colour = "#666666") +
  scale_colour_manual(values = c("#0f4a96", "#2370cd", "#519ced", "#84b9f3"),
                      name = "Disease threshold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2)),
                     labels = function(x) paste0(x, "%")) +
  labs(x = "VUS too common for disease (%)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        axis.text          = element_text(colour = "#666666"))

ggsave("results/figures/fig3_genes.png", fig3, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("results/figures/fig3_genes.pdf", fig3, width = 7, height = 5, device = cairo_pdf)