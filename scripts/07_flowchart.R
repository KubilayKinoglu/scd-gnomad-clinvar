# 07_flowchart.R - Figure 1: study flowchart
# All counts are computed from the data files and checked against the manuscript.

library(data.table)
library(ggplot2)

classes <- c(plp = "P/LP", vus = "VUS", cip = "CIP")

# ---- 1. Counts ----
n_clinvar <- sapply(names(classes), function(x) nrow(fread(sprintf("data/processed/clinvar_scd_%s.csv", x))))
n_gnomad  <- sapply(names(classes), function(x) uniqueN(fread(sprintf("data/raw/gnomad_scd_%s.csv", x))$variant_id))
s1 <- fread("results/tables/supplementary_table_S1.csv")
s2 <- fread("results/tables/supplementary_table_S2.csv")
n_tested   <- sapply(classes, function(k) s1[clinvar_class == k, .N])
n_common   <- sapply(classes, function(k) s2[clinvar_class == k, .N])
n_excluded <- n_gnomad - n_tested

# Print the counts, then stop if any differs from the manuscript
print(rbind(n_clinvar, n_gnomad, n_excluded, n_tested, n_common))
stopifnot(n_clinvar == c(14192, 59162, 12855),
          n_gnomad  == c(3184, 34275, 11403),
          n_tested  == c(3156, 33253, 11241),
          n_common  == c(26, 1162, 3045))

# ---- 2. Boxes ----
fmt <- function(v) paste0("P/LP ", format(v[1], big.mark = ","),
                          "    VUS ", format(v[2], big.mark = ","),
                          "    CIP ", format(v[3], big.mark = ","))
boxes <- data.table(
  title  = c("ClinVar records in 63 SCD genes",
             "Observed in gnomAD v4.1",
             "Tested",
             "Too common for disease\n(exceeding at least one threshold)",
             "Excluded: no applicable threshold\n(FXN, LAMP2, HCN4)"),
  counts = c(fmt(n_clinvar), fmt(n_gnomad), fmt(n_tested), fmt(n_common), fmt(n_excluded)),
  x = c(3.5, 3.5, 3.5, 3.5, 8.3),
  y = c(9.0, 6.8, 3.6, 1.4, 5.2),
  w = c(5.0, 5.0, 5.0, 5.0, 3.6),
  h = c(1.3, 1.3, 1.3, 1.6, 1.6))

# ---- 3. Arrows (box edge to box edge) ----
arrows <- data.table(x    = c(3.5, 3.5, 3.5, 3.5),
                     y    = c(8.35, 6.15, 2.95, 5.2),
                     xend = c(3.5, 3.5, 3.5, 6.5),
                     yend = c(7.45, 4.25, 2.20, 5.2))

# ---- 4. Plot ----
p <- ggplot() +
  geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
               arrow = arrow(length = unit(2, "mm"), type = "closed"),
               linewidth = 0.4, colour = "grey30") +
  geom_rect(data = boxes, aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2),
            fill = "white", colour = "grey30", linewidth = 0.4) +
  geom_text(data = boxes, aes(x = x, y = y + 0.05, label = title),
            vjust = 0, fontface = "bold", size = 3.5, lineheight = 0.95) +
  geom_text(data = boxes, aes(x = x, y = y - 0.15, label = counts), vjust = 1, size = 3.2) +
  coord_cartesian(xlim = c(0.8, 10.3), ylim = c(0.4, 9.9), expand = FALSE) +
  theme_void()

ggsave("results/figures/fig1_flowchart.pdf", p, width = 7.5, height = 6)
ggsave("results/figures/fig1_flowchart.png", p, width = 7.5, height = 6, dpi = 300)
message("Figure 1 saved.")
