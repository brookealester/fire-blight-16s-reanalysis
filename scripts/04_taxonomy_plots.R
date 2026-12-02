#!/usr/bin/env Rscript
# Step 4b: host (chloroplast/mitochondria) fraction per sample and class-level
# composition, for the paper-style (unfiltered) and bacteria-only tables.
# Usage: Rscript 04_taxonomy_plots.R <project_dir>
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(scales) })
proj <- commandArgs(trailingOnly = TRUE)[1]
source(file.path(proj, "scripts", "vt_colors.R"))
out <- file.path(proj, "results", "04_taxonomy")
pdf_dir <- file.path(proj, "results", "pdf")

meta <- fread(file.path(proj, "metadata", "metadata.tsv"))
meta[, cultivar := factor(cultivar, levels = names(cultivar_cols))]

# ASV table (biom TSV: first line is a comment, second the header)
tab <- fread(file.path(proj, "results", "03_dada2", "export", "feature-table.tsv"), skip = 1)
setnames(tab, 1, "asv")
long <- melt(tab, id.vars = "asv", variable.name = "sample-id", value.name = "reads")[reads > 0]
long[, `sample-id` := as.character(`sample-id`)]

tax <- fread(file.path(out, "export", "taxonomy.tsv"))
setnames(tax, c("asv", "taxon", "confidence"))
rank_of <- function(x, p) { m <- regmatches(x, regexpr(paste0(p, "__[^;]*"), x))
  out <- rep(NA_character_, length(x)); out[grepl(paste0(p, "__"), x)] <- sub(paste0(p, "__"), "", m); out }
tax[, `:=`(domain = rank_of(taxon, "d"), class = rank_of(taxon, "c"),
           order = rank_of(taxon, "o"), family = rank_of(taxon, "f"))]
tax[, group := fifelse(grepl("chloroplast", taxon, ignore.case = TRUE), "Chloroplast",
               fifelse(grepl("mitochondria", taxon, ignore.case = TRUE), "Mitochondria",
               fifelse(domain %in% "Bacteria", "Bacteria",
               fifelse(domain %in% "Archaea", "Archaea", "Unassigned / other"))))]
long <- merge(long, tax[, .(asv, group, class)], by = "asv")
long <- merge(long, meta[, .(`sample-id`, cultivar, health_status)], by = "sample-id")

# --- host fraction per sample ---------------------------------------------------------
host <- dcast(long[, .(reads = sum(reads)), by = .(`sample-id`, cultivar, health_status, group)],
              `sample-id` + cultivar + health_status ~ group, value.var = "reads", fill = 0)
for (g in c("Bacteria", "Chloroplast", "Mitochondria", "Archaea", "Unassigned / other"))
  if (!g %in% names(host)) host[, (g) := 0]
host[, total := Bacteria + Chloroplast + Mitochondria + Archaea + `Unassigned / other`]
host[, `:=`(pct_chloroplast = 100 * Chloroplast / total, pct_mito = 100 * Mitochondria / total,
            pct_bacteria = 100 * Bacteria / total)]
setorder(host, health_status, cultivar, `sample-id`)
fwrite(host, file.path(out, "host_fraction_per_sample.tsv"), sep = "\t")

pooled <- long[, .(reads = sum(reads)), by = .(health_status, group)][
  , pct := 100 * reads / sum(reads), by = health_status][order(health_status, -pct)]

# --- class composition --------------------------------------------------------------------
cls_unf <- long[, .(reads = sum(reads)), by = .(`sample-id`, health_status,
            label = fifelse(group %in% c("Chloroplast", "Mitochondria"), group,
                    fifelse(is.na(class), "Unassigned", class)))]
cls_bac <- long[group == "Bacteria", .(reads = sum(reads)),
                by = .(`sample-id`, health_status, label = fifelse(is.na(class), "Unclassified Bacteria", class))]
cls_unf[, rel := reads / sum(reads), by = `sample-id`]
cls_bac[, rel := reads / sum(reads), by = `sample-id`]

# Gammaproteobacteria share: pooled over reads, and mean of per-sample shares
gamma <- function(d) {
  ps <- d[, .(g = 100 * sum(rel[label == "Gammaproteobacteria"])), by = .(`sample-id`, health_status)]
  pl <- d[, .(pooled = 100 * sum(reads[label == "Gammaproteobacteria"]) / sum(reads)), by = health_status]
  merge(pl, ps[, .(mean_per_sample = mean(g), median_per_sample = median(g)), by = health_status], by = "health_status")
}
g_unf <- gamma(cls_unf); g_bac <- gamma(cls_bac)

sink(file.path(out, "taxonomy_summary.txt"))
cat("ASVs by group:\n"); print(tax[, .N, by = group][order(-N)])
cat("\nPooled read share by health status (unfiltered table):\n"); print(pooled)
cat("\nHealthy samples:\n")
cat(sprintf("  chloroplast %% per sample: median %.2f, range %.2f-%.2f\n",
            host[health_status == "Healthy", median(pct_chloroplast)],
            host[health_status == "Healthy", min(pct_chloroplast)], host[health_status == "Healthy", max(pct_chloroplast)]))
cat(sprintf("  samples with zero bacterial reads: %d of %d\n",
            host[health_status == "Healthy", sum(Bacteria == 0)], host[health_status == "Healthy", .N]))
cat(sprintf("  bacterial reads per healthy sample: %s\n", paste(host[health_status == "Healthy", Bacteria], collapse = ", ")))
cat("\nCanker samples:\n")
cat(sprintf("  chloroplast %% per sample: median %.1f, range %.1f-%.1f\n",
            host[health_status == "Canker", median(pct_chloroplast)],
            host[health_status == "Canker", min(pct_chloroplast)], host[health_status == "Canker", max(pct_chloroplast)]))
cat("\nGammaproteobacteria %, unfiltered (paper-style) table:\n"); print(g_unf)
cat("\nGammaproteobacteria %, bacteria-only table:\n"); print(g_bac)
cat("\nTop classes in cankers, bacteria-only (pooled %):\n")
top_c <- cls_bac[health_status == "Canker", .(reads = sum(reads)), by = label][, pct := 100 * reads / sum(reads)][order(-pct)]
print(head(top_c, 10))
sink()
cat(readLines(file.path(out, "taxonomy_summary.txt")), sep = "\n")

# --- figures ------------------------------------------------------------------------------
lvl <- host$`sample-id`
host_long <- melt(host[, .(`sample-id`, cultivar, health_status, Bacteria, Chloroplast, Mitochondria,
                           Other = Archaea + `Unassigned / other`)],
                  id.vars = c("sample-id", "cultivar", "health_status"), variable.name = "group", value.name = "reads")
host_long[, `:=`(`sample-id` = factor(`sample-id`, lvl), pct = 100 * reads / sum(reads)), by = `sample-id`]
p_host <- ggplot(host_long, aes(`sample-id`, pct, fill = group)) + geom_col(width = 0.9) +
  facet_grid(~ health_status, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(Bacteria = vt[["maroon"]], Chloroplast = vt[["teal"]],
                               Mitochondria = vt[["orange"]], Other = vt[["grey"]])) +
  labs(title = "Host vs bacterial reads after DADA2 (unfiltered table)", x = NULL, y = "% of reads", fill = NULL) +
  theme_vt() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
save_fig(p_host, file.path(pdf_dir, "04_host_fraction.pdf"), 11, 5)

class_plot <- function(d, title, file) {
  top <- d[, .(r = sum(rel)), by = label][order(-r)][1:min(8, .N), label]
  d <- copy(d)[, label := fifelse(label %in% top, label, "Other")][, .(rel = sum(rel)), by = .(`sample-id`, health_status, label)]
  d[, label := factor(label, c(top, "Other"))]
  d[, `sample-id` := factor(`sample-id`, lvl)]
  cols <- setNames(c(vt[["maroon"]], vt[["orange"]], vt[["teal"]], vt[["purple"]], vt[["turquoise"]],
                     vt[["pink"]], vt[["yellow"]], vt[["stone"]])[seq_along(top)], top)
  # chloroplast/mitochondria keep their host-plot colors when present
  if ("Chloroplast" %in% top) cols[["Chloroplast"]] <- vt[["teal"]]
  p <- ggplot(d, aes(`sample-id`, rel, fill = label)) + geom_col(width = 0.9) +
    facet_grid(~ health_status, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = c(cols, Other = vt[["grey"]])) + scale_y_continuous(labels = percent) +
    labs(title = title, x = NULL, y = "Relative abundance", fill = NULL) +
    theme_vt() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
  save_fig(p, file.path(pdf_dir, file), 11, 5.5)
}
class_plot(cls_unf, "Class composition, paper-style (unfiltered) table", "04_class_barplot_unfiltered.pdf")
class_plot(cls_bac, "Class composition, bacteria only (chloroplast/mitochondria removed)", "04_class_barplot_bacteria.pdf")
cat("figures written\n")
