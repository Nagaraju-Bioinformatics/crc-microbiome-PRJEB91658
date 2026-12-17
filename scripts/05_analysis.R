# Data analysis and visualisation in R.
# Usage: Rscript scripts/05_analysis.R OUT_DIR
#
# Parts whose input is missing are skipped.
#
# Tables:  diversity.csv
# Figures: R1_read_filtering.png, R2_genus_composition.png, R3_genomes.png, R4_defense_systems.png,
#          R5_ordination.png (only with four or more runs), R6_batches.png (two batches of four or more runs)
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(ggrepel)
})
out <- commandArgs(trailingOnly = TRUE)[1]
tab <- function(f) file.path(out, "tables", f)
save_plot <- function(p, f, h, w = 7.2) ggsave(file.path(out, "figures", f), p, width = w, height = h, dpi = 300, bg = "white")
theme_set(theme_classic(base_size = 9) + theme(legend.position = "top", legend.title = element_blank(),
          axis.text = element_text(colour = "black"), plot.title.position = "plot"))
read_quiet <- function(f) read_csv(tab(f), show_col_types = FALSE)

qc <- read_quiet("qc_summary.csv")
qc_runs <- qc$run_accession
height <- 1.4 + 0.24 * length(qc_runs)
have_kraken <- file.exists(tab("genus_read_pairs.csv"))

# ---- diversity, from genus-level read pairs ---------------------------------
if (have_kraken) {
genus <- read_quiet("genus_read_pairs.csv")
runs <- setdiff(names(genus), c("taxid", "name"))
counts <- t(as.matrix(genus[, runs])); colnames(counts) <- genus$name
share <- counts / rowSums(counts)
shannon <- apply(share, 1, function(p) { p <- p[p > 0]; -sum(p * log(p)) })
diversity <- tibble(run_accession = runs, genus_read_pairs = rowSums(counts),
                    genera_above_0.1_percent = rowSums(share > 0.001), shannon_genus = round(shannon, 3),
                    top_genus = colnames(counts)[max.col(share, ties.method = "first")],
                    top_genus_percent = round(100 * apply(share, 1, max), 2))
write_csv(diversity, tab("diversity.csv"))
}

# ---- 1. reads kept and removed ----------------------------------------------
p <- qc |>
  transmute(run_accession, Kept = kept_read_pairs, Removed = raw_read_pairs - kept_read_pairs) |>
  pivot_longer(-run_accession) |>
  mutate(name = factor(name, c("Removed", "Kept")), run_accession = factor(run_accession, rev(qc_runs))) |>
  ggplot(aes(value / 1e6, run_accession, fill = name)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(Kept = "#2a6fbb", Removed = "#e08a1e"), breaks = c("Kept", "Removed")) +
  scale_x_continuous(expand = expansion(c(0, 0.04))) +
  labs(x = "Read pairs (millions)", y = NULL, title = "Read pairs kept and removed by fastp")
save_plot(p, "R1_read_filtering.png", max(height, 2.2))

# ---- 2. genus composition ---------------------------------------------------
if (have_kraken) {
top <- names(sort(colMeans(share), decreasing = TRUE))[seq_len(min(10, ncol(share)))]
palette <- c("#2a6fbb", "#e08a1e", "#3d9970", "#b5423c", "#7b5ea7", "#8c6d4f", "#d678a8", "#7f9a2f", "#2fa3b5", "#4a4a4a")
comp <- as.data.frame(100 * share[, top, drop = FALSE], check.names = FALSE)
if (ncol(share) > length(top)) comp[["All other genera"]] <- 100 - rowSums(comp)
comp$run_accession <- rownames(share)
comp <- pivot_longer(comp, -run_accession) |>
  mutate(name = factor(name, rev(unique(name))), run_accession = factor(run_accession, rev(runs)))
fills <- c(setNames(palette[seq_along(top)], top), "All other genera" = "#d9d9d9")
p <- ggplot(comp, aes(value, run_accession, fill = name)) +
  geom_col(width = 0.75, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = fills, breaks = intersect(names(fills), levels(comp$name))) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = "Share of microbial read pairs assigned to a genus (%)", y = NULL, title = "Genus composition (Kraken2)") +
  theme(legend.position = "right", legend.text = element_text(face = "italic"), plot.margin = margin(5, 8, 5, 5))
save_plot(p, "R2_genus_composition.png", max(height, 3.4))
}

# ---- 3 and 4. genomes and defence systems -----------------------------------
if (file.exists(tab("mag_summary.csv"))) {
  mags <- read_quiet("mag_summary.csv")
  if (nrow(mags) > 0) {
    # short labels when there is only one run
    mags$label <- if (n_distinct(mags$run_accession) == 1) sub("^.*\\.bin\\.", "bin ", mags$mag) else mags$mag
    if ("species_name" %in% names(mags)) mags$label <- ifelse(is.na(mags$species_name), mags$label, paste0(mags$label, ": ", mags$species_name))
    if (file.exists(tab("gtdb_by_ani.csv"))) {  # names found only with the GTDB representatives
      g <- read_quiet("gtdb_by_ani.csv")
      found <- g$gtdb_species[match(mags$mag, g$mag)]
      mags$label <- ifelse(is.na(mags$species_name) & !is.na(found), paste0(mags$label, ": ", found), mags$label)
    }
    if ("looks_mixed" %in% names(mags)) mags$label <- ifelse(mags$looks_mixed %in% TRUE, paste0(mags$label, " (mixed)"), mags$label)
    if (any(!is.na(mags$completeness))) {
      mags$mimag_quality <- factor(mags$mimag_quality, c("high", "medium", "low"))
      p <- ggplot(mags, aes(completeness, contamination, shape = mimag_quality, colour = mimag_quality)) +
        geom_vline(xintercept = c(50, 90), linetype = 2, colour = "grey60") +
        geom_hline(yintercept = c(5, 10), linetype = 2, colour = "grey60") +
        geom_point(size = 2.2) +
        scale_colour_manual(values = c(high = "#2a6fbb", medium = "#e08a1e", low = "#6b6b6b")) +
        labs(x = "Completeness (%)", y = "Contamination (%)", title = "Recovered genomes by CheckM2 quality")
    } else {
      p <- ggplot(mags, aes(size_bp / 1e6, n50_bp / 1e3)) +
        geom_point(size = 2.2, colour = "#2a6fbb") +
        geom_text_repel(aes(label = label), data = filter(mags, size_bp >= 1e6), size = 2.6, seed = 1, box.padding = 0.5, min.segment.length = 0.2, segment.colour = "grey60") +
        scale_x_continuous(limits = c(0, NA), expand = expansion(c(0.02, 0.12))) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.1))) +
        labs(x = "Genome size (million bases)", y = "N50 (thousand bases)", title = "Recovered genomes (CheckM2 not run, so quality is unknown)")
    }
    save_plot(p, "R3_genomes.png", 3.4)
  }
  defence <- read_csv(tab("defense_systems.csv"), show_col_types = FALSE)
  if (nrow(defence) > 0) {
    checked <- mags$mag[!is.na(mags$defense_systems)]
    grid <- count(defence, mag, type) |> complete(mag = checked, type, fill = list(n = 0)) |>
      mutate(mag = factor(mag, rev(checked)))
    p <- ggplot(grid, aes(type, mag, fill = n)) +
      geom_tile(colour = "white", linewidth = 0.6) +
      geom_text(aes(label = ifelse(n > 0, n, ""), colour = n > max(n) / 2), size = 2.8, show.legend = FALSE) +
      scale_fill_gradient(low = "#eef3f8", high = "#1f5a96") +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
      labs(x = NULL, y = NULL, title = "Defence systems per genome (DefenseFinder)") +
      theme(legend.position = "none", axis.line = element_blank(), axis.ticks = element_blank(),
            axis.text.x = element_text(angle = 40, hjust = 1))
    save_plot(p, "R4_defense_systems.png", 1.8 + 0.26 * length(checked))
  }
}

# ---- 5. do runs differ by library batch? ------------------------------------
if (have_kraken && length(runs) >= 4) {
  n <- nrow(share)
  bray <- matrix(0, n, n, dimnames = list(runs, runs))
  for (i in seq_len(n)) for (j in seq_len(n)) bray[i, j] <- sum(abs(share[i, ] - share[j, ])) / 2
  fit <- cmdscale(as.dist(bray), k = 2, eig = TRUE)
  pct <- round(100 * fit$eig[1:2] / sum(fit$eig[fit$eig > 0]), 1)
  meta <- read_tsv(tab("my_runs.tsv"), show_col_types = FALSE) |> select(run_accession, library_batch)
  pts <- tibble(run_accession = runs, x = fit$points[, 1], y = fit$points[, 2]) |> left_join(meta, by = "run_accession")
  batch <- factor(pts$library_batch)
  colours <- c("#2a6fbb", "#e08a1e", "#3d9970")
  note <- NULL

  # Tests only with two batches of at least four runs each. Exploratory: p values are not corrected.
  if (nlevels(batch) == 2 && min(table(batch)) >= 4) {
    # PERMANOVA (Anderson 2001) on Bray-Curtis distances: share of variation explained by batch
    r2 <- function(g) {
      total <- sum(bray[lower.tri(bray)]^2) / n
      within <- sum(sapply(levels(g), function(l) { i <- g == l; d <- bray[i, i]; sum(d[lower.tri(d)]^2) / sum(i) }))
      1 - within / total
    }
    set.seed(1)
    seen <- r2(batch)
    p_perm <- (1 + sum(replicate(9999, r2(sample(batch))) >= seen - 1e-12)) / 10000
    cls <- read_quiet("classification_summary.csv")
    values <- list(
      "Read pairs before filtering (millions)" = qc$raw_read_pairs[match(runs, qc$run_accession)] / 1e6,
      "Duplicate reads (%)" = qc$duplication_percent[match(runs, qc$run_accession)],
      "Read pairs classified (%)" = cls$classified_percent[match(runs, cls$run_accession)],
      "Shannon diversity, genus level" = diversity$shannon_genus[match(runs, diversity$run_accession)])
    rows <- lapply(names(values), function(v) {
      m <- tapply(values[[v]], batch, median)
      tibble(measure = v, median_1 = m[[1]], median_2 = m[[2]], p_value = wilcox.test(values[[v]] ~ batch, exact = FALSE)$p.value, test = "Wilcoxon rank-sum")
    })
    table_out <- bind_rows(rows, tibble(measure = "Genus composition, share of variation explained by batch (%)", median_1 = NA, median_2 = NA,
                                        r2_percent = 100 * seen, p_value = p_perm, test = "PERMANOVA, Bray-Curtis, 9,999 permutations"))
    names(table_out)[2:3] <- paste0("median_", levels(batch))
    write_csv(mutate(table_out, across(where(is.numeric), \(x) signif(x, 4))), tab("batch_comparison.csv"))
    note <- sprintf("Batch explains %.1f%% of the variation (PERMANOVA p = %.2g)", 100 * seen, p_perm)

    long <- bind_rows(lapply(names(values)[3:4], function(v) tibble(measure = v, value = values[[v]], batch = batch)))
    long$measure <- factor(long$measure, names(values)[3:4])
    sizes <- table(batch)
    levels(long$batch) <- sprintf("%s\n(%d runs)", names(sizes), sizes)
    p <- ggplot(long, aes(batch, value, colour = batch, shape = batch)) +
      geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1), size = 1.8) +
      stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.35, colour = "black", show.legend = FALSE) +
      facet_wrap(~measure, scales = "free_y") +
      scale_colour_manual(values = colours) +
      labs(x = "Library batch", y = NULL, title = "Classified reads and diversity in the two library batches") +
      theme(legend.position = "none", strip.background = element_blank(), strip.text = element_text(size = 9))
    save_plot(p, "R6_batches.png", 3, 5.5)
  }

  p <- ggplot(pts, aes(x, y, colour = library_batch, shape = library_batch)) +
    geom_point(size = 2.4) +
    scale_colour_manual(values = colours) +
    coord_equal() +
    labs(x = sprintf("Axis 1 (%.1f%%)", pct[1]), y = sprintf("Axis 2 (%.1f%%)", pct[2]), title = "Runs by genus composition (Bray-Curtis)", subtitle = note)
  save_plot(p, "R5_ordination.png", 4.4, 5)
}
cat("R figures written to", file.path(out, "figures"), "\n")
