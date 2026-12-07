options(stringsAsFactors = FALSE)
root <- Sys.getenv("STUDY_PROJECT")
base <- file.path(root, "22_astro_nonharmony_methods_20260927")
out <- file.path(base, "23_composition_bubbles_20260928")
for (d in c("figures", "tables")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
.libPaths(c(file.path(root, "12_mouse_snRNA_core_20260919/software/R_libs_4.4"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
stopifnot(any(systemfonts::system_fonts()$family == "Times New Roman"))
palette <- c("#DC050C", "#008A25", "#FB8072", "#1965B0", "#661100", "#7BAFDE", "#882E72", "#B17BA6", "#FF7F00", "#FDB462")
save_pdf <- function(p, stem, h) {
  grDevices::cairo_pdf(file.path(out, "figures", paste0(stem, ".pdf")), width = 8.27, height = h, family = "Times New Roman")
  print(p); grDevices::dev.off()
}
plots_source <- plots_group <- list()
all_tables <- list()
for (method in c("rpca", "cca")) {
  dat <- read.csv(gzfile(file.path(base, "tables", paste0(method, "_umap_coordinates.csv.gz"))))
  stopifnot(nrow(dat) == 26748L, !anyDuplicated(dat$cell_id), sum(dat$dataset == "Dryad_4d") == 9488L,
            sum(dat$dataset == "GSE306031_3w6w") == 17260L, !anyNA(dat[c("cluster", "dataset", "timepoint", "condition")]))
  cl <- sort(unique(as.integer(dat$cluster)))
  prefix <- if (method == "rpca") "R" else "C"
  dat$subcluster <- factor(paste0(prefix, dat$cluster), levels = paste0(prefix, cl))
  src_levels <- c("Dryad 4 d", "GSE306031 3/6 w")
  dat$source <- ifelse(dat$dataset == "Dryad_4d", src_levels[1], src_levels[2])
  dat$source <- factor(dat$source, levels = src_levels)
  group_levels <- c("Dryad 4 d | Control", "Dryad 4 d | Epilepsy", "GSE306031 3 w | Control", "GSE306031 3 w | Epilepsy", "GSE306031 6 w | Control", "GSE306031 6 w | Epilepsy")
  dat$group <- paste0(ifelse(dat$dataset == "Dryad_4d", "Dryad 4 d", paste0("GSE306031 ", sub("w$", " w", dat$timepoint))),
                      " | ", ifelse(dat$condition == "control", "Control", "Epilepsy"))
  stopifnot(all(dat$condition %in% c("control", "epilepsy")), all(dat$group %in% group_levels))
  dat$group <- factor(dat$group, levels = group_levels)
  for (view in c("source", "group")) {
    counts <- as.data.frame(table(row = dat[[view]], subcluster = dat$subcluster))
    names(counts)[3] <- "n_cells"
    counts$row_total <- ave(counts$n_cells, counts$row, FUN = sum)
    stopifnot(all(counts$row_total > 0), sum(counts$n_cells) == nrow(dat))
    counts$percent <- 100 * counts$n_cells / counts$row_total
    stopifnot(all(abs(tapply(counts$percent, counts$row, sum) - 100) < 1e-8))
    counts$method <- toupper(method)
    write.csv(counts, file.path(out, "tables", paste0(method, "_subcluster_proportions_by_", view, ".csv")), row.names = FALSE)
    all_tables[[paste(method, view)]] <- counts
    row_levels <- if (view == "source") src_levels else group_levels
    counts$row <- factor(counts$row, levels = rev(row_levels))
    p <- ggplot(counts, aes(subcluster, row)) +
      geom_point(data = counts[counts$n_cells > 0, ], aes(size = percent, color = subcluster), alpha = 0.95) +
      scale_color_manual(values = setNames(palette[seq_along(cl)], paste0(prefix, cl)), guide = "none") +
      scale_size_area(name = "Astrocyte fraction (%)", max_size = 9, limits = c(0, 100), breaks = c(1, 5, 10, 25, 50),
                      guide = guide_legend(override.aes = list(color = "#666666"), nrow = 1, title.position = "top")) +
      scale_x_discrete(drop = FALSE, expand = expansion(add = 0.65)) +
      scale_y_discrete(drop = FALSE, expand = expansion(add = 0.5)) +
      labs(x = "Astrocyte subcluster", y = NULL, title = paste0(toupper(method), " | Astrocyte subcluster composition"),
           subtitle = "Bubble area = fraction of astrocytes within each row; all 26,748 nuclei") +
      theme_minimal(base_family = "Times New Roman", base_size = 11) +
      theme(panel.grid.major = element_line(color = "#E8ECF0", linewidth = 0.35), panel.grid.minor = element_blank(),
            axis.text.y = element_text(face = "bold", color = "#263648", size = 11),
            axis.text.x = element_text(face = "bold", color = "#263648", size = 11),
            axis.title.x = element_text(face = "bold", margin = margin(t = 8)),
            plot.title = element_text(face = "bold", size = 14), plot.subtitle = element_text(size = 9),
            legend.position = "bottom", legend.title = element_text(face = "bold"),
            plot.margin = margin(8, 12, 8, 8))
    if (view == "source") { plots_source[[method]] <- p; h <- 3.0 } else { plots_group[[method]] <- p; h <- 4.5 }
    save_pdf(p, paste0(toupper(method), "_astro_subcluster_bubbles_by_", view), h)
  }
}
save_pdf((plots_source$rpca / plots_source$cca) + plot_annotation(caption = "R/C identifiers are method-specific; matching numbers do not imply matched biological states.",
          theme = theme(text = element_text(family = "Times New Roman"), plot.caption = element_text(size = 9))),
         "RPCA_CCA_astro_subcluster_bubbles_by_dataset", 6.5)
save_pdf((plots_group$rpca / plots_group$cca) + plot_annotation(caption = "Fractions are pooled-nucleus descriptions, not animal-level estimates or statistical tests.",
          theme = theme(text = element_text(family = "Times New Roman"), plot.caption = element_text(size = 9))),
         "RPCA_CCA_astro_subcluster_bubbles_by_time_condition", 9.5)
write.csv(do.call(rbind, all_tables), file.path(out, "tables", "all_bubble_source_data.csv"), row.names = FALSE)
message("DONE: 6 vector PDFs, 5 source tables; no changes to Seurat objects.")
