root <- file.path(Sys.getenv("STUDY_PROJECT"), "19_Dryad_GSE306031_integrated_20260925")
.libPaths(c(file.path(Sys.getenv("STUDY_PROJECT"), "12_mouse_snRNA_core_20260919", "software", "R_libs_4.4"), .libPaths()))
suppressPackageStartupMessages(library(ggplot2))
stopifnot(any(systemfonts::system_fonts()$family == "Times New Roman"))
inventory <- read.csv(file.path(root, "tables", "annotation_marker_inventory.csv"))
inventory <- inventory[inventory$present, ]
gene_order <- unique(inventory$gene)
panel_order <- unique(inventory$panel)
type_order <- c("Excitatory_neuron", "Inhibitory_neuron", "Astrocyte",
                "Oligodendrocyte", "OPC", "Microglia", "Endothelial",
                "Pericyte_VLMC", "Ependymal", "Unresolved")
cluster_order <- as.character(sort(as.integer(read.csv(file.path(root, "tables", "cluster_marker_scores_and_labels.csv"))$cluster)))
theme_set(theme_classic(base_family = "Times New Roman", base_size = 10) +
            theme(axis.line = element_line(linewidth = .35),
                  axis.ticks = element_line(linewidth = .35),
                  plot.title = element_text(face = "bold", size = 12),
                  strip.text = element_text(face = "bold")))
for (nm in c("04_annotation_DotPlot_by_cluster", "05_annotation_DotPlot_by_celltype")) {
  d <- read.csv(file.path(root, "tables", paste0(nm, "_plot_data.csv")))
  d$features.plot <- factor(d$features.plot, levels = gene_order)
  d$gene_panel <- factor(d$gene_panel, levels = panel_order)
  d$id <- factor(d$id, levels = if (grepl("cluster", nm)) cluster_order else rev(type_order))
  p <- ggplot(d, aes(features.plot, id, size = pct.exp, colour = avg.exp.scaled)) +
    geom_point() +
    facet_grid(~gene_panel, scales = "free_x", space = "free_x") +
    scale_radius(name = "Percent Expressed", limits = c(0, 100), range = c(0, 4.5)) +
    scale_colour_gradient(low = "#F4EFFA", high = "#5B1A8C",
                          name = "Average Expression") +
    labs(title = if (grepl("cluster", nm)) "Marker programs by unsupervised cluster" else "Marker programs by broad cell type",
         x = NULL, y = NULL) +
    guides(size = guide_legend(order = 1),
           colour = guide_colourbar(order = 2, display = "rectangles")) +
    theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, size = 7.5),
          axis.text.y = element_text(size = 8), strip.text.x = element_text(size = 8),
          panel.spacing.x = grid::unit(2.5, "mm"), legend.position = "right")
  grDevices::cairo_pdf(file.path(root, "figures", paste0(nm, ".pdf")),
                       width = 330 / 25.4,
                       height = if (grepl("cluster", nm)) 190 / 25.4 else 150 / 25.4,
                       family = "Times New Roman")
  print(p)
  grDevices::dev.off()
}
