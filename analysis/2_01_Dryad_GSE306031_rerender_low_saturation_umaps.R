options(stringsAsFactors = FALSE)
set.seed(100)

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[[1]] else
  Sys.getenv("STUDY_PROJECT")
.libPaths(c(
  file.path(root, '12_mouse_snRNA_core_20260919', 'software', 'R_libs_4.4'),
  .libPaths()
))
out <- file.path(root, '19_Dryad_GSE306031_integrated_20260925')
fig_dir <- file.path(out, 'figures')
tab_path <- file.path(out, 'tables', 'umap_coordinates_and_labels.csv.gz')
stopifnot(file.exists(tab_path), dir.exists(fig_dir))

suppressPackageStartupMessages(library(ggplot2))
if (!any(systemfonts::system_fonts()$family == 'Times New Roman'))
  stop('Times New Roman font is unavailable')

theme_set(theme_classic(base_family = 'Times New Roman', base_size = 10) +
  theme(axis.line = element_line(linewidth = .35, colour = '#303030'),
        axis.ticks = element_line(linewidth = .35, colour = '#303030'),
        axis.title = element_text(face = 'bold'),
        axis.text = element_text(face = 'bold'),
        plot.title = element_text(face = 'bold', size = 12),
        plot.subtitle = element_text(colour = '#555555'),
        legend.text = element_text(size = 8.5),
        legend.position = 'right'))

save_pdf <- function(p, stem, width_mm, height_mm) {
  grDevices::cairo_pdf(file.path(fig_dir, paste0(stem, '.pdf')),
                       width = width_mm / 25.4,
                       height = height_mm / 25.4,
                       family = 'Times New Roman', onefile = TRUE)
  print(p)
  grDevices::dev.off()
}

save_preview <- function(p, stem, width_mm, height_mm) {
  grDevices::png(file.path(fig_dir, paste0(stem, '_preview.png')),
                 width = width_mm / 25.4, height = height_mm / 25.4,
                 units = 'in', res = 180, type = 'cairo-png',
                 family = 'Times New Roman', bg = 'white')
  print(p)
  grDevices::dev.off()
}

cat('Reading all-cell UMAP coordinate table\n')
umap <- read.csv(gzfile(tab_path), check.names = FALSE)
required <- c('cell_id', 'UMAP_1', 'UMAP_2', 'dataset', 'cluster', 'broad_celltype')
stopifnot(all(required %in% names(umap)), nrow(umap) == 207245L,
          !anyDuplicated(umap$cell_id))

type_order <- c('Excitatory_neuron', 'Inhibitory_neuron', 'Astrocyte',
                'Oligodendrocyte', 'OPC', 'Microglia', 'Endothelial',
                'Pericyte_VLMC', 'Ependymal', 'Unresolved')
cluster_levels <- as.character(sort(as.integer(unique(umap$cluster))))

dataset_cols <- c(
  Dryad_4d = '#5F88B1',
  GSE306031_3w6w = '#D97B78'
)
type_cols <- c(
  Excitatory_neuron = '#CF777E',
  Inhibitory_neuron = '#6FA17B',
  Astrocyte = '#E49A91',
  Oligodendrocyte = '#6288AD',
  OPC = '#987C72',
  Microglia = '#89AFCB',
  Endothelial = '#9C6F91',
  Pericyte_VLMC = '#B39AAF',
  Ependymal = '#D99545',
  Unresolved = '#DDB47B'
)

hues <- seq(8, 368, length.out = length(cluster_levels) + 1L)[-1L]
lum <- rep(c(65, 72, 61), length.out = length(cluster_levels))
chr <- rep(c(43, 38, 47), length.out = length(cluster_levels))
cluster_cols <- setNames(grDevices::hcl(h = hues, c = chr, l = lum,
                                       fixup = TRUE), cluster_levels)

umap$dataset <- factor(umap$dataset, levels = names(dataset_cols))
umap$cluster <- factor(as.character(umap$cluster), levels = cluster_levels)
umap$broad_celltype <- factor(umap$broad_celltype, levels = type_order)
stopifnot(!anyNA(umap$dataset), !anyNA(umap$cluster),
          !anyNA(umap$broad_celltype))

set.seed(100)
umap <- umap[sample.int(nrow(umap)), , drop = FALSE]

median_labels <- function(df, col) {
  d <- df[!is.na(df[[col]]), , drop = FALSE]
  aggregate(d[, c('UMAP_1', 'UMAP_2')],
            by = list(label = d[[col]]), FUN = median)
}

plot_umap <- function(group, colours, title, with_labels = TRUE) {
  p <- ggplot(umap, aes(UMAP_1, UMAP_2, colour = .data[[group]])) +
    geom_point(shape = 16, size = .075, alpha = .55, stroke = 0) +
    scale_colour_manual(values = colours, drop = FALSE) +
    coord_fixed(ratio = 1) +
    labs(title = title,
         subtitle = 'All 207,245 nuclei; no cell subsampling',
         x = 'UMAP 1', y = 'UMAP 2', colour = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2.4, alpha = 1)))
  if (with_labels) {
    d <- median_labels(umap, group)
    p <- p + geom_text(data = d,
      aes(UMAP_1, UMAP_2, label = label), inherit.aes = FALSE,
      family = 'Times New Roman', size = 2.8, fontface = 'bold',
      colour = '#202020')
  }
  p
}

p_dataset <- plot_umap('dataset', dataset_cols, 'Harmony UMAP by dataset', FALSE)
p_cluster <- plot_umap('cluster', cluster_cols, 'Unsupervised clusters', TRUE)
p_annotated <- plot_umap('broad_celltype', type_cols,
                         'Annotated broad cell types', TRUE)

canonical <- c('01_Harmony_UMAP_dataset', '02_Harmony_UMAP_cluster',
               '03_Harmony_UMAP_annotated')
for (stem in canonical) {
  old <- file.path(fig_dir, paste0(stem, '.pdf'))
  backup <- file.path(fig_dir, paste0(stem, '_v1_dark_palette.pdf'))
  if (file.exists(old) && !file.exists(backup)) file.copy(old, backup)
}

save_pdf(p_dataset, canonical[[1]], 240, 175)
save_pdf(p_cluster, canonical[[2]], 250, 190)
save_pdf(p_annotated, canonical[[3]], 255, 190)

save_preview(p_dataset, canonical[[1]], 240, 175)
save_preview(p_cluster, canonical[[2]], 250, 190)
save_preview(p_annotated, canonical[[3]], 255, 190)

palette_table <- rbind(
  data.frame(figure = 'dataset', level = names(dataset_cols),
             colour = unname(dataset_cols)),
  data.frame(figure = 'cluster', level = names(cluster_cols),
             colour = unname(cluster_cols)),
  data.frame(figure = 'broad_celltype', level = names(type_cols),
             colour = unname(type_cols)))
write.csv(palette_table,
          file.path(out, 'tables', 'UMAP_low_saturation_palette_20261012.csv'),
          row.names = FALSE)

writeLines(c(
  'UMAP palette-only revision (2026-10-12).',
  'All 207,245 cells retained; no subsampling or coordinate changes.',
  'Dataset, cluster and broad-cell-type factor orders retained.',
  'Point size and alpha retained from the original figures.',
  'Only the manual colour palettes and neutral text/axis greys changed.',
  'Canonical outputs are editable Times New Roman vector PDFs.'),
  file.path(out, 'UMAP_low_saturation_revision_QA.txt'))

cat('COMPLETE: low-saturation UMAP trio rendered\n')
