library("ggplot2")
library("gggenes")
library("cowplot")
library("ggrepel")
library("gridExtra")


f_plot <- function(in_file, out_file){
  df_region <- read.delim2(in_file)
  df_region$seq_domain_start <- df_region$Start + df_region$Domain_start - 1
  df_region$seq_domain_end <- df_region$Start + df_region$Domain_end - 1

  df_region$middle <- (df_region$seq_domain_start + df_region$seq_domain_end) / 2

  #------------- Specify different colors
  color_value <- c(
    "precursor" = "#FF0000",
    "immunity" = "#FFA500",
    "regulator" = "#008000",
    "peptidase/transporter" = "#0000FF",
    "peptidase" = "#00CCCC",
    "transporter" = "#FF00FF",
    "others" = "#FFFFFF"
  )

  if (sum(!is.na(df_region$Pfam_domain)) > 0) {
    color_value["domain"] <- "#000000"
  }

  #------------- Plot gene cluster
  p1 <- ggplot(
    df_region,
    aes(
      xmin = Start,
      xmax = End,
      x = middle,
      y = Region,
      fill = CDs_Class,
      forward = Orientation
    )
  ) +
    facet_wrap(~ Region, scales = "free", ncol = 1) +
    geom_gene_arrow(
      arrowhead_height = unit(3, "mm"),
      arrowhead_width = unit(1, "mm")
    ) +
    ggrepel::geom_text_repel(
      df_region,
      mapping = aes(x = middle, y = Region, label = Domain_index),
      inherit.aes = FALSE,
      nudge_y = 1,
      lineheight = 0.1
    ) +
    geom_subgene_arrow(
      data = subset(df_region, !is.na(df_region$Domain_index)),
      aes(
        xsubmin = seq_domain_start,
        xsubmax = seq_domain_end,
        fill = "domain"
      )
    ) +
    scale_fill_brewer(palette = "Set3") +
    theme(legend.position = "right") +
    labs(
      x = paste("Contig: ", unique(df_region$Contig), sep = ""),
      y = ""
    ) +
    theme(
      axis.text.y = element_blank(),
      axis.line.x = element_line(colour = "black")
    ) +
    theme(panel.grid.major.y = element_line(colour = "black")) +
    scale_fill_manual(values = color_value)

  #------------- Plot description
  df_region_plot <- df_region[, c(
    "CDs",
    "Domain_index",
    "Partial_index",
    "Domain_description",
    "CDs_Class"
  )]
  tt <- gridExtra::ttheme_default(
    colhead = list(fg_params = list(parse = TRUE)),
    base_size = 10,
    padding = unit(c(2, 4), "mm")
  )
  p2 <- gridExtra::tableGrob(df_region_plot, rows = NULL, theme = tt)

  #------------- Combine two figures
  q <- cowplot::plot_grid(
    p1,
    p2,
    ncol = 1,
    rel_heights = c(2, 14),
    align = "v",
    axis = "tb"
  )

  svg(file = out_file, height = 16, width = 12)
  print(q)
  dev.off()
}


args <- commandArgs(T)

f_plot(args[1], args[2])
