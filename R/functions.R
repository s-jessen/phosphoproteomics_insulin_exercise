# Volcano plot for differential expression results
#
# Draws a volcano plot from differential expression results with optional
# labeling of selected genes and automatic symmetric axis limits.
#
# Args:
#   results_sheet: A data.frame with at least the columns
#       - l2fc
#       - p
#       - p_adj
#     If `labels` are used, a `gene` column (character) should also be present.
#   labels: Character vector of gene IDs to annotate. Default = NULL (no labels).
#   xlim: Numeric length-2 vector giving x-axis limits. If NULL, limits are
#     symmetric around 0, based on the maximum |l2fc|.
#   ylim: Numeric length-2 vector giving y-axis limits. If NULL, uses
#     c(0, -log10(min(p_adj, na.rm = TRUE))).
#
# Details:
#   Points are colored by significance and direction using the global colors
#   `upregulated_color` and `downregulated_color` (and gray for unchanged).
#   The x-axis shows log2 fold change; the y-axis shows -log10 adjusted p-value.
#
# Returns:
#   A ggplot2 object.
#
# Example:
#   library(dplyr)
#   library(ggplot2)
#   set.seed(1)
#   df <- tibble(
#     gene = paste0("g", 1:1000),
#     l2fc = rnorm(1000, 0, 1),
#     p = runif(1000),
#     p_adj = p.adjust(p, method = "BH"),
#     regulated = ifelse(p_adj < 0.05, "+", "")
#   )
#   upregulated_color <- "#D95F02"
#   downregulated_color <- "#1B9E77"
#
#   # Basic plot
#   volcano_plot(df)
#
#   # With labels and manual limits
#   volcano_plot(
#     df,
#     labels = c("g10", "g20"),
#     xlim = c(-3, 3),
#     ylim = c(0, 8)
#   )
volcano_plot <- function(results_sheet, labels = NULL, xlim = NULL, ylim = NULL){

  #If no limits are supplied, these are standards
  if (is.null(xlim)){
    results_no_na <- results_sheet %>% 
      dplyr::filter(
        !is.na(p_adj),
        !is.na(p))

    max_x <- ceiling(max(abs(min(results_no_na$l2fc, na.rm = T)), max(results_no_na$l2fc, na.rm = T)))
    xlim <- c(-max_x, max_x)
  }

  if (is.null(ylim)){
    results_no_na <- results_sheet %>% 
      dplyr::filter(
        !is.na(p_adj),
        !is.na(p))
    
    max_y <- max(-log10(results_no_na$p))
    ylim <- c(0, max_y+1)
  }

  #Count upregulated features
  upregulated_count <- results_sheet %>%
    dplyr::filter(regulated == '+' & l2fc > 0) %>%
    nrow()

  #Count downregulated features
  downregulated_count <- results_sheet %>%
    dplyr::filter(regulated == '+' & l2fc < 0) %>%
    nrow()

  #Plot
  plot_data <- results_sheet %>%
    dplyr::mutate(label = case_when(
      site_id %in% labels ~ site_id,
      T ~NA
    )) %>%
    dplyr::mutate(color = case_when(
      l2fc >= 0 & regulated == '+' ~ "Upregulated",
      l2fc <= 0 & regulated == '+' ~ "Downregulated",
      TRUE ~ "Unchanged"))
  
  plot <- ggplot(plot_data, aes(x=l2fc, y=-log10(p)))+
    geom_point(aes(color = color, alpha=color), size = 1, shape = 16)+
    #Add feature counts in corners
    annotate("text", x = xlim[2]-0.5, y = ylim[2], label = paste("Up:", upregulated_count),
              size = 2, hjust = 1, vjust = 1, color = upregulated_color) +
    annotate("text", x = xlim[1]+0.5, y = ylim[2], label = paste("Down:", downregulated_count),
              size = 2, hjust = 0, vjust = 1, color = downregulated_color) +
    theme(
      legend.position = "none",
      aspect.ratio = 1,
      plot.title = element_text(hjust = 0.5)
    )+
    scale_color_manual(breaks = c("Upregulated", "Downregulated", "Unchanged"),
                        values=c(upregulated_color, downregulated_color, "gray50"))+
    scale_alpha_manual(breaks = c("Upregulated", "Downregulated", "Unchanged"),
                        values=c(1, 1, 0.5))+
    labs(
      x = "Log2FC",
      y = "-log10 (p-value)"
    )+
    coord_cartesian(y = ylim,
                    x = xlim)

  if (!is.null(labels)) {

    plot <- plot +
    ggrepel::geom_text_repel(
        aes(label = label),
        data = subset(plot_data, !is.na(label)),
        point.size=1,
        size=2,
        min.segment.length = 0.1,
        force=0.3,
        segment.size = 0.1,
        na.rm = T,
        max.overlaps = 20)
    }
  
  return(plot)
}
