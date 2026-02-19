This project is an analysis of a dataset published in Cell Reports ([Kjærgaard *et al*, Cell Reports Medicine](https://www.sciencedirect.com/science/article/pii/S2666379125002368?via%3Dihub)). The study contains skeletal muscle samples from 10 participants who underwent a euglycemic hyperinsulinemic glucose clamp and a bout of high intensity bike ergometer exercise on two separate days. Samples were analyzed using 11-plex TMT phosphoproteomics.

The below code uses limma for differential expression analysis and PhosR for several steps related to kinase prediction, and adheres to tidyverse coding principles.

The project was built under R v. 4.5.1 and package versions and dependencies are managed by [`renv`](https://rstudio.github.io/renv/).

To run the project locally:
```bash
#Clone the GitHub repository
git clone https://github.com/s-jessen/b2a_res_single_fiber.git
```

From within R:
```r
#Install renv, if not already installed
install.packages("renv")

#Restore the package environment
renv::restore()
```

Data files created are stored as RDS files in the `/data` folder and loaded at the top of the relevant Quarto files (but not depicted below)
In addition, a script containing settings, such as color mappings and ggplot theme is loaded at the top of each Quarto file (but not depicted below).

# Data preparation
In the below, we load the data frame and perform the necessary data wrangling to extract the relevant columns to construct data frames and objects for downstream analysis, which can be saved for later loading.

The objects we are creating are: 

- Metadata file (*metadata*)
- Cleaned data frame
    - Filtering for contaminants and low localization probability
    - Removing duplicate phosphosites with `PhosR::phosCollapse`
    - Obtaining columns for phosphoexperiment construction
    - Log2 transformation
    - Filtering for complete cases (no missing values)
    - MedianScaling
- Phosphoexperiments for insulin and exercise samples (denoted `se`; For downstream PhosR functions)
    - `se_insulin`
    - `se_exercise`
    - `se_ratios_insulin` (log2fold changes)
    - `se_ratios_exercise` (log2fold changes)
- Long form data frames for easy plotting
    - `df_long` for individual absolute values
    - `df_long_l2fc` for individual log2fold changes

## Clean data frame
Load data frame and construct the required columns that will later be used to create a `PhosphoExperiment`
``` r
metadata <- read.csv(here::here('data-raw/metadata.csv'), header = T) %>% 
  tibble::column_to_rownames("sample") %>% 
  dplyr::mutate(sample = row.names(.)) %>% 
  dplyr::mutate(across(everything(), as.factor)) %>% 
  dplyr::mutate(condition = paste0(treatment, "_", time))

#Load and clean data
df <- read.delim(here::here('data-raw/Combined_ins_ex.txt'), header = T) %>% 
  dplyr::rename_with(snakecase::to_snake_case) %>% 
  dplyr::mutate(across(1:20, as.numeric)) %>% 
  #Filter contaminants and low confidence values
  dplyr::filter(
    reverse != '+',
    potential_contaminant != '+',
    localization_prob >= 0.75,
    gene_names != ""
    ) %>% 
  #Build PhosR required columns
  dplyr::mutate(gene_symbols = stringr::str_replace(gene_names, ";.*", "")) %>% 
  dplyr::rename(
    residue = amino_acid,
    site = position,
    sequence = sequence_window) %>%
  dplyr::mutate(site_id = paste0(gene_symbols, ";", residue, site, ";")) %>% 
  dplyr::mutate(site_id_seq = paste0(gene_symbols, ";", residue, site, ";", sequence)) %>% 
  dplyr::mutate(across(1:20, ~ dplyr::na_if(., 0))) %>% 
  tibble::column_to_rownames("unique_identifier")

#Retrieve uid -> phosphosites mappings for later merging
gene_info <- df %>% 
  tibble::rownames_to_column("uid") %>% 
  dplyr::select(
    uid,
    gene_symbols,
    site,
    residue,
    sequence,
    site_id,
    site_id_seq
    )

#Set column names of data frame
names(df)[1:20] <- paste0("s_", rep(1:20))

#Extract samples columns and log2 transform
phos_matrix <- df %>%
  dplyr::select(starts_with("s_")) %>% 
  log2()

#Filtering for phosphosites that have complete coverage in at least one of the treatments
phos_matrix_filtered <- PhosR::selectGrps(phos_matrix, grps = metadata$treatment, (1/1), n = 1)
```

## Collapse duplicate phosphosites
The raw data file contains duplicate phosphosites. For simplicity, we use the PhosR function `phosCollapse` to combine duplicate phosphosite entries into one, using the mid value of the duplicate sites.
```r
#Collapse duplicate phosphosite entries
phos_matrix_collapsed_tmp <- phos_matrix_filtered %>% 
  tibble::rownames_to_column("uid") %>% 
  dplyr::left_join(gene_info[,c("uid", "site_id")], by = "uid") %>% 
  dplyr::select(-"uid")

phos_matrix_collapsed_tmp2 <- as.matrix(dplyr::select(phos_matrix_collapsed_tmp, -site_id))

row.names(phos_matrix_collapsed_tmp2) <- phos_matrix_collapsed_tmp$site_id

phos_matrix_collapsed <- PhosR::phosCollapse(
    phos_matrix_collapsed_tmp2,
    row.names(phos_matrix_collapsed_tmp2),
    stat = apply(abs(phos_matrix_collapsed_tmp2), 1, max),
    by = "mid"
    )
```

## Data inspection
Because the dataset is obtained from two 11-plex TMT runs (run A: all `insulin` samples, run B: all `exercise` samples), there is a great deal of variation between the two runs. For example, see sample distributions and PCA plot in the below:

![PCA and distributions](data/figures/readme_plots/pca_distributions_pre_standardization.png)

We can also inspect the distribution of missing values between our two runs:
```r
#Create a new data frame containing only peptides with missing values
df_missing <- phos_matrix_collapsed %>%
  as.data.frame() %>% 
  dplyr::filter(!complete.cases(.)) %>% #Removes rowswith no missing values
  dplyr::mutate_all(~ ifelse(is.na(.), 0, 1)) #NA's replaced with 0 and everything else with 1

svg(here::here('data/figures/data_validity/missing_values_heatmap.svg'), width = 100 / 25.4, height = 150 / 25.4)
#Heatmap
pheatmap(as.matrix(df_missing),
            cluster_rows = T,
            cluster_cols = T,
            annotation_col = dplyr::select(metadata, c("treatment", "time")),
            annotation_colors = list(
              treatment = c(insulin = ins_color, exercise = ex_color),
              time = c(pre = "#f1010e", post = "#799fcb")),
            show_rownames = F,
            color=colorRampPalette(c("white", "black"))(2),
            #cellwidth =5,
            border_color = NA,
            legend = F,
            annotation_legend = T
            )
dev.off()
```

![Missing values. White = 'missing', black = 'valid'](data/figures/readme_plots/missing_values_heatmap.svg)

White denotes missing value, whereas black denotes valid values. There is a noteiceably difference in the distribution of missing values between the two runs, and many phosphosites which are detected in all `insulin` samples are not detected in the `exercise` samples and vice versa.

Because of the differences in sample intensity distributions and missing values, from here on out we split the data into `insulin` and `exercise` data sets.

## Constructing PhosphoExperiments
With our initial data wrangling completed, we can proceed to creating the PhosphoExperiment and save it for convenient loading in downstream analysis.
```r
##Build insulin PhosphoExperiment
metadata_insulin <- metadata %>% dplyr::filter(treatment == "insulin")
matrix_insulin <- phos_matrix_collapsed[,rownames(metadata_insulin)]
matrix_insulin_complete <- matrix_insulin[complete.cases(matrix_insulin),]
matrix_insulin_scaled <- PhosR::medianScaling(matrix_insulin_complete)

#Get gene infos to match insulin matrix
gene_info_insulin <- gene_info %>%
  dplyr::filter(site_id %in% rownames(matrix_insulin_scaled)) %>%
  dplyr::slice(match(rownames(matrix_insulin_scaled), site_id))

#Build phosphoexperiment
se_insulin <- PhosR::PhosphoExperiment(
  assay = list(intensities = matrix_insulin_scaled), 
  colData = metadata_insulin,
  GeneSymbol = gene_info_insulin$gene_symbols,
  Site = gene_info_insulin$site,
  Residue = gene_info_insulin$residue,
  Sequence = gene_info_insulin$sequence
  )

##Build exercise Phosphoexperiment
metadata_exercise <- metadata %>% dplyr::filter(treatment == "exercise")
matrix_exercise <- phos_matrix_collapsed[,rownames(metadata_exercise)]
matrix_exercise_complete <- matrix_exercise[complete.cases(matrix_exercise),]
matrix_exercise_scaled <- PhosR::medianScaling(matrix_exercise_complete)

#Get gene infos to match exercise matrix
gene_info_exercise <- gene_info %>%
  dplyr::filter(site_id %in% rownames(matrix_exercise_scaled)) %>%
  dplyr::slice(match(rownames(matrix_exercise_scaled), site_id))

#Build phosphoexperiment
se_exercise <- PhosR::PhosphoExperiment(
  assay = list(intensities = matrix_exercise_scaled), 
  colData = metadata_exercise,
  GeneSymbol = gene_info_exercise$gene_symbols,
  Site = gene_info_exercise$site,
  Residue = gene_info_exercise$residue,
  Sequence = gene_info_exercise$sequence
  )

#Save
saveRDS(se_insulin, here::here('data/se_insulin.rds'))
saveRDS(se_exercise, here::here('data/se_exercise.rds'))
```

### Validating split datasets
Inspecting the two runs separately reveals comparable numbers of quantified phosphosites and proteins.
```r
##Insulin
quantified_insulin <- row.names(SummarizedExperiment::assay(se_insulin))
gene_info_insulin <- gene_info %>% 
    dplyr::filter(site_id %in% quantified_insulin) %>% 
    dplyr::mutate(treatment = "insulin")

number_of_proteins_insulin <- length(unique(gene_info_insulin$gene_symbols))
number_of_sites_insulin <- length(unique(gene_info_insulin$site))

#Exercise
quantified_exercise <- row.names(SummarizedExperiment::assay(se_exercise))
gene_info_exercise <- gene_info %>% 
    dplyr::filter(site_id %in% quantified_exercise)%>% 
    dplyr::mutate(treatment = "exercise")

number_of_proteins_exercise <- length(unique(gene_info_exercise$gene_symbols))
number_of_sites_exercise <- length(unique(gene_info_exercise$site))

#Combine
df <- tibble(
    treatment = rep(c("insulin", "exercise"), each = 2),
    variable = rep(c("proteins", "sites"), 2),
    n = c(
        number_of_proteins_insulin,
        number_of_sites_insulin,
        number_of_proteins_exercise,
        number_of_sites_exercise
        )
    )

#Plot
ggplot(df, aes(x = treatment, y = n, fill = variable))+
    geom_bar(stat = "identity", position = position_dodge(width = 1))+
    scale_fill_manual(
        values = c("sites" = "#ff6361", "proteins" = "#ffa600"),
        labels = c("sites" = "Number of phosphosites", "proteins" = "Number of proteins")
    )+
    scale_x_discrete(labels = c("insulin" = "Insulin", "exercise" = "Exercise"))+
    labs(
        x = NULL,
        y = "Count"
    )
```

![Number of quantified sites protein](data/figures/readme_plots/number_of_sites_and_proteins.svg)

## Creating long format data files
For many downstream analyses, particularly plotting with ggplot2, it is convenient to have data in a long format. Here, we use the `PhosphoExperiment` to create a long format data frame containing absolute phosphorylation values (`df_long`), and then we use `df_long` to create a long format data frame of individual log2fold changes (`df_long_l2fc`).

Because we split our datasets into `insulin`and `exercise`, respectively, the remaining data wrangling is wrapped in for loops to apply to both `PhosphoExperiments`.

### df_long
``` r
se_list <- list("insulin" = se_insulin, "exercise" = se_exercise)
dfs <- list()

for (treatment in names(se_list)){

  se <- se_list[[treatment]]

  #Transform wide format to long format
  df_long <- SummarizedExperiment::assay(se) %>% 
    as.data.frame(make.names = F) %>% 
    tibble::rownames_to_column('site_id') %>% 
    tidyr::pivot_longer( 
        cols = -'site_id',
        names_to = 'sample',
        values_to = 'abundance'
    ) %>% 
    dplyr::left_join(metadata, by = 'sample')

  dfs[[treatment]] <- df_long
}

df_long <- dplyr::bind_rows(dfs)

#Save
saveRDS(df_long, here::here('data/df_long.rds'))
```

### df_long_l2fc
```r
df_long_l2fc <- df_long %>% 
  dplyr::group_by(site_id, id, treatment) %>% 
  dplyr::mutate(l2fc = abundance[time == 'post'] - abundance[time == 'pre']) %>% 
  dplyr::ungroup() %>% 
  dplyr::filter(time == 'post') %>% 
  dplyr::select(-c('abundance', 'time')) %>% 
  dplyr::relocate(
    l2fc, .after = id
  )

#Save
saveRDS(df_long_l2fc, here::here('data/df_long_l2fc.rds'))
```

Finally, some of our downstream analysis will require `PhosphoExperiment` of ratio data, which we create here:
- `se_ratios_insulin`
- `se_ratios_exercise`
``` r
se_ratios_list <- list()

for (comparison in c("insulin", "exercise")){
  #Create wide format dataset
  df_wide_ratios <- df_long_l2fc %>%
    dplyr::filter(treatment == comparison) %>% 
    dplyr::select(sample, l2fc, site_id) %>% 
    tidyr::pivot_wider(
        id_cols = site_id,
        names_from = sample,
        values_from = l2fc
        ) %>%
    dplyr::left_join(gene_info, by = "site_id") %>% 
    tibble::column_to_rownames("site_id")

  #Subset metadata for only pre-samples
  metadata_ratios <- metadata %>% 
      dplyr::filter(
        time == "post",
        treatment == comparison)

  #Create new SE
  se_ratios <- PhosR::PhosphoExperiment(
    assay = list(ratios = dplyr::select(df_wide_ratios, starts_with("s_"))), 
    colData = metadata_ratios,
    GeneSymbol = df_wide_ratios$gene_symbols,
    Site = df_wide_ratios$site,
    Residue = df_wide_ratios$residue,
    Sequence = df_wide_ratios$sequence
    )

  se_ratios_list[[comparison]] <- se_ratios
}

se_ratios_insulin <- se_ratios_list[["insulin"]]
se_ratios_exercise <- se_ratios_list[["exercise"]]

#Save
saveRDS(se_ratios_insulin, here::here('data/se_ratios_insulin.rds')) 
saveRDS(se_ratios_exercise, here::here('data/se_ratios_exercise.rds')) 
```

# Differential expression analysis
## Fitting linear models
We fit linear models for each `PhosphoExperiment` separately to obtain two results sheets. Finally, we bind these results sheets together for convenient plotting of treatment comparisons. 

This part gives us:
- `results_insulin`
- `results_exercise`
- `results_all`

``` r
se_list <- list("insulin" = se_insulin, "exercise" = se_exercise)
results_list <- list()

for (sum_exp in names(se_list)) {

    summarized_experiment <- se_list[[sum_exp]]

    #Create design matrix
    design <- model.matrix(~0 + summarized_experiment$condition)
    colnames(design) <- c(
        "post",
        "pre"
    )

    #Estimate correlation between paired samples
    correlation <- limma::duplicateCorrelation(SummarizedExperiment::assay(summarized_experiment), design, block = summarized_experiment$id)

    #Fit linear models
    fit <- limma::lmFit(
        SummarizedExperiment::assay(summarized_experiment),
        design, 
        block = summarized_experiment$id,
        correlation = correlation$consensus
        )

    #Set up contrasts
    contrasts <- limma::makeContrasts(
        time = post - pre,
        levels = design
    )

    fit_contrasts <- limma::contrasts.fit(fit, contrasts)

    fit_final <- limma::eBayes(fit_contrasts)

    results <- limma::topTable(fit_final, coef = "time", number = Inf) %>% 
            dplyr::mutate(
                site_id = row.names(.),
                q = qvalue::qvalue(.$P.Value)$qvalues,
                regulated = ifelse(q < 0.05, "+", ""),
                `-log10(p)` = -log10(P.Value)
                )%>% 
            dplyr::arrange(desc(logFC)) %>% 
            dplyr::mutate(contrast = sum_exp) %>% 
            dplyr::left_join(
                gene_info,
                by = "site_id"
                ) %>% 
            dplyr::select(
                site_id,
                logFC,
                P.Value,
                adj.P.Val,
                q,
                regulated,
                `-log10(p)`,
                contrast,
                gene_symbols,
                site,
                residue
            ) %>% 
            dplyr::rename(
                l2fc = logFC,
                p = P.Value,
                p_adj = adj.P.Val
            )

    results_list[[sum_exp]] <- results
}

#Extract results
results_insulin <- results_list[["insulin"]]
results_exercise <- results_list[["exercise"]]
results_all <- dplyr::bind_rows(results_list)

#Save
saveRDS(results_insulin, here::here('data/results_insulin.rds'))
saveRDS(results_exercise, here::here('data/results_exercise.rds'))
saveRDS(results_all, here::here('data/results_all.rds'))
```

# PCA
Before inspecting limma results, we can visualize the effects of `insulin` and `exercise` in a PCA plot of the log2fold changes. We perform PCA on log2fold changes rather than absolute values, because as seen above we have significant batch effects.

``` r
#Maintain only phosphosites identified in both conditions
insulin <- SummarizedExperiment::assay(se_ratios_insulin) %>% tibble::rownames_to_column("site_id")
exercise <- SummarizedExperiment::assay(se_ratios_exercise) %>% tibble::rownames_to_column("site_id")

df <- dplyr::inner_join(insulin, exercise, by = "site_id") %>% 
  tibble::column_to_rownames("site_id") %>% 
  t()

#Run PCA
pca <- prcomp(df, scale = T, center = T)

#Retrieve plotting
x <- pca$x %>% 
    as.data.frame() %>% 
    tibble::rownames_to_column("sample") %>% 
    dplyr::left_join(metadata, by = "sample")

#Retrieve convex hull (for plotting)
hulls <- x %>%
  dplyr::group_by(condition) %>%
  dplyr::slice(chull(PC1, PC2))

#Retrieve variance explained for each PC
variance_explained <- (pca$sdev^2) / (sum(pca$sdev^2)) * 100

#PCA plot
ggplot(x, aes(x = PC1, y = PC2, color = condition, fill = condition))+
    geom_point(size = 3)+
    geom_polygon(data = hulls, aes(fill = condition), alpha = 0.2, color = NA) + #Convex hull
    color_manual_condition+
    fill_manual_condition+
    guides(fill = "none")+
    labs(
      x = paste0("PC1 (", round(variance_explained[1], 1), "%)"),
      y = paste0("PC2 (", round(variance_explained[2], 1), "%)")
    )
```
![PCA of log2fold changes](data/figures/readme_plots/pca_l2fc.png)

The PCA plot shows clear separation already indicating a pronounced difference in the muscle phosphoproteomic response to exercise and insulin. In addition, most of the variance in the dataset is captured by the first few components, suggesting a clear biological response.

# P-value distributions
It is advantageous to inspect p-value distributions of all comparisons to assess the degree of true biological changes.

![P-value distributions for insulin and exercise comparisons](data/figures/readme_plots/p_value_histograms.svg)

While there are clearly more sites with p\<0.05 in the exercise comparison, both histograms have a heavy skew towards the left side, indicating true biological differences.

# Volcano plots
```r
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

xlim_upper <- ceiling(max(abs(range(results_all$l2fc))))
xlims <- c(-xlim_upper, xlim_upper)
ylims <- c(0, ceiling(max(results_all$`-log10(p)`))+1)

#Insulin
labs <- c(
    "RPS6;S236;",
    "RPS6;T241;",
    "TBC1D4;S341",
    "TSC2;S939;",
    "STIM1;S519;",
    "RBM15;S741;"
    )
    
volcano_insulin <- volcano_plot(
    results_insulin,
        ylim = ylims,
        xlim = xlims,
        labels = labs
    )+
    labs(title = "Insulin")

#Exercise
labs <- c(
    "STIM1;S257;",
    "ACACB;S222;",
    "PDHA1;S300;"
    )
    
volcano_exercise <- volcano_plot(
    results_exercise,
        ylim = ylims,
        xlim = xlims,
        labels = labs
    )+
    labs(title = "Exercise")

#Collect into one figure
volcano_plots <- (volcano_insulin | volcano_exercise)

```
![Volcano plots](data/figures/readme_plots/volcano_plots.svg)

# Upset plots
To get an idea of the concordance between `insulin` and `exercise` effects, we can create upset plots
```r
#Function for creating upset plots
create_upset_plot <- function(results_insulin, results_exercise, direction = c("all", "up", "down")) {

    dir = match.arg(direction)

    #Helper function to extract either up- or downregulated sites, or all together
    filter_sites <- function(df, dir) {
    if (dir == "up") {
      df %>% dplyr::filter(regulated == "+" & l2fc > 0) %>% dplyr::pull(site_id)
    } else if (dir == "down") {
      df %>% dplyr::filter(regulated == "+" & l2fc < 0) %>% dplyr::pull(site_id)
    } else {
      df %>% dplyr::filter(regulated == "+") %>% dplyr::pull(site_id)
      }
    }

    #Pull significant sites
    sig_insulin <- filter_sites(results_insulin, direction)
    sig_exercise <- filter_sites(results_exercise, direction)
    all_sites <- unique(c(sig_insulin, sig_exercise))

    #Collect as overview in tibble
    upset_data <- dplyr::tibble(
    site   = all_sites,
    Insulin    = all_sites %in% sig_insulin,
    Exercise   = all_sites %in% sig_exercise)

    #Plot
    ComplexUpset::upset(
    upset_data,
    intersect = c("Insulin", "Exercise"),
    name = "Differentially expressed sites"
    )
}

#Create plots
upset_plot_all <- create_upset_plot(results_insulin, results_exercise, direction = "all")+
    labs(title = "All significant sites")
upset_plot_up <- create_upset_plot(results_insulin, results_exercise, direction = "up")+
    labs(title = "Upregulated")
upset_plot_down <- create_upset_plot(results_insulin, results_exercise, direction = "down")+
    labs(title = "Downregulated")

#Combine plots
upset_plots_combined <- (upset_plot_all | upset_plot_up | upset_plot_down)
```
![Upset plots](data/figures/readme_plots/upset_plots.svg)

A simpler alternative, sometimes visually easier to understand, is the Venn diagram. In this case containing the upregulated phosphosites between `insulin` and `exercise` samples.
```r
sig_ins <- results_insulin %>% 
    dplyr::filter(
        regulated == "+",
        l2fc > 0) %>% 
    dplyr::pull(site_id)

sig_ex <- results_exercise %>% 
    dplyr::filter(
        regulated == "+",
        l2fc > 0) %>% 
    dplyr::pull(site_id)

# Plot euler
venn <- plot(
  eulerr::euler(
    list(
      INS = sig_ins,
      EX = sig_ex
    )
  ),
  fills = c("white", "firebrick3"), quantities = list(type = "counts"), legend = TRUE
)
```
![Venn diagram of upregulated phosphosites with insulin and exercise](data/figures/readme_plots/venn.svg)

# Heatmap of regulated phosphosites
```r
#Create vector of regulated genes
regulated <- results_all %>% 
    dplyr::filter(regulated == "+") %>% 
    dplyr::distinct(site_id) %>% 
    dplyr::pull(site_id)

#Create expression df from computed log2fold changes
df_heatmap <- df_long_l2fc %>% 
    tidyr::pivot_wider(
        id_cols = 'site_id',
        names_from = 'sample',
        values_from = 'l2fc'
    ) %>% 
    tibble::column_to_rownames('site_id') %>% 
    dplyr::mutate(dplyr::across(where(is.numeric), ~ tidyr::replace_na(., 0))) %>%
    dplyr::filter(row.names(.) %in% regulated) %>% 
    as.matrix() %>%
    scale()

#Adjust metadata (remove pre)
metadata_l2fc <- metadata %>% 
    dplyr::filter(time == 'post')

  #Define legend color spectrum
heatmap_colors <- circlize::colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))

#Create group annotations
treatment_colors <- list(group = c(
    "insulin" = ins_color,
    "exercise" = ex_color
        )
    )

col_annotation <- ComplexHeatmap::columnAnnotation(
    group = as.factor(metadata_l2fc$treatment),
    col = treatment_colors,
    show_legend = FALSE,
    show_annotation_name = FALSE
    )

#Create legends
legend_expression <- ComplexHeatmap::Legend(
    title = "Phos. (l2fc)",
    col_fun = heatmap_colors
    )

legend_groups <- ComplexHeatmap::Legend(
    title = "Groups",
    at = c("ins", "ex"),
    labels = c("Insulin", "Exercise"),
    legend_gp = gpar(
        fill = c(
            ins_color,
            ex_color
        )
    )
)

stacked_legends <- ComplexHeatmap::packLegend(
    legend_expression,
    legend_groups,
    direction = "vertical"
)

#Select site_ids for row annotation (if desired)
site_ids <- c(
    "TTN;T33762;",
    "MAPK14;T180;",
    "AKT1S1;T246;",
    "TBC1D4;S754;",
    "TBC1D4;S757;",
    "TBC1D4;S666;",
    "RPS6KA3;S227;",
    "RPS6KA3;S715;",
    "RPS6KA3;S369;"
    )

#Retrieve row indices of selected genes
row_indices <- match(site_ids, row.names(df_heatmap)) 

row_annotations <- ComplexHeatmap::rowAnnotation(
    genes = anno_mark(at = row_indices,
    labels = site_ids,
    labels_gp = gpar(fontsize = 8, fontface = "italic"))
    ) 

#Set seed for reproducible kmeans clustering
set.seed(42)

#Create heatmap 
heatmap <- ComplexHeatmap::Heatmap(
    df_heatmap,
    col = heatmap_colors,
    show_row_names = FALSE,
    show_column_names = FALSE,
    clustering_method_columns = "ward.D2",
    clustering_method_rows = "ward.D2",
    column_title = "Differentially expressed genes",
    row_dend_width = unit(15, "mm"),
    column_km = 4,
    row_km = 2,
    # column_split = 2,
    # row_split = 4,
    border = TRUE,
    top_annotation = col_annotation,
    right_annotation = row_annotations,
    show_heatmap_legend = FALSE
    )

svg(here::here('data/figures/heatmap/heatmap.svg'), width = 4, height = 7)
ht <- ComplexHeatmap::draw(heatmap, annotation_legend_list = list(stacked_legends))
dev.off()
```
![Heatmap of regulated phosphosites (Z-scored)](data/figures/readme_plots/heatmap.svg)

# PhosR
Below, I show output of the exercise group, but the code can easily be adapted to create corresponding plots for the insulin group by changing the first line to `treatment_group <- "insulin"`.

## Kinase substrate score
### Data preparation
```r
#Select treatment
treatment_group <- "exercise"

if (treatment_group == "insulin"){
  se_ratios <- se_ratios_insulin
  } else {
    se_ratios <- se_ratios_exercise
  }

#Create list of regulated phosphosites
regulated_sites <- results_all %>% 
    dplyr::filter(
      regulated == '+',
      contrast == treatment_group,
      l2fc > 1
    ) %>% 
    dplyr::pull(site_id) %>% 
    unique()

#Extract the ratio matrix
phos_matrix_tmp <- SummarizedExperiment::assay(se_ratios)

#Retrieve indices for regulated sites in se
idx <- which(row.names(phos_matrix_tmp) %in% regulated_sites)

#Subset phos_matrix and z-score
phos_matrix_tmp2 <- phos_matrix_tmp[idx,] %>% 
    t() %>% 
    scale() %>% 
    t()

#Subset for only the correct treatment
phos_matrix <- phos_matrix_tmp2[,rownames(metadata)[metadata$treatment == treatment_group & metadata$time == "post"]]

#Extract sequence information
phos_sequences <- PhosR::Sequence(se_ratios)[rownames(phos_matrix)]

# Kinase substrate score
set.seed(1)
kinase_matrices <- PhosR::kinaseSubstrateScore(
  substrate.list = PhosphoSite.human,
  mat = phos_matrix,
  seqs = phos_sequences,
  numMotif = 5,   # number of top kinase motifs to consider
  numSub = 1,     # number of top substrates per kinase
  verbose = TRUE,
  species = "human"
)

kin_motif_score_matrix <- kinase_matrices$motifScoreMatrix
kin_profile_score_matrix <- kinase_matrices$profileScoreMatrix
kin_combined_score_matrix <- kinase_matrices$combinedScoreMatrix
kin_ks_activity_matrix <- kinase_matrices$ksActivityMatrix
kin_weights <- kinase_matrices$weights

#Obtain kinase prediction matrix
kinase_prediction_matrix <- kinaseSubstratePred(kinase_matrices, top=30, verbose = T)
```

## Kinase substrate score heatmap
`PhosR::kinaseSubstrateScore` does print out a heatmap. Below is adapted code to recreate the heatmap with `ComplexHeatmap` which provides more customizability and the option to easily output the plot to any desired file type.
```r
#Load kinase family annotation table from PhosR
utils::data("KinaseFamily", envir = environment())

#Extract top-n sites
mat <- kinase_matrices$combinedScoreMatrix

all_sites <- c()
for (i in seq_len(ncol(mat))) {
  # Get top N sites for each kinase
  top_sites <- names(sort(mat[, i], decreasing = TRUE)[seq_len(3)]) #top
  all_sites <- union(all_sites, top_sites)
}

#Subset matrix and annotation consistently (exactly like PhosR)
o <- intersect(colnames(mat), rownames(KinaseFamily))
mat_sub <- mat[all_sites, o, drop = FALSE]

# Define kinases present in both matrix and annotation table
keep_kinases <- intersect(colnames(mat_sub), rownames(KinaseFamily))

annot_df <- data.frame(
  group = as.factor(KinaseFamily[o, "kinase_group"]),
  family = as.factor(KinaseFamily[o, "kinase_family"])
)
rownames(annot_df) <- o

annot_df <- data.frame(
  group = as.factor(KinaseFamily[keep_kinases, "kinase_group"]),
  family = as.factor(KinaseFamily[keep_kinases, "kinase_family"])
)
rownames(annot_df) <- keep_kinases

#Convert annotation to ComplexHeatmap annotation
group_levels  <- levels(annot_df$group)
family_levels <- levels(annot_df$family)

group_colors  <- setNames(viridis::viridis(length(group_levels), option = "D"), group_levels)
family_colors <- setNames(viridis::viridis(length(family_levels), option = "C"), family_levels)

col_ha <- ComplexHeatmap::HeatmapAnnotation(
  df = annot_df,
  col = list(
    group = group_colors,
    family = family_colors
  ),
  annotation_name_side = "left"
)

# Heatmap colors
vals <- range(mat_sub, na.rm = TRUE)

pheatmap_colors <- colorRampPalette(c("#2166AC", "white", "#FFF200", "#B2182B"))(100)

col_fun <- circlize::colorRamp2(
  seq(vals[1], vals[2], length.out = 100),
  pheatmap_colors
)

#Create heatmap
ht <- ComplexHeatmap::Heatmap(
  mat_sub,
  name = "score",
  col = col_fun,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  top_annotation = col_ha,
  show_row_names = TRUE,
  show_column_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 6),
  column_names_gp = grid::gpar(fontsize = 7),
  heatmap_legend_param = list(title = "Combined\nScore"),
  rect_gp = grid::gpar(col = "white", lwd = 0.5)
)

#Save heatmap
#Ensure plot output folder exists
fs::dir_create(here::here('data/figures/kinaseSubstrateScore'))
svg(here::here(paste0("data/figures/kinaseSubstrateScore/heatmap_", treatment_group, ".svg")), width = 8, height = 10)
ht <- ComplexHeatmap::draw(ht, annotation_legend_side = "right")
dev.off()
```
![Heatmap of kinase substrate scores (top-3 phosphosites for each kinase)](data/figures/readme_plots/heatmap_exercise.svg)

## Signalome
```r
#Signalome 
if (treatment_group == "insulin"){
  kinaseOI <- c("FGFR1", "ERBB2")
} else{
  kinaseOI = c("RPS6KA3", "AKT1")
}

n_modules <- 5

svg(here::here(paste0('data/figures/signalomes/signalome_plot_', treatment_group, '.svg')))
signalomes_results <- Signalomes(KSR=kinase_matrices, 
                                predMatrix=kinase_prediction_matrix, 
                                exprsMat=phos_matrix, 
                                KOI= kinaseOI,
                                module_res = n_modules,
                                verbose = T)
dev.off()
```
![Signalome plot (exercise)](data/figures/readme_plots/signalome_plot_exercise.svg)

### Balloon plot
`PhosR` has a function to plot the signalome results as a balloon plot using `PhosR::plotSignalomeMap`. In the below, the code that creates `df_balloon` produces the exact same data frame as the `PhosR` source code for greater plotting flexibility.
```r
# Modified source code for signalome plot
#Prepare colors
my_color_palette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Accent"))
kinase_all_color <- my_color_palette(ncol(kinase_matrices$combinedScoreMatrix))
names(kinase_all_color) <- colnames(kinase_matrices$combinedScoreMatrix)
kinase_signalome_color <- kinase_all_color[colnames(kinase_prediction_matrix)]

#Prepare data (modified source code from PhosR)
df_balloon <- signalomes_results$kinaseSubstrates %>%
  # Convert list to long tibble
  purrr::imap(~ tibble(
    value = .x,
    ind = .y
  )) %>%
  purrr::list_rbind() %>% 
  # Add module assignments
  dplyr::mutate(cluster = signalomes_results$proteinModule[value]) %>%
  dplyr::filter(!is.na(cluster)) %>%
  # Count how many substrates per kinase/module
  dplyr::count(cluster, ind, name = "n") %>%
  # Spread to wide form and replace missing with 0
  tidyr::pivot_wider(names_from = ind, values_from = n, values_fill = 0) %>%
  # Convert counts to within-row percentages
  dplyr::rowwise() %>%
  dplyr::mutate(
  dplyr::across(-cluster, ~ .x / sum(dplyr::c_across(-cluster)) * 100)
  ) %>%
  dplyr::ungroup() %>% 
  # Back to long format for plotting
  tidyr::pivot_longer(
    cols = -cluster,
    names_to = "ind",
    values_to = "n"
  ) %>%
  dplyr::mutate(
    cluster = as.factor(cluster),
    ind = as.factor(ind)
  )

module_colors <- tibble::tibble(
  cluster = sort(unique(df_balloon$cluster)),
  module_color = viridis::viridis(length(unique(df_balloon$cluster)))
)

module_bar <- module_colors %>%
  dplyr::mutate(y = 0)

ggplot2::ggplot(df_balloon, aes(x = cluster, y = ind)) + 
    geom_point(aes(col = ind, size = n)) + 
    scale_color_manual(values = kinase_signalome_color) + 
    geom_tile(data = module_bar, aes(x = cluster, y = y, fill = module_color),
            height = 0.4, width = 0.6, inherit.aes = FALSE) + 
    scale_fill_identity()+
    scale_size_continuous(
      range = c(1, 7),
      name = "% of phosphosites\nregulated by kinase"
    ) + 
    scale_y_discrete(position = "right")+
    scale_x_discrete(breaks = 1:n_modules)+
    guides(
      color = "none",
      size = guide_legend(
        title.position = "left"
      ))+
    theme_classic() + 
    coord_cartesian(clip = "off") +
    theme(
      legend.position = "left",
      legend.justification = "bottom", 
      legend.direction = "vertical",
      legend.title = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
      axis.line = element_blank(),
      axis.title = element_blank(), 
      axis.ticks = element_blank(),
      panel.grid.major.x = element_line(color = "lightgrey"), 
      panel.grid.minor.x = element_blank(),
      text = element_text(size = 8)
      )
```
![Signalome balloon plot (exercise)](data/figures/readme_plots/signalome_balloon_plot_exercise.svg)

## Kinase network plot
```r
svg(here::here(paste0('data/figures/signalomes/kinase_network_', treatment_group, '.svg')))
plotKinaseNetwork(
  KSR = kinase_matrices,
   predMatrix = kinase_prediction_matrix, 
   threshold = 0.9, 
   color = kinase_all_color,
   type = "chord",
   verbose = T)
dev.off()
```
![Kinase network plot (exercise)](data/figures/readme_plots/kinase_network_exercise.svg)

## Alternative kinase activation plot
Below is a non-PhosR function which takes the phosphosite annotation list and computes how many percent of annotated sites are significantly phosphorylated in the `exercise` and `insulin` samples for each kinase in the annotation list.
```r
#List to store data frames
dfs <- list()

for (treatment_group in c("insulin", "exercise")){

sig_sites <- results_all %>% 
    dplyr::filter(
        contrast == treatment_group,
        regulated == "+",
        l2fc > 0) %>% 
    dplyr::pull(site_id)

df_phospho_site <- purrr::imap(PhosphoSite.human,
    ~tibble::tibble(
        kinase = .y,
        site_id = .x
    )) %>% 
    purrr::list_rbind() %>% 
    #Column of whether site is regulated
    dplyr::mutate(regulated = site_id %in% sig_sites) %>% 
    #Count number of sites annotated to kinase and number regulated
    dplyr::group_by(kinase) %>% 
    dplyr::summarize(
        n_sites = dplyr::n(),
        n_regulated = sum(regulated),
        .groups = "drop"
    ) %>% 
    #Calculate percent of annotated sites regulated
    dplyr::mutate(
        percent = n_regulated / n_sites * 100,
        treatment = treatment_group
    ) %>% 
    dplyr::filter(percent != 0)

    dfs[[treatment_group]] <- df_phospho_site
}

#Combine exercise and insulin data
df_plotting <- dplyr::bind_rows(dfs) %>% 
    dplyr::mutate(kinase = forcats::fct_relevel(kinase, sort(unique(kinase))))

#Plot colors
kinase_signalome_color <- setNames(
  grDevices::colorRampPalette(RColorBrewer::brewer.pal(10, "Accent"))(
    length(unique(df_plotting$kinase))),
    levels(df_plotting$kinase)
)

#Plot
ggplot2::ggplot(df_plotting, aes(x = kinase, y = treatment)) + 
    geom_point(aes(col = kinase, size = percent)) + 
    scale_color_manual(values = kinase_signalome_color) + 
    scale_size_continuous(
      range = c(1, 7),
      name = "% of phosphosites\nregulated by kinase"
    ) + 
    # scale_y_discrete(position = "right")+
    scale_y_discrete(labels = c(
        "exercise" = "Exercise",
        "insulin" = "Insulin"))+
    guides(
      color = "none",
      size = guide_legend(
        title.position = "left"
      ))+
    theme_classic() + 
    coord_cartesian(clip = "off") +
    theme(
      legend.position = "right",
      legend.justification = "bottom", 
      legend.direction = "vertical",
      legend.title = element_text(angle = 90, vjust = 0.5, hjust = 0.5),
      axis.line = element_blank(),
      axis.title = element_blank(), 
      axis.ticks = element_blank(),
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5
      ),
      # panel.grid.major.y = element_line(color = "lightgrey"), 
      panel.grid.major.x = element_line(color = "lightgrey"),
      text = element_text(size = 8)
      )
```
![Percent of annotated kinase substrate phosphosites phosphorylated](data/figures/readme_plots/percent_kinase_plot.svg)

# Plotting of individual phosphosites
## All phosphosites belonging to a kinase
Plotting of every phosphosite annotated as belonging to RPS6KB1 with asterisks denoting `FDR<0.05`. 
```r
#Specify kinase(s) of interest
kinase <- PhosphoSite.human$RPS6KB1
treatment_group <- "exercise"

# Identify regulated sites of kinase
regulated <- results_all %>% 
    dplyr::filter(
        contrast == treatment_group,
        site_id %in% kinase,
        regulated == "+") %>% 
    dplyr::pull(site_id)

#Create annotation df
annotations <- df_long_l2fc %>% 
    dplyr::filter(
        treatment == treatment_group,
        site_id %in% regulated) %>% 
    dplyr::group_by(site_id) %>% 
    dplyr::summarize(
        y = max(l2fc),
        mean = mean(l2fc), 
        .groups = "drop"
    ) %>% 
    dplyr::mutate(annotation = '*')


#Subset results
results <- df_long_l2fc %>% 
    dplyr::filter(
        treatment == treatment_group,
        site_id %in% kinase)

#Plot
ggplot(results, aes(x = forcats::fct_reorder(site_id, l2fc) , y = l2fc))+
    geom_point()+
    geom_violin(fill = NA)+
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25)+
    geom_text(
        data = annotations,
        size = 10,
        aes(
            x = site_id,
            y = y + 0.1,
            label = annotation))+
    theme(
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5
        )
    )+
    labs(
        y = "Log2fold change",
        x = NULL
    )
```
![Quantified phosphosites annotated as RPS6KB1 sites](data/figures/readme_plots/RPS6KB1.svg)

## Group comparison of selected phosphosite
```r
phosphosite <- "REPS1;S709;"

# Identify regulated sites of kinase
regulated <- results_all %>% 
    dplyr::filter(
        site_id == phosphosite,
        regulated == "+") %>% 
    dplyr::distinct(site_id) %>% 
    dplyr::pull(site_id)

#Create annotation df
annotations <- df_long_l2fc %>% 
    dplyr::filter(site_id == phosphosite) %>% 
    dplyr::group_by(treatment, site_id) %>% 
    dplyr::summarize(
        y = max(l2fc),
        mean = mean(l2fc), 
        .groups = "drop"
    ) %>% 
    dplyr::mutate(annotation = '*')

#Subset results
results <- df_long_l2fc %>% 
    dplyr::filter(site_id == phosphosite)

#Plot
ggplot(results, aes(x = treatment, y = l2fc))+
    geom_violin(aes(fill = treatment), alpha = 0.5)+
    geom_point(position = position_dodge(width = 1))+
    fill_manual_treatment+
    scale_x_discrete(labels = c("exercise" = "Exercise", "insulin" = "Insulin"))+
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.25)+
    geom_text(
        data = annotations,
        size = 10,
        aes(
            x = treatment,
            y = y + 0.1,
            label = annotation))+
    theme(
        axis.text.x = element_text(
            angle = 90,
            hjust = 1,
            vjust = 0.5
        )
    )+
    labs(
        y = "Log2fold change",
        x = NULL,
        title = phosphosite
    )
```
![REPS1 phosphorylation at S709](data/figures/readme_plots/REPS1.svg)
