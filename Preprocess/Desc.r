#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
})

descriptive_stats <- function(DATA_DIR, OUTPUT_DIR, TOP_GENES = 100)  {
  
  # CONFIGURATION
  
  dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
  FIG <- file.path(OUTPUT_DIR, "figures")
  
  for (folder in c(
    "expression",
    "samples",
    "clinical",
    "molecular",
    "groups"
  )) {
    dir.create(
      file.path(FIG, folder),
      recursive = TRUE,
      showWarnings = FALSE
    )
  }
  
  LOGCPM_FILE <- file.path(DATA_DIR, "normalized_log2CPM.tsv")
  TPM_FILE <- file.path(DATA_DIR, "merged_samples_SYMBOL_tpm.tsv")
  METADATA_FILE <- file.path(DATA_DIR, "Metadata_for_M2_Biomede.txt")
  
  SAMPLE_ID <- "sample"
  GROUP_COLUMN <- "DMG_subgroup"
  
  # Metadata variables used for PCA coloring if present
  
  PCA_CATEGORICAL_VARIABLES <- c(
    "Sexe",
    "kit",
    "Localisation",
    "data_omics",
    "Mut_type",
    "Mutation_type",
    "mutation_type",
    "Metastases_at_progression",
    "survival",
    "Survival",
    "progression",
    "Progression",
    "Cancer_progression",
    "cancer_progression",
    "DMG_subtype"
  )
  
  PCA_NUMERIC_VARIABLES <- c(
    "age",
    "vaf_h3_K27M"
  )
  
  GROUP_COLORS <- c(
    "DMG_H3.3_K27M_TP53wt" = "#377EB8",
    "DMG_H3.3_K27M_TP53mut" = "#E41A1C"
  )
  
  
  # SIGNIFICANCE FUNCTIONS
  
  significance_label <- function(p) {
    if (is.na(p)) return("NA")
    if (p < 0.0001) return("****")
    if (p < 0.001) return("***")
    if (p < 0.01) return("**")
    if (p < 0.05) return("*")
    
    return("ns")
  }
  
  format_p_value <- function(p) {
    if (is.na(p) || !is.finite(p)) return("p = NA")
    if (p < 0.001) return("p < 0.001")
    paste0("p = ", formatC(p, format = "f", digits = 3))
  }
  
  add_significance <- function(plot, data, value) {
    
    test_data <- data[
      !is.na(data[[value]]) &
        is.finite(data[[value]]) &
        !is.na(data$Group),
      ,
      drop = FALSE
    ]
    
    test_data$Group <- droplevels(factor(test_data$Group))
    
    if (nlevels(test_data$Group) != 2 ||
        any(table(test_data$Group) < 2)) {
      
      warning(
        paste("Cannot test", value,
              ": two groups with at least two observations are required.")
      )
      
      return(list(plot = plot, result = NULL))
    }
    
    test <- wilcox.test(
      test_data[[value]] ~ test_data$Group,
      exact = FALSE
    )
    
    p_value <- test$p.value
    
    label <- paste0(
      significance_label(p_value),
      " (",
      format_p_value(p_value),
      ")"
    )
    
    y_max <- max(test_data[[value]], na.rm = TRUE)
    y_min <- min(test_data[[value]], na.rm = TRUE)
    
    y_range <- y_max - y_min
    
    if (!is.finite(y_range) || y_range == 0) {
      y_range <- max(abs(y_max), 1)
    }
    
    bracket_y <- y_max + 0.12 * y_range
    bracket_height <- 0.035 * y_range
    
    plot <- plot +
      annotate(
        "segment",
        x = 1, xend = 2,
        y = bracket_y,
        yend = bracket_y
      ) +
      annotate(
        "segment",
        x = 1, xend = 1,
        y = bracket_y - bracket_height,
        yend = bracket_y
      ) +
      annotate(
        "segment",
        x = 2, xend = 2,
        y = bracket_y - bracket_height,
        yend = bracket_y
      ) +
      annotate(
        "text",
        x = 1.5,
        y = bracket_y + 0.04 * y_range,
        label = label,
        size = 6
      ) +
      expand_limits(
        y = bracket_y + 0.15 * y_range
      )
    
    result <- data.frame(
      Variable = value,
      Test = "Wilcoxon rank-sum",
      Group_1 = levels(test_data$Group)[1],
      Group_2 = levels(test_data$Group)[2],
      N_Group_1 = sum(
        test_data$Group == levels(test_data$Group)[1]
      ),
      N_Group_2 = sum(
        test_data$Group == levels(test_data$Group)[2]
      ),
      P_value = p_value,
      Significance = label
    )
    
    return(list(
      plot = plot,
      result = result
    ))
  }
  
  significance_results <- list()
  
  
  # LOAD DATA
  
  logCPM <- read.delim(
    LOGCPM_FILE,
    row.names = 1,
    check.names = FALSE
  )
  
  tpm <- read.delim(
    TPM_FILE,
    row.names = 1,
    check.names = FALSE
  )
  
  metadata <- read.delim(
    METADATA_FILE,
    check.names = FALSE,
    na.strings = c("", "NA")
  )
  
  logCPM <- as.matrix(logCPM)
  tpm <- as.matrix(tpm)
  
  storage.mode(logCPM) <- "numeric"
  storage.mode(tpm) <- "numeric"
  
  if (anyDuplicated(rownames(logCPM)) ||
      anyDuplicated(rownames(tpm))) {
    stop("Duplicated gene identifiers.")
  }
  
  if (!all(colnames(logCPM) %in% colnames(tpm))) {
    stop("Sample mismatch between logCPM and TPM.")
  }
  
  if (!all(rownames(logCPM) %in% rownames(tpm))) {
    stop("Some logCPM genes are missing from TPM.")
  }
  
  if (!all(colnames(logCPM) %in% metadata[[SAMPLE_ID]])) {
    stop("Expression samples missing from metadata.")
  }
  
  metadata <- metadata[
    match(colnames(logCPM), metadata[[SAMPLE_ID]]),
    ,
    drop = FALSE
  ]
  
  if (anyNA(metadata[[GROUP_COLUMN]])) {
    stop("Missing DMG_subgroup information.")
  }
  
  GROUP <- factor(metadata[[GROUP_COLUMN]])
  
  if (nlevels(GROUP) != 2) {
    stop("Exactly two DMG subgroups are required.")
  }
  
  tpm <- tpm[
    rownames(logCPM),
    colnames(logCPM),
    drop = FALSE
  ]
  
  
  # SAMPLE STATISTICS
  
  detected <- colSums(logCPM > 1)
  
  sample_stats <- data.frame(
    Sample = colnames(logCPM),
    Group = GROUP,
    Mean = colMeans(logCPM),
    Median = apply(logCPM, 2, median),
    SD = apply(logCPM, 2, sd),
    Q1 = apply(logCPM, 2, quantile, 0.25),
    Q3 = apply(logCPM, 2, quantile, 0.75),
    Detected_Genes = detected,
    Detected_Genes_Percent =
      detected / nrow(logCPM) * 100
  )
  
  write.table(
    sample_stats,
    file.path(OUTPUT_DIR, "sample_descriptive_stats.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  group_stats <- aggregate(
    sample_stats[, c(
      "Mean",
      "Median",
      "SD",
      "Detected_Genes",
      "Detected_Genes_Percent"
    )],
    list(Group = GROUP),
    function(x) c(
      mean = mean(x),
      median = median(x),
      sd = sd(x)
    )
  )
  
  write.table(
    group_stats,
    file.path(OUTPUT_DIR, "sample_statistics_by_group.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # GENE STATISTICS
  
  gene_stats <- data.frame(
    Gene = rownames(logCPM),
    Mean_logCPM = rowMeans(logCPM),
    Median_logCPM = apply(logCPM, 1, median),
    SD_logCPM = apply(logCPM, 1, sd),
    Variance_logCPM = apply(logCPM, 1, var),
    MAD_logCPM = apply(logCPM, 1, mad),
    Mean_TPM = rowMeans(tpm),
    SD_TPM = apply(tpm, 1, sd)
  )
  
  gene_stats$CV_TPM <- ifelse(
    gene_stats$Mean_TPM > 0,
    gene_stats$SD_TPM / gene_stats$Mean_TPM,
    NA_real_
  )
  
  gene_stats <- gene_stats[
    order(
      gene_stats$Variance_logCPM,
      decreasing = TRUE
    ),
  ]
  
  write.table(
    gene_stats,
    file.path(OUTPUT_DIR, "gene_descriptive_stats.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  write.table(
    head(gene_stats, TOP_GENES),
    file.path(OUTPUT_DIR, "top_variable_genes.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # SAMPLE CORRELATION
  
  sample_cor <- cor(
    logCPM,
    method = "pearson",
    use = "pairwise.complete.obs"
  )
  
  write.table(
    sample_cor,
    file.path(OUTPUT_DIR, "sample_correlation.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  
  annotation <- data.frame(
    Group = GROUP
  )
  
  rownames(annotation) <- colnames(logCPM)
  
  heatmap <- pheatmap(
    sample_cor,
    annotation_col = annotation,
    annotation_row = annotation,
    main = "Sample-to-sample Pearson correlation",
    silent = TRUE
  )
  
  png(
    file.path(FIG, "samples", "sample_correlation.png"),
    width = 1800,
    height = 1600,
    res = 200
  )
  
  grid::grid.newpage()
  grid::grid.draw(heatmap$gtable)
  
  dev.off()
  
  
  # PCA
  
  gene_variances <- apply(logCPM, 1, var)
  selected_genes <- names(
    sort(
      gene_variances,
      decreasing = TRUE
    )
  )[seq_len(min(TOP_GENES, length(gene_variances)))]
  
  pca <- prcomp(
    t(logCPM[selected_genes, , drop = FALSE]),
    center = TRUE,
    scale. = FALSE
  )
  
  explained <- pca$sdev^2 / sum(pca$sdev^2) * 100
  
  pca_coordinates <- data.frame(
    Sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC2 = pca$x[, 2],
    Group = GROUP
  )
  
  write.table(
    pca_coordinates,
    file.path(OUTPUT_DIR, "PCA_coordinates.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  write.table(
    data.frame(
      Component = paste0(
        "PC",
        seq_along(explained)
      ),
      Explained_Variance_Percent = explained
    ),
    file.path(OUTPUT_DIR, "PCA_explained_variance.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  pca_plot <- ggplot(
    pca_coordinates,
    aes(
      PC1,
      PC2,
      color = Group
    )
  ) +
    geom_point(size = 3) +
    scale_color_manual(
      values = GROUP_COLORS,
      drop = FALSE
    ) +
    labs(
      title = "Principal Component Analysis",
      x = paste0(
        "PC1 (",
        round(explained[1], 2),
        "%)"
      ),
      y = paste0(
        "PC2 (",
        round(explained[2], 2),
        "%)"
      ),
      color = "TP53 subgroup"
    ) +
    theme_bw()
  
  ggsave(
    file.path(FIG, "samples", "PCA.png"),
    pca_plot,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  
  # PCA COLORED BY METADATA
  
  pca_variables <- intersect(
    c(
      PCA_CATEGORICAL_VARIABLES,
      PCA_NUMERIC_VARIABLES
    ),
    names(metadata)
  )
  
  for (variable in pca_variables) {
    
    values <- as.character(metadata[[variable]])
    
    values[
      values %in% c("", ".", "NA", "NaN")
    ] <- NA
    
    pca_coordinates$Metadata <- values
    
    # Numeric variables use a continuous scale
    
    if (variable %in% PCA_NUMERIC_VARIABLES) {
      
      numeric_values <- suppressWarnings(
        as.numeric(values)
      )
      
      pca_coordinates$Metadata_numeric <- numeric_values
      
      plot <- ggplot(
        pca_coordinates,
        aes(
          PC1,
          PC2,
          color = Metadata_numeric,
          shape = Group
        )
      ) +
        geom_point(
          size = 3,
          alpha = 0.85
        ) +
        scale_color_viridis_c(
          na.value = "grey75"
        ) +
        labs(
          title = paste(
            "PCA colored by",
            variable
          ),
          x = paste0(
            "PC1 (",
            round(explained[1], 2),
            "%)"
          ),
          y = paste0(
            "PC2 (",
            round(explained[2], 2),
            "%)"
          ),
          color = variable,
          shape = "TP53 subgroup"
        ) +
        theme_bw()
      
    } else {
      
      # Categorical variables use a discrete scale
      
      pca_coordinates$Metadata <- factor(
        pca_coordinates$Metadata
      )
      
      plot <- ggplot(
        pca_coordinates,
        aes(
          PC1,
          PC2,
          color = Metadata,
          shape = Group
        )
      ) +
        geom_point(
          size = 3,
          alpha = 0.85
        ) +
        labs(
          title = paste(
            "PCA colored by",
            variable
          ),
          x = paste0(
            "PC1 (",
            round(explained[1], 2),
            "%)"
          ),
          y = paste0(
            "PC2 (",
            round(explained[2], 2),
            "%)"
          ),
          color = variable,
          shape = "TP53 subgroup"
        ) +
        theme_bw()
    }
    
    ggsave(
      file.path(
        FIG,
        "samples",
        paste0("PCA_", variable, ".png")
      ),
      plot,
      width = 8,
      height = 6,
      dpi = 300
    )
  }
  
  
  # SAMPLE DENDROGRAM
  
  hc <- hclust(
    as.dist(1 - sample_cor),
    method = "average"
  )
  
  dendrogram_groups <- as.character(GROUP)[hc$order]
  
  dendrogram_colors <- unname(
    GROUP_COLORS[dendrogram_groups]
  )
  
  png(
    file.path(FIG, "samples", "sample_dendrogram.png"),
    width = 2200,
    height = 1500,
    res = 200
  )
  
  layout(
    matrix(c(1, 2), nrow = 2),
    heights = c(4, 0.5)
  )
  
  par(mar = c(2, 4, 3, 1))
  
  plot(
    hc,
    main = "Sample hierarchical clustering",
    xlab = "",
    sub = "",
    ylab = "Distance (1 - Pearson correlation)",
    cex = 0.7
  )
  
  legend(
    "topright",
    legend = c("WT", "MUT"),
    fill = c(
      GROUP_COLORS["DMG_H3.3_K27M_TP53wt"],
      GROUP_COLORS["DMG_H3.3_K27M_TP53mut"]
    ),
    border = NA,
    bty = "n"
  )
  
  par(mar = c(0, 4, 1, 1))
  
  plot.new()
  
  plot.window(
    xlim = c(0.5, length(hc$order) + 0.5),
    ylim = c(0, 1)
  )
  
  rect(
    xleft = seq_along(hc$order) - 0.5,
    ybottom = 0,
    xright = seq_along(hc$order) + 0.5,
    ytop = 1,
    col = dendrogram_colors,
    border = NA
  )
  
  dev.off()
  
  
  # EXPRESSION DISTRIBUTION BY SUBGROUP
  
  # One median value per sample
  
  expression_sample <- data.frame(
    Sample = colnames(logCPM),
    Group = GROUP,
    Median_log2CPM = apply(
      logCPM,
      2,
      median
    )
  )
  
  expression_plot <- ggplot(
    expression_sample,
    aes(
      Group,
      Median_log2CPM,
      fill = Group
    )
  ) +
    geom_boxplot(
      width = 0.55,
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.12,
      size = 2.5,
      alpha = 0.8
    ) +
    scale_fill_manual(
      values = GROUP_COLORS
    ) +
    theme_bw() +
    labs(
      title = "Expression distribution by DMG subgroup",
      x = "DMG subgroup",
      y = "Median log2-CPM per sample"
    )
  
  expression_result <- add_significance(
    expression_plot,
    expression_sample,
    "Median_log2CPM"
  )
  
  expression_plot <- expression_result$plot
  
  if (!is.null(expression_result$result)) {
    significance_results[[length(significance_results) + 1]] <-
      expression_result$result
  }
  
  ggsave(
    file.path(
      FIG,
      "groups",
      "expression_distribution_by_group.png"
    ),
    expression_plot,
    width = 7,
    height = 6,
    dpi = 300
  )
  
  
  # EXPRESSION DENSITY
  
  expression_df <- data.frame(
    Expression = as.vector(logCPM),
    Sample = rep(
      colnames(logCPM),
      each = nrow(logCPM)
    ),
    Group = rep(
      GROUP,
      each = nrow(logCPM)
    )
  )
  
  density_plot <- ggplot(
    expression_df,
    aes(
      Expression,
      group = Sample,
      color = Group
    )
  ) +
    geom_density(alpha = 0.15) +
    scale_color_manual(
      values = GROUP_COLORS
    ) +
    theme_bw() +
    labs(
      title = "Expression density across samples",
      x = "log2-CPM",
      y = "Density",
      color = "TP53 subgroup"
    )
  
  ggsave(
    file.path(
      FIG,
      "expression",
      "expression_density.png"
    ),
    density_plot,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  
  # MEAN VARIANCE PLOT
  
  mean_variance <- ggplot(
    gene_stats,
    aes(
      Mean_logCPM,
      Variance_logCPM
    )
  ) +
    geom_point(
      alpha = 0.3,
      size = 0.7
    ) +
    scale_y_log10() +
    theme_bw() +
    labs(
      title = "Mean-variance relationship",
      x = "Mean log2-CPM",
      y = "Variance of log2-CPM"
    )
  
  ggsave(
    file.path(
      FIG,
      "expression",
      "mean_variance.png"
    ),
    mean_variance,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  
  # DETECTED GENES BY GROUP
  
  detection_plot <- ggplot(
    sample_stats,
    aes(
      Group,
      Detected_Genes,
      fill = Group
    )
  ) +
    geom_boxplot() +
    geom_jitter(
      width = 0.1,
      size = 2
    ) +
    scale_fill_manual(
      values = GROUP_COLORS
    ) +
    theme_bw() +
    labs(
      title = "Detected genes by DMG subgroup",
      x = "DMG subgroup",
      y = "Number of detected genes (log2-CPM > 1)"
    )
  
  detection_result <- add_significance(
    detection_plot,
    sample_stats,
    "Detected_Genes"
  )
  
  detection_plot <- detection_result$plot
  
  if (!is.null(detection_result$result)) {
    significance_results[[length(significance_results) + 1]] <-
      detection_result$result
  }
  
  ggsave(
    file.path(
      FIG,
      "groups",
      "detected_genes_by_group.png"
    ),
    detection_plot,
    width = 7,
    height = 6,
    dpi = 300
  )
  
  
  # AGE BY SUBGROUP
  
  if ("age" %in% names(metadata)) {
    
    age_data <- data.frame(
      Age = suppressWarnings(
        as.numeric(metadata$age)
      ),
      Group = GROUP
    )
    
    age_plot <- ggplot(
      age_data,
      aes(
        Group,
        Age,
        fill = Group
      )
    ) +
      geom_boxplot() +
      geom_jitter(
        width = 0.1,
        size = 2
      ) +
      scale_fill_manual(
        values = GROUP_COLORS
      ) +
      theme_bw() +
      labs(
        title = "Age by DMG subgroup",
        x = "DMG subgroup",
        y = "Age"
      )
    
    age_result <- add_significance(
      age_plot,
      age_data,
      "Age"
    )
    
    age_plot <- age_result$plot
    
    if (!is.null(age_result$result)) {
      significance_results[[length(significance_results) + 1]] <-
        age_result$result
    }
    
    ggsave(
      file.path(
        FIG,
        "clinical",
        "age_by_group.png"
      ),
      age_plot,
      width = 7,
      height = 5,
      dpi = 300
    )
  }
  
  
  # H3 K27M VAF
  if ("vaf_h3_K27M" %in% names(metadata)) {
    
    # VAF DATA
    
    vaf_data <- data.frame(
      VAF = suppressWarnings(
        as.numeric(as.character(metadata$vaf_h3_K27M))
      ),
      Group = GROUP,
      PC1 = pca$x[, 1],
      Name = as.character(metadata$sample)
    )
    
    vaf_data$Outlier <- FALSE
    
    # OUTLIER DETECTION
    
    vaf_data$Outlier <- FALSE
    
    message("\n========== VAF OUTLIER DIAGNOSTIC ==========")
    
    for (grp in levels(GROUP)) {
      
      idx <- which(
        vaf_data$Group == grp &
          is.finite(vaf_data$VAF)
      )
      
      if (length(idx) == 0) next
      
      values <- vaf_data$VAF[idx]
      
      box_stats <- boxplot.stats(values)
      
      lower_whisker <- box_stats$stats[1]
      upper_whisker <- box_stats$stats[5]
      
      lower_outliers <- values[values < lower_whisker]
      upper_outliers <- values[values > upper_whisker]
      
      # Every value outside the box is flagged
      lower_box <- box_stats$stats[2]
      upper_box <- box_stats$stats[4]
      
      vaf_data$Outlier[idx] <-
        vaf_data$VAF[idx] < lower_box |
        vaf_data$VAF[idx] > upper_box
      
      message("\nGROUP: ", grp)
      
      message(
        "Lower whisker: ", round(lower_whisker, 4),
        "\nUpper whisker: ", round(upper_whisker, 4),
        "\nLower outliers: ", length(lower_outliers),
        "\nUpper outliers: ", length(upper_outliers),
        "\nTotal outliers: ", length(box_stats$out)
      )
    }
    
    # OUTLIER TABLE
    
    vaf_outliers <- vaf_data[
      vaf_data$Outlier &
        !is.na(vaf_data$Name) &
        nzchar(vaf_data$Name),
      ,
      drop = FALSE
    ]
    
    message(
      "\nTotal VAF outliers detected: ",
      nrow(vaf_outliers)
    )
    
    if (nrow(vaf_outliers) > 0) {
      print(
        vaf_outliers[, c("Name", "Group", "VAF")]
      )
    }
    
    # POINT POSITIONS
    
    set.seed(123)
    
    vaf_data$Group_x <- as.numeric(vaf_data$Group)
    
    vaf_data$Point_x <- vaf_data$Group_x +
      runif(nrow(vaf_data), -0.08, 0.08)
    
    vaf_outliers$Group_x <- as.numeric(vaf_outliers$Group)
    
    vaf_outliers$Point_x <- vaf_data$Point_x[
      match(vaf_outliers$Name, vaf_data$Name)
    ]
    
    # VAF BOXPLOT
    
    vaf_plot <- ggplot() +
      
      geom_boxplot(
        data = vaf_data,
        aes(
          x = Group_x,
          y = VAF,
          group = Group,
          fill = Group
        ),
        outlier.shape = NA
      ) +
      
      geom_point(
        data = vaf_data,
        aes(
          x = Point_x,
          y = VAF
        ),
        color = "black",
        size = 2
      ) +
      
      # Label only detected outliers
      ggrepel::geom_text_repel(
        data = vaf_outliers,
        aes(
          x = Point_x,
          y = VAF,
          label = Name
        ),
        direction = "y",
        nudge_x = 0.15,
        hjust = 0,
        size = 3,
        max.overlaps = Inf,
        box.padding = 0.4,
        point.padding = 0.2,
        min.segment.length = 0,
        seed = 123
      ) +
      
      scale_x_continuous(
        breaks = seq_along(levels(GROUP)),
        labels = levels(GROUP)
      ) +
      
      scale_fill_manual(
        values = GROUP_COLORS
      ) +
      
      coord_cartesian(
        clip = "off"
      ) +
      
      theme_bw() +
      
      theme(
        plot.margin = margin(
          5.5, 60, 5.5, 5.5
        )
      ) +
      
      labs(
        title = "H3 K27M VAF by DMG subgroup",
        x = "DMG subgroup",
        y = "VAF"
      )
    
    # SIGNIFICANCE TEST
    
    vaf_result <- add_significance(
      vaf_plot,
      vaf_data,
      "VAF"
    )
    
    vaf_plot <- vaf_result$plot
    
    if (!is.null(vaf_result$result)) {
      significance_results[[length(significance_results) + 1]] <-
        vaf_result$result
    }
    
    # SAVE VAF BOXPLOT
    
    ggsave(
      file.path(
        FIG,
        "molecular",
        "VAF_by_group.png"
      ),
      vaf_plot,
      width = 10,
      height = 5,
      dpi = 300
    )
    
    # VAF VERSUS PC1
    
    vaf_pc1 <- ggplot(
      vaf_data,
      aes(
        VAF,
        PC1,
        color = Group
      )
    ) +
      
      geom_point(
        size = 3
      ) +
      
      geom_smooth(
        method = "lm",
        se = FALSE
      ) +
      
      scale_color_manual(
        values = GROUP_COLORS
      ) +
      
      theme_bw() +
      
      labs(
        title = "H3 K27M VAF and PC1",
        x = "VAF",
        y = "PC1",
        color = "TP53 subgroup"
      )
    
    ggsave(
      file.path(
        FIG,
        "molecular",
        "VAF_vs_PC1.png"
      ),
      vaf_pc1,
      width = 7,
      height = 5,
      dpi = 300
    )
  }
  
  
  
  # GENE CATEGORIES FIGURE
  
  library(ggplot2)
  library(patchwork)
  
  WT_LEVEL  <- "DMG_H3.3_K27M_TP53wt"
  MUT_LEVEL <- "DMG_H3.3_K27M_TP53mut"
  
  # Fallbacks if helper functions are missing
  
  if (!exists("significance_label")) {
    significance_label <- function(p) {
      if (is.na(p)) "ns"
      else if (p < 0.001) "***"
      else if (p < 0.01) "**"
      else if (p < 0.05) "*"
      else "ns"
    }
  }
  
  if (!exists("format_p_value")) {
    format_p_value <- function(p) {
      ifelse(
        is.na(p), "NA",
        ifelse(p < 0.001, "p<0.001", paste0("p=", formatC(p, digits = 2, format = "g")))
      )
    }
  }
  
  # Gene sets in display order with label as name and symbol as value
  
  gene_sets <- list(
    "p53 Activation" = c(
      "CDKN1A (p21)" = "CDKN1A", "MDM2" = "MDM2", "BAX" = "BAX",
      "BBC3" = "BBC3", "GADD45A" = "GADD45A", "DDB2" = "DDB2"
    ),
    "p53 Repression / Cell Cycle" = c(
      "FOXM1" = "FOXM1", "MKI67" = "MKI67", "TOP2A" = "TOP2A",
      "CDK1" = "CDK1", "CCNB1" = "CCNB1", "E2F1" = "E2F1"
    ),
    "p53 Bypass Proxies" = c(
      "MDM4" = "MDM4", "TP53BP1" = "TP53BP1", "PPM1D" = "PPM1D", "TP53" = "TP53"
    ),
    "DNA Repair & CIN" = c(
      "BRCA1" = "BRCA1", "BRCA2" = "BRCA2", "RAD51" = "RAD51",
      "CHEK1" = "CHEK1", "ATR" = "ATR", "RB1" = "RB1", "MGMT" = "MGMT"
    ),
    "RTK Signaling" = c(
      "PDGFRA" = "PDGFRA", "MET" = "MET", "EGFR" = "EGFR"
    ),
    "PI3K / AKT / mTOR" = c(
      "PIK3CA" = "PIK3CA", "PTEN" = "PTEN", "ACVR1" = "ACVR1"
    ),
    "MYC Signaling" = c(
      "MYC" = "MYC", "MYCN" = "MYCN", "CCDC26" = "CCDC26"
    ),
    "CREB5 / SWI-SNF" = c(
      "CREB5" = "CREB5", "ID1" = "ID1", "SMARCA4 (BRG1)" = "SMARCA4"
    ),
    "OPC-like & Glial States" = c(
      "PDGFRA" = "PDGFRA", "BMI1" = "BMI1", "OLIG2" = "OLIG2", "SOX2" = "SOX2"
    ),
    "EMT" = c(
      "SNAI1" = "SNAI1", "TWIST1" = "TWIST1", "FN1" = "FN1",
      "CDH2" = "CDH2", "CDH11" = "CDH11"
    ),
    "Immune / TME" = c(
      "KLRC1" = "KLRC1", "GATA2-AS1" = "GATA2-AS1", "TNFSF12" = "TNFSF12",
      "CD276" = "CD276", "CD47" = "CD47", "TMEM119" = "TMEM119",
      "P2RY12" = "P2RY12", "CD163" = "CD163", "SPP1" = "SPP1"
    )
  )
  
  gene_map <- do.call(
    rbind,
    lapply(names(gene_sets), function(category) {
      data.frame(
        Category = category,
        Label = names(gene_sets[[category]]),
        Gene = unname(gene_sets[[category]]),
        stringsAsFactors = FALSE
      )
    })
  )
  
  # Genes missing after expression filtering
  
  missing_genes <- setdiff(unique(gene_map$Gene), rownames(logCPM))
  
  if (length(missing_genes) > 0) {
    warning(
      paste(
        "Genes not found in expression matrix (removed from figure):",
        paste(missing_genes, collapse = ", ")
      )
    )
  }
  
  gene_map <- gene_map[gene_map$Gene %in% rownames(logCPM), , drop = FALSE]
  
  # Keep only TP53 WT and MUT samples
  
  keep_samples <- colnames(logCPM)[GROUP %in% c(WT_LEVEL, MUT_LEVEL)]
  group_vec    <- setNames(as.character(GROUP), colnames(logCPM))[keep_samples]
  expr         <- logCPM[unique(gene_map$Gene), keep_samples, drop = FALSE]
  
  # Wilcoxon test per gene with BH correction
  
  category_stats <- do.call(
    rbind,
    lapply(rownames(expr), function(gene) {
      
      values <- as.numeric(expr[gene, ])
      ok     <- is.finite(values)
      grp    <- factor(group_vec[ok], levels = c(WT_LEVEL, MUT_LEVEL))
      values <- values[ok]
      
      if (any(table(grp) < 2)) {
        p_value <- NA_real_
      } else {
        p_value <- wilcox.test(values ~ grp, exact = FALSE)$p.value
      }
      
      data.frame(
        Gene = gene,
        N_WT = sum(grp == WT_LEVEL),
        N_MUT = sum(grp == MUT_LEVEL),
        Median_WT = median(values[grp == WT_LEVEL]),
        Median_MUT = median(values[grp == MUT_LEVEL]),
        P_value = p_value
      )
    })
  )
  
  category_stats$Adjusted_P_value <- p.adjust(category_stats$P_value, method = "BH")
  
  category_stats$Significance <- vapply(
    category_stats$Adjusted_P_value,
    significance_label,
    character(1)
  )
  
  write.table(
    merge(gene_map, category_stats, by = "Gene", sort = FALSE),
    file.path(OUTPUT_DIR, "Gene_categories_statistics.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE
  )
  
  # Long format with z-score per gene
  
  z_limit <- 2.5
  
  z_expr <- t(scale(t(expr)))
  z_expr[!is.finite(z_expr)] <- NA
  z_expr <- pmax(pmin(z_expr, z_limit), -z_limit)
  
  ORDER_BY_GENE <- "TP53"   # samples sorted by this gene inside each group
  
  sample_order <- unlist(lapply(c(WT_LEVEL, MUT_LEVEL), function(g) {
    samples_g <- keep_samples[group_vec == g]
    if (ORDER_BY_GENE %in% rownames(expr)) {
      samples_g[order(expr[ORDER_BY_GENE, samples_g], decreasing = TRUE)]
    } else {
      samples_g
    }
  }))
  
  panel_levels <- c(
    paste0("TP53 WT (n=", sum(group_vec == WT_LEVEL), ")"),
    paste0("TP53 MUT (n=", sum(group_vec == MUT_LEVEL), ")"),
    "Wilcoxon\nWT vs MUT"
  )
  
  label_levels <- rev(unique(gene_map$Label))
  category_levels <- unique(gene_map$Category)
  
  heat_data <- do.call(
    rbind,
    lapply(seq_len(nrow(gene_map)), function(i) {
      data.frame(
        Category = gene_map$Category[i],
        Label = gene_map$Label[i],
        Sample = keep_samples,
        Z = as.numeric(z_expr[gene_map$Gene[i], keep_samples]),
        Panel = ifelse(group_vec[keep_samples] == WT_LEVEL,
                       panel_levels[1], panel_levels[2]),
        stringsAsFactors = FALSE
      )
    })
  )
  
  sig_data <- merge(gene_map, category_stats, by = "Gene", sort = FALSE)
  # The Wilcoxon panel gets 5 empty dummy columns for width with the text in sig3
  
  sig_levels <- paste0("sig", 1:5)
  
  sig_data <- do.call(
    rbind,
    lapply(sig_levels, function(s) {
      data.frame(
        Category = sig_data$Category,
        Label = sig_data$Label,
        Sample = s,
        Z = NA_real_,
        Panel = panel_levels[3],
        Text = if (s == "sig3") {
          paste0(
            sig_data$Significance, "  ",
            vapply(sig_data$Adjusted_P_value, format_p_value, character(1))
          )
        } else {
          NA_character_
        },
        Significant = !is.na(sig_data$Adjusted_P_value) &
          sig_data$Adjusted_P_value < 0.05,
        stringsAsFactors = FALSE
      )
    })
  )
  
  heat_data$Text <- NA_character_
  heat_data$Significant <- NA
  
  plot_data <- rbind(heat_data, sig_data)
  
  plot_data$Category <- factor(plot_data$Category, levels = category_levels)
  plot_data$Label    <- factor(plot_data$Label, levels = label_levels)
  plot_data$Panel    <- factor(plot_data$Panel, levels = panel_levels)
  plot_data$Sample   <- factor(plot_data$Sample, levels = c(sample_order, sig_levels))
  
  # Oncoprint style figure
  
  sig_panel <- panel_levels[3]
  
  group_cols <- c(WT_LEVEL = "#4C9F70", MUT_LEVEL = "#D1495B")
  if (exists("GROUP_COLORS") && all(c(WT_LEVEL, MUT_LEVEL) %in% names(GROUP_COLORS))) {
    group_cols <- c(GROUP_COLORS[[WT_LEVEL]], GROUP_COLORS[[MUT_LEVEL]])
  } else {
    group_cols <- c("#4C9F70", "#D1495B")
  }
  names(group_cols) <- panel_levels[1:2]
  
  base_theme <- theme_minimal(base_size = 11) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks = element_blank(),
      panel.spacing.x = unit(0.5, "lines")
    )
  
  # Main heatmap
  
  heat_plot <- ggplot(plot_data, aes(x = Sample, y = Label)) +
    geom_blank() +
    geom_tile(
      data = subset(plot_data, Panel != sig_panel),
      aes(fill = Z),
      color = "white",
      linewidth = 0.6
    ) +
    geom_text(
      data = subset(plot_data, Panel == sig_panel & !is.na(Text)),
      aes(
        label = Text,
        fontface = ifelse(Significant, "bold", "plain"),
        color = Significant
      ),
      size = 3,
      lineheight = 0.85,
      show.legend = FALSE
    ) +
    scale_color_manual(values = c("TRUE" = "black", "FALSE" = "grey45")) +
    facet_grid(
      Category ~ Panel,
      scales = "free",
      space = "free",
      switch = "y",
      labeller = labeller(Category = label_wrap_gen(width = 13))
    ) +
    scale_fill_gradient2(
      low = "#2B5FA8",
      mid = "grey90",
      high = "#C8102E",
      midpoint = 0,
      limits = c(-z_limit, z_limit),
      na.value = "grey90",
      name = "Expression (z-score of log2-CPM)",
      guide = guide_colorbar(
        title.position = "top",
        barwidth = unit(6, "cm"),
        barheight = unit(0.4, "cm")
      )
    ) +
    labs(x = NULL, y = NULL) +
    base_theme +
    theme(
      axis.text.y = element_text(size = 11, color = "black"),
      strip.placement = "outside",
      strip.text.x = element_blank(),
      strip.text.y.left = element_text(
        angle = 0, hjust = 1, face = "bold", size = 11, lineheight = 0.9
      ),
      strip.background = element_blank(),
      panel.spacing.y = unit(0.9, "lines"),
      legend.position = "bottom",
      legend.title = element_text(size = 10)
    )
  
  # Top bars with TP53 expression per sample
  
  top_data <- data.frame(
    Sample = factor(c(sample_order, sig_levels), levels = c(sample_order, sig_levels)),
    Value = c(
      if (ORDER_BY_GENE %in% rownames(expr)) as.numeric(expr[ORDER_BY_GENE, sample_order])
      else rep(NA_real_, length(sample_order)),
      rep(0, length(sig_levels))
    ),
    Panel = factor(
      c(ifelse(group_vec[sample_order] == WT_LEVEL, panel_levels[1], panel_levels[2]),
        rep(sig_panel, length(sig_levels))),
      levels = panel_levels
    )
  )
  
  top_plot <- ggplot(top_data, aes(x = Sample, y = Value)) +
    geom_col(fill = "black", width = 0.75, na.rm = TRUE) +
    facet_grid(. ~ Panel, scales = "free_x", space = "free_x") +
    scale_y_continuous(
      expand = expansion(mult = c(0, 0.08)),
      breaks = scales::pretty_breaks(n = 3)
    ) +
    labs(x = NULL, y = paste0(ORDER_BY_GENE, "\nlog2-CPM")) +
    base_theme +
    theme(
      strip.text.x = element_text(face = "bold", size = 12),
      strip.background = element_blank(),
      axis.title.y = element_text(angle = 0, vjust = 0.5, hjust = 1, size = 11),
      axis.text.y = element_text(size = 8, color = "grey30"),
      axis.line.y = element_line(color = "grey40", linewidth = 0.3)
    )
  
  # Group color band
  
  band_data <- subset(top_data, Panel != sig_panel)
  
  band_plot <- ggplot(band_data, aes(x = Sample, y = 1, fill = Panel)) +
    geom_tile(color = "white", linewidth = 0.6, height = 1) +
    facet_grid(. ~ Panel, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = group_cols, guide = "none") +
    labs(x = NULL, y = NULL) +
    base_theme +
    theme(
      strip.text = element_blank(),
      axis.text.y = element_blank(),
      legend.position = "none"
    )
  
  # Pad the band with empty columns to keep the same facet widths
  
  band_pad <- data.frame(
    Sample = factor(sig_levels, levels = c(sample_order, sig_levels)),
    Panel = factor(sig_panel, levels = panel_levels)
  )
  
  band_plot <- band_plot +
    geom_blank(data = transform(band_pad, y = 1), aes(x = Sample, y = y), inherit.aes = FALSE)
  
  gene_categories_plot <- top_plot / band_plot / heat_plot +
    plot_layout(heights = c(1.1, 0.1, 20), guides = "collect") +
    plot_annotation(
      title = "Gene expression by functional category in H3K27M gliomas",
      subtitle = "TP53 WT vs MUT (Wilcoxon test, BH-adjusted p-values)",
      theme = theme(plot.title = element_text(face = "bold", size = 14))
    ) &
    theme(legend.position = "bottom")
  
  ggsave(
    file.path(FIG, "molecular", "Gene_categories_figure.png"),
    gene_categories_plot,
    width = 13,
    height = 16,
    dpi = 300
  )
  
  
  # DIFFERENTIAL EXPRESSION AND VOLCANO PLOT
  
  GROUP_SHORT <- factor(
    ifelse(
      grepl("mut$", as.character(GROUP), ignore.case = TRUE),
      "MUT",
      "WT"
    ),
    levels = c("WT", "MUT")
  )
  
  design <- model.matrix(~ 0 + GROUP_SHORT)
  
  colnames(design) <- levels(GROUP_SHORT)
  
  # Linear model on normalized log2-CPM
  
  fit <- limma::lmFit(
    logCPM[selected_genes, , drop = FALSE],
    design
  )
  
  # MUT against WT
  
  contrast <- limma::makeContrasts(
    MUT - WT,
    levels = design
  )
  
  fit_contrast <- limma::contrasts.fit(
    fit,
    contrast
  )
  
  # Empirical Bayes moderation
  
  fit_contrast <- limma::eBayes(
    fit_contrast,
    trend = TRUE,
    robust = TRUE
  )
  
  volcano_results <- limma::topTable(
    fit_contrast,
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )
  
  volcano_results$Gene <- rownames(volcano_results)
  
  write.table(
    volcano_results,
    file.path(
      OUTPUT_DIR,
      "volcano_differential_expression.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Thresholds
  
  LOGFC_THRESHOLD <- 1
  PADJ_THRESHOLD <- 0.05
  
  volcano_results$Significance <- "Not significant"
  
  volcano_results$Significance[
    volcano_results$logFC >= LOGFC_THRESHOLD &
      volcano_results$adj.P.Val < PADJ_THRESHOLD
  ] <- "Upregulated in MUT"
  
  volcano_results$Significance[
    volcano_results$logFC <= -LOGFC_THRESHOLD &
      volcano_results$adj.P.Val < PADJ_THRESHOLD
  ] <- "Downregulated in MUT"
  
  volcano_results$Significance <- factor(
    volcano_results$Significance,
    levels = c(
      "Downregulated in MUT",
      "Not significant",
      "Upregulated in MUT"
    )
  )
  
  # Avoid infinite values when adjusted p-values are zero
  
  volcano_results$NegLog10_Padj <- -log10(
    pmax(volcano_results$adj.P.Val, 1e-300)
  )
  
  # Label the 10 most significant genes
  
  significant_genes <- volcano_results[
    volcano_results$adj.P.Val < PADJ_THRESHOLD &
      abs(volcano_results$logFC) >= LOGFC_THRESHOLD,
    ,
    drop = FALSE
  ]
  
  significant_genes <- significant_genes[
    order(significant_genes$adj.P.Val),
    ,
    drop = FALSE
  ]
  
  labels_to_display <- head(
    significant_genes,
    10
  )
  
  volcano_plot <- ggplot(
    volcano_results,
    aes(
      x = logFC,
      y = NegLog10_Padj,
      color = Significance
    )
  ) +
    geom_point(
      alpha = 0.7,
      size = 1.5
    ) +
    geom_vline(
      xintercept = c(
        -LOGFC_THRESHOLD,
        LOGFC_THRESHOLD
      ),
      linetype = "dashed",
      color = "black"
    ) +
    geom_hline(
      yintercept = -log10(PADJ_THRESHOLD),
      linetype = "dashed",
      color = "black"
    ) +
    geom_text(
      data = labels_to_display,
      aes(label = Gene),
      inherit.aes = TRUE,
      size = 3,
      vjust = -0.7,
      check_overlap = TRUE,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        "Downregulated in MUT" = "#377EB8",
        "Not significant" = "grey75",
        "Upregulated in MUT" = "#E41A1C"
      )
    ) +
    theme_bw() +
    labs(
      title = "Differential expression: TP53 MUT vs WT",
      subtitle = paste(
        "log2FC threshold:",
        LOGFC_THRESHOLD,
        "| Adjusted p-value:",
        PADJ_THRESHOLD
      ),
      x = "log2 fold change (MUT - WT)",
      y = "-log10 adjusted p-value (BH)",
      color = "Expression status"
    )
  
  ggsave(
    file.path(
      FIG,
      "groups",
      "volcano_plot.png"
    ),
    volcano_plot,
    width = 10,
    height = 7,
    dpi = 300
  )
  
  write.table(
    significant_genes,
    file.path(
      OUTPUT_DIR,
      "significant_DE_genes.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  message(
    "Volcano plot completed. Significant genes: ",
    nrow(significant_genes)
  )
  
  
  # VARIABILITY VERSUS EXPRESSION DIFFERENCE
  
  # Top most variable genes
  
  gene_variances <- apply(logCPM, 1, var, na.rm = TRUE)
  
  selected_genes <- names(
    sort(gene_variances, decreasing = TRUE)
  )[seq_len(min(TOP_GENES, length(gene_variances)))]
  
  mvg_matrix <- logCPM[
    selected_genes,
    ,
    drop = FALSE
  ]
  
  # GROUP COMPARISON
  
  group_vector <- as.character(GROUP)
  
  WT_samples <- which(
    group_vector == "DMG_H3.3_K27M_TP53wt"
  )
  
  MUT_samples <- which(
    group_vector == "DMG_H3.3_K27M_TP53mut"
  )
  
  if (length(WT_samples) == 0 || length(MUT_samples) == 0) {
    stop("TP53 WT or MUT samples could not be identified.")
  }
  
  mean_WT <- rowMeans(
    mvg_matrix[, WT_samples, drop = FALSE],
    na.rm = TRUE
  )
  
  mean_MUT <- rowMeans(
    mvg_matrix[, MUT_samples, drop = FALSE],
    na.rm = TRUE
  )
  
  # Difference MUT minus WT
  
  expression_difference <- mean_MUT - mean_WT
  
  # RESULTS TABLE
  
  variability_results <- data.frame(
    Gene = selected_genes,
    Mean_WT = mean_WT[selected_genes],
    Mean_MUT = mean_MUT[selected_genes],
    Difference_log2CPM = expression_difference[selected_genes],
    Variance_log2CPM = gene_variances[selected_genes],
    stringsAsFactors = FALSE
  )
  
  # Expression tendency from the WT perspective
  
  variability_results$Expression_tendency_WT <- ifelse(
    variability_results$Difference_log2CPM < 0,
    "Higher in WT",
    ifelse(
      variability_results$Difference_log2CPM > 0,
      "Lower in WT",
      "Equal expression"
    )
  )
  
  # Expression tendency from the MUT perspective
  
  variability_results$Expression_tendency_MUT <- ifelse(
    variability_results$Difference_log2CPM > 0,
    "Higher in MUT",
    ifelse(
      variability_results$Difference_log2CPM < 0,
      "Lower in MUT",
      "Equal expression"
    )
  )
  
  variability_results <- variability_results[
    order(
      variability_results$Variance_log2CPM,
      decreasing = TRUE
    ),
  ]
  
  write.table(
    variability_results,
	file.path(OUTPUT_DIR, paste0("top_", TOP_GENES, "_MVGs_expression_variability.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  # Label the 10 genes with the largest absolute difference
  
  labels_to_display <- variability_results[
    order(
      abs(variability_results$Difference_log2CPM),
      decreasing = TRUE
    ),
  ]
  
  labels_to_display <- head(
    labels_to_display,
    10
  )
  
  # WT PERSPECTIVE PLOT
  
  variability_plot_WT <- ggplot(
    variability_results,
    aes(
      x = Difference_log2CPM,
      y = Variance_log2CPM,
      color = Expression_tendency_WT
    )
  ) +
    
    geom_point(
      size = 2.5,
      alpha = 0.8
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "black",
      alpha = 0.6
    ) +
    
    ggrepel::geom_text_repel(
      aes(label = Gene),
      size = 2.5,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.2,
      force = 2,
      show.legend = FALSE,
      seed = 42
    ) +
    
    scale_color_manual(
      values = c(
        "Higher in WT" = "#377EB8",
        "Lower in WT" = "#E41A1C",
        "Equal expression" = "grey70"
      )
    ) +
    
    scale_y_log10() +
    
    theme_bw() +
    
    labs(
      title = "Expression variability – WT perspective",
      subtitle = paste(
        "Top", nrow(variability_results),
        "most variable genes across all samples"
      ),
      x = "Mean expression difference (WT - MUT, log2-CPM)",
      y = "Global expression variance (log scale)",
      color = "Expression tendency"
    )
  
  
  # MUT PERSPECTIVE PLOT
  
  variability_plot_MUT <- ggplot(
    variability_results,
    aes(
      x = -Difference_log2CPM,
      y = Variance_log2CPM,
      color = Expression_tendency_MUT
    )
  ) +
    
    geom_point(
      size = 2.5,
      alpha = 0.8
    ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "black",
      alpha = 0.6
    ) +
    
    ggrepel::geom_text_repel(
      aes(label = Gene),
      size = 2.5,
      max.overlaps = Inf,
      box.padding = 0.35,
      point.padding = 0.2,
      force = 2,
      show.legend = FALSE,
      seed = 42
    ) +
    
    scale_color_manual(
      values = c(
        "Higher in MUT" = "#E41A1C",
        "Lower in MUT" = "#377EB8",
        "Equal expression" = "grey70"
      )
    ) +
    
    scale_y_log10() +
    
    theme_bw() +
    
    labs(
      title = "Expression variability – MUT perspective",
      subtitle = paste(
        "Top", nrow(variability_results),
        "most variable genes across all samples"
      ),
      x = "Mean expression difference (MUT - WT, log2-CPM)",
      y = "Global expression variance (log scale)",
      color = "Expression tendency"
    )
  
  
  # SAVE PLOTS
  
  ggsave(
    file.path(
      FIG,
      "groups",
      "variability_expression_difference_WT.png"
    ),
    variability_plot_WT,
    width = 14,
    height = 10,
    dpi = 300
  )
  
  ggsave(
    file.path(
      FIG,
      "groups",
      "variability_expression_difference_MUT.png"
    ),
    variability_plot_MUT,
    width = 14,
    height = 10,
    dpi = 300
  )
  
  # SIGNIFICANCE RESULTS
  
  if (length(significance_results) > 0) {
    
    significance_table <- do.call(
      rbind,
      significance_results
    )
    
    significance_table$Adjusted_P_value <- p.adjust(
      significance_table$P_value,
      method = "BH"
    )
    
    write.table(
      significance_table,
      file.path(
        OUTPUT_DIR,
        "group_significance_tests.tsv"
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )
  }
  
  
  # ANOVA ON PCA SCORES
  
  ANOVA_FACTORS <- c("Sexe", "kit")
  
  N_PC_TEST <- min(5, ncol(pca$x))
  
  anova_pca_data <- data.frame(
    Sample = rownames(pca$x),
    pca$x[, seq_len(N_PC_TEST), drop = FALSE],
    Sexe = metadata$Sexe,
    kit = metadata$kit,
    check.names = FALSE
  )
  
  anova_pca_data$Sexe <- factor(anova_pca_data$Sexe)
  anova_pca_data$kit <- factor(anova_pca_data$kit)
  
  # Replace missing value encodings
  for (variable in ANOVA_FACTORS) {
    
    values <- as.character(anova_pca_data[[variable]])
    
    values[values %in% c("", ".", "NA", "NaN")] <- NA
    
    anova_pca_data[[variable]] <- factor(values)
  }
  
  anova_results <- list()
  
  # One partial F test per component and factor
  
  for (pc in paste0("PC", seq_len(N_PC_TEST))) {
    
    for (variable in ANOVA_FACTORS) {
      
      other_factor <- setdiff(
        ANOVA_FACTORS,
        variable
      )
      
      test_data <- anova_pca_data[
        complete.cases(
          anova_pca_data[, c(pc, ANOVA_FACTORS)]
        ),
        ,
        drop = FALSE
      ]
      
      test_data <- droplevels(test_data)
      
      # Both factors need at least two levels
      if (nlevels(test_data[[variable]]) < 2 ||
          nlevels(test_data[[other_factor]]) < 2) {
        next
      }
      
      # Full model with both factors
      full_model <- lm(
        reformulate(
          c(variable, other_factor),
          response = pc
        ),
        data = test_data
      )
      
      # Reduced model without the tested factor
      reduced_model <- lm(
        reformulate(
          other_factor,
          response = pc
        ),
        data = test_data
      )
      
      comparison <- anova(
        reduced_model,
        full_model
      )
      
      p_value <- comparison$`Pr(>F)`[2]
      
      anova_results[[length(anova_results) + 1]] <-
        data.frame(
          PC = pc,
          Factor = variable,
          N = nrow(test_data),
          F_statistic = comparison$F[2],
          P_value = p_value,
          stringsAsFactors = FALSE
        )
    }
  }
  
  # MULTIPLE TESTING CORRECTION
  
  anova_results <- do.call(
    rbind,
    anova_results
  )
  
  anova_results$FDR <- p.adjust(
    anova_results$P_value,
    method = "BH"
  )
  
  anova_results$Significance <- vapply(
    anova_results$FDR,
    significance_label,
    character(1)
  )
  
  anova_results <- anova_results[
    order(
      anova_results$Factor,
      anova_results$PC
    ),
  ]
  
  write.table(
    anova_results,
    file.path(
      OUTPUT_DIR,
      "PCA_ANOVA_sex_library_kit.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  print(anova_results)
  
  
  # SAMPLE DISTRIBUTION TABLES
  
  sex_kit_distribution <- table(metadata$Sexe, metadata$kit, useNA = "ifany")
  tp53_kit_distribution <- table(metadata$TP53_status, metadata$kit, useNA = "ifany")
  loc_kit_distribution <- table(metadata$Localisation, metadata$kit, useNA = "ifany")
  
  sex_tp53_distribution <- table(metadata$Sexe, metadata$TP53_status, useNA = "ifany")
  loc_tp53_distribution <- table(metadata$Localisation, metadata$TP53_status, useNA = "ifany")
  loc_sex_distribution <- table(metadata$Localisation, metadata$Sexe, useNA = "ifany")
  
  print(sex_kit_distribution)
  print(tp53_kit_distribution)
  print(loc_kit_distribution)
  print(sex_tp53_distribution)
  print(loc_tp53_distribution)
  print(loc_sex_distribution)
  
  write.table(
    as.data.frame.matrix(sex_kit_distribution),
    file.path(OUTPUT_DIR, "Sex_Kit_distribution.tsv"),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )
  
  
  # PCA PC1 VERSUS PC3
  
  if (ncol(pca$x) < 3) {
    stop("At least three principal components are required.")
  }
  
  pca_pc1_pc3 <- data.frame(
    Sample = rownames(pca$x),
    PC1 = pca$x[, 1],
    PC3 = pca$x[, 3],
    TP53_status = metadata$TP53_status,
    kit = metadata$kit,
    check.names = FALSE
  )
  
  for (variable in c("TP53_status", "kit")) {
    values <- as.character(pca_pc1_pc3[[variable]])
    values[values %in% c("", ".", "NA", "NaN")] <- NA
    pca_pc1_pc3[[variable]] <- factor(values)
  }
  
  
  # PC1 VERSUS PC3 BY TP53 STATUS
  
  pca_pc1_pc3_tp53 <- ggplot(
    pca_pc1_pc3,
    aes(
      x = PC1,
      y = PC3,
      color = TP53_status
    )
  ) +
    geom_point(
      size = 3,
      alpha = 0.85
    ) +
    labs(
      title = "PCA - PC1 vs PC3 according to TP53 status",
      x = paste0("PC1 (", round(explained[1], 2), "%)"),
      y = paste0("PC3 (", round(explained[3], 2), "%)"),
      color = "TP53 status"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )
  
  ggsave(
    file.path(FIG,"groups", "PCA_PC1_PC3_TP53.png"),
    plot = pca_pc1_pc3_tp53,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  
  # PC1 VERSUS PC3 BY LIBRARY KIT
  
  pca_pc1_pc3_kit <- ggplot(
    pca_pc1_pc3,
    aes(
      x = PC1,
      y = PC3,
      color = kit
    )
  ) +
    geom_point(
      size = 3,
      alpha = 0.85
    ) +
    labs(
      title = "PCA - PC1 vs PC3 according to library kit",
      x = paste0("PC1 (", round(explained[1], 2), "%)"),
      y = paste0("PC3 (", round(explained[3], 2), "%)"),
      color = "Library kit"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )
  
  ggsave(
    file.path(FIG, "groups", "PCA_PC1_PC3_Kit.png"),
    plot = pca_pc1_pc3_kit,
    width = 8,
    height = 6,
    dpi = 300
  )
  
  
  # GENES DRIVING SEX ASSOCIATED PCA VARIATION
  
  SEX_COLUMN <- "Sexe"
  N_TOP_LOADING_GENES <- 30
  
  if (!"PC2" %in% colnames(pca$x)) {
    stop("PC2 is not available in the PCA results.")
  }
  
  if (!SEX_COLUMN %in% colnames(metadata)) {
    stop("Sex column not found in metadata.")
  }
  
  # Match metadata to PCA sample order
  
  metadata_index <- match(
    rownames(pca$x),
    metadata[[SAMPLE_ID]]
  )
  
  if (any(is.na(metadata_index))) {
    stop("Some PCA samples could not be matched to metadata.")
  }
  
  sex_values <- as.character(
    metadata[[SEX_COLUMN]][metadata_index]
  )
  
  sex_values[sex_values %in% c("", ".", "NA", "NaN")] <- NA
  
  
  # PC2 SCORES BY SEX
  
  sex_pc2_data <- data.frame(
    Sample = rownames(pca$x),
    PC2 = pca$x[, "PC2"],
    Sexe = factor(sex_values)
  )
  
  sex_pc2_data <- sex_pc2_data[
    complete.cases(sex_pc2_data),
    ,
    drop = FALSE
  ]
  
  sex_pc2_means <- aggregate(
    PC2 ~ Sexe,
    data = sex_pc2_data,
    FUN = mean
  )
  
  sex_pc2_means <- sex_pc2_means[
    order(sex_pc2_means$PC2, decreasing = TRUE),
  ]
  
  print(sex_pc2_means)
  
  write.table(
    sex_pc2_means,
    file.path(OUTPUT_DIR, "PC2_mean_scores_by_sex.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  if (nrow(sex_pc2_means) < 2) {
    stop("At least two sex groups are required.")
  }
  
  higher_pc2_sex <- as.character(sex_pc2_means$Sexe[1])
  lower_pc2_sex <- as.character(
    sex_pc2_means$Sexe[nrow(sex_pc2_means)]
  )
  
  
  # PC2 GENE LOADINGS
  
  pc2_loadings <- data.frame(
    Gene = rownames(pca$rotation),
    Loading = pca$rotation[, "PC2"],
    stringsAsFactors = FALSE
  )
  
  pc2_loadings$Absolute_loading <- abs(
    pc2_loadings$Loading
  )
  
  # Rank genes by absolute loading
  
  pc2_loadings <- pc2_loadings[
    order(
      pc2_loadings$Absolute_loading,
      decreasing = TRUE
    ),
  ]
  
  pc2_loadings$Rank <- seq_len(nrow(pc2_loadings))
  
  top_pc2_genes <- head(
    pc2_loadings,
    min(N_TOP_LOADING_GENES, nrow(pc2_loadings))
  )
  
  top_pc2_genes$Loading_direction <- ifelse(
    top_pc2_genes$Loading > 0,
    "Positive",
    "Negative"
  )
  
  write.table(
    top_pc2_genes,
    file.path(OUTPUT_DIR, "Top_PC2_sex_associated_gene_loadings.tsv"),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
  
  
  # PLOT TOP PC2 LOADINGS
  
  top_pc2_genes$Loading_direction <- factor(
    top_pc2_genes$Loading_direction,
    levels = c("Negative", "Positive")
  )
  
  pc2_loading_plot <- ggplot(
    top_pc2_genes,
    aes(
      x = reorder(Gene, Loading),
      y = Loading,
      fill = Loading_direction
    )
  ) +
    geom_col(width = 0.75) +
    geom_hline(
      yintercept = 0,
      color = "black",
      linewidth = 0.4
    ) +
    coord_flip() +
    scale_fill_manual(
      values = c(
        "Negative" = "#377EB8",
        "Positive" = "#E41A1C"
      )
    ) +
    labs(
      title = "Top genes contributing to PC2",
      subtitle = paste(
        "Higher mean PC2 score:",
        higher_pc2_sex,
        "| Lower mean PC2 score:",
        lower_pc2_sex
      ),
      x = "Gene",
      y = "PC2 loading",
      fill = "Loading direction"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      ),
      plot.subtitle = element_text(
        hjust = 0.5
      ),
      legend.position = "bottom"
    )
  
  ggsave(
    file.path(FIG, "molecular", "Top_PC2_sex_associated_gene_loadings.png"),
    plot = pc2_loading_plot,
    width = 9,
    height = 8,
    dpi = 300
  )
  
  
  message("Descriptive statistics completed.")
}


# COMMAND LINE

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2 || length(args) > 3) {
  stop("Usage: Rscript Desc.r DATA_DIR OUTPUT_DIR [TOP_GENES]")
}

descriptive_stats(
  args[1],
  args[2],
  if (length(args) == 3) as.integer(args[3]) else 100L
)
