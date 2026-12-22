read_h2_cts_results <- function(traits = NULL, result_dir = NULL, exclude_cells = NULL) {
  all_results <- lapply(traits, function(trait) {
    file_path <- file.path(result_dir, paste0(trait, ".cell_type_results.txt"))
    if (!file.exists(file_path)) {
      warning(sprintf("File for trait '%s' not found: %s", trait, file_path))
      return(NULL)
    }

    df <- tryCatch(read.table(file_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE),
      error = function(e) {
        warning(sprintf("Failed to read file for trait '%s': %s", trait, file_path))
        return(NULL)
      }
    )
    if (is.null(df) || nrow(df) == 0) {
      warning(sprintf("No data in file for trait '%s': %s", trait, file_path))
      return(NULL)
    }
    df$trait <- trait
    df
  })
  all_results <- Filter(Negate(is.null), all_results)
  if (length(all_results) == 0) {
    return(data.frame())
  }
  combined <- bind_rows(all_results)
  if (!is.null(exclude_cells)) {
    combined <- combined %>% filter(!Name %in% exclude_cells)
  }

  combined <- combined %>%
    group_by(trait) %>%
    mutate(
      log_p = -log10(Coefficient_P_value),
      Coefficient_z = Coefficient / Coefficient_std_error,
      FDR_BH = p.adjust(Coefficient_P_value, method = "BH")
    ) %>%
    ungroup()
  as.data.frame(combined)
}

get_distinct_colors <- function(n) {
  okabe_ito <- c(
    "#E69F00", "#56B4E9", "#009E73", "#F0E442",
    "#0072B2", "#D55E00", "#CC79A7", "#000000"
  )
  if (n <= length(okabe_ito)) {
    return(okabe_ito[1:n])
  } else {
    return(viridis::viridis(n))
  }
}

plot_ldsc_pheatmap <- function(dat = NULL, plot_value = "log_p",
                               display_sig = TRUE, fdr_threshold = 0.05,
                               anno_df = NULL, maxSig = NULL,
                               keep_sig_row = FALSE, keep_sig_col = FALSE,
                               labels_col = NULL,
                               ...) {
  mat <- reshape2::acast(dat, Name ~ trait, value.var = plot_value)
  if (is.null(maxSig)) {
    maxSig <- quantile(mat, probs = 0.995)
  }
  if (plot_value == "log_p") {
    mat[mat >= maxSig] <- maxSig
  }

  signif_mat <- reshape2::acast(dat, Name ~ trait, value.var = "FDR_BH")
  signif_labels <- matrix("",
    nrow = nrow(signif_mat), ncol = ncol(signif_mat),
    dimnames = dimnames(signif_mat)
  )

  signif_labels[signif_mat < fdr_threshold] <- "*"
  signif_labels[signif_mat < 0.005] <- "**"
  signif_labels[signif_mat < 0.0005] <- "***"

  if (keep_sig_row) {
    row_keep <- rowSums(signif_mat < fdr_threshold) > 0
    mat <- mat[row_keep, ]
    signif_labels <- signif_labels[row_keep, ]
  }
  if (keep_sig_col) {
    col_keep <- colSums(signif_mat < fdr_threshold) > 0
    mat <- mat[, col_keep]
    signif_labels <- signif_labels[, col_keep]
    if (!is.null(labels_col)) {
      labels_col <- labels_col[col_keep]
    }
  }
  if (!is.null(anno_df)) {
    anno_group <- anno_df[, "type", drop = FALSE]
    group_levels <- levels(anno_group$type)
    pal <- get_distinct_colors(length(group_levels))
    group_colors <- setNames(pal, group_levels)
    anno_colors <- list(type = group_colors)
  } else {
    anno_group <- NULL
    anno_colors <- NULL
  }
  if (plot_value == "log_p") {
    myColor <- colorRampPalette(brewer.pal(9, "Blues"))(100)
    myBreaks <- NULL
  } else {
    paletteLength <- 100
    myColor <- colorRampPalette(rev(brewer.pal(n = 7, name = "RdBu")))(paletteLength)
    myBreaks <- c(
      seq(min(mat), 0, length.out = ceiling(paletteLength / 2) + 1),
      seq(max(mat) / paletteLength, max(mat), length.out = floor(paletteLength / 2))
    )
  }
  if (display_sig) {
    pheatmap::pheatmap(
      mat,
      color = myColor,
      annotation_col = anno_group,
      annotation_colors = anno_colors,
      display_numbers = signif_labels,
      number_color = "black",
      border_color = NA,
      fontsize = 9,
      breaks = myBreaks,
      labels_col = labels_col,
      ...
    )
  } else {
    pheatmap::pheatmap(
      mat,
      color = myColor,
      annotation_col = anno_group,
      annotation_colors = anno_colors,
      number_color = "black",
      border_color = NA,
      fontsize = 9,
      breaks = myBreaks,
      labels_col = labels_col,
      ...
    )
  }
}

# modified from <https://github.com/linnarsson-lab/fetal_brain_multiomics/blob/main/notebooks/Figure_5.ipynb>
plot_magma_Manhattan <- function(fname = NULL,
                                 label_top_n = 10, label_selected = NULL,
                                 plot_title = NULL) {
  # cumulative chromosome starts (GRCh38 lengths)
  chrom_starts <- c(
    "1" = 0, "2" = 248956422, "3" = 491149951, "4" = 689445510, "5" = 879660065,
    "6" = 1061198324, "7" = 1232004303, "8" = 1391350276, "9" = 1536488912, "10" = 1674883629,
    "11" = 1808681051, "12" = 1943767673, "13" = 2077042982, "14" = 2191407310, "15" = 2298451028,
    "16" = 2400442217, "17" = 2490780562, "18" = 2574038003, "19" = 2654411288, "20" = 2713028904,
    "21" = 2777473071, "22" = 2824183054
  )

  MAGMA <- data.table::fread(fname) |>
    as.data.frame()

  MAGMA <- MAGMA |>
    mutate(
      chrom_offset = chrom_starts[CHR],
      pos = chrom_offset + START,
      odd_chr = CHR %% 2 == 1,
      BH = p.adjust(P, method = "BH"),
      sig = BH < 0.05,
    )

  s <- .8
  alpha_cutoff <- mean(c(
    max(MAGMA$P[MAGMA$BH < 0.05], na.rm = TRUE),
    min(MAGMA$P[MAGMA$BH >= 0.05], na.rm = TRUE)
  ))
  threshold <- -log10(alpha_cutoff)

  chrom_lengths <- diff(c(chrom_starts, 2824183054))
  chr_pos_df <- tibble(
    CHR = names(chrom_starts),
    start = chrom_starts,
    mid = chrom_starts + chrom_lengths / 2
  ) |>
    filter(CHR %in% as.character(c(1, 2, 4, 6, 8, 10, 12, 14, 18, 22)))

  label_df <- MAGMA |>
    filter(sig) |>
    arrange(BH)

  if (is.null(label_selected)) {
    if (!is.null(label_top_n)) {
      if (nrow(label_df) > label_top_n) {
        label_df <- label_df |>
          slice_head(n = label_top_n)
      }
    }
  } else {
    if (is.data.frame(label_selected)) {
      label_df <- label_selected |>
        left_join(label_df, by = "GENE") |>
        filter(!is.na(CHR)) |>
        mutate(GENE = GENE_NEW)
    } else {
      label_df <- MAGMA |>
        filter(GENE %in% label_selected)
    }
  }

  p <- ggplot(MAGMA, aes(x = pos, y = -log10(P))) +
    geom_point(data = filter(MAGMA, !sig & odd_chr), color = "#8099bf", alpha = 0.5, size = s) +
    geom_point(data = filter(MAGMA, !sig & !odd_chr), color = "#c7bd80", alpha = 0.5, size = s) +
    geom_point(data = filter(MAGMA, sig), color = "#fe5005", alpha = 1, size = s) +
    geom_hline(yintercept = threshold, color = "red", linewidth = 0.3) +
    geom_text_repel(
      data = label_df, aes(label = GENE), max.overlaps = Inf,
      segment.color = "grey50", min.segment.length = 0
    ) +
    scale_x_continuous(breaks = chr_pos_df$mid, labels = chr_pos_df$CHR) +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(size = 8),
      plot.title = element_text(size = 10)
    ) +
    labs(x = "Chromosome", y = expression(-log[10](italic(P))), title = plot_title)
  df <- MAGMA |>
    filter(sig) |>
    arrange(BH, NSNPS) |>
    dplyr::select(GENE, CHR, START, STOP, NSNPS, NPARAM, N, ZSTAT, P, BH)
  return(list(p = p, df = df))
}
