#' @return TRUE for purrr versions with a non-deprecated when().
#' @keywords internal
#' @noRd
.purrr_when_available <- function() {
  utils::packageVersion("purrr") < "1.0.0"
}

#' Create a Grouped Heatmap with tidyHeatmap Compatibility
#'
#' @param data Long-format data frame grouped by the annotation column.
#' @param column Sample identifier column.
#' @param row Feature identifier column.
#' @param value Heatmap value column.
#' @param palette_grouping Annotation colors.
#' @param palette_value Continuous color mapping.
#' @param show_column_names Whether to display sample identifiers.
#'
#' @return A tidyHeatmap input or ComplexHeatmap heatmap object.
#' @keywords internal
#' @noRd
.grouped_heatmap <- function(data, column, row, value,
                             palette_grouping, palette_value,
                             show_column_names = FALSE,
                             ...) {
  if (.purrr_when_available()) {
    return(tidyHeatmap::heatmap(
      data,
      .column = {{ column }},
      .row = {{ row }},
      .value = {{ value }},
      palette_grouping = palette_grouping,
      palette_value = palette_value,
      show_column_names = show_column_names,
      ...
    ))
  }

  group <- dplyr::group_vars(data)
  if (length(group) == 0) {
    cli::cli_abort("The compatibility heatmap requires at least one grouping column")
  }

  data <- dplyr::ungroup(data)
  heatmap_data <- data[!is.na(data[[value]]), , drop = FALSE]
  if (nrow(heatmap_data) == 0) {
    cli::cli_abort("The heatmap data must contain non-missing values")
  }

  heatmap_options <- list(...)
  scale <- heatmap_options$scale %||% "none"
  column_title <- heatmap_options$column_title
  row_title <- heatmap_options$row_title
  size_col <- heatmap_options$column_names_gp$fontsize %||% 10
  size_row <- heatmap_options$row_names_gp$fontsize %||% 8
  angle_col <- heatmap_options$column_names_rot %||% 90

  samples <- unique(heatmap_data[[column]])
  sample_groups <- heatmap_data[
    match(samples, heatmap_data[[column]]), c(column, group), drop = FALSE
  ]
  combined_groups <- interaction(sample_groups[group], drop = TRUE, sep = " / ")
  sample_groups <- sample_groups[order(combined_groups), , drop = FALSE]
  combined_groups <- droplevels(interaction(sample_groups[group], drop = TRUE))
  group_index <- as.integer(combined_groups)

  annotations <- stats::setNames(vector("list", length(group)), group)
  for (index in seq_along(group)) {
    group_name <- group[index]
    group_levels <- unique(sample_groups[[group_name]])
    colors <- palette_grouping[[index]]
    if (is.null(colors) || length(colors) == 0) {
      colors <- grDevices::hcl.colors(length(group_levels), "Dark 3")
    }
    group_colors <- grDevices::colorRampPalette(colors)(length(group_levels))
    group_colors <- stats::setNames(group_colors, group_levels)
    annotation_colors <- group_colors[as.character(combined_groups)]
    annotations[[index]] <- ComplexHeatmap::anno_block(
      gp = grid::gpar(fill = annotation_colors),
      labels = levels(combined_groups),
      labels_gp = grid::gpar(fontsize = 8),
      which = "column"
    )
  }

  features <- unique(heatmap_data[[row]])
  heatmap_matrix <- stats::xtabs(
    stats::reformulate(c(row, column)),
    data = heatmap_data[, c(row, column, value), drop = FALSE]
  )
  heatmap_matrix <- methods::as(heatmap_matrix, "matrix")
  colnames(heatmap_matrix) <- as.character(colnames(heatmap_matrix))
  heatmap_matrix <- heatmap_matrix[
    features, as.character(sample_groups[[column]]), drop = FALSE
  ]
  heatmap_matrix <- matrix(
    as.numeric(heatmap_matrix),
    nrow = nrow(heatmap_matrix),
    ncol = ncol(heatmap_matrix),
    dimnames = dimnames(heatmap_matrix)
  )
  if (scale %in% c("row", "both")) {
    row_centers <- rowMeans(heatmap_matrix, na.rm = TRUE)
    row_scale <- apply(heatmap_matrix, 1, stats::sd, na.rm = TRUE)
    row_scale[row_scale == 0] <- 1
    heatmap_matrix <- sweep(
      sweep(heatmap_matrix, 1, row_centers, `-`), 1, row_scale, `/`
    )
  }
  if (scale %in% c("column", "both")) {
    col_centers <- colMeans(heatmap_matrix, na.rm = TRUE)
    col_scale <- apply(heatmap_matrix, 2, stats::sd, na.rm = TRUE)
    col_scale[col_scale == 0] <- 1
    heatmap_matrix <- sweep(
      sweep(heatmap_matrix, 2, col_centers, `-`), 2, col_scale, `/`
    )
  }

  annotation <- do.call(ComplexHeatmap::columnAnnotation, annotations)
  ComplexHeatmap::Heatmap(
    heatmap_matrix,
    name = value,
    col = palette_value,
    top_annotation = annotation,
    column_split = group_index,
    cluster_column_slices = FALSE,
    column_title = column_title %||% column,
    row_title = row_title %||% row,
    show_column_names = show_column_names,
    column_names_gp = if (show_column_names) {
      grid::gpar(fontsize = size_col)
    } else {
      grid::gpar(fontsize = 0)
    },
    column_names_rot = angle_col,
    row_names_gp = grid::gpar(fontsize = size_row)
  )
}

#' Save a Heatmap to PDF
#'
#' @param heatmap Heatmap object.
#' @param filename Output PDF path.
#' @param width Plot width in inches.
#' @param height Plot height in inches.
#' @keywords internal
#' @noRd
.save_heatmap_pdf <- function(heatmap, filename, width, height) {
  if (inherits(heatmap, "InputHeatmap")) {
    tidyHeatmap::save_pdf(heatmap, filename, width = width, height = height)
    return(invisible(NULL))
  }

  old_device <- grDevices::dev.cur()
  grDevices::pdf(filename, width = width, height = height)
  pdf_device <- grDevices::dev.cur()
  on.exit({
    current_device <- grDevices::dev.cur()
    if (current_device == pdf_device) {
      grDevices::dev.off()
    }
    if (old_device > 1 && grDevices::dev.cur() != old_device) {
      grDevices::dev.set(old_device)
    }
  }, add = TRUE)
  print(heatmap)
  invisible(NULL)
}
