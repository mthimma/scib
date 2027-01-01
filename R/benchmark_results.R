process_project <- function(project_path) {
  files <- list.files(
    file.path(project_path, "nbatch_3"),
    pattern = "_LogNormalize\\.csv$",
    full.names = TRUE
  )

  if (!length(files)) return(NULL)

  lapply(files, function(f) {
    x <- utils::read.csv(f, skip = 1, check.names = FALSE)
    names(x) <- c("metric", "value")
    tool <- sub("_LogNormalize\\.csv$", "", basename(f))
    x$metric <- paste0(tool, "_", x$metric)
    x
  }) |>
    dplyr::bind_rows() |>
    tidyr::pivot_wider(names_from = metric, values_from = value) |>
    dplyr::mutate(Project = basename(project_path), .before = 1)
}


#' Write benchmark results
#' @param root Dataset directory.
#' @param output_dir Output directory.
#' @export
write_results <- function(root, output_dir = root) {

  if (!dir.exists(root))
    stop("Directory does not exist: ", root)

  dirs <- list.dirs(root, recursive = FALSE)

  dirs <- dirs[!grepl(
    "HumanLiverHepatocyte|MouseEmbryonicDevelopment_BCells",
    basename(dirs)
  )]

  res <- dplyr::bind_rows(lapply(dirs, process_project))

  if (!nrow(res))
    stop("No benchmark CSV files found")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  writexl::write_xlsx(
    res,
    file.path(output_dir, "BenchmarkedDatasetswithMetrics.xlsx")
  )

  invisible(res)
}


make_heatmap <- function(obj, V, project_levels,
                         offset = 0.001, reverse = FALSE) {

  x <- dplyr::filter(obj, metric == V)

  lev <- x |>
    dplyr::mutate(
      rank_value = value - ifelse(tool == "Unintegrated", offset, 0)
    ) |>
    dplyr::group_by(tool) |>
    dplyr::summarise(m = mean(rank_value), .groups = "drop") |>
    dplyr::arrange(m) |>
    dplyr::pull(tool)

  x$tool <- factor(x$tool, levels = if (reverse) rev(lev) else lev)
  x$Project <- factor(x$Project, levels = project_levels)

  ggplot2::ggplot(
    x, ggplot2::aes(Project, tool, fill = value, label = round(value, 2))
  ) +
    ggplot2::geom_tile() +
    ggplot2::geom_text() +
    ggplot2::scale_fill_viridis_c(
      begin = 0.5, end = 1,
      direction = if (reverse) -1 else 1
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = NULL, title = V) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 18, hjust = 0.5, face = "bold"),
      axis.text = ggplot2::element_text(size = 15)
    )
}


#' Summarise and plot benchmark results
#' @param root Dataset directory.
#' @param output_dir Directory for summary files and plots.
#' @export
summarise_results <- function(root, output_dir = root) {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Long format
  res <- write_results(root, output_dir) |>
    dplyr::select(
      -dplyr::contains("lisi_median"),
      -dplyr::contains("_n_batch")
    ) |>
    tidyr::pivot_longer(-Project) |>
    dplyr::mutate(
      name = sub("lisi_mean", "lisi", name),
      name = sub("time_minutes", "minutes_time", name)
    ) |>
    tidyr::extract(
      name, c("tool", "metric", "purpose"),
      "^(.*)_([^_]+)_([^_]+)$"
    )

  # Dataset names
  dmap <- c(
    D1 = "GepLiver_NAFLD",
    D2 = "GepLiver",
    D3 = "MouseEmbryonicDevelopment_Cardiomyocytes",
    D4 = "MouseEmbryonicDevelopment_Intestines",
    D5 = "LungAdenoCarcinoma_NormalLung",
    D6 = "LungAdenoCarcinoma_NormalLymphNode",
    D7 = "LungAdenoCarcinoma_TumourLung",
    D8 = "TS_Blood"
  )

  mapped <- names(dmap)[match(res$Project, dmap)]
  res$Project <- ifelse(is.na(mapped), res$Project, mapped)

  metrics <- list(
    celltype = c("ari", "asw", "nmi", "1 - lisi"),
    batch = c("1 - ari", "1 - asw", "1 - nmi", "lisi", "kbet"),
    time = "minutes"
  )

  heatmaps <- list()
  averages <- list()

  # Celltype, batch and time metrics
  for (type in names(metrics)) {

    x <- dplyr::filter(res, purpose == type)

    swap <- switch(
      type,
      celltype = "lisi",
      batch = c("ari", "asw", "nmi"),
      time = character()
    )

    x <- x |>
      dplyr::mutate(
        value = ifelse(metric %in% swap, 1 - value, value),
        metric = ifelse(metric %in% swap, paste0("1 - ", metric), metric)
      ) |>
      dplyr::select(-purpose)

    if (type == "batch") x$value <- pmin(x$value, 1)
    if (type == "time") x$value <- round(x$value, 1)

    # Unintegrated ranking
    ranking <- x |>
      dplyr::filter(tool == "Unintegrated") |>
      dplyr::select(-tool) |>
      tidyr::pivot_wider(names_from = metric, values_from = value) |>
      dplyr::mutate(
        average = rowMeans(dplyr::across(-Project), na.rm = TRUE)
      )

    ranking <- if (type == "time") {
      dplyr::arrange(ranking, dplyr::desc(average))
    } else {
      dplyr::arrange(ranking, average)
    }

    prefix <- switch(
      type, celltype = "CellType", batch = "batch", time = "time"
    )

    readr::write_csv(
      ranking,
      file.path(output_dir, paste0(prefix, "Metrics_unintegrated.csv"))
    )

    # Heatmaps
    project_levels <- unique(c(ranking$Project, x$Project))

    heatmaps[[type]] <- patchwork::wrap_plots(
      lapply(metrics[[type]], function(m) {
        make_heatmap(x, m, project_levels, reverse = type == "time")
      }),
      ncol = 2
    )

    # Aggregate across datasets
    a <- x |>
      dplyr::filter(tool != "Unintegrated") |>
      dplyr::group_by(tool, metric) |>
      dplyr::summarise(avg = mean(value), .groups = "drop")

    if (type != "time") {
      overall <- a |>
        dplyr::group_by(tool) |>
        dplyr::summarise(
          metric = paste("overall", type),
          avg = mean(avg),
          .groups = "drop"
        )

      a <- dplyr::bind_rows(a, overall)
    }

    averages[[type]] <- dplyr::mutate(a, type = type)
  }

  # Combined metrics
  combined <- dplyr::bind_rows(averages) |>
    dplyr::mutate(type = factor(type, levels = names(metrics))) |>
    dplyr::arrange(tool, type, metric)

  wide <- combined |>
    dplyr::select(-type) |>
    tidyr::pivot_wider(
      id_cols = tool, names_from = metric, values_from = avg
    )

  # Scatterplots
  scatter <- function(x, y, title) {

    if (!all(c(x, y) %in% names(wide))) return(NULL)

    ggplot2::ggplot(
      wide, ggplot2::aes(x = .data[[x]], y = .data[[y]], color = tool)
    ) +
      ggplot2::geom_point() +
      ggrepel::geom_text_repel(
        ggplot2::aes(label = tool),
        size = 5, force = 20, max.overlaps = 100
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(legend.position = "none") +
      ggplot2::labs(
        x = "Bioconservation", y = "Batch Correction", title = title
      )
  }

  scatterplots <- Filter(Negate(is.null), list(
    scatter("ari", "1 - ari", "ARI"),
    scatter("asw", "1 - asw", "ASW"),
    scatter("nmi", "1 - nmi", "NMI"),
    scatter("1 - lisi", "lisi", "LISI")
  ))

  overall <- scatter("overall celltype", "overall batch", "Overall")

  # Tool ranking
  tool_order <- combined |>
    dplyr::filter(metric %in% c("overall celltype", "overall batch")) |>
    dplyr::group_by(tool) |>
    dplyr::summarise(score = sum(avg), .groups = "drop") |>
    dplyr::arrange(dplyr::desc(score)) |>
    dplyr::pull(tool)

  tool_order <- unique(c(tool_order, combined$tool))

  # Dotplots
  colours <- list(
    celltype = c("#fff5f0", "#fb6a4a", "#a50f15"),
    batch = c("#fcfbfd", "#807dba", "#3f007d"),
    time = c("#ffeda0", "#feb24c", "#f03b20")
  )

  dots <- lapply(names(metrics), function(t) {

    x <- dplyr::filter(combined, type == t)
    lev <- c(metrics[[t]], if (t != "time") paste("overall", t))

    ggplot2::ggplot(
      x, ggplot2::aes(
        x = factor(metric, levels = lev),
        y = factor(tool, levels = rev(tool_order)),
        fill = avg, size = avg
      )
    ) +
      ggplot2::geom_point(shape = 21, color = "black") +
      ggplot2::scale_fill_gradientn(colours = colours[[t]]) +
      ggplot2::labs(title = paste(t, "Metrics"), x = "", y = "") +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, vjust = 1, hjust = 1)
      )
  })

  names(dots) <- names(metrics)

  # Save plots
  for (t in names(heatmaps)) {
    ggplot2::ggsave(
      file.path(output_dir, paste0(t, "_heatmap.png")),
      plot = heatmaps[[t]], width = 12, height = 12
    )
  }

  if (length(scatterplots)) {
    ggplot2::ggsave(
      file.path(output_dir, "scatterplot_metrics.png"),
      plot = patchwork::wrap_plots(scatterplots),
      width = 13, height = 12
    )
  }

  invisible(list(
    results = combined,
    heatmaps = heatmaps,
    scatterplots = scatterplots,
    overall = overall,
    dotplots = dots
  ))
}
