#' Generate scIB benchmarking commands
#'
#' @param datasets Dataset filenames relative to datasets_path.
#' @param datasets_path Input dataset directory.
#' @param results_path Output results directory.
#' @param script_path Path to run_integration.R.
#' @param command_file Output shell script filename.
#' @param tools Integration methods.
#' @param batches Number of batches.
#' @param norm_methods Normalisation methods.
#' @return Data frame containing parameters and commands.
#' @export
generate_commands <- function(
    datasets,
    datasets_path,
    results_path,
    script_path,
    command_file = "run_benchmark.sh",
    tools = c("BBKNN", "CCA", "CONOS", "FastMNN",
              "Harmony", "LIGER", "RPCA", "SCANORAMA",
              "SCMC", "scVI", "Unintegrated"),
    batches = c(3, 5, 10),
    norm_methods = c("LogNormalize", "SCT")
) {

  parameters <- expand.grid(
    itool = tools,
    dataset = datasets,
    batch_name = paste0("nbatch_", batches),
    norm_method = norm_methods,
    stringsAsFactors = FALSE
  )

  parameters$data_file <- file.path(
    datasets_path, parameters$dataset
  )

  parameters$id <- tools::file_path_sans_ext(
    basename(parameters$data_file)
  )

  out_dir <- file.path(
    results_path,
    dirname(parameters$dataset),
    parameters$batch_name
  )

  for (d in unique(out_dir))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)

  parameters$out_fn <- file.path(
    out_dir,
    paste0(parameters$itool, "_",
           parameters$norm_method, "_testing.csv")
  )

  parameters$log_fn <- sub(
    "\\.csv$", ".log", parameters$out_fn
  )

  parameters$cmd <- with(parameters, paste(
    "Rscript", shQuote(script_path),
    shQuote(data_file),
    shQuote(batch_name),
    shQuote(norm_method),
    shQuote(itool),
    shQuote(out_fn),
    ">", shQuote(log_fn), "2>&1"
  ))

  dir.create(dirname(command_file),
             recursive = TRUE, showWarnings = FALSE)

  writeLines(
    c("#!/bin/bash", parameters$cmd),
    command_file
  )

  invisible(parameters)
}
