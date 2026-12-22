#!/usr/bin/env Rscript
# Draw NanoTel's two analysis figures for the Python port of NanoTel.R.
# The plotting functions are taken from NanoTel.R itself (not copied), so the
# figures are the ones NanoTel.R would save for the same reads.
# Usage: Rscript --vanilla render_nanotel_plots.R PLOT_INPUT_CSV SAVE_PATH BARCODE
#        MAX_EDGE_DISTANCE MAX_MISMATCH
# PLOT_INPUT_CSV: density/start-filtered reads sorted by read length (longest
# first), with the running-median columns, as NanoTel.R's df_for_plot.
# Outputs: SAVE_PATH/report_details/BARCODE_telomere_{plot,histogram}.plotly.json
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Expected plot input, save path, barcode, max edge distance, mismatch")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1]])
script_file <- gsub("~+~", " ", script_file, fixed = TRUE)
data_dir <- dirname(normalizePath(script_file))
suppressPackageStartupMessages({ library(dplyr); library(plotly) })

source(file.path(data_dir, "nanotel_histogram.R"))
wanted <- c("BUFFER", "make_analysis_plot_data", "make_telomere_line_plot", "save_analysis_plot")
for (expression in parse(file.path(data_dir, "NanoTel.R"), keep.source = FALSE)) {
  if (is.call(expression) && identical(expression[[1]], as.name("<-")) &&
      is.name(expression[[2]]) && as.character(expression[[2]]) %in% wanted) {
    eval(expression, globalenv())
  }
}
missing <- wanted[!vapply(wanted, exists, logical(1))]
if (length(missing)) stop("NanoTel.R no longer defines: ", paste(missing, collapse = ", "))

save_path <- args[[2]]
barcode_name <- args[[3]]
max_edge_distance <- as.numeric(args[[4]])
global_max_mismatch <- as.integer(args[[5]])
suffix <- if (global_max_mismatch == 0L) "" else "_mismatch"
analysis_columns <- c(density = paste0("telo_density", suffix), start = paste0("Telomere_start", suffix),
                      end = paste0("Telomere_end", suffix), length = paste0("Telomere_length", suffix))
classes <- c(sequence_ID = "character", sequence_length = "integer", TelLenMM_RunningMed = "numeric",
             SeqLen_minus_RunMed = "numeric")
classes[[analysis_columns[["length"]]]] <- "integer"
classes[[analysis_columns[["end"]]]] <- "integer"
df_for_plot <- utils::read.csv(args[[1]], colClasses = classes, check.names = FALSE,
                               stringsAsFactors = FALSE, na.strings = "NA")
df_filtered <- df_for_plot[df_for_plot$SeqLen_minus_RunMed > max_edge_distance, , drop = FALSE]

line_data <- make_analysis_plot_data(df_for_plot, analysis_columns, max_edge_distance, FALSE)
histogram_data <- make_telomere_histogram_data(
  make_analysis_plot_data(df_filtered, analysis_columns, max_edge_distance, FALSE))
save_analysis_plot(make_telomere_line_plot(line_data, barcode_name, global_max_mismatch),
                   file.path(save_path, paste0(barcode_name, "_telomere_plot")))
save_analysis_plot(make_telomere_histogram_plot(histogram_data, barcode_name, global_max_mismatch,
                                                include_km = FALSE),
                   file.path(save_path, paste0(barcode_name, "_telomere_histogram")))
