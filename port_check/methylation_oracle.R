# Independent oracle: run current R functions, without CLI startup or workers.
suppressPackageStartupMessages({library(dplyr);library(readr);library(stringr);library(jsonlite)})
args <- commandArgs(TRUE)
for(path in c('functions/utils.R','functions/methylation_functions.R','batch_methylation_prep.R')) {
 for(expr in parse(file.path(args[1],path))) {
  if(is.call(expr)&&identical(expr[[1]],as.name('<-'))&&length(expr)==3L&&is.call(expr[[3]])&&identical(expr[[3]][[1]],as.name('function')))eval(expr,.GlobalEnv)
 }
}
`%||%` <- function(x,y) if(is.null(x))y else x
cases <- read_json(args[2],simplifyVector=FALSE)
results <- lapply(cases,function(case){
 tryCatch({
  mapping <- if(is.null(case$barcode_mapping))NULL else bind_rows(case$barcode_mapping)
  info <- find_pileup_bed_files(case$directory,mapping)
  if(!nrow(info))stop('No pileup BED files')
  samples <- process_all_bed_files(info)
  rows <- standardize_methylation_data(samples)
  filtered <- filter_telomeric_regions(rows,case$head_max_pos,case$tail_min_pos,case$reference_length)
  summary <- if(nrow(filtered))create_methylation_summary(filtered,tempfile(fileext='.csv')) else data.frame()
  interactive <- if(nrow(filtered))prepare_interactive_data(filtered,tempfile(fileext='.rds')) else data.frame()
  list(name=case$name,standardized=rows,filtered=filtered,summary=summary,interactive=interactive,processed_files=length(samples))
 },error=function(e)list(name=case$name,error=conditionMessage(e)))
})
write_json(results,args[3],auto_unbox=TRUE,dataframe='rows',na='null',null='null',digits=NA)
