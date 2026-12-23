# Read current NanoTel KM functions and policy without running the workflow.
suppressPackageStartupMessages({library(survival);library(jsonlite)})
args <- commandArgs(TRUE)
for (expr in parse(args[1])) {
  if (is.call(expr) && identical(expr[[1]],as.name('<-')) && length(expr)==3L &&
      ((is.call(expr[[3]]) && identical(expr[[3]][[1]],as.name('function'))) ||
       as.character(expr[[2]]) %in% c('BUFFER','KM_MAX_RELATIVE_CI_WIDTH_PCT','KM_REPORT_MESSAGES'))) eval(expr,.GlobalEnv)
}
cases <- read_json(args[2],simplifyVector=FALSE)
output <- lapply(cases,function(case){
  rows <- case$rows
  data <- data.frame(sequence_length=sapply(rows,function(r)if(is.null(r$sequence_length)) NA_real_ else r$sequence_length),
    telomere_length=sapply(rows,function(r)if(is.null(r$telomere_length)) NA_real_ else r$telomere_length),
    telomere_end=sapply(rows,function(r)if(is.null(r$telomere_end)) NA_real_ else r$telomere_end))
  if(!length(rows)) data <- data.frame(sequence_length=numeric(),telomere_length=numeric(),telomere_end=numeric())
  result <- fit_km_result(data)
  events <- as.integer(data$sequence_length-data$telomere_end>=BUFFER)
  curve <- tryCatch({f<-survfit(Surv(data$telomere_length,events)~1,conf.type='log-log',conf.int=.95)
    unclass(f)[c('time','n.risk','n.event','n.censor','surv','lower','upper')]},error=function(e)NULL)
  list(name=case$name,result=result,curve=curve,statistics=make_km_statistics('barcode01',data,result),text=format_km_report(result))
})
write_json(output,args[3],auto_unbox=FALSE,dataframe='rows',na='null',null='null',digits=NA)
