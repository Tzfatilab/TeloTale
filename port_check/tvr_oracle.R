# Read-only oracle: evaluate the current R functions, not CLI startup or workers.
suppressPackageStartupMessages({library(Biostrings);library(IRanges);library(stringr);library(testit);library(jsonlite);library(tibble);library(dplyr)})
args <- commandArgs(TRUE)
for (expr in parse(args[1])) {
  if (is.call(expr) && identical(expr[[1]],as.name('<-')) && length(expr)==3L &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]],as.name('function'))) eval(expr,.GlobalEnv)
}
cases <- jsonlite::read_json(args[2],simplifyVector=FALSE)
global_subseq_length <- 100L
completed <- 0L
output <- lapply(cases,function(case){
  completed <<- completed+1L
  if(completed %% 10L == 0L) {cat('R reference:',completed,'/',length(cases),'cases\n');flush.console()}
  global_max_mismatch <<- as.integer(case$mismatch)
  global_tsq_pattern <<- case$tsq
  variants <- unlist(case$variants)
  variants <- if (!length(variants)) NULL else if (length(variants)>1L) as.list(variants) else variants
  seq <- DNAString(case$sequence)
  read <- DNAStringSet(seq);names(read) <- case$name
  tryCatch({
    row <- analyze_read(read,1L,case$canonical,case$density,tempdir(),variants,summary_only=TRUE)
    modes <- list(exact=NULL,mismatch=NULL)
    if(!is.null(variants)) modes$tvr_inclusive <- variants
    if(!is.null(variants) && global_tsq_pattern %in% unlist(variants)) {
      modes$tsq_inclusive <- global_tsq_pattern
      ordinary <- setdiff(unlist(variants),global_tsq_pattern)
      if(length(ordinary)) modes$tvr_only <- if(length(ordinary)>1L) as.list(ordinary) else ordinary
    }
    details <- lapply(names(modes),function(method){
      # Independent calls union canonical hits even with mismatches off.
      analysis <- analyze_subtelos(dna_seq=seq,sub_length=100L,patterns=case$canonical,min_density=case$density,
        with_mismatch=method!='exact' && global_max_mismatch>0,tvr_patterns=modes[[method]])
      windows <- analysis[[1]]
      list(method=method,windows=lapply(seq_len(nrow(windows)),function(i)
        unname(as.list(windows[i,c('start_index','end_index','density')]))),hits=analysis[[2]]$motif_matches)
    })
    list(name=case$name,row=row,details=details)
  },error=function(e)list(name=case$name,error=conditionMessage(e)))
})
jsonlite::write_json(output,args[3],auto_unbox=TRUE,dataframe='rows',na='null',null='null',digits=NA)
cat('R oracle generated',length(output),'cases\n')
