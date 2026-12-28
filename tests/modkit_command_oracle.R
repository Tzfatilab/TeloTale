# Capture the current R modkit invocation without requiring the binary.
suppressPackageStartupMessages(library(jsonlite))
args<-commandArgs(TRUE)
for(path in c('functions/utils.R','functions/mapping_functions.R')){
 for(expr in parse(file.path(args[1],path))){
  if(is.call(expr)&&identical(expr[[1]],as.name('<-'))&&length(expr)==3L&&is.call(expr[[3]])&&identical(expr[[3]][[1]],as.name('function')))eval(expr,.GlobalEnv)
 }
}
bam_has_modified_base_tags<-function(...)TRUE
run_system_command<-function(command,description,timeout_seconds=NULL){captured<<-list(command=command,timeout=timeout_seconds)}
cases<-read_json(args[2],simplifyVector=FALSE)
output<-lapply(cases,function(case){
 run_modkit_pileup(case$bam,case$bed,case$c,case$g,case$m,case$timeout)
 captured
})
write_json(output,args[3],auto_unbox=TRUE,digits=NA)
