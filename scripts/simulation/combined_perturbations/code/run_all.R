# Run the clustering and stability simulations with the combined perturbations.
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
script <- gsub("~+~", " ", script, fixed=TRUE)
release <- dirname(normalizePath(script))
bundle <- dirname(release)
source(file.path(release, "R", "dimensionality_reduction_methods.R"))
source(file.path(release, "R", "simulation_utils.R"))
source(file.path(release, "R", "combined_conditions.R"))
cli <- parse_cli()
param_file <- if(is.null(cli[["param-file"]])) file.path(bundle, "parameters", "sim_params_combined.xlsx") else normalizePath(cli[["param-file"]])
cli <- apply_run_defaults(cli, param_file)
params <- read_parameter_grid(param_file, cli)
phase <- if(is.null(cli$phase)) "both" else match.arg(cli$phase,c("both","clustering","subspace"))
ids <- if(!is.null(cli[["param-ids"]])) cli_numeric_csv(cli[["param-ids"]],numeric()) else params$ParamID
if(any(!ids %in% params$ParamID))stop("Unknown --param-ids.")
# Always provide the shared background reference for the requested comparisons.
ref <- which(params$Role=="reference")
if(length(ref)!=1L)stop("Exactly one reference row is required.")
tasks <- sort(unique(c(ref, match(ids,params$ParamID))))
out <- if(is.null(cli[["output-root"]])) file.path(bundle,"results",paste0("run_",format(Sys.time(),"%Y%m%d_%H%M%S"))) else cli[["output-root"]]
nonempty_output_guard(out)
out <- normalizePath(out)
fwrite(params,file.path(out,"effective_parameter_grid.csv"))
writeLines(c(paste("Phase:",phase),paste("Selected ParamIDs:",paste(params$ParamID[tasks],collapse=",")),
             capture.output(str(cli))),file.path(out,"effective_settings.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
pass <- cli[intersect(names(cli),c("repeats","base-seed","kpc","methods","alphas","de-fac-loc",
 "background-dropout-mid","clustering-seed-mode","gmm-itmax","repeat-ids"))]
common <- c(paste0("--param-file=",param_file),vapply(names(pass),function(k)paste0("--",k,"=",pass[[k]]),character(1)))
run <- function(file,args) {
 cat("\nRUN ",basename(file)," ",paste(args[grepl("task-index|mode=",args)],collapse=" "),"\n",sep="");flush.console()
 status <- system2(file.path(R.home("bin"),"Rscript"),args=shQuote(c(file,args)))
 if(!identical(status,0L))stop("Subprocess failed: ",file," (",status,")")
}
check_failures <- function(dir) {
 f <- list.files(dir,pattern="_runtime_failure[.]csv$",recursive=TRUE,full.names=TRUE)
 for(p in f) {z<-fread(p);if("success"%in%names(z)&&any(!z$success))stop("Method/evaluation failures recorded: ",p)}
}
if(phase %in% c("both","clustering")){
 for(i in tasks)run(file.path(release,"scripts/simulation1/run_simulation1.R"),c(common,paste0("--task-index=",i),
   paste0("--output-dir=",file.path(out,"formal/simulation1",sprintf("task_%02d",i)))))
 run(file.path(release,"scripts/simulation1/aggregate_simulation1.R"),
   c(paste0("--input-root=",file.path(out,"formal/simulation1")),
     paste0("--output-dir=",file.path(out,"clustering"))))
 check_failures(file.path(out,"formal/simulation1"))
}
if(phase %in% c("both","subspace")){
 run(file.path(release,"scripts/simulation2/run_simulation2.R"),
   c(common,"--mode=clean-reference",paste0("--task-index=",ref),
     paste0("--output-dir=",file.path(out,"formal/simulation2_reference","task_01"))))
 for(i in setdiff(tasks,ref))run(file.path(release,"scripts/simulation2/run_simulation2.R"),
   c(common,"--mode=perturbed",paste0("--task-index=",i),
     paste0("--output-dir=",file.path(out,"formal/simulation2_perturbed",sprintf("task_%02d",i)))))
 run(file.path(release,"scripts/simulation2/aggregate_simulation2.R"),
   c(paste0("--clean-root=",file.path(out,"formal/simulation2_reference")),
     paste0("--perturbed-root=",file.path(out,"formal/simulation2_perturbed")),
     paste0("--output-dir=",file.path(out,"subspace"))))
 check_failures(file.path(out,"formal/simulation2_reference"))
 check_failures(file.path(out,"formal/simulation2_perturbed"))
}
writeLines("Selected workflows completed.",file.path(out,"COMPLETE.txt"))
cat("\nCompleted output: ",out,"\n",sep="")

