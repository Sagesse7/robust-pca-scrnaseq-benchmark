# Inputs for the PcaGrid diagnostic: the baseline datasets of the 10 clustering-simulation
# replicates (base seeds 13346-13355; background dropout midpoint 0), generated and
# preprocessed as in the benchmark. Genes are filtered as in normalize_log_scale_counts
# (simulation_utils.R): positive variance across all 2,000 cells.
suppressPackageStartupMessages({library(data.table);library(splatter);library(SummarizedExperiment);library(digest)})
if(requireNamespace('RhpcBLASctl',quietly=TRUE))RhpcBLASctl::blas_set_num_threads(1L)
setDTthreads(1L)
script<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
out<-dirname(normalizePath(script))
source(file.path(out,'canonical_sources','simulation_utils.R'))
dir.create(file.path(out,'inputs'),showWarnings=FALSE)
if(file.exists(file.path(out,'task_grid.csv')))stop('Inputs already generated; refusing to overwrite.')
stopifnot(splatter::getParam(splatter::newSplatParams(),'dropout.shape') == -1)
params<-list(CellType=5L,Cell=2000L,Gene=2000L,de_prob=.08)
seeds<-13346:13355
manifest<-list();tasks<-list();condition<-'background_mid0'
for(seed in seeds){
  cat('Generating base seed',seed,'\n');flush.console()
  sce<-simulate_clean_splatter_base(params,seed=seed,de_fac_loc=.1)
  labels<-to_int_labels(colData(sce)$Group)
  set.seed(background_dropout_seed(seed))
  background<-as.matrix(assay(apply_splatter_dropout(sce,midpoint=0),'counts'))
  lib<-colSums(background);lib[lib==0]<-1
  logged<-t(log1p(t(1e6*t(background)/lib)))
  genes<-which(apply(logged,2,function(z)isTRUE(is.finite(var(z)))&&var(z)>0))
  X<-scale(logged[,genes,drop=FALSE])
  Xb<-normalize_log_scale_counts(background)
  stopifnot(identical(dim(X),dim(Xb)),identical(as.vector(X),as.vector(Xb)),all(is.finite(X)),nrow(X)==2000L)
  obj<-list(seed=seed,counts=list(background_mid0=background),labels=labels,
            analysis_genes=genes,analysis_gene_names=rownames(background)[genes],params=params,
            background_seed=background_dropout_seed(seed),dropout_mid=0,dropout_shape=-1,
            filtering_rule='benchmark_normalize_log_scale_counts_all_cells')
  saveRDS(obj,file.path(out,'inputs',paste0('seed_',seed,'.rds')),compress='gzip')
  manifest[[length(manifest)+1L]]<-data.table(BaseSeed=seed,Condition=condition,
    Cells=nrow(X),GeneratedGenes=2000L,AnalysisGenes=ncol(X),CountZeroFraction=mean(background==0),
    InputHash=digest(X,algo='sha256'),LabelsHash=digest(labels,algo='sha256'),
    CountsHash=digest(background,algo='sha256'),GeneIndicesHash=digest(genes,algo='sha256'))
  tasks[[length(tasks)+1L]]<-data.table(TaskIndex=length(tasks)+1L,BaseSeed=seed,Condition=condition,
    InputFile=file.path('inputs',paste0('seed_',seed,'.rds')),
    OutputDir=file.path('tasks',paste0('seed_',seed,'_',condition)))
}
fwrite(rbindlist(manifest),file.path(out,'input_manifest.csv'))
fwrite(rbindlist(tasks),file.path(out,'task_grid.csv'))
writeLines(capture.output(sessionInfo()),file.path(out,'generation_sessionInfo.txt'))
cat('Generated',length(seeds),'bases and',length(tasks),'background_mid0 tasks.\n')
