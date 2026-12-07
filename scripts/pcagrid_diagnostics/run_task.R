suppressPackageStartupMessages({library(data.table);library(mclust);library(rrcov);library(digest)})
Sys.setenv(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
if(requireNamespace('RhpcBLASctl',quietly=TRUE)){
  RhpcBLASctl::blas_set_num_threads(1L);RhpcBLASctl::omp_set_num_threads(1L)
}
setDTthreads(1L)
script<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
root<-dirname(normalizePath(script))
args<-commandArgs(TRUE);task_index<-as.integer(sub('^--task-index=','',args[grepl('^--task-index=',args)]))
grid<-fread(file.path(root,'task_grid.csv'))
stopifnot(length(task_index)==1L,task_index %in% grid$TaskIndex)
task<-grid[TaskIndex==task_index]
out<-file.path(root,task$OutputDir);dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(out,'TASK_PASS')))stop('Completed task already exists; refusing to overwrite.')
source(file.path(root,'canonical_sources','dimensionality_reduction_methods.R'))
method_source_hash<-digest(file=file.path(root,'canonical_sources','dimensionality_reduction_methods.R'),algo='sha256')
log_line<-function(...){cat(format(Sys.time(),'%Y-%m-%d %H:%M:%S'),...,'\n');flush.console()}
warning_rows<-list()
capture<-function(expr,method,stage){withCallingHandlers(expr,warning=function(w){
  warning_rows[[length(warning_rows)+1L]]<<-data.table(Method=method,Stage=stage,Warning=conditionMessage(w))
  invokeRestart('muffleWarning')})}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
inputs<-readRDS(file.path(root,task$InputFile));condition<-task$Condition;seed<-inputs$seed
C<-inputs$counts[[condition]];lib<-colSums(C);lib[lib==0]<-1
logged<-t(log1p(t(1e6*t(C)/lib)))
X<-scale(logged[,inputs$analysis_genes,drop=FALSE]);y<-inputs$labels;p<-ncol(X)
stopifnot(nrow(X)==2000L,p<=2000L,p>20L,all(is.finite(X)),length(unique(y))==5L)
xhash<-digest(X,algo='sha256')
manifest<-fread(file.path(root,'input_manifest.csv'))[BaseSeed==seed & Condition==condition]
stopifnot(nrow(manifest)==1L,xhash==manifest$InputHash)
log_line('task',task_index,'seed',seed,condition,'dimensions',nrow(X),p)
log_line('computing full SVD rotation without truncation/rescaling')
t0<-proc.time()[['elapsed']];sv<-svd(X,nu=0L,nv=p);V<-sv$v;Z<-X%*%V
svd_seconds<-proc.time()[['elapsed']]-t0
rotation_error<-max(abs(crossprod(V)-diag(p)))
reconstruction_error<-sqrt(sum((X-tcrossprod(Z,V))^2)/sum(X^2))
energy_error<-abs(sum(Z^2)/sum(X^2)-1)
stopifnot(rotation_error<1e-10,reconstruction_error<1e-10,energy_error<1e-10)
check<-data.table(BaseSeed=seed,Condition=condition,Cells=nrow(X),Genes=p,InputHash=xhash,
  RotationHash=digest(V,algo='sha256'),RelativeInputReconstructionError=reconstruction_error,
  RotationOrthogonalityMaxError=rotation_error,RelativeEnergyError=energy_error,FullSVDSeconds=svd_seconds,
  InternalSVDTriggeredOriginal=p>nrow(X),InternalSVDTriggeredRotated=ncol(Z)>nrow(Z))
fwrite(check,file.path(out,'paired_input_checks.csv'))
coordinate_rows<-lapply(c('original','full_svd'),function(rep){
  A<-if(rep=='original')X else Z;am<-apply(A,2,mad);asd<-apply(A,2,sd);active<-asd>1e-12*max(asd)
  data.table(BaseSeed=seed,Condition=condition,Representation=rep,Columns=p,
    MADExactlyZeroFraction=mean(am==0),SDNearZeroFraction=mean(!active),
    MADOverSDNearZeroAmongActive=mean(am[active]/asd[active]<=1e-12),
    MedianMADOverSDAmongActive=median(am[active]/asd[active]),MinSD=min(asd),MaxSD=max(asd))
})
fwrite(rbindlist(coordinate_rows),file.path(out,'coordinate_diagnostics.csv'))
fits<-list()
for(method in c('PcaGrid_original','PcaGrid_full_SVD','PCA')){
  path<-file.path(out,paste0(method,'.rds'))
  if(file.exists(path)){
    a<-readRDS(path)
    stopifnot(a$input_hash==xhash,a$method_source_hash==method_source_hash,identical(a$labels,y))
    log_line('reusing validated fit checkpoint',method)
  }else{
    log_line('fitting',method)
    A<-if(method=='PcaGrid_full_SVD')Z else X
    set.seed(20261122L);t0<-proc.time()[['elapsed']]
    fit<-capture(if(method=='PCA')fit_pca(A,k=20L) else fit_grid(A,k=20L),method,'fit')
    elapsed<-proc.time()[['elapsed']]-t0
    native_loadings<-fit$loadings
    native_scores<-A%*%native_loadings
    if(method=='PcaGrid_full_SVD')fit$loadings<-V%*%native_loadings
    scores<-X%*%fit$loadings
    mapping_error<-max(abs(scores-native_scores))
    ortho_error<-max(abs(crossprod(fit$loadings)-diag(20L)))
    stopifnot(all(is.finite(scores)),all(is.finite(fit$values)),mapping_error<1e-10,ortho_error<1e-10)
    a<-list(condition=condition,base_seed=seed,cells=seq_len(nrow(X)),genes=inputs$analysis_genes,
      labels=y,fit=fit,scores=scores,input_hash=xhash,method_source_hash=method_source_hash,
      native_loadings=if(method=='PcaGrid_full_SVD')native_loadings else NULL,
      native_scores=if(method=='PcaGrid_full_SVD')native_scores else NULL,
      fit_seconds=elapsed,score_mapping_max_error=mapping_error,
      mapped_orthogonality_max_error=ortho_error)
    saveRDS(a,path,compress='gzip')
    log_line('fit saved',method,'seconds',round(elapsed,2))
  }
  fits[[method]]<-a
  if(length(warning_rows))fwrite(rbindlist(warning_rows,fill=TRUE),file.path(out,'warnings.csv'))
}
check[,`:=`(RotatedScoreMappingMaxError=fits$PcaGrid_full_SVD$score_mapping_max_error,
             MappedLoadingOrthogonalityMaxError=fits$PcaGrid_full_SVD$mapped_orthogonality_max_error)]
fwrite(check,file.path(out,'paired_input_checks.csv'))
metrics<-list();components<-list();similarities<-list()
for(method in names(fits)){
  a<-fits[[method]]
  pmad<-apply(a$scores,2,mad);psd<-apply(a$scores,2,sd)
  components[[length(components)+1L]]<-data.table(BaseSeed=seed,Condition=condition,Method=method,
    PC=1:20,Eigenvalue=a$fit$values,MAD=pmad,SD=psd,MADOverSD=pmad/psd)
  for(k in c(10L,20L)){
    log_line('clustering',method,'PC',k)
    S<-a$scores[,seq_len(k),drop=FALSE]
    ari<-vapply(1:20,function(r){set.seed(9000L+r)
      km<-capture(kmeans(S,centers=5L,nstart=10L,iter.max=100L),method,paste0('km100_pc',k))
      adjustedRandIndex(km$cluster,y)},numeric(1))
    set.seed(9001L);t0<-proc.time()[['elapsed']]
    gm<-capture(Mclust(S,G=1:15,verbose=FALSE,control=emControl(itmax=c(1000L,1000L))),method,paste0('gmm_pc',k))
    stopifnot(!is.null(gm$classification),length(gm$classification)==length(y))
    row<-data.table(BaseSeed=seed,Condition=condition,Cells=nrow(X),Genes=p,Method=method,PCs=k,
      ARI_kmeans_iter100_mean=mean(ari),ARI_kmeans_iter100_starts_sd=sd(ari),
      ARI_gmm=adjustedRandIndex(gm$classification,y),GMM_G=gm$G,GMM_model=gm$modelName,
      GMMSeconds=proc.time()[['elapsed']]-t0,DRFitSeconds=a$fit_seconds,
      LoadingOrthogonalityMaxError=a$mapped_orthogonality_max_error)
    metrics[[length(metrics)+1L]]<-row
    fwrite(rbindlist(metrics),file.path(out,'metrics.csv'))
    fwrite(rbindlist(components),file.path(out,'component_diagnostics.csv'))
    if(length(warning_rows))fwrite(rbindlist(warning_rows,fill=TRUE),file.path(out,'warnings.csv'))
    log_line('completed',method,'PC',k,'KM',round(row$ARI_kmeans_iter100_mean,4),'GMM',round(row$ARI_gmm,4))
  }
}
for(k in c(10L,20L))for(pair in list(c('PcaGrid_original','PcaGrid_full_SVD'),c('PcaGrid_original','PCA'),c('PcaGrid_full_SVD','PCA'))){
  A<-fits[[pair[1]]]$fit$loadings[,seq_len(k),drop=FALSE]
  B<-fits[[pair[2]]]$fit$loadings[,seq_len(k),drop=FALSE]
  sig<-svd(crossprod(A,B),nu=0L,nv=0L)$d
  stopifnot(all(sig<=1+1e-10),all(sig>=0))
  similarities[[length(similarities)+1L]]<-data.table(BaseSeed=seed,Condition=condition,PCs=k,
    MethodA=pair[1],MethodB=pair[2],MeanCosinePrincipalAngles=mean(pmin(1,sig)),
    ProjectionFrobeniusDistance=sqrt(max(0,2*k-2*sum(sig^2))))
}
fwrite(rbindlist(similarities),file.path(out,'subspace_comparisons.csv'))
stopifnot(nrow(rbindlist(metrics))==6L,all(is.finite(rbindlist(metrics)$ARI_gmm)))
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
writeLines(paste('TASK_PASS',seed,condition),file.path(out,'TASK_PASS'))
log_line('TASK_PASS',seed,condition)
