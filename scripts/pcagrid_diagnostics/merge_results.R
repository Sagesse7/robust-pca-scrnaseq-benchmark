# Merge the 10 diagnostic tasks into one replicate-level table and the gene-level
# table for replicate 1 (seed 13346). Also compares default PcaGrid and PCA with the
# benchmark GMM ARI (benchmark_reproduction_check.csv).
suppressPackageStartupMessages(library(data.table))
script<-sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
root<-dirname(normalizePath(script))
# Benchmark Source Data: Source_Data/simulation_figures_input_alpha005.csv
bench_arg<-grep('^--benchmark-input=',commandArgs(TRUE),value=TRUE)
if(length(bench_arg)!=1L)stop('Usage: Rscript merge_results.R --benchmark-input=<Source_Data/simulation_figures_input_alpha005.csv>')
bench_file<-normalizePath(sub('^--benchmark-input=','',bench_arg),mustWork=TRUE)
grid<-fread(file.path(root,'task_grid.csv'))
stopifnot(nrow(grid)==10L,all(file.exists(file.path(root,grid$OutputDir,'TASK_PASS'))))
rows<-list();genes_rep1<-NULL
for(i in seq_len(nrow(grid))){
  g<-grid[i];inp<-readRDS(file.path(root,g$InputFile));seed<-inp$seed
  C<-inp$counts$background_mid0;lib<-colSums(C);lib[lib==0]<-1
  X<-scale(t(log1p(t(1e6*t(C)/lib)))[,inp$analysis_genes,drop=FALSE])
  gene_mad<-apply(X,2,mad);zero<-rowMeans(C[inp$analysis_genes,,drop=FALSE]==0)
  met<-fread(file.path(root,g$OutputDir,'metrics.csv'))[PCs==10L]
  comp<-fread(file.path(root,g$OutputDir,'component_diagnostics.csv'))
  for(m in c('PcaGrid_original','PcaGrid_full_SVD','PCA')){
    f<-readRDS(file.path(root,g$OutputDir,paste0(m,'.rds')))
    L<-f$fit$loadings[,1:10];dom<-apply(abs(L),2,which.max)
    rows[[length(rows)+1L]]<-data.table(BaseSeed=seed,Method=m,Genes=ncol(X),
      ARI_gmm=met[Method==m,ARI_gmm],ARI_kmeans=met[Method==m,ARI_kmeans_iter100_mean],
      MedianLargestSquaredLoading=median(apply(L^2,2,max)),
      MinLargestSquaredLoading=min(apply(L^2,2,max)),
      PC1_MAD=comp[Method==m & PC==1L,MAD],BestGeneMAD=max(gene_mad),
      DomZeroMin=if(m=='PcaGrid_original')min(zero[dom]) else NA_real_,
      DomZeroMax=if(m=='PcaGrid_original')max(zero[dom]) else NA_real_)
    if(seed==13346L && m=='PcaGrid_original'){
      genes_rep1<-data.table(Replicate=1L,BaseSeed=seed,Gene=inp$analysis_gene_names,
        ZeroFraction=zero,MAD=gene_mad,
        DominantComponent=vapply(seq_along(gene_mad),function(j)paste(which(dom==j),collapse=','),''))
    }
  }
}
r<-rbindlist(rows)
stopifnot(nrow(r)==30L,all(is.finite(r$ARI_gmm)),!is.null(genes_rep1))
stopifnot(all(genes_rep1[MAD!=0,ZeroFraction]<=0.5))
fwrite(r,file.path(root,'merged_10_replicates.csv'))
fwrite(genes_rep1,file.path(root,'gene_MAD_replicate1.csv'))
bench<-fread(bench_file)[ParamID==1 & Method %in% c('PCA','PcaGrid'),.(BaseSeed=CleanSeed,Method=ifelse(Method=='PCA','PCA','PcaGrid_original'),BenchARI=ARI_gmm_pc10,BenchGenes=AnalysisGenes)]
cmp<-merge(r[Method!='PcaGrid_full_SVD',.(BaseSeed,Method,Genes,ARI_gmm)],bench,by=c('BaseSeed','Method'))
cmp[,Diff:=ARI_gmm-BenchARI];fwrite(cmp,file.path(root,'benchmark_reproduction_check.csv'))
cat('Max |ARI - benchmark| by method:\n');print(cmp[,.(MaxAbsDiff=max(abs(Diff)),GenesMatch=all(Genes==BenchGenes)),by=Method])
w<-dcast(r,BaseSeed~Method,value.var=c('ARI_gmm','ARI_kmeans','PC1_MAD','MedianLargestSquaredLoading'))
cat(sprintf('genes %d-%d\n',min(r$Genes),max(r$Genes)))
cat(sprintf('mean GMM: default %.3f rotated %.3f PCA %.3f\n',mean(w$ARI_gmm_PcaGrid_original),mean(w$ARI_gmm_PcaGrid_full_SVD),mean(w$ARI_gmm_PCA)))
cat(sprintf('mean kmeans: default %.3f rotated %.3f PCA %.3f\n',mean(w$ARI_kmeans_PcaGrid_original),mean(w$ARI_kmeans_PcaGrid_full_SVD),mean(w$ARI_kmeans_PCA)))
cat(sprintf('rotated < PCA: GMM %d/10, kmeans %d/10\n',sum(w$ARI_gmm_PcaGrid_full_SVD<w$ARI_gmm_PCA),sum(w$ARI_kmeans_PcaGrid_full_SVD<w$ARI_kmeans_PCA)))
cat(sprintf('MAD ratio rotated/default %.3f-%.3f\n',min(w$PC1_MAD_PcaGrid_full_SVD/w$PC1_MAD_PcaGrid_original),max(w$PC1_MAD_PcaGrid_full_SVD/w$PC1_MAD_PcaGrid_original)))
cat(sprintf('PC1 MAD: default %.2f-%.2f rotated %.2f-%.2f PCA %.2f-%.2f\n',min(w$PC1_MAD_PcaGrid_original),max(w$PC1_MAD_PcaGrid_original),min(w$PC1_MAD_PcaGrid_full_SVD),max(w$PC1_MAD_PcaGrid_full_SVD),min(w$PC1_MAD_PCA),max(w$PC1_MAD_PCA)))
cat(sprintf('default loading median range %.3f-%.3f; best gene MAD %.3f-%.3f; dominant zero %.4f-%.4f\n',min(w$MedianLargestSquaredLoading_PcaGrid_original),max(w$MedianLargestSquaredLoading_PcaGrid_original),min(r$BestGeneMAD),max(r$BestGeneMAD),min(r$DomZeroMin,na.rm=TRUE),max(r$DomZeroMax,na.rm=TRUE)))
cat(sprintf('default smallest largest squared loading over PC1-PC10: %.3f\n',min(r[Method=='PcaGrid_original',MinLargestSquaredLoading])))
cat(sprintf('replicate 1 genes %d; genes with zero fraction > 0.5: %.3f\n',nrow(genes_rep1),mean(genes_rep1$ZeroFraction>0.5)))
