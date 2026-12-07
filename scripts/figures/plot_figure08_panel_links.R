#!/usr/bin/env Rscript
# Figure 8: runtime scaling. Method colours and line types come from figure02_08_method_styles.R
# (shared with Figure 2). Panels c and d show the 0-7 s range of panels a and b on a linear axis;
# the shaded regions in a and b are labelled "Expanded in c/d" and the titles of c and d read
# "Detail of a/b (0-7 s)". The logarithmic runtime axes of a and b are labelled with plain numbers
# (0.1 to 1000), so that all lettering is at least 5 pt at the final 178 mm width.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figure08_panel_links.R [--source-data=Source_Data] [--output-dir=figures]
suppressPackageStartupMessages({
 library(data.table); library(ggplot2); library(grid); library(patchwork)
 library(scales); library(svglite); library(rsvg); library(farver)
})
script <- sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1])
here <- dirname(normalizePath(script)); root <- dirname(dirname(here))
source(file.path(dirname(here),'utils','figure_style.R'))
source(file.path(here,'figure02_08_method_styles.R'))
args <- commandArgs(TRUE)
arg <- function(name, default) {
 hit <- sub(paste0('^--',name,'='),'',grep(paste0('^--',name,'='),args,value=TRUE))
 if(length(hit)) hit[length(hit)] else default
}
source_data_dir <- normalizePath(arg('source-data',file.path(root,'Source_Data')),mustWork=TRUE)
out <- arg('output-dir',file.path(root,'figures'))

# Figure 8: retain the accepted layout, axes and all 80 source observations.
z <- fread(file.path(source_data_dir,'Figure08_runtime_scaling_source_data.csv'))
stopifnot(nrow(z)==80L,all(z$N==5L),uniqueN(z$CodeVersion)==1L,
 all(z$Q25RuntimeSec<=z$MedianRuntimeSec),all(z$MedianRuntimeSec<=z$Q75RuntimeSec))
z[,Method:=clean_method(MethodLabel)]
detail_methods <- c('PCA',"K's tau",'Winsor','Quad','Ball','Shell','LR')
detail <- z[as.character(Method)%in%detail_methods]
stopifnot(nrow(detail)==56L,all(detail$Q75RuntimeSec<7))
base_theme <- theme_journal(7)+theme(legend.position='bottom',legend.text=element_text(size=6.5),
 legend.key.width=unit(8,'mm'),legend.key.height=unit(4,'mm'),
 plot.title=element_text(size=7,face='bold'),plot.subtitle=element_text(size=6.4,colour='#555555'),
 plot.tag=element_text(size=8.5,face='bold'),axis.text=element_text(size=6.5),
 axis.title=element_text(size=7),plot.margin=margin(4,6,4,5))
make_panel <- function(panel,xvar,title,zoom=FALSE) {
 d <- if(zoom)detail[FigurePanel==panel] else z[FigurePanel==panel]
 p <- ggplot(d,aes(x=.data[[xvar]],y=MedianRuntimeSec,colour=Method,shape=Method,linetype=Method,group=Method))
 if(!zoom)p <- p+annotate('rect',xmin=-Inf,xmax=Inf,ymin=.15,ymax=7,fill='#EFF3F6',colour=NA)+
   geom_hline(yintercept=7,colour='#A8AFB5',linewidth=.25,linetype='dotted')+
   annotate('text',x=1650,y=.23,label=if(xvar=='Gene')'Expanded in c' else 'Expanded in d',
            family='Arial',size=2.2,colour='#5D6670')
 p <- p+geom_errorbar(aes(ymin=Q25RuntimeSec,ymax=Q75RuntimeSec),width=35,linewidth=.28,alpha=.65,show.legend=FALSE)+
   geom_line(linewidth=.43)+geom_point(size=1.75,stroke=.45)+
   scale_method_colour()+scale_method_shape()+scale_method_linetype()+
   scale_x_continuous(breaks=c(500,1000,2000,3000),expand=expansion(mult=c(.045,.06)))+
   labs(x=if(xvar=='Gene')'Genes, d' else 'Cells, n',y='Runtime (s)',title=title,
        colour=NULL,shape=NULL,linetype=NULL)+base_theme+
   guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE),linetype=guide_legend(nrow=2,byrow=TRUE))
 if(zoom)p <- p+scale_y_continuous(breaks=0:7,expand=expansion(mult=0))+coord_cartesian(ylim=c(0,7))+
   guides(colour='none',shape='none',linetype='none')
 else p <- p+scale_y_log10(breaks=c(.1,1,10,100,1000),labels=c('0.1','1','10','100','1000'))+coord_cartesian(ylim=c(.15,3000))
 if(xvar=='Cell')p <- p+labs(y=NULL)
 p
}
a <- make_panel('A_gene_scaling','Gene','Runtime across gene dimensions (n = 2,000)')
b <- make_panel('B_cell_scaling','Cell','Runtime across cell numbers (d = 2,000)')
c <- make_panel('A_gene_scaling','Gene','Detail of a (0\u20137 s)',TRUE)
d <- make_panel('B_cell_scaling','Cell','Detail of b (0\u20137 s)',TRUE)
p8 <- wrap_plots(a,b,c,d,ncol=2,guides='collect',heights=c(1,1.12))+plot_annotation(tag_levels='a')&theme(legend.position='bottom')
save_pub_r(p8,file.path(out,'Runtime','Figure08_runtime_scaling'),178,132)
cat('Saved Figure 8.\n')
