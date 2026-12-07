#!/usr/bin/env Rscript
# Figure 2: weight functions. Method colours and line types come from
# figure02_08_method_styles.R (shared with Figure 8); the "Winsor, Quad / Ball, LR" label with a
# short leader line marks the unit-weight segment shared by these four methods.
#
# Usage (from the repository root):
#   Rscript scripts/figures/plot_figure02_overlap_label.R [--source-data=Source_Data] [--output-dir=figures]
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

# Figure 2: read unchanged curve values rather than regenerate them.
w <- fread(file.path(source_data_dir,'Figure02_weight_functions_source_data.csv'))
stopifnot(nrow(w)==34937L,all(is.finite(w$r)),all(is.finite(w$Weight)))
order2 <- METHOD_ORDER[METHOD_ORDER %in% c('PCA',"K's tau",'Winsor','Quad','Ball','Shell','LR')]
w[,Method:=factor(Method,levels=order2)]
q1 <- .85; q2 <- 2.15; q3 <- 3.45; q3s <- 4.15
labels2 <- c('PCA'='PCA reference',"K's tau"="K's tau reference",'Winsor'='Winsor',
 'Quad'='Quad','Ball'='Ball','Shell'='Shell','LR'='LR')
thresholds <- data.table(r=c(q1,q2,q3,q3s),Weight=.075,Label=c('Q[1]','Q[2]','Q[3]',"Q[3]^'*'"))
p2 <- ggplot(w,aes(r,Weight,colour=Method,linetype=Method))+
 geom_line(linewidth=.58,lineend='round')+
 annotate('text',x=.38,y=1.29,label='Winsor, Quad\nBall, LR',family='Arial',size=2.2,lineheight=.95,colour='#444444')+
 annotate('segment',x=.38,xend=.38,y=1.16,yend=1.015,colour='#737373',linewidth=.25,arrow=grid::arrow(length=grid::unit(1.2,'mm'),type='open'))+
 geom_label(data=thresholds,aes(r,Weight,label=Label),inherit.aes=FALSE,
   parse=TRUE,size=3,colour='#4E5962',fill='white',linewidth=0,label.padding=unit(.45,'mm'))+
 scale_colour_manual(values=METHOD_COLORS[order2],breaks=order2,labels=labels2[order2])+
 scale_linetype_manual(values=METHOD_LINETYPES[order2],breaks=order2,labels=labels2[order2])+
 scale_x_continuous(breaks=0:5,limits=c(0,5),expand=expansion(mult=c(0,.01)))+
 scale_y_continuous(breaks=c(0,.5,1,1.5,2),expand=c(0,0))+
 labs(x='r (pairwise distance)',y=expression(xi(r)),colour=NULL,linetype=NULL)+
 theme_journal(6.5)+theme(legend.position='bottom',legend.direction='horizontal',
   legend.key.width=unit(7.5,'mm'),legend.key.height=unit(3.2,'mm'),
   legend.text=element_text(size=6.3,colour='#30363B'),legend.spacing.x=unit(.8,'mm'),
   legend.spacing.y=unit(.2,'mm'),legend.margin=margin(t=2,r=0,b=0,l=0),
   plot.margin=margin(4,5,2,6))+
 coord_cartesian(ylim=c(0,2.1),clip='on')+
 guides(colour=guide_legend(nrow=2,byrow=TRUE,override.aes=list(linewidth=.52)),
        linetype=guide_legend(nrow=2,byrow=TRUE))
save_pub_r(p2,file.path(out,'main_paper','Figure02_weight_functions'),140,86)
cat('Saved Figure 2.\n')
