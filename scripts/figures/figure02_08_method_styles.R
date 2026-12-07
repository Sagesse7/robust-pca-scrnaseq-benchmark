# Method colours and line types shared by Figures 2 and 8.
# Sourced after scripts/utils/figure_style.R.
# Shared methods retain the Okabe-Ito hues already chosen for Figure 8.
# Additional reference methods use Tol indigo/wine and neutral grey.
METHOD_COLORS <- c(
 'PCA'='#222222','Grid'='#777777','Hubert'='#882255','PCP'='#332288',
 "K's tau"='#009E73','Winsor'='#E69F00','Quad'='#D55E00',
 'Ball'='#56B4E9','Shell'='#CC79A7','LR'='#0072B2')
METHOD_LINETYPES[c('Winsor','Quad','Ball','Shell','LR')] <-
 c('solid','longdash','dotted','dotdash','dashed')
# Keep the previously selected Figure 8 point symbols.
stopifnot(!anyDuplicated(paste(METHOD_COLORS,METHOD_SHAPES,METHOD_LINETYPES)))
