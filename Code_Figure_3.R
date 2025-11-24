.libPaths("D:/Program Files/R/R-4.0.5/library")
library(tidyverse)
#these results were inspired from (https://github.com/dylkot/cNMF)
exprSet <- data.table::fread("NMF_epi/example_cNMF.gene_spectra_score.k_6.dt_2_0.txt")
exprSet <- column_to_rownames(exprSet,var = "V1") 
rownames(exprSet) <- c("C1","C2","C3","C4","C5","C6")
top_genes <- apply(exprSet, 1, function(x) {
  names(sort(x, decreasing = TRUE)[1:300])
})
nor <- read.csv("NMF_epi/usagenorm.csv")
nor <-column_to_rownames(nor,var = "X") 
identical(colnames(epi),rownames(nor))
colnames(nor) <- paste0("NMF",1:6)
epi <- AddMetaData(epi,nor)
VlnPlot(epi,features = paste0("NMF",1:6),pt.size = 0) 
meta <- epi@meta.data
library(ggplot2)
#colors <- c("#E6D6EC","#B0C4DE","#E1E8D2","#61c1bf")
plotnmf3 <- ggplot(data = meta,
                   aes(x=Handle,y=NMF3,fill=Handle,color='grey')) +
  geom_boxplot(width=0.66,outlier.shape = NA)+
  #geom_jitter() +
  scale_color_manual(values = colors)+
  scale_fill_manual(values = colors)+theme_bw()+
  labs(x='NMF3',y="Activity of program")+
  theme(axis.text = element_text(color = "black",size=10),
        axis.title = element_text(color = "black",size=10))+
  theme(legend.position = "none") +
  scale_x_discrete(labels=c('Untreatment', 'Radiotherapy', 'CR', 'IR'),
                   limits=c('E', 'R', 'C','I' ))
