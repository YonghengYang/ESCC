.libPaths("D:/Program Files/R/R-4.0.5/library")
#References:major codes in this  were curated from  (https://github.com/yqq-chen/CRC_ICB)
#Chen Y, Wang D, Li Y, et al. Spatiotemporal single-cell analysis decodes cellular dynamics underlying different responses to immunotherapy in colorectal cancer. Cancer Cell. 2024;42(7):1268-1285.e7.
library(ggplot2)
library(tidyverse)
library(grid)
library(gridExtra)
library(jjPlot)
library(jjAnno)
library(scRNAtoolVis)
library(tidydr)
library(tidyr)
library(data.table)
library(ComplexHeatmap)
library(dplyr)
library(ggplot2)
require(ggpubr)
library(Seurat)
library(NMF)
fib_meta$MajorCellType = "Fib"
T_meta$MajorCellType = "T"
myeloid_meta$MajorCellType = "Macrophage"
meta_F <- fib_meta[,c("pt_stg","annotation","MajorCellType")]
meta_T <- T_meta[,c("pt_stg","annotation","MajorCellType")]
meta_mye <- myeloid_meta[,c("pt_stg","annotation","MajorCellType")]
meta <- meta_F
i <- "Fib"
global_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(pt_stg) %>% summarise(n = n())

sub_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(annotation, pt_stg) %>% summarise(n1 = n())

tmp = meta %>% filter(MajorCellType == i) %>% 
  tidyr::expand(annotation, pt_stg) %>%
  left_join(sub_df, by=c('annotation', 'pt_stg')) %>% 
  left_join(global_df, by = c('pt_stg')) %>% replace_na(list(n1=0,n=0)) %>%
  mutate(freq = n1/n) 
sub_freq_df = tmp

nmf_input_F = sub_freq_df %>% 
  mutate(pt_stg_2 = pt_stg) %>% 
  
  tidyr::pivot_wider(
    id_cols = c('pt_stg'),
    names_from = annotation, 
    values_from = freq) 
i <- "Macrophage"
meta <- meta_mye
global_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(pt_stg) %>% summarise(n = n())

sub_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(annotation, pt_stg) %>% summarise(n1 = n())

tmp = meta %>% filter(MajorCellType == i) %>% 
  tidyr::expand(annotation, pt_stg) %>%
  left_join(sub_df, by=c('annotation', 'pt_stg')) %>% 
  left_join(global_df, by = c('pt_stg')) %>% replace_na(list(n1=0,n=0)) %>%
  mutate(freq = n1/n) 
sub_freq_df = tmp

nmf_input_M = sub_freq_df %>% 
  mutate(pt_stg_2 = pt_stg) %>% 
  
  tidyr::pivot_wider(
    id_cols = c('pt_stg'),
    names_from = annotation, 
    values_from = freq) 

i <- "T"
meta <- meta_T
global_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(pt_stg) %>% summarise(n = n())

sub_df = meta %>% filter(MajorCellType == i) %>% 
  group_by(annotation, pt_stg) %>% summarise(n1 = n())

tmp = meta %>% filter(MajorCellType == i) %>% 
  tidyr::expand(annotation, pt_stg) %>%
  left_join(sub_df, by=c('annotation', 'pt_stg')) %>% 
  left_join(global_df, by = c('pt_stg')) %>% replace_na(list(n1=0,n=0)) %>%
  mutate(freq = n1/n) 
sub_freq_df = tmp

nmf_input_T = sub_freq_df %>% 
  mutate(pt_stg_2 = pt_stg) %>% 
  
  tidyr::pivot_wider(
    id_cols = c('pt_stg'),
    names_from = annotation, 
    values_from = freq) 
nmf_input <- cbind(nmf_input_T,nmf_input_M[,2:ncol(nmf_input_M)],nmf_input_F[,2:ncol(nmf_input_F)])
nrank=4
mtx = nmf_input[, 2:ncol(nmf_input)]

nmf.res = nmf(t(mtx), rank=nrank, seed=123456)
w = basis(nmf.res)
rownames(w) = colnames(mtx)
colnames(w) = paste0('NMF', seq(1,nrank))

w_ = w %>% t %>% scale
ComplexHeatmap::Heatmap(w_, width = 11, height = 4,column_km = nrank, 
                        cluster_rows = T,name = "Loading",border = 'black',
                        col = colorRamp2(c(-2, 0, 2), c("#3a97c0", "#edf3f3", "#ec9594"))) 
h = coef(nmf.res) %>% t
colnames(h) = paste0('NMF', seq(1,nrank))
h_df = h %>% as.data.frame() %>% 
  mutate(
    response = nmf_input$pt_stg,
    pt_stg = nmf_input$pt_stg)
h_df$stage <- substr(h_df$response,1,1)
input = h_df %>%  
  pivot_longer(names_to = 'NMF', values_to = 'value', cols = contains('NMF')) 
input %>%
  ggplot(aes(x=stage, y=value)) +
  geom_boxplot(aes(col=stage),alpha=.5, width=.6, lwd=.8, outlier.color = NA) +
  geom_point(aes(col=stage), position = position_jitter(width = .15)) + 
  facet_wrap(~NMF, nrow=1)
#colors <- c("#E6D6EC","#B0C4DE","#E1E8D2","#61c1bf")
input %>%
  ggplot(aes(x=stage, y=value)) +
  geom_boxplot(aes(col=stage,fill=stage),alpha=.5, width=.6, lwd=.5, outlier.color = NA) +
  geom_point(aes(col=stage), position = position_jitter(width = .05),size=1) + 
  facet_wrap(~NMF, nrow=1) +
  scale_fill_manual(values = colors)+
  scale_color_manual(values = colors)+
  theme_test()+
  theme(axis.text = element_text(color = 'black'),
        axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        strip.background = element_blank(),legend.position = 'none')+
  labs(x=NULL)


