.libPaths("D:/Program Files/R/R-4.0.5/library")
library(ggplot2)
library(tidyverse)
library(grid)
library(gridExtra)
library(jjPlot)
library(jjAnno)
library(scRNAtoolVis)
library(tidydr)
meta$Cell_type <- meta$label_anno
#label_id <- meta %>% group_by(Cell_type) %>%
#summarise(x_m = median(UMAP_1),y_m = median(UMAP_2))
label_id <- meta %>% group_by(label_anno) %>%
  summarise(x_m = median(tSNE_1),y_m = median(tSNE_2))
label_id$facet <- "tsne"
#label_id$facet <- "umap"

label_id$number <- 1:11
color_T <- color_T[1:11]
names(color_T) <- label_id$label_anno
#names(color_T) <- label_id$Cell_type
#label_id <- edit(label_id)
ggplot() + geom_point(data = meta,
                      aes(color =label_anno,x = tSNE_1,y =tSNE_2),size=0.01,
                      key_glyph = draw_number_circle)+
  geom_label(data = label_id,
             aes(x = x_m,y = y_m,label = number,alpha=0.2),
             fill = "white",
             label.size = NA,label.r = unit(0.25,"cm"),size = 3,alpha=0.5) +
  scale_color_manual(values = color_T)+
  scale_fill_manual(values = color_T) +
  theme_dr(xlength = 0.2,
           ylength = 0.2,
           arrow = grid::arrow(length = unit(0.1,"inches"),
                               type = "closed"))+
  theme(aspect.ratio = 1,
        panel.grid = element_blank())+
  guides(color = guide_legend(override.aes = list(label =label_id$number))) +labs(color=NULL)
