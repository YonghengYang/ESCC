.libPaths("D:/Program Files/R/R-4.0.5/library")
library(tidyverse)
#devtools::install_github("xl0418/ggradar2",dependencies=TRUE)
library(ggradar2)
library(ggplot2)
library(ggradar)
library(gridExtra)
library(fmsb)
library(scales)
library(ggiraphExtra)
library(ggh4x)
permutation <- readRDS("Cpermutation.rds")
dataci <- permutation[[4]]
dataei <- permutation[[5]]
datari <- permutation[[6]]
blank_df <- data.frame(
  c1 = numeric(0),
  c2 = numeric(0),
  c3 = numeric(0),
  c4 = numeric(0),
  c5 = numeric(0),
  c6 =numeric(0),
  c7 = numeric(0),
  c8 = numeric(0),
  c9 =numeric(0),
  c10 = numeric(0), c11 = numeric(0), c11 = numeric(0), c13 = numeric(0)
)
colnames(blank_df) <- dataci$clusters
blank_df[1,] <- dataci$obs_log2FD
blank_df[2,] <- dataei$obs_log2FD
blank_df[3,] <- datari$obs_log2FD
blank_df$group <- c("vs Chemoradiotherapy",
                    'vs Untreatment',
                    'vs Radiotherapy') 
#mycolor <- c("#6ca3d4","#61c1bf","#a5d395")
#fullscore<- c(2,2,2,2,2,2,2,2,2,2,2,2,2)
#blank_df <- blank_df[,c('group',dataci$clusters)]

#ggradar
library(ggradar)
blank_df <- blank_df[,c('group',dataci[order(dataci$obs_log2FD),]$clusters)]
p1 <- ggradar(blank_df[,c('group',dataci[order(dataci$obs_log2FD),]$clusters)],
              grid.min = -2,
              grid.max = 2,
              grid.mid =0,
              values.radar = c(-2, 0,2),
              grid.line.width = 0.5,             
              gridline.min.colour = "grey",   
              gridline.mid.colour = "grey",    
              gridline.max.colour = "grey",    
              gridline.min.linetype = "longdash",   
              gridline.mid.linetype = "longdash",
              gridline.max.linetype = "longdash", 
              grid.label.size = 3,      
              gridline.label.offset = 0.5,      
              label.gridline.min = TRUE,      
              label.gridline.mid = TRUE,        
              label.gridline.max = TRUE, 
              axis.label.offset = 1.1,         
              axis.label.size = 3,              
              group.line.width = 0.8,          
              group.point.size = 3,            
              group.colours = c("#B0C4DE","#61c1bf","#E6D6EC"),
              background.circle.colour = "grey90",   
              legend.position = "bottom",               
              legend.text.size = 9,plot.title ='Immunoradiotherapy'
)+theme(plot.title = element_text(hjust = 0.5,size = 12))+
  annotate("text", x=-1.5, y =3.6, label = "**", size = 5, color = "#B0C4DE")+
  annotate("text",x=-0.8, y =2.8, label = "**", size = 5, color = "#61c1bf")+
  annotate("text",  x=-1, y =3, label = "**", size = 5, color = "#E6D6EC")
max(dataci$obs_log2FD)
datace <- permutation[[1]]
dataei <- permutation[[2]]
datare <- permutation[[3]]
blank_df <- data.frame(
  c1 = numeric(0),
  c2 = numeric(0),
  c3 = numeric(0),
  c4 = numeric(0),
  c5 = numeric(0),
  c6 =numeric(0),
  c7 = numeric(0),
  c8 = numeric(0),
  c9 =numeric(0),
  c10 = numeric(0), c11 = numeric(0), c11 = numeric(0), c13 = numeric(0)
)
colnames(blank_df) <- datace$clusters
blank_df[1,] <- datace$obs_log2FD
blank_df[2,] <- dataei$obs_log2FD
blank_df[3,] <- datare$obs_log2FD
blank_df$group <- c("Chemoradiotherapy vs",
                    'Immunoradiotherapy vs',
                    'Radiotherapy vs') 
blank_df <- blank_df[,c('group',datace[order(datace$obs_log2FD),]$clusters)]
p2 <- ggradar(blank_df[,c('group',datace[order(datare$obs_log2FD),]$clusters)],
              grid.min = -2,
              grid.max = 2,
              grid.mid =0,
              values.radar = c(-2, 0,2),
              grid.line.width = 0.5,             
              gridline.min.colour = "grey",   
              gridline.mid.colour = "grey",    
              gridline.max.colour = "grey",    
              gridline.min.linetype = "longdash",   
              gridline.mid.linetype = "longdash",
              gridline.max.linetype = "longdash", 
              grid.label.size = 3,      
              gridline.label.offset = 0.5,      
              label.gridline.min = TRUE,      
              label.gridline.mid = TRUE,        
              label.gridline.max = TRUE, 
              axis.label.offset = 1.1,         
              axis.label.size = 3,              
              group.line.width = 0.8,          
              group.point.size = 3,            
              group.colours = c("#B0C4DE","#E1E8D2","#61c1bf"),
              background.circle.colour = "grey90",   
              legend.position = "bottom",               
              legend.text.size = 9,plot.title ='Untreatment'
)+theme(plot.title = element_text(hjust = 0.5,size = 12))+
  annotate("text", x=-1.5, y =3.4, label = "**", size = 5, color = "#B0C4DE")+
  annotate("text",x=-0.9, y =2.8, label = "**", size = 5, color = "#E1E8D2")+
  annotate("text",  x=-1.2, y =3, label = "**", size = 5, color = "#61c1bf")
p1|p2
