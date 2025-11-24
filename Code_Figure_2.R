.libPaths("D:/Program Files/R/R-4.0.5/library")
#these results were inspired from (https://github.com/jbergenstrahle/STUtility/)
library(ggplot2)
library(tidyverse)
library(grid)
library(gridExtra)
library(jjPlot)
library(jjAnno)
library(scRNAtoolVis)
library(tidydr)
library(Seurat)
library(STutility)
library(tidyverse)
EC <- data.frame(samples="EC/filtered_feature_bc_matrix.h5",
                 spotfiles ="EC/tissue_positions.csv",
                 imgs ="EC/tissue_hires_image.png",
                 json = "EC/scalefactors_json.json")
EC$sample_id <- paste0("EC")
IR <- data.frame(samples="IR/filtered_feature_bc_matrix.h5",
                 spotfiles ="IR/tissue_positions.csv",
                 imgs ="IR/tissue_hires_image.png",
                 json = "IR/scalefactors_json.json")
IR$sample_id <- paste0("IR")
R1 <- data.frame(samples="R1/filtered_feature_bc_matrix.h5",
                 spotfiles ="R1/tissue_positions.csv",
                 imgs ="R1/tissue_hires_image.png",
                 json = "R1/scalefactors_json.json")
R1$sample_id <- paste0("R1")
R4 <- data.frame(samples="R4/filtered_feature_bc_matrix.h5",
                 spotfiles ="R4/tissue_positions.csv",
                 imgs ="R4/tissue_hires_image.png",
                 json = "R4/scalefactors_json.json")
R4$sample_id <- paste0("R4")
CR <- data.frame(samples="CR/filtered_feature_bc_matrix.h5",
                 spotfiles ="CR/tissue_positions.csv",
                 imgs ="CR/tissue_hires_image.png",
                 json = "CR/scalefactors_json.json")
CR$sample_id <- paste0("CR")
data <- rbind(EC,CR,IR,R1,R4)
#READ 
EC <- InputFromTable(infotable = EC,
                     platform =  "Visium")
EC <- LoadImages(EC,time.resolve = FALSE)
ImagePlot(EC, method = "raster", annotate = FALSE)
#MAUNAL
EC <- ManualAnnotation(EC)
table(EC@meta.data$labels)
FeatureOverlay(EC, features = "labels")
#SPLIT
crop.geoms <- GetCropWindows(EC, groups.to.keep =paste0("group", 1:3))
crop.geoms
im <- magick::image_read(GetStaffli(EC)@imgs[1]) %>% imager::magick2cimg()
plot(im)
corners <- apply(do.call(rbind, sapply(crop.geoms, function(x) {
  strsplit(x[1]$geom, "x|\\+")
})), 2, as.numeric)
plot(im)
rect(xleft = corners[, 3], ybottom = corners[, 4], xright = corners[, 3] + corners[, 1], ytop = corners[, 4] + corners[, 2])
#crop
EC.cropped <- CropImages(EC, crop.geometry.list = crop.geoms, xdim = 500, time.resolve = FALSE, verbose = TRUE)
msk.fkn <- function(im) {
  suppressWarnings({
    im <- imager::grayscale(im)
    im <- imager::isoblur(im, 3)
    out <- imager::threshold(im)
    out <- !out
    out <- imager::fill(out, 5)
    out <- EBImage::as.Image(out)
    out <- EBImage::fillHull(out)
    out <- imager::as.pixset(out)
  })
  return(out)
}
EC.masked <- MaskImages(EC.cropped, custom.msk.fkn = msk.fkn, verbose = TRUE)
EC.masked <- ManualAlignImages(EC.masked, fix.axes = TRUE)
ImagePlot(EC.masked, ncols = 3, method = "raster")
VlnPlot(EC.masked, features = c("nFeature_RNA", "nCount_RNA"), group.by = "labels")
EC.masked <- EC.masked %>% 
  SCTransform() %>%
  RunPCA() %>%
  RunUMAP(reduction = "pca", dims = 1:30)
EC.masked <- EC.masked %>% 
  FindNeighbors(reduction = "pca", dims = 1:30) %>%
  FindClusters() %>%
  RunUMAP(reduction = "pca", dims = 1:30)
P1 <- DimPlot(EC.masked, group.by = "labels", reduction = "umap")
EC.masked$seurat_clusters_pca <- EC.masked$seurat_clusters
P2 <- DimPlot(EC.masked, group.by = "seurat_clusters_pca", label = TRUE, label.size = 8, reduction = "umap")
P1 -P2
p1 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_pca", indices = 1, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
p2 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_pca", indices = 2, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
p3 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_pca", indices = 3, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
cowplot::plot_grid(p1, p2, p3, ncol = 3)
#harmony
library(harmony)
EC.masked <- RunHarmony(EC.masked, group.by.vars = "labels", reduction = "pca", dims.use = 1:30, assay.use = "SCT", verbose = FALSE) %>%
  RunUMAP(reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony") %>%
  FindNeighbors(reduction = "harmony", dims = 1:30) %>%
  FindClusters()
EC.masked$seurat_clusters_harmony <- EC.masked$seurat_clusters
p1 <- DimPlot(EC.masked, group.by = "labels", reduction = "umap.harmony")
p2 <- DimPlot(EC.masked, group.by = "seurat_clusters_harmony", label = TRUE, label.size = 8, reduction = "umap.harmony")
p1 - p2
p1 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_harmony", indices = 1, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
p2 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_harmony", indices = 2, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
p3 <- ST.FeaturePlot(EC.masked, features = "seurat_clusters_harmony", indices = 3, split.labels = T, pt.size = 2) &
  theme(plot.title = element_blank(), strip.text = element_blank())
cowplot::plot_grid(p1, p2, p3, ncol = 3)
de.markers <- FindAllMarkers(EC.masked, only.pos = TRUE)
top10 <- de.markers %>%
  dplyr::filter(p_val_adj < 0.01) %>%
  dplyr::group_by(cluster) %>%
  dplyr::top_n(wt = -p_val_adj, n = 10)