#small script were I assigned additional morphotypes for the seurat objects
#libraries####
library(Seurat)
library(tidyverse)
source("color_pallets.R")

#get the seuratObj####
obj_path <- "../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds"
seuratObj <- readRDS(obj_path)

#define annotations per cluster
annotations <- c(
  `0` = "metacyclics", 
  `1` = "procyclics", 
  `2` = "leptomonads", 
  `3` = "leptomonads", 
  `4` = "haptomonads", 
  `5` = "nectomonads", 
  `6` = "amastigotes", 
  `7` = "procyclics-to-nectomonads", 
  `8` = "gamete-like", 
  `9` = "not-determined"
  )

annotations <- data.frame(seurat_clusters = names(annotations), cluster_morphotype = annotations)

#remove any previous data if present
seuratObj@meta.data$cluster_morphotype <- NULL
seuratObj@meta.data$is_gamete <- NULL

seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(annotations, by = "seurat_clusters") %>%
  mutate(is_gamete = as.character(seurat_clusters) == "8") %>%
  mutate(cluster_morphotype = ifelse(cluster_morphotype == "metacyclics" & pbm_day == "day06", "early-metacyclics", cluster_morphotype)) %>%
  mutate(cluster_morphotype = ifelse(cluster_morphotype == "metacyclics" & pbm_day == "day10", "late-metacyclics", cluster_morphotype)) %>%
  column_to_rownames("rowname")
  
#save it
saveRDS(seuratObj, obj_path)

#visualize it
DimPlot(seuratObj, group.by = "cluster_morphotype", cols = morphotype_colors)