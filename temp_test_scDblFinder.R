rm(list = ls(all.names = TRUE))
gc()

library(tidyverse)
library(Seurat)
library(scDblFinder)
library(BiocParallel)

doublet_test <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds")

#cells <- sample(colnames(doublet_test), size = 5000)
#doublet_test <- subset(doublet_test, cells = cells)
doublets <- scDblFinder(doublet_test[["RNA"]]@layers$counts, sample = doublet_test$orig.ident, BPPARAM=MulticoreParam(5))

doublet_test@meta.data <- cbind(doublet_test@meta.data, doublets@colData)

doublet_test@meta.data %>%
  group_by(seurat_clusters, scDblFinder.class) %>%
  summarise(n_cells = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n_cells/sum(n_cells)) %>%
  filter(scDblFinder.class == "doublet")

