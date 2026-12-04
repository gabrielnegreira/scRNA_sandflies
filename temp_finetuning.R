#This script performs the basic seurat worflow and add morphotype anotations based on the L. major atlas.

#clean the environment####
rm(list = ls(all.names = TRUE))
gc()

#set a seed
#future::plan(future::sequential)
#set.seed(123, kind = "L'Ecuyer-CMRG")

#libraries####
library(Seurat)
library(tidyverse)
library(Matrix)
library(conflicted)
library(scDblFinder)
source("git_modules/scRNA_tools/scRNA_functions.R")
source("scRNA_analysis/env.R")
source("color_pallets.R")

seuratObj <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds")
resolutions <- grep("SCT_snn", colnames(seuratObj@meta.data), value = TRUE)
colors <- seuratObj@meta.data[,resolutions] %>%
  unlist() %>%
  unique() %>%
  create_colors()


DimPlot(
  seuratObj, 
  group.by = resolutions, 
  cols = colors,
  label = TRUE
)