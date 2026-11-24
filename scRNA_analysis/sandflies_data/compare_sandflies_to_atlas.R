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
library(clustree)
source("git_modules/scRNA_tools/scRNA_functions.R")
source("scRNA_analysis/env.R")
source("color_pallets.R")

#fix package conflicts
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("rowSds", "MatrixGenerics")

#set paths####
seurat_list <- list(
  Ld_obj = "../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds",
  Lmj_obj = "../inputs/scRNA/seurat_objects/Lmj_Atlas.rds"
)
plots_out_dir <- "../outputs/scRNA/sandflies_analysis/integraged_with_atlas/"

conversion_table <- read_tsv("../inputs/reference_genome/Ld_sandfly_to_Lmj_one_to_one.tsv")
ids_conversion <- conversion_table %>%
  rename(Ld_id = seurat_id) %>%
  select(Lmj_ortholog, Ld_id) %>% 
  deframe()

#get objects####
seurat_list <- lapply(seurat_list, readRDS)

#get count matrices####
counts_list <- lapply(seurat_list, function(x){
  x <- x[["RNA"]]$counts
  return(x)
})

#get cell metadata####
meta_list <- lapply(seurat_list, function(x){
  x <- x@meta.data
  return(x)
})

#get feature metadata 
feature_meta <- seurat_list$Ld_obj[["RNA"]]@meta.data

#specify the species in the metadatas####
meta_list$Ld_obj$species <- "L. donovani"
meta_list$Lmj_obj$species <- "L. major"

#sepecify morphotype
meta_list$Lmj_obj$morphotype <- meta_list$Lmj_obj$stages.ident
meta_list$Ld_obj$morphotype <- meta_list$Ld_obj$cluster_morphotype

#replace L.major ids for L. donovani orthologs####
counts_list$Lmj_obj <- counts_list$Lmj_obj[rownames(counts_list$Lmj_obj) %in% names(ids_conversion),]
counts_list$Ld_obj <- counts_list$Ld_obj[rownames(counts_list$Ld_obj) %in% ids_conversion,]
rownames(counts_list$Lmj_obj) <- ids_conversion[rownames(counts_list$Lmj_obj)]

#now create new seurat objects####
##this also ensures both objects are on the same seurat version####
seurat_list <- lapply(names(seurat_list), function(x){
  x <- CreateSeuratObject(counts = counts_list[[x]], meta.data = meta_list[[x]], project = "sandflies")
  return(x)
})

#temporary: subset objects to speedup analysis####
# seurat_list <- lapply(seurat_list, function(x){
#   cells <- colnames(x)
#   cells <- sample(cells, size = 5000)
#   x <- subset(x, cells = cells)
#   return(x)
# })

#merge the object####
seuratObj <- merge(seurat_list[[1]], seurat_list[[2]])


#fix the metadata 
seuratObj@meta.data <- seuratObj@meta.data %>%
  select(-contains("snn_res")) %>%
  select(-contains("subcluster_of")) %>%
  mutate(morphotype = ifelse(is.na(stages.ident), assigned_morphotype, stages.ident))

#perform the standard workflow####
seuratObj <- SCTransform(seuratObj, return.only.var.genes = FALSE)
seuratObj <- RunPCA(seuratObj)
seuratObj <- IntegrateLayers(seuratObj, normalization.method = "SCT", method = CCAIntegration)
seuratObj <- RunUMAP(seuratObj, dims = 1:14, reduction = "integrated.dr")
seuratObj <- FindNeighbors(seuratObj, dims = 1:14, reduction = "integrated.dr")
seuratObj <- FindClusters(seuratObj, resolution = seq(0, 0.5, by = 0.05))

##choose a resolution####
clustree(seuratObj)
seuratObj$seurat_clusters <- seuratObj$SCT_snn_res.0.25
Idents(seuratObj) <- "seurat_clusters"

#visualize clusters#####
cluster_colors <- create_colors(levels(seuratObj$seurat_clusters), palette = "colorblind friendly")
p1 <- DimPlot(seuratObj, group.by = "morphotype", split.by = "species", reduction = "umap", cols = morphotype_colors)
p2 <- DimPlot(seuratObj, split.by = "species", cols = cluster_colors, label = TRUE)

umap_plot <- align_plots(p1, p2, ncol = 1)

#now find markers####
seuratObj <- PrepSCTFindMarkers(seuratObj)
marker_genes <- FindAllMarkers(
  seuratObj, 
  group.by = "seurat_clusters", 
  logfc.threshold = log2(1.5), 
  only.pos = T, 
  min.pct = 0.1
)

marker_genes <- marker_genes %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  as.data.frame() %>%
  mutate(seurat_id = gene) %>%
  dplyr::rename(gene_id = gene) %>%
  mutate(gene_id = gsub("LdCL-", "LdCL_", gene_id)) %>%
  mutate(gene_id = gsub("LdBPK-", "LdBPK_", gene_id)) %>%
  mutate(gene_id = gsub("-t42-1", "", gene_id)) %>%
  mutate(trypDB_link = ifelse(grepl("LdCL", gene_id), paste0("https://tritrypdb.org/tritrypdb/app/record/gene/", gene_id), NA)) 


genes_to_plot <- marker_genes %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 20) %>%
  pull("seurat_id") %>%
  unique()

#plot heatmap####
#gene_names <- seuratObj@assays$RNA@meta.data %>%
# rownames_to_column("rowname") %>%
# select(rowname, cellranger_name) 

heatmap_plot <- DoHeatmap_plus(seuratObj, 
                       features = genes_to_plot,
                       #feature_labels = gene_names,
                       group.by = c("seurat_clusters", "species"),
                       group.colors = list(seurat_clusters = cluster_colors)
)

final_plot <- align_plots(umap_plots, heatmap_plot, nrow = 1, widths = c(0.3, 0.7))

dir.create(plots_out_dir, showWarnings = FALSE)
ggsave(paste0(plots_out_dir, "/integration_with_atlas.pdf"), width = 8.27, height = 8.27, scale = 2)
