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
library(metap)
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

#specify the original clusters####
meta_list <- lapply(meta_list, function(x){
  x$original_cluster <- x$seurat_clusters
  return(x)
})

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
seuratObj <- NormalizeData(seuratObj) #useful for plotting later
seuratObj <- ScaleData(seuratObj)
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

umap_plots <- align_plots(p1, p2, ncol = 1)

#now find markers####
seuratObj <- PrepSCTFindMarkers(seuratObj)
marker_genes <- list()
for(Cluster in levels(seuratObj$seurat_clusters)){
  df <- FindConservedMarkers(
    seuratObj, 
    assay = "SCT",
    ident.1 = Cluster,
    grouping.var = "species", 
    logfc.threshold = log2(1.5), 
    only.pos = T, 
    min.pct = 0.1
  )
  df <- rownames_to_column(df, "feature")
  marker_genes[[Cluster]] <- df
}
marker_genes <- bind_rows(marker_genes, .id = "cluster")

#temporary check
marker_genes %>%
  ggplot(aes(x = `L. donovani_avg_log2FC`, y = `L. major_avg_log2FC`))+
  geom_point()+
  geom_smooth(aes(group = cluster), method = "lm")+
  scale_x_continuous(transform = "log10")+
  scale_y_continuous(transform = "log10")+
  facet_wrap(vars(cluster))

heatmap_plot <- DoHeatmap_plus(seuratObj, 
                       features = marker_genes$feature,
                       #feature_labels = gene_names,
                       group.by = c("seurat_clusters", "species"),
                       group.colors = list(seurat_clusters = cluster_colors)
)

final_plot <- align_plots(umap_plots, heatmap_plot, nrow = 1, widths = c(0.3, 0.7))

dir.create(plots_out_dir, showWarnings = FALSE)
ggsave(paste0(plots_out_dir, "/integration_with_atlas.pdf"), final_plot, width = 8.27, height = 3, scale = 4)
