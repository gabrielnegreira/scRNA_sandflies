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
library(shadowtext)
source("git_modules/scRNA_tools/scRNA_functions.R")
source("scRNA_analysis/env.R")
source("color_pallets.R")

#fix package conflicts
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("rowSds", "MatrixGenerics")

#set paths####
seurat_obj_paths <- list(
  Ld_obj = "../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed_backup.rds",
  Lmj_obj = "../inputs/scRNA/seurat_objects/Lmj_Atlas.rds"
)
out_dir <- "../outputs/scRNA/sandflies_analysis/integraged_with_atlas/"

conversion_table <- read_tsv("../inputs/reference_genome/Ld_sandfly_to_Lmj_one_to_one.tsv")
ids_conversion <- conversion_table %>%
  rename(Ld_id = seurat_id) %>%
  select(Lmj_ortholog, Ld_id) %>% 
  deframe()

#create output directory if needed####
dir.create(out_dir, showWarnings = FALSE)

#get objects####
seurat_list <- lapply(seurat_obj_paths, readRDS)

#remove cluster 9 from L. donovani####
seurat_list$Ld_obj <- subset(seurat_list$Ld_obj, seurat_clusters != "9")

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

#replace L.major ids for L. donovani orthologs####
counts_list$Lmj_obj <- counts_list$Lmj_obj[rownames(counts_list$Lmj_obj) %in% names(ids_conversion),]
counts_list$Ld_obj <- counts_list$Ld_obj[rownames(counts_list$Ld_obj) %in% ids_conversion,]
rownames(counts_list$Lmj_obj) <- ids_conversion[rownames(counts_list$Lmj_obj)]

#now create new seurat objects####
##this also ensures both objects are on the same seurat version####
seurat_list <- lapply(names(seurat_list), function(x){
  x <- CreateSeuratObject(counts = counts_list[[x]], meta.data = meta_list[[x]], project = x)
  return(x)
})

#merge the object####
seuratObj <- merge(seurat_list[[1]], seurat_list[[2]])

#remove old objects to free RAM
rm(seurat_list)

#set the feature metadata
seuratObj[["RNA"]]@meta.data <- feature_meta[rownames(seuratObj[["RNA"]]),]

#fix the cells metadata 
seuratObj@meta.data <- seuratObj@meta.data %>%
  select(-contains("snn_res")) %>%
  select(-contains("subcluster_of")) 

#perform the standard workflow####
seuratObj <- SCTransform(seuratObj, return.only.var.genes = FALSE)
seuratObj <- RunPCA(seuratObj)
seuratObj <- IntegrateLayers(seuratObj, normalization.method = "SCT", method = CCAIntegration)
seuratObj <- RunUMAP(seuratObj, dims = 1:30, reduction = "integrated.dr")
seuratObj <- FindNeighbors(seuratObj, dims = 1:30, reduction = "integrated.dr")
seuratObj <- FindClusters(seuratObj, resolution = seq(0, 0.5, by = 0.05))
seuratObj[["RNA"]] <- NormalizeData(seuratObj[["RNA"]]) #useful for plotting later
seuratObj[["RNA"]] <- ScaleData(seuratObj[["RNA"]])

##choose a resolution####
clustree(seuratObj)
seuratObj$integration_cluster <- seuratObj$SCT_snn_res.0.45
Idents(seuratObj) <- "integration_cluster"

##quick check on how clusters align with morphotypes
DimPlot(seuratObj, group.by = c("integration_cluster", "stages.ident"), split.by = "species")

#now we assign a cluster to a morphotype based on the Lmj reference annotation
clusters_morphotypes <- seuratObj@meta.data %>%
  filter(species == "L. major") %>%
  group_by(integration_cluster, stages.ident) %>%
  summarise(n_cells = n()) %>%
  group_by(integration_cluster) %>%
  filter(n_cells == max(n_cells)) %>%
  filter(row_number() == 1) %>%
  mutate(integration_morphotype = stages.ident) %>%
  #mutate(integration_morphotype = ifelse(integration_cluster == "8", "gamete-like", stages.ident)) %>%
  mutate(integration_morphotype = factor(integration_morphotype, levels = names(morphotype_colors))) %>%
  arrange(integration_morphotype) %>%
  group_by(integration_morphotype) %>%
  mutate(number = row_number()) %>%
  ungroup() %>%
  mutate(integration_morphotype = ifelse(number > 1, paste0(integration_morphotype, "_", number), as.character(integration_morphotype))) %>%
  select(integration_cluster, integration_morphotype) 

morphotype_levels <- clusters_morphotypes$integration_morphotype

seuratObj$integration_morphotype <- NULL
seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(clusters_morphotypes, by = "integration_cluster") %>%
  mutate(integration_morphotype = factor(integration_morphotype, levels = morphotype_levels)) %>%
  column_to_rownames("rowname")


#since late-metacyclics have 2 groups now, update the colors for them
morphotype_colors["late-metacyclics_2"] <- "green"
morphotype_colors["early-metacyclics_2"] <- "purple"

seuratObj@misc$colors$integration_cluster <- create_colors(levels(seuratObj$integration_cluster), palette = "pastel")
seuratObj@misc$colors$stages.ident <- morphotype_colors
seuratObj@misc$colors$preassigned_morphotype <- morphotype_colors
seuratObj@misc$colors$integration_morphotype <- morphotype_colors

#save seurat object
saveRDS(seuratObj, paste0(out_dir, "/Ld_Lmj_integrated.rds"))

#now find markers####
##We start by defining markers for each morphotype in each species####
seuratObj <- PrepSCTFindMarkers(seuratObj)
marker_genes <- list()
Idents(seuratObj) <- "integration_morphotype"
for(Species in unique(seuratObj$species)){
  marker_genes[["species_markers"]][[Species]] <- FindAllMarkers(
    subset(seuratObj, species == Species),
    assay = "SCT",
    group.by = "integration_morphotype",
    logfc.threshold = log2(1.5), 
    only.pos = T, 
    min.pct = 0.1,
    return.thresh = 0.05
  ) %>%
    as.data.frame() %>%
    rename(integration_morphotype = cluster) %>%
    rename(seurat_id = gene)
}

##now we find common markers between both species####
for(Morphotype in levels(seuratObj$integration_morphotype)){
  marker_genes[["common_markers"]][[Morphotype]] <- FindConservedMarkers(
    seuratObj, 
    assay = "SCT",
    ident.1 = Morphotype,
    grouping.var = "species", 
    logfc.threshold = log2(1.5), 
    only.pos = T, 
    min.pct = 0.1,
    return.thresh = 0.05
  ) %>%
    as.data.frame() %>%
    rownames_to_column("seurat_id")  
}

marker_genes[["species_markers"]] <- bind_rows(marker_genes[["species_markers"]], .id = "species")
marker_genes[["common_markers"]] <- bind_rows(marker_genes[["common_markers"]], .id = "integration_morphotype")

#define exclusive markers as markes not present int the common markers
marker_genes[["species_markers"]] <- marker_genes[["species_markers"]] %>%
  left_join(
    marker_genes[["common_markers"]] %>%
      select(integration_morphotype, seurat_id) %>%
      mutate(is_common = TRUE)
    , by = c("integration_morphotype", "seurat_id")
  ) %>%
  mutate(is_common = !is.na(is_common)) %>%
  mutate(is_exclusive = !is_common)

##append relevant metadata to the data frames####
marker_genes <- lapply(marker_genes, function(x){
  x <- x %>%
    as.data.frame() %>%
    mutate(gene_id = seurat_id) %>%
    mutate(gene_id = gsub("LdCL-", "LdCL_", gene_id)) %>%
    mutate(gene_id = gsub("LdBPK-", "LdBPK_", gene_id)) %>%
    mutate(gene_id = gsub("-t42-1", "", gene_id)) %>%
    mutate(trypDB_link = ifelse(grepl("LdCL", gene_id), paste0("https://tritrypdb.org/tritrypdb/app/record/gene/", gene_id), NA)) %>%
    left_join(seuratObj[["RNA"]]@meta.data, by = "seurat_id", keep =  FALSE)
  return(x)
})

##export the tables to excel files####
openxlsx::write.xlsx(marker_genes$common_markers, file = paste0(out_dir, "/common_morphotype_markers.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(marker_genes$species_markers, file = paste0(out_dir, "/morphotype_markers_per_species.xlsx"), overwrite = TRUE)

marker_genes$species_markers %>%
  filter(species == "L. donovani" & is_exclusive) %>%
  openxlsx::write.xlsx(file = paste0(out_dir, "/L_donovani_exclusive_morphotype_markers.xlsx"), overwrite = TRUE)

marker_genes$species_markers %>%
  filter(species == "L. major" & is_exclusive) %>%
  openxlsx::write.xlsx(file = paste0(out_dir, "/L_major_exclusive_morphotype_markers.xlsx"), overwrite = TRUE)

#save the seuratObj
saveRDS(object = seuratObj, file = paste0(out_dir, "/Ld_Lmj_integrated.rds"))

#keep only the metadata
integration_metadata <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  filter(species == "L. donovani") %>%
  select(rowname, integration_cluster, integration_morphotype)

#append metadata to sandfly seuratObj
seuratObj <- readRDS(seurat_obj_paths$Ld_obj)

if(any(grepl("integration_", colnames(seuratObj@meta.data)))){
  seuratObj@meta.data <- seuratObj@meta.data %>%
    select(-contains("integration_"))
}


seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(integration_metadata, by = "rowname", keep = FALSE) %>%
  column_to_rownames("rowname")

seuratObj@misc$colors$integration_morphotypes <- morphotype_colors

#now we attempt to split clusters with multiple morphotypes####

####get a table with the most frequent morphotype for each cluster
morpho_table <- seuratObj@meta.data %>%
  group_by(seurat_clusters, integration_morphotype) %>%
  summarise(n_cells = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(n_cells_total = sum(n_cells)) %>%
  mutate(prop = n_cells/n_cells_total) %>%
  filter(prop == max(prop)) 

####since some clusters are mixture, we will find subclusters for them
#####first, define which clusters are mixed
mix_clusters <- morpho_table %>%
  filter(prop < 0.7) %>% #so any cluster where at least 30% of the cells were assigned a different morphotype is considered a mixed cluster
  pull("seurat_clusters") %>%
  as.character()

##### then for each mixed cluster, find subclusters
for(Cluster in mix_clusters){
  seuratObj <- FindSubCluster(seuratObj, cluster = Cluster, graph.name = paste0(DefaultAssay(seuratObj),"_snn"), subcluster.name = paste0("subcluster_of_", Cluster), resolution = 0.4)
}

##### combine the results into a single column
cluster_cols <- grep("subcluster_of", colnames(seuratObj@meta.data), value = TRUE)
cluster_table <- seuratObj@meta.data[,cluster_cols, drop = FALSE]
seuratObj@meta.data$subcluster <- apply(cluster_table, 1, function(x){
  x <- as.character(x)
  counts <- table(x)
  
  if(length(counts) == 1){
    x <- x[1]
  }else{
    x <- names(counts)[counts == 1][1]
  }
  return(x)
})

####Now reassigned morphotypes
seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  select(-contains("assigned_morphotype")) %>%
  left_join(
    seuratObj@meta.data %>%
      group_by(seurat_clusters, subcluster, integration_morphotype) %>%
      summarise(n_cells = n()) %>%
      group_by(seurat_clusters) %>%
      group_by(seurat_clusters, subcluster) %>%
      filter(n_cells == max(n_cells)) %>%
      rename(assigned_morphotype = integration_morphotype) %>%
      group_by(subcluster) %>%
      filter(assigned_morphotype == assigned_morphotype[1]) %>% #in case of ties just chose one
      ungroup() %>%
      select(subcluster, assigned_morphotype) 
    , by = "subcluster"
  ) %>%
  column_to_rownames("rowname")

#set factor level for annotations####
seuratObj@meta.data$assigned_morphotype <- factor(seuratObj@meta.data$assigned_morphotype, levels = names(morphotype_colors))

saveRDS(seuratObj, seurat_obj_paths$Ld_obj)

#check the new anotation####
DimPlot(seuratObj, group.by = c("seurat_clusters", "integration_morphotype", "assigned_morphotype"), cols = c(seuratObj@misc$colors$seurat_clusters, seuratObj@misc$colors$integration_morphotype))

