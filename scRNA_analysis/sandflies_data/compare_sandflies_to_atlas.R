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
marker_genes$species_markers %>%
  filter(species == "L. donovani" & is_exclusive) %>%
  openxlsx::write.xlsx(file = paste0(out_dir, "/L_donovani_exclusive_morphotype_markers.xlsx"), overwrite = TRUE)

marker_genes$species_markers %>%
  filter(species == "L. major" & is_exclusive) %>%
  openxlsx::write.xlsx(file = paste0(out_dir, "/L_major_exclusive_morphotype_markers.xlsx"), overwrite = TRUE)


#plots####
##visualize clusters#####
to_plot <- seuratObj %>%
  FetchData(c("umap_1", "umap_2", "integration_cluster", "stages.ident", "species")) %>%
  filter(species == "L. major")

umap_plots <- list()
for(Category in c("integration_cluster", "stages.ident")){
  plot <- to_plot %>%
    ggplot(aes(x = umap_1, y = umap_2, color = .data[[Category]]))+
    geom_point(size = 0.00001)+
    scale_color_manual(
      values = seuratObj@misc$colors[[Category]],
      name = c(integration_cluster = "cluster", stages.ident = "atlas\nmorphotype")[Category])+
    guides(color = guide_legend(override.aes = list(size = 3)))+
    cowplot::theme_cowplot()
  
  if(Category == "integration_cluster"){
    labels <- to_plot %>%
      group_by(integration_cluster) %>%
      summarise(umap_1 = median(umap_1), umap_2 = median(umap_2)) 
    plot <- plot+ 
      geom_shadowtext(
        data = labels, 
        aes(label = integration_cluster), 
        color = "white", 
        bg.colour = "black", 
        bg.r = 0.1,
        show.legend = FALSE
        )
  }
  
  umap_plots[[Category]] <- plot
}

#plot stage ident per cluster
stage_per_cluster_plot <- seuratObj@meta.data %>%
  filter(species == "L. major") %>%
  group_by(integration_cluster, stages.ident) %>%
  summarise(n_cells = n()) %>%
  ggplot(aes(x = integration_cluster, y = n_cells, fill = stages.ident))+
  geom_col()+
  scale_fill_manual(values = morphotype_colors)+
  ggtitle("Morphotypes in L. major")+
  labs(x = "cluster", y = "Number of cells", fill = "atlas\nmorphotype")

labels <- clusters_morphotypes %>%
  group_by(integration_morphotype) %>%
  summarise(
    suffix = ifelse(n() > 1, "clusters: ", "cluster: "),
    cluster_label = paste0(suffix, paste0(integration_cluster, collapse = ", "))) %>%
  mutate(label = paste0(integration_morphotype, " (", cluster_label, ")")) %>%
  select(integration_morphotype, label)

umap_plots[[length(umap_plots) + 1]] <- DimPlot(seuratObj, group.by = "integration_morphotype", split.by = "species")+
  scale_color_manual(
    values = seuratObj@misc$colors$integration_morphotype,
    breaks = labels$integration_morphotype, 
    labels = labels$label
    )


##plot venn Diagrams####
ven_list <- marker_genes$species_markers %>%
  group_by(species, integration_morphotype, is_common) %>%
  summarise(n_genes = n())
  
  



#check how many common and how many species specfic there are
to_plot <- marker_genes$species_markers %>%
  select(species, integration_morphotype, seurat_id, avg_log2FC, is_common) %>%
  pivot_wider(names_from = species, values_from = avg_log2FC) %>%
  mutate(`L. donovani` = ifelse(is.na( `L. donovani`), 0,  `L. donovani`)) %>%
  mutate(`L. major` = ifelse(is.na( `L. major`), 0,  `L. major`)) %>%
  rowwise() %>%
  mutate(both_express = `L. donovani` != 0 & `L. major` != 0)

#visualize it
to_plot %>%
  ggplot(aes(x = `L. donovani`, y = `L. major`, color = is_common))+
  geom_point()+
  geom_smooth(data = filter(to_plot, is_common), method = "lm", color = "blue", se = FALSE)+
  scale_x_continuous(transform = "log10")+
  scale_y_continuous(transform = "log10")+
  facet_wrap(vars(integration_morphotype), scales = "free")



#plot violing with morphotype modules####
  
morpho_module_features <- marker_genes %>%
  group_by(integration_morphotype) %>%
  summarise(seurat_ids = list(seurat_id)) %>%
  deframe()

seuratObj <- AddModuleScore(
  seuratObj, 
  features = morpho_module_features, 
  name = paste0("module_", names(morpho_module_features))
  )


vln_modules <- seuratObj@meta.data %>%
  select(species, integration_morphotype, contains("module_")) %>%
  pivot_longer(cols = -c(species, integration_morphotype), names_to = "module", values_to = "expression") %>%
  mutate(module = sub("[0-9]$", "", module)) %>%
  mutate(module = gsub("module_procyclics-to-nectomonads1", "module_procyclics-to-nectomonads", module)) %>%
  mutate(module_level = gsub("module_", "", module)) %>%
  mutate(module_level = factor(module_level, levels = levels(integration_morphotype))) %>%
  mutate(module = fct_reorder(module, as.integer(module_level))) %>%
  group_by(species, integration_morphotype, module) %>%
  mutate(expression = expression + rnorm(n())/1e5) %>%
  ggplot(aes(x = integration_morphotype, y = expression, fill = species, group = paste0(integration_morphotype, species)))+
  #geom_violin(scale = "width")+
  geom_boxplot(outliers = FALSE)+
  facet_wrap(vars(module), scales = "free_y")+
  theme(axis.text = element_text(angle = 45, hjust = 1))



#append metadata
VlnPlot(seuratObj, features = "LdCL-230019430-t42-1", split.by = "species", group.by = "integration_morphotype", assay = "RNA")

#build figure panel####
figure_panel <- list()
figure_panel[["A"]] <- umap_plots[[1]] + ggtitle("L. major only")
figure_panel[["B"]] <- stage_per_cluster_plot
figure_panel[["C"]] <- umap_plots[[3]]
figure_panel[["D"]] <- heatmap_plot
figure_panel[["E"]] <- vln_modules

#free labels from alignment
figure_panel <- lapply(figure_panel, free_align)

#reduce color legends
figure_panel <- lapply(figure_panel, function(x){
  x <- x & guides(fill = guide_legend(
    keyheight = grid::unit(0.3, "cm"),
    keywidth  = grid::unit(0.3, "cm")
  )) &
    theme(
      legend.text = element_text(size = 8),
      legend.title = element_text(size = 9)
    )
  return(x)
})

figure_panel[["A-C"]] <- align_plots(figure_panel[["A"]], figure_panel[["B"]], figure_panel[["C"]], nrow = 1, widths = c(0.25, 0.25, 0.5))
figure_panel[["A-E"]] <- align_plots(figure_panel[["A-C"]], figure_panel[["D"]], figure_panel[["E"]], ncol = 1, heights = c(0.2, 0.4, 0.4))

final_plot <- figure_panel[["A-E"]] + layout_tags("A")

ggsave(paste0(out_dir, "/main_figures.pdf"), final_plot, width = 8.27, height = 10, scale = 2)

#save the seuratObj
saveRDS(object = seuratObj, file = paste0(out_dir, "/Ld_Lmj_integrated.rds"))

#keep only the metadata
integration_metadata <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  filter(species == "L. donovani") %>%
  select(rowname, integration_cluster, integration_morphotype)

#append metadata to sandfly seuratObj
seuratObj <- readRDS(seurat_obj_paths$Ld_obj)

seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(integration_metadata, by = "rowname", keep = FALSE) %>%
  column_to_rownames("rowname")

seuratObj@misc$colors$integrated_morphotypes <- morphotype_colors

saveRDS(seuratObj, seurat_obj_paths$Ld_obj)

#check the new anotation####
DimPlot(seuratObj, group.by = c("seurat_clusters", "integration_morphotype"), cols = c(seuratObj@misc$colors$seurat_clusters, seuratObj@misc$colors$integrated_morphotype))



