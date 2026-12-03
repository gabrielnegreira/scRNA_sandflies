#script to plot the figure 1 pannel
#clean the environment
rm(list = ls(all.names = TRUE))
gc()

#libraries#####
library(tidyverse)
library(ggalign)
library(ggrepel)
library(ggalluvial)
library(ggpubr)
library(Seurat)
library(stringr)
library(conflicted)
source("git_modules/scRNA_tools/scRNA_functions.R")
source("color_pallets.R")

#set defaults
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("align_plots", "ggalign")
conflict_prefer("unname", "base")
conflict_prefer("crossing", "tidyr")

#get the seurat object
Ld_obj <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds")
Ld_integrated <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/Ld_Lmj_integrated.rds")

#update colors
Ld_obj@misc$colors$integration_morphotype <- morphotype_colors
Ld_obj@misc$colors$pbm_day <- pbm_day_colors
Ld_obj@misc$colors$seurat_clusters <- seurat_cluster_colors
Ld_integrated@misc$colors$integration_morphotype <- morphotype_colors
Ld_integrated@misc$colors$pbm_day <- pbm_day_colors
Ld_integrated@misc$colors$seurat_clusters <- seurat_cluster_colors

#get cluster markers
#cluster_markers <- openxlsx::read.xlsx(paste0("../outputs/scRNA/sandflies_analysis/testing_different_resolutions/SCT_snn_res.", resolution_to_use, "_markers.xlsx")) %>%
cluster_markers <- openxlsx::read.xlsx("../outputs/scRNA/sandflies_analysis/Heatmaps/seurat_clusters_markers.xlsx") %>%
  mutate(feature_id = gsub("_", "-", seurat_id))

Ld_exclusive_markers <- openxlsx::read.xlsx("../outputs/scRNA/sandflies_analysis/integraged_with_atlas/L_donovani_exclusive_morphotype_markers.xlsx")

#plot cluster umap####
umaps <- list()
umaps[[1]] <- DimPlot(Ld_obj, group.by = "pbm_day", cols = Ld_obj@misc$colors$pbm_day, label = TRUE) + 
  ggtitle("Clusters") +
  theme(legend.position = "top")

#plot umap per day####
to_plot <- Embeddings(Ld_obj, reduction = "umap") %>%
  as.data.frame() %>%
  rownames_to_column("cell") %>%
  left_join(
    Ld_obj@meta.data %>%
      rownames_to_column("cell")
    , by = "cell")

#create a background dataset for all cells
day_levels <- unique(to_plot$pbm_day)

background <- to_plot %>%
  select(cell, umap_1, umap_2) %>%
  crossing(pbm_day = day_levels) %>%
  mutate(seurat_clusters = NA)

#needed to draw the dashed lines separating the panels
x_rng <- range(to_plot$umap_1)
x_sep <- x_rng[2] + diff(x_rng) * 0.03

#create a dataframe for the labels
labels_df <- to_plot %>%
  group_by(seurat_clusters, pbm_day) %>%
  summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), n_cells = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n_cells/sum(n_cells)) %>%
  mutate(label = ifelse(prop < 0.1, NA, as.character(seurat_clusters)))

umap_per_day <- ggplot(to_plot, aes(x = umap_1, y = umap_2, color = seurat_clusters))+
  geom_point(data = background, size = 0.00001, show.legend = FALSE, color = "lightgrey") + 
  geom_point(size = 0.00001) + 
  geom_text(data = labels_df, aes(label = label), color = "black", size = 3)+
  geom_vline(xintercept = x_sep, linetype = "dashed",color = "grey40",linewidth = 0.3) +
  facet_wrap(vars(pbm_day), nrow = 1) + 
  scale_color_manual(values = Ld_obj@misc$colors$seurat_clusters)+
  guides(name = "Cluster", color = "none")+
  theme_void()+
  theme(legend.spacing.y = grid::unit(0, "cm"), legend.key.height = grid::unit(0.25, "cm"))

#plot clusters per day####
clusters_per_day <- Ld_obj@meta.data %>%
  select(pbm_day, seurat_clusters)%>%
  group_by(pbm_day, seurat_clusters)%>%
  summarise(ncells = n(), .groups = "drop") %>%
  complete(pbm_day, seurat_clusters, fill = list(ncells = 0)) %>%
  group_by(pbm_day) %>%
  mutate(percent = ncells/sum(ncells)) %>%
  mutate(percent_text = paste0(round(percent*100, 1), "%"))%>%
  mutate(percent_text = ifelse(percent < 0.1, NA, percent_text)) %>%
  ggplot(aes(x = pbm_day, alluvium = seurat_clusters, stratum = seurat_clusters, y = percent, fill = seurat_clusters, label = percent_text))+
  geom_alluvium(alpha = 0.8, decreasing = FALSE)+geom_text_repel(stat = "stratum", decreasing = FALSE, direction = "y", nudge_x = 0.1)+
  labs(fill = "Cluster", x = NULL, y = "Percentage")+
  scale_fill_manual(values = Ld_obj@misc$colors$seurat_clusters)+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

#plot integration umap####
umaps[[2]] <- DimPlot(Ld_integrated, split.by = "species", group.by = "integration_morphotype", cols = Ld_integrated@misc$colors$integration_morphotype)

#plot how that translate into morphotypes####
umaps[[3]] <- DimPlot(Ld_obj, group.by = c("integration_morphotype", "assigned_morphotype", "atlas.stages.ident"), cols = Ld_obj@misc$colors$integrated_morphotypes, ncol = 1)

#plot cluster to morphotype columns#####
seuratObj@meta.data %>%
  mutate(integration_morphotype = assigned_morphotype) %>%
  group_by(pbm_day, seurat_clusters, integration_morphotype) %>%
  summarise(n_cells = n()) %>%
  ggplot(aes(x = seurat_clusters, y = n_cells, fill = integration_morphotype))+
  geom_col()+
  scale_fill_manual(values = seuratObj@misc$colors$integration_morphotype)

#check which clusters expresse the L.donovani exclusive markers
markers_list <- Ld_exclusive_markers %>%
  group_by(integration_morphotype) %>%
  arrange(desc(avg_log2FC)) %>%
  slice_head(n = 10) %>%
  select(integration_morphotype, seurat_id) %>%
  summarise(features = list(seurat_id)) %>%
  deframe()

seuratObj <- AddModuleScore(seuratObj, markers_list, name = paste0("module_", names(markers_list)))
features_to_plot <- grep("module_", colnames(seuratObj@meta.data), value = TRUE)

VlnPlot(seuratObj, features = features_to_plot, group.by = "seurat_clusters", cols = seuratObj@misc$colors$seurat_clusters, pt.size = 0)

#plot cluster marker genes####
features_to_plot <- cluster_markers %>%
  mutate(cluster = factor(cluster, levels = levels(Ld_obj@meta.data$seurat_clusters))) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 20) %>%
  pull(feature_id)

feature_labels <- Ld_obj[["RNA"]]@meta.data %>%
  select(seurat_id, cellranger_name) 

cluster_markers_plot <- DoHeatmap_plus(
  Ld_obj = Ld_obj,
  features = unique(features_to_plot),
  group.by = c("seurat_clusters", "pbm_day", "integration_morphotype"),
  group.colors = Ld_obj@misc$colors,
  feature_labels = feature_labels,
  feature_label_size = 4,
  feature_labels_max_char = 50
)


#plot sherp violin####

#plot sherp ordered by expression
sherp_id <- Ld_obj[["RNA"]]@meta.data %>%
  filter(grepl("sherp", cellranger_name)) %>%
  rownames()

to_plot <- FetchData(Ld_obj, c(sherp_id, "seurat_clusters"), assay = "RNA") %>%
  rownames_to_column("cell") %>%
  pivot_longer(cols = -c(cell, seurat_clusters), names_to = "feature", values_to = "expression")

cluster_order <- to_plot %>%
  group_by(seurat_clusters, feature) %>%
  summarise(mean_expression = mean(expression[which(expression != 0)])) %>%
  arrange(mean_expression) %>%
  pull(seurat_clusters) %>%
  as.character()

to_plot$seurat_clusters <- factor(to_plot$seurat_clusters, levels = cluster_order)

sherp_violin <- to_plot %>%
  group_by(seurat_clusters, feature) %>%
  ggplot(aes(x = seurat_clusters, y = expression, fill = seurat_clusters))+
  geom_violin(scale = "width")+
  geom_jitter(size = 0.0001, show.legend = FALSE)+
  scale_fill_manual(values = Ld_obj@misc$colors$seurat_clusters, name = NULL)+
  ggtitle(paste0("SHERP (", sherp_id, ")"))+
  cowplot::theme_cowplot()


#temporary: plot top 10 markers from Catta-Preta et al 2024####
##get the markers table
Lmj_markers <- read_tsv("../inputs/external_data/markers_from_Lmj_atlas_formatted.tsv")

##get the corresponding L. donovani orthologs
Lmj_to_Ld <- read_tsv("../inputs/reference_genome/TripDB_based_orthologs_for_LdCL.tsv")
Lmj_to_Ld <- Lmj_to_Ld %>%
  select(seurat_id, Lmj_orthologs) %>%
  separate_rows(Lmj_orthologs, sep = ",") %>%
  group_by(Lmj_orthologs) %>%
  summarise(seurat_id = paste0(seurat_id, collapse = ","))

##append the orthologs
Lmj_markers <- Lmj_markers %>%
  select(cluster, geneID, avg_log2FC) %>%
  rename(Lmj_orthologs = geneID) %>%
  left_join(Lmj_to_Ld, by = "Lmj_orthologs")

markers_to_plot <- Lmj_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 12) %>%
  separate_rows(seurat_id, sep = ",")

plot_list <- list()
for(Cluster in unique(markers_to_plot$cluster)){
  markers_subset <- filter(markers_to_plot, cluster == Cluster)
  
  to_plot <- FetchData(Ld_obj, vars = c(unique(markers_subset$seurat_id), "seurat_clusters", "integration_morphotype"), assay = "RNA", layer = "data") %>%
    as.data.frame() %>%
    rownames_to_column("cell") %>%
    pivot_longer(cols = contains("Ld"), names_to = "seurat_id", values_to = "expression") %>%
    left_join(
      Ld_obj[["RNA"]]@meta.data %>%
        select(seurat_id, cellranger_name)
      , by = "seurat_id"
    )
  
  plot_list[[Cluster]] <- to_plot %>%
    group_by(seurat_clusters, seurat_id) %>%
    mutate(expression = expression + (rnorm(n = n()) / 1e5)) %>% #add noise to mimic seurat's VlnPlot behaviour
    ggplot(aes(x = seurat_clusters, y = expression, fill = seurat_clusters))+
    geom_violin(scale = "width")+
    #geom_jitter(size = 0.00001) +
    ggtitle(paste("Markers of", Cluster)) +
    labs(fill = "cluster")+
    scale_fill_manual(values = Ld_obj@misc$colors$seurat_clusters)+
    facet_wrap(vars(cellranger_name))
}

markers_violins <- ggalign::align_plots(!!!plot_list)


#plot markers as module
Lmj_modules <- Lmj_markers %>%
  filter(!is.na(seurat_id)) %>% #removes markers with no L. donovani orthologs
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  select(cluster, seurat_id) %>%
  mutate(cluster = tolower(cluster)) %>%
  mutate(cluster = trimws(gsub("\\([^)]*\\)", "", cluster))) %>%
  mutate(cluster = gsub(".*- ", "", cluster)) %>%
  mutate(cluster = gsub("pro-to-necto", "procyclics-to-nectomonad", cluster)) %>%
  mutate(cluster = paste0(cluster, "s")) %>%
  mutate(cluster = gsub("new clusters", "new cluster", cluster)) %>%
  separate_rows(seurat_id, sep = ",") %>%
  group_by(cluster) %>%
  summarise(seurat_ids = list(seurat_id)) %>%
  deframe()

Ld_obj <- AddModuleScore(
  Ld_obj, 
  assay = "RNA",
  features = Lmj_modules, 
  name = paste0("module_", names(Lmj_modules))
)

features_to_plot <- colnames(Ld_obj@meta.data)
features_to_plot <- grep("module_", features_to_plot, value = TRUE)

scCustomize::FeaturePlot_scCustom(Ld_obj, features = features_to_plot, na_cutoff = 0.5)

#format the umap plots
umaps <- lapply(umaps, function(x){
  x <- x +
    scale_x_continuous(breaks = NULL, name = "UMAP 1") +
    scale_y_continuous(breaks = NULL, name = "UMAP 2") +
    ggtitle(NULL)
  return(x)
})


#now build the main figure panel
panel_list <- list()
panel_list[["A"]] <- umaps[[1]]
panel_list[["B"]] <- umap_per_day
panel_list[["C"]] <- clusters_per_day
panel_list[["D"]] <- cluster_markers_plot
panel_list[["E"]] <- sherp_violin
panel_list[["F"]] <- NULL
panel_list[["G"]] <- NULL


#remove label-base alignment
panel_list <- lapply(panel_list, free_lab)

#build sub panels
panel_list[["A-C"]] <- align_plots(panel_list[["A"]], panel_list[["B"]], panel_list[["C"]], nrow = 1, widths = c(0.15, 0.55, 0.2))
panel_list[["E-G"]] <- align_plots(panel_list[["E"]], panel_list[["F"]], panel_list[["G"]], ncol = 1)
panel_list[["D-G"]] <- align_plots(panel_list[["D"]], panel_list[["E-G"]], nrow = 1, widths = c(0.6, 0.4))
panel_list[["A-G"]] <- align_plots(free_align(panel_list[["A-C"]]), free_align(panel_list[["D-G"]]), ncol = 1, heights = c(0.25, 0.75))


final_plot <- panel_list[["A-G"]] + layout_tags("A")

#save the figure
dir.create("../Figures")
ggsave("../Figures/Figure1.pdf", final_plot, width = 8.27, height = 8.27, scale = 2)

#temporary: export violin markers
ggsave("../Figures/vln_key_markers.pdf", markers_violins, width = 15, height = 11, scale = 4, limitsize = FALSE)

