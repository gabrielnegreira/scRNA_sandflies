#this is an auxiliary script meant to test different resolutions
#this script find marker genes for morphotypes and seurat clusters

#prepare the environment####
rm(list = ls(all.names = TRUE))
gc()

#load libraries####
library(Seurat)
library(glmGamPoi)
library(presto)
library(MAST)
library(tidyverse)
library(clustree)
library(conflicted)
source("git_modules/scRNA_tools/scRNA_functions.R")

#solve package conflicts####
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("vars", "dplyr")
conflict_prefer("as.factor", "base")
conflict_prefer("align_plots", "ggalign")

#set parameters####
out_dir <- "../outputs/scRNA/sandflies_analysis/testing_different_resolutions/"
seuratObj <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds")

#create out dir####
dir.create(out_dir, showWarnings = FALSE)

#do different clusters####
#seuratObj <- FindClusters(seuratObj, resolution = seq(0, 1, by = 0.05), n.iter = 100, n.start = 100, random.seed = 0)

#save clustree####
clustree_plot <- clustree(seuratObj)
ggsave(paste0(out_dir, "/clustree_plot.pdf"), clustree_plot, width = 10, height = 10)

#get col names of the resolutions in the metadata####
res_key <- paste0(DefaultAssay(seuratObj), "_snn_res.")
resolutions <- grep(res_key, colnames(seuratObj@meta.data), value = TRUE)

#visualize all resolutions####
colors <- seuratObj@meta.data[,resolutions] %>%
  unlist() %>%
  unique() %>%
  create_colors()

res_plot <- DimPlot(
  seuratObj, 
  group.by = resolutions, 
  cols = colors,
  label = TRUE
)

ggsave(paste0(out_dir, "/UMAPS_different_resolutions.pdf"), res_plot, height = 8, width = 8, scale = 3)

#visualize how different resolutions behave over time.
res_per_day_plot <- seuratObj@meta.data %>%
  select(pbm_day, contains("SCT_snn_res.")) %>%
  pivot_longer(cols = -pbm_day, names_to = "resolution", values_to = "seurat_clusters") %>%
  mutate(resolution = as.numeric(gsub("SCT_snn_res.", "", resolution))) %>%
  group_by(pbm_day, resolution, seurat_clusters) %>%
  summarise(n_cells = n()) %>%
  ungroup() %>%
  tidyr::complete(pbm_day, resolution, seurat_clusters, fill = list(n_cells = 0)) %>%
  group_by(pbm_day, resolution) %>%
  mutate(prop = n_cells/sum(n_cells)) %>%
  ggplot(aes(x = pbm_day, y = prop, fill = seurat_clusters, stratum = seurat_clusters, alluvium = seurat_clusters))+
  #geom_col()+
  geom_alluvium(alpha = 0.8, decreasing = FALSE)+
  scale_fill_manual(values = colors)+
  facet_wrap(vars(resolution))

ggsave(paste0(out_dir, "/different_resolutions_per_day.pdf"), res_per_day_plot, height = 8, width = 8, scale = 2)

#plot umaps showing how clusters progress overtime in each resolution
to_plot <- FetchData(seuratObj, c("umap_1", "umap_2", "pbm_day", resolutions))

#create a background dataset for all cells
day_levels <- unique(to_plot$pbm_day)

background <- to_plot %>%
  select(umap_1, umap_2) %>%
  crossing(pbm_day = day_levels) %>%
  mutate(seurat_clusters = NA)

#needed to draw the dashed lines separating the panels
x_rng <- range(to_plot$umap_1)
x_sep <- x_rng[2] + diff(x_rng) * 0.03

plot_list <- list()
for(Resolution in resolutions){
  to_plot <- to_plot %>%
    mutate(seurat_clusters = .data[[Resolution]])
  
  #create a dataframe for the labels
  labels_df <- to_plot %>%
    group_by(seurat_clusters, pbm_day) %>%
    summarise(umap_1 = median(umap_1), umap_2 = median(umap_2), n_cells = n()) %>%
    group_by(seurat_clusters) %>%
    mutate(prop = n_cells/sum(n_cells)) %>%
    mutate(label = ifelse(prop < 0.1, NA, as.character(seurat_clusters)))
  
  
  plot_list[[Resolution]] <- ggplot(to_plot, aes(x = umap_1, y = umap_2, color = seurat_clusters)) +
    geom_point(data = background, size = 0.00001, show.legend = FALSE, color = "lightgrey") + 
    geom_point(size = 0.00001) + 
    geom_text(data = labels_df, aes(label = label), color = "black", size = 3) +
    geom_vline(xintercept = x_sep, linetype = "dashed",color = "grey40",linewidth = 0.3) +
    scale_color_manual(values = colors)+
    facet_wrap(vars(pbm_day), nrow = 1) + 
    guides(name = "Cluster", color = "none")+
    theme_void()+
    theme(legend.spacing.y = grid::unit(0, "cm"), legend.key.height = grid::unit(0.25, "cm")) +
    ggtitle(Resolution)
}

final_plot <- align_plots(!!!plot_list, ncol = 1)
ggsave(paste0(out_dir, "/umaps_clusters_per_pbm.png"), plot = final_plot, width = 4 , height = length(final_plot) * 12, scale = 3, limitsize = FALSE)

#check how morphotypes map to clusters at different resolutions
if("integration_morphotype" %in% colnames(seuratObj@meta.data)){
  plot <- seuratObj@meta.data %>%
    select(integration_morphotype, all_of(resolutions)) %>%
    pivot_longer(cols = -integration_morphotype, names_to = "resolution", values_to = "seurat_clusters") %>%
    group_by(integration_morphotype, resolution, seurat_clusters) %>%
    summarise(n_cells = n()) %>%
    ggplot(aes(x = seurat_clusters, y = n_cells, fill = integration_morphotype))+
    geom_col()+
    scale_fill_manual(values = seuratObj@misc$colors$integration_morphotype)+
    facet_wrap(vars(resolution), scales = "free_y")

  ggsave(paste0(out_dir, "/clusters_vs_morphotypes.png"), plot = plot, scale = 3)  
}
  

#now plot heatmaps####
#check marker genes####
for(Resolution in resolutions[2:length(resolutions)]){
  marker_genes <- FindAllMarkers(
    seuratObj, 
    group.by = Resolution, 
    logfc.threshold = log2(1.5), 
    only.pos = T, 
    min.pct = 0.1
  )
  if(nrow(marker_genes) == 0){
    warning(paste0("No markers found at resolution: ", Resolution))
    next
  }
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
    mutate(trypDB_link = ifelse(grepl("LdCL", gene_id), paste0("https://tritrypdb.org/tritrypdb/app/record/gene/", gene_id), NA)) %>%
    left_join(seuratObj[["RNA"]]@meta.data, by = "seurat_id", keep =  FALSE)
  
  #save excel file with marker_genes
  openxlsx::write.xlsx(marker_genes, paste0(out_dir, "/", Resolution, "_markers.xlsx"))
  
  genes_to_plot <- marker_genes %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 20) %>%
    pull("seurat_id") %>%
    unique()
  
  #plot heatmap####
  gene_names <- seuratObj@assays$RNA@meta.data %>%
    rownames_to_column("rowname") %>%
    select(rowname, cellranger_name)
  
  plot <- DoHeatmap_plus(seuratObj, 
                         features = genes_to_plot,
                         feature_labels = gene_names,
                         group.by = c(Resolution, "pbm_day"),
                         group.colors = cluster_colors
  )
  
  
  ggsave(plot = plot, filename = paste0(out_dir, "/", Resolution, "_markers_Heatmap.pdf"), height = 20, width = 30)
}




