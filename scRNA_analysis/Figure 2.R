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
library(ggvenn)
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
seuratObj <- readRDS("../outputs/scRNA/sandflies_analysis/integraged_with_atlas/Ld_Lmj_integrated.rds")

#get markers
all_markers <- openxlsx::read.xlsx("../outputs/scRNA/sandflies_analysis/integraged_with_atlas/morphotype_markers_per_species.xlsx")
common_markers <- openxlsx::read.xlsx("../outputs/scRNA/sandflies_analysis/integraged_with_atlas/common_morphotype_markers.xlsx")

#fix factor levels
all_markers$integration_morphotype <- factor(all_markers$integration_morphotype, levels = levels(seuratObj$integration_morphotype))
common_markers$integration_morphotype <- factor(common_markers$integration_morphotype, levels = levels(seuratObj$integration_morphotype))

#update colors
seuratObj@misc$colors$integration_morphotype <- morphotype_colors
seuratObj@misc$colors$pbm_day <- pbm_day_colors
seuratObj@misc$colors$seurat_clusters <- seurat_cluster_colors
seuratObj@misc$colors$species <- species_colors

#plots####
##check how well clusters align with morphotypes in the L. major atlas#####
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

#plot stage ident per cluster####
stage_per_cluster_plot <- seuratObj@meta.data %>%
  filter(species == "L. major") %>%
  group_by(integration_cluster, stages.ident) %>%
  summarise(n_cells = n()) %>%
  ggplot(aes(x = integration_cluster, y = n_cells, fill = stages.ident))+
  geom_col()+
  scale_fill_manual(values = morphotype_colors)+
  ggtitle("Morphotypes in L. major")+
  labs(x = "cluster", y = "Number of cells", fill = "atlas\nmorphotype")

#plot umap showing morphotypes in both L.donovani and L.major
labels <- seuratObj@meta.data %>%
  select(integration_cluster, integration_morphotype) %>%
  distinct() %>%
  group_by(integration_morphotype) %>%
  summarise(
    suffix = ifelse(n() > 1, "clusters: ", "cluster: "),
    cluster_label = paste0(suffix, paste0(integration_cluster, collapse = ", "))) %>%
  mutate(label = paste0(integration_morphotype, " (", cluster_label, ")")) %>%
  select(integration_morphotype, label)

umap_plots[[3]] <- DimPlot(seuratObj, group.by = "integration_morphotype", split.by = "species")+
  scale_color_manual(
    values = seuratObj@misc$colors$integration_morphotype,
    breaks = labels$integration_morphotype, 
    labels = labels$label
  )



#plot correlation between morphotype markers in both species####
to_plot <- all_markers %>%
  select(species, integration_morphotype, seurat_id, avg_log2FC, is_common) %>%
  pivot_wider(names_from = species, values_from = avg_log2FC) %>%
  mutate(`L. donovani` = ifelse(is.na( `L. donovani`), 0,  `L. donovani`)) %>%
  mutate(`L. major` = ifelse(is.na( `L. major`), 0,  `L. major`)) %>%
  rowwise() %>%
  mutate(both_express = `L. donovani` != 0 & `L. major` != 0) %>%
  filter(integration_morphotype != "early-metacyclics_2") %>%
  mutate(integration_morphotype = droplevels(integration_morphotype))


#calculate pearson
cor_data <- to_plot %>%
  filter(is_common) %>%
  group_by(integration_morphotype) %>%
  summarise(
    p_cor = cor(`L. donovani`, `L. major`),
    `L. donovani` = max(`L. donovani`)*0.95,
    `L. major` = max(`L. major`)*0.95
  ) %>%
  mutate(is_common = TRUE) %>%
  mutate(both_express = TRUE) %>%
  mutate(p_cor = round(p_cor, 2))

correlation_plot <- to_plot %>%
  ggplot(aes(x = `L. donovani`, y = `L. major`, color = both_express))+
  geom_point()+
  geom_smooth(data = filter(to_plot, is_common), method = "lm", color = "blue", se = FALSE)+
  geom_label(data = cor_data, aes(label = p_cor))+
  scale_x_continuous(transform = "log10")+
  scale_y_continuous(transform = "log10")+
  facet_wrap(vars(integration_morphotype), scales = "free", nrow = 1)

#plot venn diagrams with markers for each morphotype####
##first get a list with markers for each morphotype in each species####
markers_list <- all_markers
markers_list <- lapply(
  split(markers_list, markers_list$integration_morphotype),
  function(morphotype_df) {
    split(morphotype_df$seurat_id, morphotype_df$species)
  }
)

venn_plots <- list()
for(Morphotype in names(markers_list)){
  if(length(markers_list[[Morphotype]]) == 1){
    next
  }
  venn_plots[[Morphotype]] <- ggvenn(markers_list[[Morphotype]], fill_color = seuratObj@misc$colors$species) + 
    ggtitle(Morphotype)
}

venn_plots <- align_plots(!!!venn_plots, nrow = 1)

#plot violing with morphotype modules####
morpho_module_features <- common_markers %>%
  filter(integration_morphotype != "early-metacyclics_2") %>%
  mutate(integration_morphotype = droplevels(integration_morphotype)) %>%
  group_by(integration_morphotype) %>%
  summarise(seurat_ids = list(seurat_id)) %>%
  deframe()

seuratObj@meta.data <- seuratObj@meta.data %>%
  select(-contains("module_"))

seuratObj <- AddModuleScore(
  seuratObj, 
  features = morpho_module_features, 
  name = paste0("module_", names(morpho_module_features))
)


vln_modules <- seuratObj@meta.data %>%
  filter(integration_morphotype != "early-metacyclics_2") %>%
  mutate(integration_morphotype = droplevels(integration_morphotype)) %>%
  select(species, integration_morphotype, contains("module_")) %>%
  pivot_longer(cols = -c(species, integration_morphotype), names_to = "module", values_to = "expression") %>%
  mutate(module = sub("[0-9]$", "", module)) %>%
  mutate(module = gsub("s1", "s", module)) %>%
  mutate(module = gsub("21", "2", module)) %>%
  mutate(module = gsub("module_", "", module)) %>%
  mutate(module = gsub("module_", "", module)) %>%
  mutate(module = factor(paste0("aggr_markers_of:\n", module), levels = paste0("aggr_markers_of:\n", levels(integration_morphotype)))) %>%
  #mutate(module = paste0("aggr_markers_of:\n", module)) %>%
  group_by(species, integration_morphotype, module) %>%
  mutate(expression = expression + rnorm(n())/1e5) %>%
  ggplot(aes(x = integration_morphotype, y = expression, fill = species, group = paste0(integration_morphotype, species)))+
  #geom_violin(scale = "width")+
  geom_boxplot(outliers = FALSE)+
  facet_wrap(vars(module), scales = "free_y", nrow = 1)+
  theme(axis.text = element_text(angle = 45, hjust = 1))

#plot key metacyclics markers####
lm_exclusives <- c(
  "hydrophilic acylated surface protein b",
  "hypothetical protein.1033",
  "lipase, putative"
)

ld_exclusives <- c(
  "META domain containing protein, putative",
  "FYVE zinc finger containing protein, putative",
  "Tryptophan/tyrosine permease family/Transmembrane amino acid transporter protein, putative"
)

common <- c(
  "small hydrophilic endoplasmic reticulum-associated protein 1 (sherp1)",
  "hypothetical protein.2259",
  "paraflagellar rod component, putative.1"
)

markers_list <- list(common = common, ld_exclusives = ld_exclusives, lm_exclusives = lm_exclusives)

key_meta_markers_plot <- list()
for(Type in names(markers_list)){
  
  features_to_plot <- seuratObj[["RNA"]]@meta.data %>%
    filter(cellranger_name %in% markers_list[[Type]])
  
  plot_list <- list()
  for(Feature in unique(features_to_plot$seurat_id)){
    data_to_plot <- features_to_plot %>%
      filter(seurat_id == Feature)
    
    plot_list[[Feature]] <- VlnPlot(
      seuratObj, 
      features = data_to_plot$seurat_id, 
      split.by = "species", 
      group.by = "integration_morphotype", 
      assay = "RNA", 
      layer = "data", 
      cols = seuratObj@misc$colors$species,
      pt.size = 0
    ) + 
      ggtitle(data_to_plot$cellranger_name) +
      theme(title = element_text(size = 8))
    
  }
  key_meta_markers_plot[[Type]] <- align_plots(!!!plot_list, nrow = 1) + layout_title(Type)
}
key_meta_markers_plot[[Type]]

#build figure panel####
figure_panel <- list()
figure_panel[["A"]] <- umap_plots[[3]]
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



