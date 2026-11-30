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

#fix package conflicts
conflict_prefer("rename", "dplyr")
conflict_prefer("filter", "dplyr")
conflict_prefer("rowSds", "MatrixGenerics")
#set paths#### 
cellranger_outs_path <- "../inputs/scRNA/cellranger_outputs/sandfly_data/"
out_seurat_path <- "../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed.rds"
out_dir <- "../outputs/scRNA/sandflies_analysis/"

#get additional data####
Ld_to_Lmj <- read_tsv(Lmj_to_Ld_sandflies)
dirs <- list.dirs(cellranger_outs_path, recursive = FALSE)

#set parameters####
pca_dims <- 1:14

#create output dir
dir.create(paste0(out_dir, "/UMAPS"), showWarnings = FALSE, recursive = TRUE)

#read counts into seurat objects####
objects <- list()
for(dir in dirs){
  #get count matrix from cellranger outputs
  library <- basename(dir)
  counts <- Read10X(paste0(dir, "/filtered_feature_bc_matrix"), gene.column = 1)
  
  #create seurat object
  objects[[library]] <- CreateSeuratObject(counts, min.cells = 2, min.features = 200, project = library)
  
  #create metadata for features
  ##get the gene names set in cellranger (thus, from the genome annotation)
  cellranger_names <- Read10X(paste0(dir, "/filtered_feature_bc_matrix"), gene.column = 2) %>%
    rownames()
  
  #format it to include a list of ids compatible with seurat
  cellranger_names <- data.frame(cellranger_id = rownames(counts), cellranger_name = cellranger_names) %>%
    mutate(seurat_id = gsub("_", "-", cellranger_id)) %>%
    mutate(mean_counts = rowMeans(counts)[cellranger_id]) %>%
    mutate(sd_counts = MatrixGenerics::rowSds(counts)[cellranger_id])
  
  #create the metadata
  objects[[library]][["RNA"]]@meta.data <- data.frame(seurat_id = rownames(objects[[library]])) %>%
    left_join(cellranger_names, by = "seurat_id") %>%
    mutate(rowname = seurat_id) %>%
    column_to_rownames("rowname")
}

#flag doublets (time-consuming)####
objects <- lapply(objects, function(x){
  doublets <- scDblFinder(x[["RNA"]]@layers$counts)
  x@meta.data <- cbind(x@meta.data, doublets@colData)
  return(x)
  }
)  

#flag outlier cells####
objects <- lapply(objects, function(x){
  x[["percent_mito"]] <- PercentageFeatureSet(x, pattern = "LdBPK-37")
  return(x)
}
)

#save metadata (so I can inspect removed cells if needed)
metadata <- lapply(objects, function(x){
  x@meta.data <- x@meta.data %>%
    rownames_to_column("barcode")
  return(x@meta.data)
})  %>%
  bind_rows() %>%
  rename(library = orig.ident)

#remove outliers and doublets
objects <- lapply(objects, function(x){
  x <- subset(x, !percent_mito %in% boxplot.stats(percent_mito)$out) #removes outliers for percentage of mitochondrial RNA
  x <- subset(x, !nCount_RNA %in% boxplot.stats(nCount_RNA)$out) #removes outliers for percentage of mitochondrial RNA
  x <- subset(x, scDblFinder.class == "singlet") #remove doublets
})

#flag non-amastigotes from day 0####
#microscopy inspection of the day 0 sample showed a mix of amastigote and free-promastigotes. We attempt to remove the promastigotes here.
#for that we map the day 0 library to the L.maj reference and keep only the cells flagged as amastigotes
#start by getting a L. donovani to L. major gene convertion table
Ld_to_Lmj <- Ld_to_Lmj %>% 
  select(seurat_id, Lmj_ortholog) %>%
  distinct() %>%
  deframe()

##map the object to the atlas
objects$`107706-001-001` <- meta_from_ref(
  query_obj = objects$`107706-001-001`,
  ref_obj = readRDS(Lmj_ref_obj),
  dims = pca_dims,
  metadata_to_extract = "stages.ident",
  prefix = "atlas.",
  #normalization_method = "SCT",
  id_conversion = Ld_to_Lmj
)

#update the saved metadata
metadata <- metadata %>%
  left_join(
    objects$`107706-001-001`@meta.data %>%
      rownames_to_column("barcode") %>%
      rename(library = orig.ident) %>%
      select(library, barcode, contains("atlas."))
    , by = c("library", "barcode") 
    ) 

#save metadata to disk
write_tsv(metadata, file = paste0(out_dir, "/cells_metadata_before_removal.tsv"))
objects$`107706-001-001` <- subset(objects$`107706-001-001`, atlas.stages.ident == "amastigotes") #remove non-amastigotes from day 0

#clean the metadata
objects <- lapply(objects, function(x){
  x@meta.data <- x@meta.data %>%
    rownames_to_column("rowname") %>%
    select(-contains("atlas.")) %>%
    column_to_rownames("rowname")
  return(x)
})

#Normalize and scale each object####
objects <- lapply(objects, NormalizeData)
objects <- lapply(objects, ScaleData)

#merge the objects####
seuratObj <- merge(objects[[1]], objects[(c(2:length(objects)))], add.cell.ids = names(objects), project = "sandflies")

#now run analysis on merged object####
seuratObj <- JoinLayers(seuratObj)
seuratObj <- SCTransform(seuratObj, vars.to.regress = "percent_mito", return.only.var.genes = FALSE, seed.use = 1448145)
seuratObj <- RunPCA(seuratObj, verbose = FALSE, seed.use = 42)
seuratObj <- FindNeighbors(seuratObj, dims = pca_dims, nn.method = "annoy")
seuratObj <- FindClusters(seuratObj, resolution = seq(0, 1, by = 0.05), random.seed = 0, n.start = 100, n.iter = 100) #to have alternative resolutions if needed
seuratObj <- RunUMAP(seuratObj, dims = pca_dims, seed.use = 42)

#choose a resolution for downstream analysis
seuratObj@meta.data$seurat_clusters <- seuratObj@meta.data$SCT_snn_res.0.4
Idents(seuratObj) <- "seurat_clusters"
DimPlot(seuratObj)


#set factor level for annotations####
seuratObj@meta.data$orig.ident <- factor(seuratObj@meta.data$orig.ident)

#define pbm_day####
seuratObj@meta.data <- seuratObj@meta.data %>%
  mutate(pbm_day = c("day00", "day02", "day04", "day06", "day10")[as.integer(orig.ident)])

#assign colors for clusters and morphotypes####
seuratObj@misc$colors$pbm_day <- pbm_day_colors
seuratObj@misc$colors$seurat_clusters <- create_colors(unique(seuratObj@meta.data$seurat_clusters), palette = "all colors")

#append genes_metadata####
##first we need to fix feature metadata because it changes after JoinLayers
seuratObj[["RNA"]]@meta.data <- data.frame(seurat_id = rownames(seuratObj[["RNA"]])) %>%
  left_join(cellranger_names, by = "seurat_id") %>%
  mutate(mean_counts = rowMeans(seuratObj[["RNA"]]$counts)[seurat_id]) %>%
  mutate(sd_counts = rowSds(seuratObj[["RNA"]]$counts)[seurat_id]) %>%
  mutate(rowname = seurat_id) %>%
  column_to_rownames("rowname")

##now append extra information
source("scRNA_analysis/add_genes_metadata.R")

#visualize the annotations####
plot_list <- list()
for(Category in c("pbm_day", "seurat_clusters")){
  plot_list[[Category]] <- DimPlot(seuratObj, group.by = Category, cols = seuratObj@misc$colors[[Category]])
}

final_plot <- ggalign::align_plots(!!!plot_list, ncol = 1)

ggsave(paste0(out_dir, "/UMAPS/UMAPs.pdf"), final_plot, height = 5 * length(plot_list), width = 8)

#save the object to disk####
saveRDS(seuratObj, file = out_seurat_path)


#quick test
seuratObj <- readRDS("../inputs/scRNA/seurat_objects/sandfly_data/sandfly_processed_backup.rds")
doublets <- read_tsv("../outputs/scRNA/sandflies_analysis/cells_metadata_before_removal.tsv")

doublets <- doublets %>%
  mutate(rowname = paste0(library, "_", barcode)) %>%
  select(rowname, contains("scDblFinder."))

seuratObj@meta.data <- seuratObj@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(doublets, by = "rowname") %>%
  column_to_rownames("rowname")

DimPlot(seuratObj, group.by = c("seurat_clusters", "scDblFinder.class"))
