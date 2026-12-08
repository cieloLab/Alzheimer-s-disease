# ============================================================================
# Fig 2
# ============================================================================

setwd('./')
library(Seurat)
library(tidyverse)
library(cowplot)
library(patchwork)
library(WGCNA)
library(hdWGCNA)


# Fig 2A-C & Fig S2A-B ----------------------------------------------------

##
# PBMC
##
load(file = './GSE181279_Annoted.Rdata')
load(file = './GSE181279_Scissor.Rdata')

table(scRna$scissor)
table(scRna$sample_1)
set.seed(12345)
# detectCores()
enableWGCNAThreads(nThreads = 8)
meta <- SetupForWGCNA(scRna, gene_select = "fraction", fraction = 0.05, wgcna_name = "ADscissor")

meta <- MetacellsByGroups(
  seurat_obj = meta,
  group.by = c("scissor", "sample_1"), # specify the columns in seurat_obj@meta.data to group by
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  k = 15, # nearest-neighbors parameter 20-75.a lower number for k can be used for small datasets
  max_shared = 10, # maximum number of shared cells between two metacells
  ident.group = 'scissor', # set the Idents of the metacell seurat object
  min_cells = 50)

# normalize metacell expression matrix:
meta <- NormalizeMetacells(meta)
meta <- SetDatExpr(meta,
                   group_name = c('Background', 'Scissor+'), # the name of the group of interest in the group.by column
                   group.by = 'scissor', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
                   assay = 'RNA', layer = 'data')

meta <- TestSoftPowers(meta, networkType = 'signed')
plot_list <- PlotSoftPowers(meta);wrap_plots(plot_list, ncol = 2)
meta <- ConstructNetwork(meta, tom_name = 'AD_PBMC_SINGLE')

mod_colors_df <- GetModules(meta) %>% dplyr::select(., c(module, color)) %>% distinct %>% arrange(module)
meta <- ResetModuleColors(meta, myf_Color('complex')[1:nrow(mod_colors_df) - 1])
meta <- ModuleEigengenes(meta, group.by.vars = "sample_1")

mod_colors_df <- GetModules(meta) %>% dplyr::select(., c(module, color)) %>% distinct %>% arrange(module)
meta <- ResetModuleColors(meta, myf_Color('complex')[1:nrow(mod_colors_df) - 1])

PlotDendrogram(meta, main = '', cex.rowText = 2)
hMEs <- GetMEs(meta)
# module eigengenes:
MEs <- GetMEs(meta, harmonized = FALSE)
# compute eigengene-based connectivity (kME):
meta <- ModuleConnectivity(meta, group.by = 'scissor', group_name = c('Background', 'Scissor-'))

# Applying UMAP to co-expression networks
meta <- RunModuleUMAP(
  meta,
  n_hubs = 10, # number of hub genes to include for the UMAP embedding
  n_neighbors=15, # neighbors parameter for UMAP
  min_dist=0.1 # min distance between points in UMAP space
)
options(future.globals.maxSize = 10 * 1024^3)  # 
ModuleUMAPPlot(
  meta,
  edge.alpha = 0.25,
  sample_edges = TRUE,
  edge_prop = 0.2, # proportion of edges to sample (20% here)
  label_hubs = 0,# how many hub genes to plot per module?
  keep_grey_edges=FALSE
)













##
# Brain
##
set.seed(12345)
load(file = './GSE174367_Annoted.Rdata')
load(file = './GSE174367_Scissor.Rdata')


enableWGCNAThreads(nThreads = 8)
merge_meta <- SetupForWGCNA(snRna, gene_select = "fraction", fraction = 0.05, wgcna_name = "ADscissor")

merge_meta <- MetacellsByGroups(
  seurat_obj = merge_meta,
  group.by = c("scissor", "sample_1"), # specify the columns in seurat_obj@meta.data to group by
  reduction = 'harmony', # select the dimensionality reduction to perform KNN on
  k = 15, # nearest-neighbors parameter 20-75.a lower number for k can be used for small datasets
  max_shared = 10, # maximum number of shared cells between two metacells
  ident.group = 'scissor', # set the Idents of the metacell seurat object
  min_cells = 50)

# normalize metacell expression matrix:
merge_meta <- NormalizeMetacells(merge_meta)
merge_meta$metacell_grouping %>% table()
merge_meta <- SetDatExpr(
  merge_meta,
  group_name = c('Background', 'Scissor+'), # the name of the group of interest in the group.by column
  group.by = 'scissor', # the metadata column containing the cell type info. This same column should have also been used in MetacellsByGroups
  assay = 'RNA', layer = 'data')

merge_meta <- TestSoftPowers(merge_meta, networkType = 'signed')
plot_list <- PlotSoftPowers(merge_meta)
wrap_plots(plot_list, ncol = 2)

merge_meta <- ConstructNetwork(merge_meta, tom_name = 'AD_Merge_Meta20')

mod_colors_df <- GetModules(merge_meta) %>% dplyr::select(., c(module, color)) %>% distinct %>% arrange(module)
merge_meta <- ResetModuleColors(merge_meta)

PlotDendrogram(merge_meta, main = '')


# need to run ScaleData first or else harmony throws an error:
#seurat_obj <- ScaleData(seurat_obj, features=VariableFeatures(seurat_obj))
merge_meta <- ModuleEigengenes(merge_meta, group.by.vars = "sample_1")

# harmonized module eigengenes:
hMEs <- GetMEs(merge_meta)
# module eigengenes:
MEs <- GetMEs(merge_meta, harmonized = FALSE)

# compute eigengene-based connectivity (kME):
merge_meta <- ModuleConnectivity(merge_meta, group.by = 'scissor', group_name = c('Background', 'Scissor+'))

merge_meta <- RunModuleUMAP(
  merge_meta,
  n_hubs = 10, # number of hub genes to include for the UMAP embedding
  n_neighbors=15, # neighbors parameter for UMAP
  min_dist=0.1 # min distance between points in UMAP space
)
options(future.globals.maxSize = 50 * 1024^3)  
ModuleUMAPPlot(
  merge_meta,
  edge.alpha=0.25,
  sample_edges=T,
  edge_prop=0.1, # proportion of edges to sample (20% here)
  label_hubs=2 ,# how many hub genes to plot per module?
  keep_grey_edges=F
)






# Fig 2D ------------------------------------------------------------------

get_top_terms <- function(enrich_df, n = 20, p_cutoff = NULL) {
  enrich_df <- enrich_df %>% arrange(p.adjust)
  
  if (!is.null(p_cutoff)) {
    top_terms <- enrich_df %>%
      filter(p.adjust < p_cutoff) %>%
      pull(Description)
    
    if (length(top_terms) == 0) {
      warning("No significant terms found with p.adjust < ", p_cutoff)
      return(character(0))
    }
    
    return(top_terms)
  } 
  else {
    top_terms <- enrich_df %>%
      slice_head(n = n) %>%
      pull(Description)
    return(top_terms)
  }
}

jaccard_similarity <- function(set_a, set_b) {
  intersection <- length(intersect(set_a, set_b))
  union <- length(union(set_a, set_b))
  if (union == 0) {
    return(0)
  } else {
    return(intersection / union)
  }
}


modules <- GetModules(snRna)
mods <- levels(modules$module)
mods <- mods[mods != "grey"]
combined_output <- list()
max_genes <- Inf
for (i in 1:length(mods)) {
  cur_mod <- mods[i]
  if (max_genes != Inf) {
    cur_info <- subset(modules, module == cur_mod)
    cur_info <- cur_info[, c("gene_name", paste0("kME_", cur_mod))]
    cur_genes <- top_n(cur_info, max_genes) %>% .$gene_name %>% as.character
  }
  else {
    cur_genes <- subset(modules, module == cur_mod) %>% 
      .$gene_name %>% as.character
  }
  combined_output[[i]] <- cur_genes
  names(combined_output)[i] <- cur_mod
}

PBMC_AD <- combined_output$turquoise
BRAIN_AD <- combined_output[c('salmon', 'brown', 'cyan', 'tan')]

pbmc_top_terms <- get_top_terms(PBMC_AD_ENRICH$go, p_cutoff = 0.05)
brain_top_terms_list <- lapply(list(BRAIN_AD_ENRICH$salmon$go, BRAIN_AD2$brown$go, BRAIN_AD2$cyan$go, BRAIN_AD2$tan$go), get_top_terms, p_cutoff = 0.05)
names(brain_top_terms_list) <- c("Brain_salmon", "Brain_brown", "Brain_cyan", "Brain_tan")


module_names <- c("PBMC_turquoise", names(brain_top_terms_list))
similarity_matrix <- matrix(0,
                            nrow = length(brain_top_terms_list) + 1,
                            ncol = length(brain_top_terms_list) + 1,
                            dimnames = list(module_names, module_names))


for (i in seq_along(brain_top_terms_list)) {
  brain_module_name <- names(brain_top_terms_list)[i]
  similarity_matrix["PBMC_turquoise", brain_module_name] <- jaccard_similarity(pbmc_top_terms, brain_top_terms_list[[i]])
  similarity_matrix[brain_module_name, "PBMC_turquoise"] <- similarity_matrix["PBMC_turquoise", brain_module_name] 
}

diag(similarity_matrix) <- 1











# Fig 2E ------------------------------------------------------------------

modules <- GetModules(meta) %>% subset(module == 'turquoise')
pbmcDEG <- FindMarkers(scRna, ident.1 = 'Scissor+', ident.2 = 'Scissor-', group.by = 'scissor') %>% filter(p_val < 0.05 & abs(avg_log2FC) > 0.58)
pbmcDEG_d1 <- modules$gene_name
pbmcDEG_d2 <- rownames(pbmcDEG)

modules <- GetModules(meta) %>% filter(module %in% c('brown', 'tan', 'cyan', 'salmon'))


brainDEG <- FindMarkers(snRna, ident.1 = 'Scissor+', ident.2 = 'Scissor-', group.by = 'scissor') %>% filter(p_val < 0.05 & abs(avg_log2FC) > 0.58)
BRAIN_d1 <- modules$gene_name
BRAIN_d2 <- rownames(brainDEG)

venn <- list("PBMC\nModules" = pbmcDEG_d1, "PBMC\nDEGs" = pbmcDEG_d2, "Brain\nModules" = BRAIN_d1, "Brain\nDEGs" = BRAIN_d2)
