# ============================================================================
# Fig 9
# ============================================================================


library(Signac)
library(Seurat)



load(file = './snATAC.Rdata')
load(file = './snRna.Rdata')


DefaultAssay(scATAC) <- "Activity"
scATAC <- FindVariableFeatures(scATAC, verbose = T) %>% RunPCA(., verbose = T)
transfer_anchors <- FindTransferAnchors(
  reference = scRna,
  query = scATAC,
  normalization.method = "LogNormalize",
  reference.reduction = "pca",
  recompute.residuals = FALSE,
  dims = 1:50
)
predictions <- TransferData(
  anchorset = transfer_anchors,
  refdata = scRna@meta.data[,'mainType'],
  weight.reduction = scATAC[['pca']],
  dims = 1:50
)
scATAC <- AddMetaData(object = scATAC, metadata = predictions)
print(DimPlot(scATAC,  reduction = "umap", group.by = paste0(scRna_CellType, '_predicted.id')))



DefaultAssay(snATAC) <- 'peaks'
snATAC$atac_peak_region_fragments
table(snATAC$group_1)
table(snATAC$predicted.id)
da_peaks <- FindMarkers(object = subset(snATAC, predicted.id == 'Neuron'), ident.1 = "ad", ident.2 = "con", group.by = 'group_1', 
                        min.pct = 0.05, test.use = 'LR', latent.vars = 'atac_peak_region_fragments')



if (T) {
  library(ScReNI)
  library(Seurat) # remotes::install_version("Seurat", "5.0.1", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
  library(SeuratObject) # remotes::install_version("SeuratObject", "5.0.1", repos = c("https://satijalab.r-universe.dev", getOption("repos")))
  library(Signac) # 1.10.0
  library(dplyr)
  library(ggpubr)
  library(monocle3)
  library(ggplot2)
  library(igraph)
  library(Matrix) ###remotes::install_version("Matrix", version = "1.6-5")
  library(harmony) ###remotes::install_version("harmony", version = "0.1.1")
  library(sctransform) ###remotes::install_version("sctransform", version = "0.4.1")
  library(GenomeInfoDb)
  library(BSgenome.Mmusculus.UCSC.mm10)
  library(EnsDb.Mmusculus.v79)
  library(ComplexHeatmap)
  library(IReNA)
  library(patchwork)
  library(future)
  library(cowplot)

  
  IntegratedDimensions <- 20
  KNN <- 20
  AnchorsDim <- 50
  scRNA_scATAC_neighbor <- Get_scRNA_scATAC_neighbors(coembed, datatypes = 'datatypes')
  scRNA_scATAC_neighbor_undup <- scRNA_scATAC_neighbor[[2]]
  
  
  scRNA.scATAC.cells <- Select_partial_cells_for_scNewtorks(coembed, Partial_cell, cell.num, data.type = "unpaired", scRNA_scATAC_neighbor_undup)
  sub.scrna <- scRNA.scATAC.cells[[1]]  
  sub.scatac <- scRNA.scATAC.cells[[2]]  
  sub.celltype <- scRNA.scATAC.cells[[3]] 

  sub.scrna.top <- select_features_target(sub.scrna, ngenes, datatype = 'RNA', keep_genes = target_gene)
  sub.scatac.top <- select_features_target(sub.scatac, npeaks, datatype = 'peaks', keep_genes = target_gene)

  # Step 2.4: infer scNetworks using wScReNI
  # Step 2.4.1: identification of peak-associated genes
  library(BSgenome.Mmusculus.UCSC.mm10) ### 1.4.3
  genome_database = BSgenome.Mmusculus.UCSC.mm10
  load('./scIRENA/Tranfac201803_Mm_MotifTFsF.rda')
  load('./scIRENA/mm10_gene_tss_FIXED.rda') # genome region
  load('./scIRENA/Transfac_PWMatrixList.rda')
  
  gene_peak_overlap <- Infer_gene_peak_relationships(gtf_data = mm10_gene_tss, 
                                                     scrna = sub.scrna.top, 
                                                     scatac = sub.scatac.top,
                                                     motif_database = Tranfac201803_Mm_MotifTFsF, 
                                                     motif_pwm = Transfac_PWMatrixList, 
                                                     genome_database = genome_database,
                                                     nthread = nthreads)
  gene_peak_overlap_matrix <- peakMat(sub.scatac.top, gene_peak_overlap)
  gene_peak_overlap_labs <- peak_gene_TF_labs_fixed(gene_peak_overlap)

  scRNA_scATAC_WNN <- Integrate_scRNA_scATAC(sub.scrna.top, sub.scatac.top, IntegratedDimensions = 20, KNN, data.type = 'paired')
  nearest.neighbors.idx <- scRNA_scATAC_WNN[['weighted.nn']]@nn.idx
  rownames(nearest.neighbors.idx) <- scRNA_scATAC_WNN[['weighted.nn']]@cell.names

  wScReNI.weights <- Infer_wScReNI_scNetworks(sub.scrna.top, gene_peak_overlap_matrix, gene_peak_overlap_labs, nearest.neighbors.idx,
                                                    network.path, data.name, cell.index = 1:3000, nthread = nthreads, 
                                                    max.cell.per.batch = max.cell.per.batch, importance.nb.trees = 100)
  consensus_network <- Combine_wScReNI_scNetworks(sub.scatac.top = sub.scrna.top, network.path = network.path)
  
  
}
target_gene <- 'St8sia6'
target_as_regulator <- consensus_network[target_gene, , drop = FALSE]

regulated_genes_network <- data.frame(
  regulator = target_gene,
  target = colnames(target_as_regulator),
  regulatory_weight = as.numeric(target_as_regulator[1, ])
)
regulated_genes_network <- regulated_genes_network[regulated_genes_network$regulatory_weight != 0, ]
regulated_genes_network <- regulated_genes_network[order(abs(regulated_genes_network$regulatory_weight), decreasing = TRUE), ]
regulated_genes_network <- regulated_genes_network[order(abs(regulated_genes_network$regulatory_weight), decreasing = F), ]
regulated_genes_network[1:30,]

shapiro.test(regulated_genes_network[1,])
Hmisc::rcorr(regulated_genes_network, type = 'separman')