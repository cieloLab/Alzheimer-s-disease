# ============================================================================
# Fig 1
# ============================================================================

setwd('./')
suppressMessages(library(Seurat))
suppressMessages(library(dplyr))
suppressMessages(library(stringr))
suppressMessages(library(ggplot2))

if (T) {
  Combine_scissor <- function(omicList = list(), scissorAlpha = 0.05, scissorPhenotypeTag = NULL) {

    library(Seurat)
    library(preprocessCore)
    library(Scissor)
    library(stringr)
    
    omicScissor <- RUNScissor(bulk_dataset = as.matrix(omicList[[2]]), sc_dataset = omicList[[1]], phenotype = omicList[[3]], 
                              alpha = scissorAlpha, 
                              tag = scissorPhenotypeTag,
                              family = scissorPhenoType, 
                              Save_file_prefix = NULL)
    

    Scissor_select <- rep("Background", ncol(omicList[[1]]))
    names(Scissor_select) <- colnames(omicList[[1]])
    Scissor_select[omicScissor$Scissor_pos] <- "Scissor+"
    Scissor_select[omicScissor$Scissor_neg] <- "Scissor-"
    omicList[[1]] <- AddMetaData(omicList[[1]], metadata = Scissor_select, col.name = "scissor")
    print(DimPlot(omicList[[1]], group.by = 'scissor', cols = c('grey','indianred1','royalblue'), pt.size = 1.2))
    
    return(omicList[[1]]@meta.data)
  }
  
}


# Fig 1 A-C --------------------------------------------------------------------


##
# PBMC: loading and Processing
##
scRnalist <- list()
sample_1 <- c(rep('AD', 3), rep('Control', 2))
for (i in seq_len(dir('./GSE181279'))) {
  scRnalist[[i]] <- Read10X(dir('./GSE181279')[i]) %>% CreateSeuratObject(., min.cells = minCell)
  scRnalist[[i]]$group_1 <- sample_1[i]
}
scRna <- merge(scRnalist[[1]], scRnalist[2:length(scRnalist)])
scRna <- JoinLayers(scRna)

plot.featrures <- intersect(c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb","percent.hb"), colnames(scRna@meta.data))
plots <- list()
for (i in seq_along(plot.featrures)) {
  suppressWarnings(plots[[i]] <- VlnPlot(scRna, group.by = checkGroup, pt.size = 0, features = plot.featrures[i], raster = F) + NoLegend())
  if (plot.featrures[i] == 'nFeature_RNA' || plot.featrures[i] == 'nCount_RNA' ) {
    plots[[i]] <- plots[[i]] + 
      geom_hline(yintercept = 500, linetype = 'dotted') + annotate(geom = "text", x = 1.5, y = 500, label = '500', size = 3) +
      geom_hline(yintercept = 2000, linetype = 'dotted') + annotate(geom = "text", x = 1.5, y = 2000, label = '2000', size = 3) 
  } else if (plot.featrures[i] == 'percent.mt') {
    plots[[i]] <- plots[[i]] + geom_hline(yintercept = 10, linetype = 'dotted') + 
      annotate(geom = "text", x = 1.5, y = 10, label = '10', size = 3)
  }
}

scRna <- subset(scRna, subset = nFeature_RNA >= 500 & nFeature_RNA <= 3000)
scRna <- subset(scRna, subset = nCount_RNA >= 500 & nCount_RNA <= 10000)
scRna <- subset(scRna, subset = percent.mt < 10)

scRna <- NormalizeData(scRna, verbose = T) %>%
  FindVariableFeatures(nfeatures = norFeature, verbose = T) %>% 
  ScaleData(verbose = T) %>% 
  RunPCA(npcs = 1:50, verbose = T)
scRna <- harmony::RunHarmony(scRna, group.by.vars = 'sample_1', max_iter = 20, verbose = T)

ElbowPlot(scRna, ndims = 50)
scRna <- scRna %>% 
  FindNeighbors(dims = 1:30) %>% 
  FindClusters(resolution = .2, verbose = T)  %>% 
  RunUMAP(dims = 1:30)

##
# PBMC: Mapping
##
library(SeuratDisk)
options(future.globals.maxSize = 10000 * 1024^2)
scRna <- SCTransform(scRna)
scRna_ref <- LoadH5Seurat('./multi.h5seurat')
anchors <- FindTransferAnchors(reference = scRna_ref, query = scRna, dims = 1:30, reference.reduction = "spca", normalization.method = 'SCT')
scRna <- MapQuery(anchorset = anchors, query = scRna, reference = scRna_ref,
                  refdata = list(
                    celltype.l1 = "celltype.l1",
                    celltype.l2 = "celltype.l2",
                    predicted_ADT = "ADT"
                  ), reference.reduction = "spca", reduction.model = "wnn.umap"
)

Idents(scRna) <- 'predicted.celltype.l2'

p1 = DimPlot(scRna, reduction = "umap", group.by = "predicted.celltype.l1", label = TRUE, label.size = 3, repel = TRUE) + NoLegend()
p2 = DimPlot(scRna, reduction = "umap", group.by = "predicted.celltype.l2", label = TRUE, label.size = 3 ,repel = TRUE) + NoLegend()
p1 + p2
save(scRna, file = './GSE181279_Annoted.Rdata')



##
# PBMC: scissor
##
exprSet <- read.csv('./GSE249477_raw_count_normalize_1.csv_2.gz')
table(exprSet$Name) %>% sort() %>% tail()
rownames(exprSet) <- exprSet$Name
exprSet <- exprSet[,str_detect(colnames(exprSet), 'TPM')]
scRna_scissor <- Combine_scissor(omicList = list(scRna, exprSet, data.frame(row.names = colnames(exprSet), type = c(rep(0, 21), rep(1, 21)))), 
                                 scissorPhenotypeTag = c('Con', 'AD'), scissorAlpha = 0.3)
save(scRna_scissor, file = './GSE181279_Scissor.Rdata')




##
# Brain: loading and Processing
##
snRna <- Read10X_h5('./GSE174367_snRNA-seq_filtered_feature_bc_matrix.h5') %>% as.matrix()
dim(snRna)
meta <- read.csv('./GSE174367_snRNA-seq_cell_meta.csv.gz')
snRna <- snRna[,meta$Barcode]
dim(snRna)
snRna <- CreateSeuratObject(counts = snRna, meta.data = meta)
snRna$sample_1 <- snRna$SampleID
snRna$group_1 <- snRna$Diagnosis
snRna$fineType <- snRna$Cell.Type

snRna <- NormalizeData(snRna, verbose = T) %>%
  FindVariableFeatures(nfeatures = norFeature, verbose = T) %>% 
  ScaleData(verbose = T) %>% 
  RunPCA(npcs = 1:50, verbose = T)
snRna <- harmony::RunHarmony(snRna, group.by.vars = 'sample_1', max_iter = 20, verbose = T)

ElbowPlot(snRna, ndims = 50)
snRna <- snRna %>% 
  FindNeighbors(dims = 1:30) %>% 
  FindClusters(resolution = .2, verbose = T)  %>% 
  RunUMAP(dims = 1:30)

DimPlot(snRna, group.by = 'group_1') + DimPlot(snRna, group.by = 'fineType') 
save(snRna, file = './GSE174367_Annoted.Rdata')


##
# Brain: scissor
##
meta <- pData(getGEO('GSE174367', destdir = '.', GSEMatrix = T, getGPL = F, AnnotGPL = F)[[1]])
meta <- meta[str_detect(meta$title, pattern = 'Bulk'),]
meta$sample <- str_split(meta$title, ' \\(', simplify = T)[,1]

load('./GSE174367_bulkRNA_processed.rda')
meta <- meta[match(colnames(exprSet), meta$sample),]

snRna_scissor <- Combine_scissor(omicList = list(snRna, exprSet, data.frame(row.names = colnames(exprSet), 
                                                                            type = ifelse(meta$`diagnosis:ch1` == 'Control', 0, 1))),
                                  scissorPhenotypeTag = c('Con', 'AD'),  scissorAlpha = 0.1)
save(scRna_scissor, file = './GSE174367_Scissor.Rdata')




# Fig 1 D-F --------------------------------------------------------------------

suppressMessages(library(AUCell))
suppressMessages(library(GSVA))

gmtFile <- clusterProfiler::read.gmt('./c2.cp.kegg.v7.5.1.symbols.gmt')
gmtFile <- gmtFile[gmtFile$term == 'KEGG_ALZHEIMERS_DISEASE',]


##
# PBMC: scissor Score
##
load(file = './GSE181279_Scissor.Rdata')
# SSGSEA
scRna$scissor
distributeMode <- 'Gaussian'
gsvaRe <- ssgseaParam(exprData = scRna@assays$RNA$data, geneSets = gmtFile$gene, minSize = 1, normalize = T)
t1 <- gsva(gsvaRe) %>% as.data.frame(t(.))
scRna$ssgsea <- t1$ssgsea

# AUCell
tmp <- as.matrix(scRna@assays$RNA$data)
CellRank <- AUCell_buildRankings(tmp, plotStats = F)
cells_AUC <- AUCell_calcAUC(geneSets, CellRank, nCores = runningCore, aucMaxRank = nrow(CellRank)*0.05)
tarPathAUCs <- as.numeric(getAUC(cells_AUC))
scRna$AUC <- tarPathAUCs



##
# Brain: scissor Score
##
load(file = './GSE174367_Annoted.Rdata')
# SSGSEA
snRna$scissor
distributeMode <- 'Gaussian'
gsvaRe <- ssgseaParam(exprData = snRna@assays$RNA$data, geneSets = gmtFile$gene, minSize = 1, normalize = T)
t1 <- gsva(gsvaRe) %>% as.data.frame(t(.))
snRna$ssgsea <- t1$ssgsea
# AUCell
tmp <- as.matrix(snRna@assays$RNA$data)
CellRank <- AUCell_buildRankings(tmp, plotStats = F)
cells_AUC <- AUCell_calcAUC(geneSets, CellRank, nCores = runningCore, aucMaxRank = nrow(CellRank)*0.05)
tarPathAUCs <- as.numeric(getAUC(cells_AUC))
snRna$AUC <- tarPathAUCs


# Fig 1 H --------------------------------------------------------------------


pbmcDEG <- FindMarkers(scRna, ident.1 = 'Scissor-', ident.2 = 'Scissor+', group.by = 'scissor')
brainDEG <- FindMarkers(snRna, ident.1 = 'Scissor-', ident.2 = 'Scissor+', group.by = 'scissor') 
common_genes <- intersect(rownames(pbmcDEG), rownames(brainDEG))

de_comparison <- data.frame(
  gene = common_genes,
  blood_logFC = pbmcDEG[common_genes, "avg_log2FC"],
  brain_logFC = brainDEG[common_genes, "avg_log2FC"],
  blood_pval = pbmcDEG[common_genes, "p_val"],
  brain_pval = brainDEG[common_genes, "p_val"]
)


de_comparison$sig <- apply(de_comparison, 1, function (x) {
  x <- as.numeric(x)
  if (x[4] < 0.05 & x[5] < 0.05) {
    if (abs(x[2]) > 0.58 & abs(x[3]) > 0.58) {
      if (sign(x[2]) == sign(x[3])) {
        'all'
      } else {
        'part'
      }
    } else {
      'unsig'
    }
  } else {'unsig'}
})
cor_test <- cor.test(de_comparison$blood_logFC[de_comparison$sig == 'all'], de_comparison$brain_logFC[de_comparison$sig == 'all'], method = "pearson");cor_test

high_de_comparison <- de_comparison[de_comparison$sig == 'all',]
high_de_comparison$sum <- high_de_comparison$blood_logFC + high_de_comparison$brain_logFC
high_de_comparison <- high_de_comparison[order(high_de_comparison$sum, decreasing = T),]

library(ggrepel)
ggplot(de_comparison, aes(x = blood_logFC, y = brain_logFC)) +
  geom_point(aes(color = sig), size = 4, alpha = 1) +
  geom_smooth(data = high_de_comparison, mapping =  aes(x = blood_logFC, y = brain_logFC), method = "lm", color = "#E43924", se = FALSE, linewidth = 2) +
  geom_hline(yintercept = 0.58, linetype = "dashed", linewidth = 1) +
  geom_hline(yintercept = -0.58, linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = 0.58, linetype = "dashed", linewidth = 1) +
  geom_vline(xintercept = -0.58, linetype = "dashed", linewidth = 1) +
  geom_text_repel(data = high_de_comparison[c(1:20),], aes(label = gene), size = 4, max.overlaps = 5, direction = "y", nudge_x = 4, fontface = 'bold') +
  geom_text_repel(data = high_de_comparison[c(192:212),], aes(label = gene), size = 4, max.overlaps = 30, direction = "y", nudge_x = -6, fontface = 'bold') +
  scale_color_manual(values = c('#293890', "lightblue", "grey")) +
  labs(title = "", subtitle = '', x = "PBMC log2FC",  y = "Brain log2FC") +
  theme(text = element_text(size = 22, face = 'bold'),
        axis.line = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = 'none',
        legend.text = element_text(size = 22),
        legend.title = element_text(size = 22), 
        panel.background = element_blank(),
        axis.ticks = element_line(linewidth = 2, colour = "black"),
        axis.text = element_text(size = 22, colour = "black", face = 'bold'),
        axis.title = element_text(size = 22, colour = "black", face = 'bold'),
        panel.border = element_rect(color = 'black', linewidth = 2, fill = NA)) +
  scale_x_continuous(limits = c(-9,9), breaks = seq(-9,9,3)) +
  scale_y_continuous(limits = c(-6, 4), breaks = seq(-6,4,2))


# Fig 1 I-L --------------------------------------------------------------------

suppressMessages(library(clusterProfiler))

pbmcDEG <- FindMarkers(scRna, ident.1 = 'Scissor-', ident.2 = 'Scissor+', group.by = 'scissor')
brainDEG <- FindMarkers(snRna, ident.1 = 'Scissor-', ident.2 = 'Scissor+', group.by = 'scissor') 
degs <- pbmcDEG

GO <- compareCluster(degs, fun = "enrichGO", OrgDb = 'org.Mm.eg.db') 
KEGG <- compareCluster(degs, fun = "enrichKEGG", OrgDb = 'org.Mm.eg.db') 





