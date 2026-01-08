#Anschütz et al., 2026
#SCENIC analysis of WT-14d dataset
#please contact Katja Rust (Katja.Rust@uni-marburg.de)
#please refer to https://github.com/aertslab/SCENIC for more information on how to explore the dataset with SCENIC

library(Seurat) #note that SCENIC runs on Rstudio only with Seurat files from earlier versions, eg. v3.1.0
library(SCENIC) #v1.1.2-2 - ensure correct database file!
library(AUCell)
library(RcisTarget)
library(SCopeLoomR)
options(width=200)

#create loom file
WT <- FindVariableFeatures(WT)
WT <- ScaleData(WT)
WT@meta.data$orig.ident <- WT@active.ident
loom <- as.loom(WT)
init_global_meta_data(loom = loom, loom.spec.version = 2)
convert_to_loom_v3_spec(loom)
seurat.umap <- Embeddings(object =WT[["umap"]])
add_embedding(loom=loom, embedding= seurat.umap, name="seurat.umap", is.default = T)

add_clustering(
  loom = loom,
  group = "WT",
  name = "WT Active Ident",
  clusters = WT@active.ident
)

close_loom(loom)

#run SCENIC workflow
exprMat <- get_dgem(loom)
scenicOptions <- initializeScenic(org="dmel", dbDir="SCENIC", nCores=10)
saveRDS(scenicOptions, file="datasetX/int/scenicOptions.Rds") 

genesKept <- geneFiltering(exprMat, scenicOptions)
exprMat_filtered <- exprMat[genesKept, ]
runCorrelation(exprMat_filtered, scenicOptions)
exprMat_filtered_log <- log2(exprMat_filtered+1) 
runGenie3(exprMat_filtered_log, scenicOptions)

exprMat_log <- log2(exprMat+1)
runSCENIC_1_coexNetwork2modules(scenicOptions)
org <- "dmel"
dbs <- defaultDbNames[[org]]
runSCENIC_2_createRegulons(scenicOptions)

scenicOptions@settings$defaultTsne$perpl <- 50

cellInfo<- data.frame(seuratCluster=Idents(WT))
nGene <- WT@meta.data$nFeature_RNA
nGene <- as.data.frame(nGene)
nUMI <- WT@meta.data$nCount_RNA
nUMI <- as.data.frame(nUMI)
cellInfo["nGene"] <- nGene
cellInfo["nUMI"] <- nUMI
names(cellInfo)[1] <- "CellType"

runSCENIC_3_scoreCells(scenicOptions, exprMat_log)

logMat <- log2(exprMat+1)
aucellApp <- plotTsne_AUCellApp(scenicOptions, logMat)
savedSelections <- shiny::runApp(aucellApp)
newThresholds <- savedSelections$thresholds
scenicOptions@fileNames$int["aucell_thresholds",1] <- "int/newThresholds2.Rds"
saveRDS(newThresholds, file=getIntName(scenicOptions, "aucell_thresholds"))
saveRDS(scenicOptions, file="int/scenicOptions.Rds") 

runSCENIC_4_aucell_binarize(scenicOptions)

regulonActivity_byCellType <- sapply(split(rownames(cellInfo), cellInfo$CellType),
                                     function(cells) rowMeans(getAUC(regulonAUC)[,cells]))
regulonActivity_byCellType_Scaled <- t(scale(t(regulonActivity_byCellType), center = T, scale=T))
topRegulators <- reshape2::melt(regulonActivity_byCellType_Scaled)
colnames(topRegulators) <- c("Regulon", "seuratCluster", "RelativeActivity")
topRegulators <- topRegulators[which(topRegulators$RelativeActivity>0),]

tableSubset_pnt <- regulonTargetsInfo[TF=="pnt" & highConfAnnot==TRUE]
tableSubset_E2f1 <- regulonTargetsInfo[TF=="E2f1" & highConfAnnot==TRUE]
tableSubset_zfh1 <- regulonTargetsInfo[TF=="zfh1" & highConfAnnot==TRUE]

#plot expression in Seurat (v5.3.1) using updated Seurat structure - an example

seur[["zfh1_regulon"]] <- PercentageFeatureSet(seur, features = tableSubset_zfh1$gene)
list_seur <- SplitObject(seur, split.by = "dataset_genotype")
FeaturePlot(list$dataset, "zfh1", reduction = "umap", split.by = "dataset_genotype", order = T) + scale_color_viridis_c(option = "plasma")
#ensure plotting each dataset with the same scale by using (min.cutoff = 0, max.cutoff = 2) in FeaturePlot()


