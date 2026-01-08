#Anschütz et al., 2026
#Filtering, data integration, unsupervised cluster and cell cycle scoring
#please contact Katja Rust (Katja.Rust@uni-marburg.de)

library(Seurat) #version 5.2.1
library(sctransform)
library(cowplot)
library(ggplot2)

#Data preparation
#for each dataset we created a Seurat object containing features detected in at least 3 cells (min.cells = 3)
#and cells containing at least 200 detected features (min.features = 200)
#for each dataset we stored the following information in meta.data
obj <-  CreateSeuratObject(GetAssayData(object = counts, slot = "counts"), project = "dataset", assay = "RNA",
                                                 min.cells = 3, min.features = 200, names.field = 1,
                                                 names.delim = "_", meta.data = NULL)

obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "mt:")
obj@meta.data[, "sample"] <- "obj"
#eg. w1118_SOA1
obj@meta.data[, "genotype"] <- "genotype"
#eg. w1118
obj@meta.data[, "dataset"] <- "dataset"
#SOA for dataset 1 - single overactivations, DOA for dataset 2 - double overactivations
obj@meta.data[, "dataset_genotype"] <- "dataset_genotype"
obj <- RenameCells(obj, add.cell.id = "obj")

#quality filtering
obj <- subset(obj, percent.mt < 5, nFeature_RNA > x)
#for exact values of nFeature_RNA consult supplementary data on dataset quality
#for "Hh_Ltop2 unfiltered" we refrained from filtering for percent.mt

#normalization with sctransform
obj <- SCTransform(obj, vars.to.regress = "percent.mt", verbose = FALSE)

#data integration
combined <- merge(x = w1118_SOA1, y = c(w1118_SOA2, w1118_SOA3, w1118_SOA4, Ltop1, Ltop2, Ras1, Ras2, Hh1, Hh2, w1118_DOA1, w1118_DOA2, Hh_Ltop1, Hh_Ltop2, Hh_Ras1, Hh_Ras2),  merge.data = T, project = "signaling map")

#testing for batch effects by running unintegrated analysis
DefaultAssay(combined) <- "RNA"
combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined)
combined <- ScaleData(combined)
combined <- RunPCA(combined)
combined <- FindNeighbors(combined, dims = 1:40, reduction = "pca")
combined <- FindClusters(combined, resolution = 2, cluster.name = "unintegrated_clusters")
combined <- RunUMAP(combined, dims = 1:40, reduction = "pca", reduction.name = "umap.unintegrated", return.model = T)

#data integration
#note that Seurat integration performed best in comparison to integration with harmony or liger
combined <- IntegrateLayers(object = combined, k.weight = 70, method = CCAIntegration, orig.reduction = "pca", new.reduction = "integrated.cca",verbose = FALSE)
combined[["RNA"]] <- JoinLayers(combined[["RNA"]])
combined <- FindNeighbors(combined, reduction = "integrated.cca", dims = 1:35)
combined <- RunUMAP(combined, dims = 1:35, reduction = "integrated.cca", return.model = TRUE)

#clustering and annotation
#clustering was performed using iterative rounds of FindClusters() with resolution factors as described in the supplement
combined <- FindClusters(combined, resolution = x)
#cluster annotation was performed by identifying markers and evaluating known markers using the following code
#for annotation we only considered the wildtype dataset
markers <- FindAllMarkers(combined)
p <- FeaturePlot(combined,reduction = "umap", features = "gene", split.by = "genotype", combine = F, order = T)
plot_grid(plotlist = p, ncol=3)

#marker visualization in wildtype datasets only
list <- SplitObject(combined, split.by = "genotype")
DotPlot(list$w1118, features = c("vas", "corolla", "osk", "Wnt4", "bin", "zfh1", "CG46339", "LamC", "upd1", "dpn", "cas", "eya", "Fas2", "CadN", "br", "Yp1", "dpp", "psd", "Vml", "crq")) + theme(axis.text.x = element_text(angle = 45,hjust= 1,vjust=1))

#cell cycle scoring
#cell cycle genes are provided as supplementary table
cc.genes <- read.csv(file.choose(), header = T, sep = ";")
s.genes <- cc.genes$s.genes
s.genes <- s.genes[1:44]
g2m.genes <- cc.genes$g2m.genes
combined <- CellCycleScoring(combined, s.features = s.genes, g2m.features = g2m.genes, set.ident = F)
UMAPPlot(combined, group.by = "Phase", pt.size = 0.3,split.by = "dataset_genotype", ncol = 4)







