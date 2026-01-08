#Anschütz et al., 2026
#Multimodal reference mapping
#please contact Katja Rust (Katja.Rust@uni-marburg.de)
#Reference Mapping was performed with the adult ovary atlas described in Rust et al., 2020 Nat Comms as a reference dataset

library(Seurat)
library(RColorBrewer)

Rust <- readRDS(file.choose())
Rust <- UpdateSeuratObject(Rust)
Rust@meta.data[, "celltype"] <- Rust@active.ident
DefaultAssay(combined) <- "RNA"
DefaultAssay(Rust) <- "RNA"
list <- SplitObject(combined, split.by = "dataset_genotype")
#reference mapping was performed for each genotype and dataset
query <- list$dataset_genotype
query <- NormalizeData(query, verbose = FALSE)
query <- FindVariableFeatures(query, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
Rust <- FindVariableFeatures(Rust, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
anchors <- FindTransferAnchors(reference = Rust, query = query, dims = 1:30, reference.reduction = "pca")
query@meta.data[, "mapping score"] <- MappingScore(anchors, ndim = 30)
predictions <- TransferData(anchorset = anchors, refdata = Rust$celltype,dims = 1:30)
query <- AddMetaData(query, metadata = predictions)

#plotting the results
UMAPPlot(query, group.by = "predicted.id")
UMAPPlot(query)
FeaturePlot(query, reduction = "umap", "mapping score") + scale_colour_gradientn(colours = rev(brewer.pal(n = 11, name = "PiYG")))





