#Anschütz et al., 2026
#Differential abundance testing
#please contact Katja Rust (Katja.Rust@uni-marburg.de)

library(miloR)
library(Seurat)
library(SingleCellExperiment)
library(scater)
library(scran)
library(dplyr)
library(patchwork)
#milo was performed on a genetic perturbation in comparison to the matched wildtype control
DefaultAssay(obj) <- "RNA"

obj <- as.SingleCellExperiment(obj)
obj <- Milo(obj)

#k for Hh = 30
#k for Ltop = 20
#k for Ras = 20
#k for Hh_Ltop = 20
#k for Hh_Ras = 20

obj <- buildGraph(obj)
obj <- makeNhoods(obj)
plotNhoodSizeHist(obj)
obj <- countCells(obj, meta.data = data.frame(colData(obj)), samples="sample")
traj_design <- data.frame(colData(obj))[,c("sample", "genotype")]
traj_design <- distinct(traj_design)
rownames(traj_design) <- traj_design$sample
traj_design <- traj_design[colnames(nhoodCounts(obj)), , drop=FALSE]
rownames(traj_design) <- traj_design$sample
obj <- calcNhoodDistance(obj, d=30)
da_results <- testNhoods(obj, design = ~ genotype, design.df = traj_design)
da_results %>%
  arrange(- SpatialFDR) %>%
  head() 
obj <- buildNhoodGraph(obj)
plotUMAP(obj) + plotNhoodGraphDA(obj, da_results_lig, alpha=1) +
  plot_layout(guides="collect")

#plotting the neighborhoodgraph
plotNhoodGraphDA(obj, da_results, alpha=1)

da_results <- annotateNhoods(Ltop_milo, da_results, coldata_col = "ident")

#plotting the Beeswarm plot
plotDAbeeswarm(da_results, group.by = "ident",alpha = 1)


