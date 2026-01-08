#Anschütz et al., 2026
#Pseudotime analysis with monocle3
#please contact Katja Rust (Katja.Rust@uni-marburg.de)
#monocle3 was performed on all genotypes and clusters which we expect to have Gal4 expression using 109-30-Gal4

library(monocle3)
library(Seurat)
library(SeuratWrappers)
library(ggplot2)
library(cowplot)
library(dplyr)
library(viridis)

#com refers to the Seurat file of all datasets combined
com <- readRDS(file.choose())
com_sub <- subset(com, cells = WhichCells(com, idents = c("FSC", "early pFC", "late pFC", "early stalk", "mature stalk", "polar cell", "MB 2-5")))
cds <- as.cell_data_set(com_sub)
colData(cds)$seurat_clusters <- Idents(com_sub)
colData(cds)$genotype          <- com_sub@meta.data[ , "genotype"]
colData(cds)$dataset           <- com_sub@meta.data[ , "dataset"]
colData(cds)$dataset_genotype  <- com_sub@meta.data[ , "dataset_genotype"]
colData(cds)$sample  <- com_sub@meta.data[ , "sample"]

cds <- preprocess_cds(cds, num_dim = 50)
cds <- align_cds(cds, preprocess_method = "PCA", alignment_group = "sample")
cds <- reduce_dimension(cds, preprocess_method = "Aligned", reduction_method = "UMAP")
cds <- cluster_cells(cds)   
cds <- learn_graph(cds, use_partition = TRUE, close_loop = FALSE) 
cds <- order_cells(cds, reduction_method = "UMAP")
#the pseudotime root was chosen based on the FSCs of the wildtype datasets

cell_type_color <- c("MB 2-5"  = "lightgrey",      
                     "polar cell"  =  "blue",
                     "mature stalk"  = "green4",   
                     "early stalk"   = "green", 
                     "late pFC"    = "#eb7734",
                     "early pFC" ="#ebb434",       
                     "FSC"= "magenta")

#plotting the UMAP coordinates for each dataset, labeled by Seurat cluster
datasets <- unique(colData(cds)$dataset_genotype)
plot_list <- list()

for (i in seq_along(datasets)) {
  ds <- datasets[i]
  
  cds_subset <- cds[, colData(cds)$dataset_genotype == ds]
  
  p <- plot_cells(
    cds_subset,
    color_cells_by = "seurat_clusters",
    label_groups_by_cluster = FALSE,
    label_leaves = FALSE,
    label_roots = FALSE,
    label_branch_points = FALSE,
    show_trajectory_graph = TRUE,
    graph_label_size = 1,
    label_cell_groups = FALSE,
    cell_size = 1
  ) +scale_color_manual(values = cell_type_color)+ ggtitle(paste("Dataset:", ds))+ theme(legend.position = "none")
  
  plot_list[[i]] <- p
}

plot_grid(plotlist = plot_list, ncol = 3, align = "hv")

#plotting the UMAP coordinates for each dataset, labeled by pseudotime
datasets <- unique(colData(cds)$dataset_genotype)
plot_list <- list()

for (i in seq_along(datasets)) {
  ds <- datasets[i]
  
  cds_subset <- cds[, colData(cds)$dataset_genotype == ds]
  
  p <- plot_cells(
    cds_subset,
    color_cells_by = "pseudotime",
    label_groups_by_cluster = FALSE,
    label_leaves = FALSE,
    label_branch_points = FALSE,
    show_trajectory_graph = TRUE,
    label_roots = FALSE,
    cell_size = 0.5) + ggtitle(paste("Dataset:", ds))
  
  plot_list[[i]] <- p
}

plot_grid(plotlist = plot_list, ncol = 3, align = "hv")

#plotting a dotplot with average pseudotime and log2FC of normalized cluster contribution for each dataset and cluster
#normalization for cluster contribution was performed using the w1118 controls from dataset 1
com_list <- SplitObject(com, split.by = "dataset_genotype")

pseudotime_df <- data.frame(
  pseudotime = pseudotime(cds),
  cluster = as.character(colData(cds)$seurat_clusters),
  dataset_genotype = as.character(colData(cds)$dataset_genotype)
)

counts_list <- list()
total_cells_list <- list()

for(dataset_name in names(com_list)) {
  total_cells_list[[dataset_name]] <- ncol(com_list[[dataset_name]])
  
  cds_clusters <- unique(pseudotime_df$cluster)
  cluster_counts <- table(Idents(com_list[[dataset_name]]))
  cluster_counts_subset <- cluster_counts[names(cluster_counts) %in% cds_clusters]
  
  counts_list[[dataset_name]] <- data.frame(
    dataset_genotype = dataset_name,
    cluster = names(cluster_counts_subset),
    n_cells = as.numeric(cluster_counts_subset),
    total_cells = total_cells_list[[dataset_name]]
  )
}

counts_com <- do.call(rbind, counts_list) %>%
  mutate(prop = n_cells / total_cells)

ref_props <- counts_com %>%
  filter(dataset_genotype == "SOA_w1118") %>%
  select(cluster, ref_n_cells = n_cells, ref_total_cells = total_cells, ref_prop = prop)

counts_df <- counts_com %>%
  left_join(ref_props, by = "cluster") %>%
  mutate(log2FC = log2(prop / ref_prop))

summary_df <- counts_df %>%
  left_join(
    pseudotime_df %>%
      group_by(dataset_genotype, cluster) %>%
      summarise(avg_pseudotime = mean(pseudotime, na.rm = TRUE), .groups = "drop"),
    by = c("dataset_genotype", "cluster")
  )

ggplot(summary_df, aes(
  x = dataset_genotype,
  y = factor(cluster, levels = sort(unique(cluster))),
  size = log2FC,        
  color = avg_pseudotime             
)) +
  geom_point(alpha = 0.9) +
  scale_color_viridis_c(option = "plasma") + 
  scale_size(range = c(2, 12), name = "log2FC\n(vs SOA_w1118)") +
  labs(
    x = "Dataset-genotype",
    y = "Seurat cluster",
    color = "Average pseudotime"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "right"
  )






