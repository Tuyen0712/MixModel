library(monocle3)
library(SeuratWrappers)
library(ggplot2)
library(ggpubr)

#========================
# Load Seurat object
#========================
query <- readRDS(
  "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_3D_HVG2000.rds"
)

#========================
# Nếu chưa có UMAP / cluster thì chạy
#========================
if (!"umap" %in% names(query@reductions)) {
  
  query <- NormalizeData(query)
  query <- FindVariableFeatures(query, selection.method="vst", nfeatures=2000)
  query <- ScaleData(query)
  query <- RunPCA(query, features=VariableFeatures(query))  # thêm cái này
  query <- FindNeighbors(query, dims=1:20)
  query <- FindClusters(query, resolution=0.5)
  query <- RunUMAP(query, dims=1:20)
}

#========================
# Convert Seurat -> Monocle3
#========================
cds <- as.cell_data_set(query)

#========================
# Use Seurat partitions/clusters
#========================

# Put all cells into one partition
recreate.partition <- rep(1, ncol(cds))
names(recreate.partition) <- colnames(cds)

cds@clusters$UMAP$partitions <- as.factor(recreate.partition)

# Use Seurat clusters
cds@clusters$UMAP$clusters <- query@active.ident

# Use Seurat UMAP
cds@int_colData@listData$reducedDims$UMAP <- 
  query@reductions$umap@cell.embeddings

#========================
# Learn trajectory graph
#========================
cds <- learn_graph(cds)

#========================
# Choose root cells manually
#========================
plot_cells(cds)


# Sau khi plot hiện lên:
# click vào node đầu trajectory
# rồi stop chunk và chạy tiếp đoạn dưới
root_cells <- colnames(query)[query$Sample == "EP3D"]

root_cells <- intersect(root_cells, colnames(cds))

cds <- order_cells(cds, root_cells = root_cells)

#========================
# Plot pseudotime
#========================
plot1 <- plot_cells(
  cds,
  color_cells_by = "pseudotime",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  label_groups_by_cluster = FALSE,
  label_roots = FALSE,
  graph_label_size = 3,
  group_label_size = 3,
  cell_size = 1
)



plot1

ggsave(
  filename = "pseudotime_trajectory.png",
  plot = plot1,
  path = "D:/thanhtuyen/zombie/MixModel/Output",
  width = 8,
  height = 6,
  dpi = 300
)

#========================
# Save pseudotime into metadata
#========================
query$monocle3_pseudotime <- pseudotime(cds)

#========================
# Density plot
#========================
data.pseudo <- query@meta.data

ggdensity(
  data.pseudo,
  x = "monocle3_pseudotime",
  add = "mean",
  rug = TRUE
)

ggplot(
  data.pseudo,
  aes(x = monocle3_pseudotime)
) +
  geom_density(alpha = 0.2)

#========================
# Feature plots
#========================
FeaturePlot(
  query,
  features = "CDKN1A",
  pt.size = 1
)

ggsave(
  "CDKN1A_featureplot.tiff",
  plot = last_plot(),
  device = "tiff",
  path = "D:/thanhtuyen/zombie/MixModel/Output",
  width = 8,
  height = 8
)

FeaturePlot(
  query,
  features = "CDKN2A",
  pt.size = 1
)

ggsave(
  "CDKN2A_featureplot.tiff",
  plot = last_plot(),
  device = "tiff",
  path = "D:/thanhtuyen/zombie/MixModel/Output",
  width = 8,
  height = 8
)

#========================
# Save objects
#========================
saveRDS(
  query,
  file = "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_3D_pseudotime.rds"
)

saveRDS(
  cds,
  file = "D:/thanhtuyen/zombie/MixModel/Data/hdf_monocle3_3D_cds.rds"
)

# index của nearest neighbor — nếu sau này cần dùng lại đúng index đó thì dùng
#save_monocle_objects(cds, directory_path = "D:/thanhtuyen/zombie/MixModel/Data/cds_2D")
