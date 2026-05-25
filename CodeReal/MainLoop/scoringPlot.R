library(Seurat)
library(monocle3)
library(ggplot2)
library(ggridges)

# Load data
query <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_2D_HVG2000.rds")

# Load cds đã có pseudotime
cds <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdf_monocle3_2D_cds.rds")

# Gán pseudotime vào metadata Seurat
query$pseudotime <- pseudotime(cds)[colnames(query)]

# Scatter plot: Pseudotime vs hUSI score
scatter_plot <- ggplot(query@meta.data, aes(x = pseudotime, y = hUSI_score, color = Sample)) +
  geom_point(alpha = 0.5, size = 0.8) +
  geom_smooth(method = "loess", color = "black", se = TRUE) +
  labs(
    title = "Pseudotime vs hUSI Score (2D)",
    x = "Pseudotime",
    y = "hUSI Score"
  ) +
  theme_classic()

# Load model
#load("sc/SenOCLR_features.rdata")

# Normalize trước
#query <- NormalizeData(query)

# Lấy data layer
#profile_data <- GetAssayData(query, layer="data")

# Tính hUSI score
#husi_scores <- cal_hUSI(profile_data)

# Gán vào metadata
#query$hUSI_score <- husi_scores

# Load model



scatter_plot

ggsave("D:/thanhtuyen/zombie/MixModel/Output/scatter_pseudotime_hUSI_2D.png", 
       plot=scatter_plot, width=8, height=6, dpi=300)

# Ridge plot: phân phối hUSI score theo Sample
ridge_plot <- ggplot(query@meta.data, aes(x = hUSI_score, y = Sample, fill = Sample)) +
  geom_density_ridges(alpha = 0.7) +
  labs(
    title = "hUSI Score Distribution by Sample (2D)",
    x = "hUSI Score",
    y = "Sample"
  ) +
  theme_classic()

ridge_plot
ggsave("D:/thanhtuyen/zombie/MixModel/Output/ridge_hUSI_2D.png", 
       plot=ridge_plot, width=8, height=6, dpi=300)

sse_plot <- ggplot(query@meta.data, aes(x=pseudotime, y=hUSI_score, color=factor(Senescence_SSE))) +
  geom_point(alpha=0.5, size=0.8) +
  geom_smooth(method="loess", se=TRUE) +
  theme_classic()

ggsave(
  "D:/thanhtuyen/zombie/MixModel/Output/scatter_pseudotime_SSE_2D.png",
  plot = sse_plot,
  width = 8,
  height = 6,
  dpi = 300
)

gmm_plot <- ggplot(query@meta.data, aes(x=pseudotime, y=hUSI_score, color=factor(Senescence_GMM))) +
  geom_point(alpha=0.5, size=0.8) +
  geom_smooth(method="loess", se=TRUE) +
  labs(
    title="Pseudotime vs hUSI Score (GMM 2D)",
    x="Pseudotime",
    y="hUSI Score",
    color="GMM Class"
  ) +
  theme_classic()

gmm_plot
ggsave("D:/thanhtuyen/zombie/MixModel/Output/scatter_pseudotime_GMM_2D.png",
       plot=gmm_plot, width=8, height=6, dpi=300)

#saveRDS(query, file = "query_with_pseudotime_hUSI.rds")