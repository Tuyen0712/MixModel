library(dplyr)
library(Seurat)
library(gplots)

# Load data
matrisome <- read.csv("D:/thanhtuyen/zombie/MixModel/Data/matrisome.grp", header=FALSE)
matrisome_genes <- matrisome$V1

hdfseurat_filt_2D <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_2D.rds")
hdfseurat_filt_3D <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_3D.rds")

# Tách nhóm Mix từ Seurat object gốc
hdfseurat_mix <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_mix_filtered.rds")
#========================
# Tính median cho 2D
#========================
# Tính median cho 2D
common_genes_2D <- intersect(rownames(hdfseurat_filt_2D), matrisome_genes)
df_2D <- as.data.frame(GetAssayData(hdfseurat_filt_2D, assay="RNA", layer="counts"))
filtered_df_2D <- df_2D[rownames(df_2D) %in% common_genes_2D, ]  # thiếu dòng này
median_df_2D <- data.frame("mediancounts_2D" = apply(filtered_df_2D, 1, median),
                           row.names = rownames(filtered_df_2D))

# Tính median cho 3D
common_genes_3D <- intersect(rownames(hdfseurat_filt_3D), matrisome_genes)
df_3D <- as.data.frame(GetAssayData(hdfseurat_filt_3D, assay="RNA", layer="counts"))
filtered_df_3D <- df_3D[rownames(df_3D) %in% common_genes_3D, ]  # thiếu dòng này
median_df_3D <- data.frame("mediancounts_3D" = apply(filtered_df_3D, 1, median),
                           row.names = rownames(filtered_df_3D))

#========================
# Tính median cho Mix
#========================
common_genes_mix <- intersect(rownames(hdfseurat_mix), matrisome_genes)
if (length(common_genes_mix) == 0) stop("Không tìm thấy gene Matrisome trong nhóm Mix!")
df_mix <- as.data.frame(GetAssayData(hdfseurat_mix, assay="RNA", layer="counts"))
filtered_df_mix <- df_mix[rownames(df_mix) %in% common_genes_mix, ]
median_df_mix <- data.frame("mediancounts_Mix" = apply(filtered_df_mix, 1, median),
                            row.names = rownames(filtered_df_mix))

#========================
# Gộp 3 nhóm lại
#========================
common_row_names <- Reduce(intersect, list(
  rownames(median_df_2D),
  rownames(median_df_3D),
  rownames(median_df_mix)
))

merged_df <- cbind(
  median_df_2D[common_row_names, "mediancounts_2D", drop=FALSE],
  median_df_3D[common_row_names, "mediancounts_3D", drop=FALSE],
  median_df_mix[common_row_names, "mediancounts_Mix", drop=FALSE]
)

#========================
# Heatmap
#========================
merged_df_nozero <- merged_df[rowSums(merged_df != 0) != 0, ]
numeric_matrix <- as.matrix(merged_df_nozero)

breaks <- unique(c(seq(-0.011, 0.01, length=100), seq(0.011, 20, length=100)))
my_palette <- colorRampPalette(c("white", "white", "blue"))(length(breaks)-1)

dir.create("D:/thanhtuyen/zombie/MixModel/Output/Matrisome", recursive=TRUE, showWarnings=FALSE)

png(filename="D:/thanhtuyen/zombie/MixModel/Output/Matrisome/Matrisome_Mix_vs_2D_3D.png", width=800, height=600)

heatmap.2(numeric_matrix, col=my_palette, breaks=breaks, key=TRUE, trace="none",
          main="Matrisome: 2D vs 3D vs Mix", key.title="Gene count",
          cexRow=0.1, cexCol=0.8,
          distfun=function(x) dist(x, method="euclidean"),
          hclust=function(x) hclust(x, method="ward.D2"),
          symkey=FALSE, density.info="none")
dev.off()

heatmap.2(numeric_matrix, col=my_palette, breaks=breaks, key=TRUE, trace="none",
          main="Matrisome: 2D vs 3D vs Mix", key.title="Gene count",
          cexRow=0.1, cexCol=0.8,
          distfun=function(x) dist(x, method="euclidean"),
          hclust=function(x) hclust(x, method="ward.D2"),
          symkey=FALSE, density.info="none")