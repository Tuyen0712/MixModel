load('sc/SenOCLR_features.rdata')
library(Seurat)
library(dplyr)
library(mclust)

### calculate hUSI scores
minmax <- function(x){
  x_scale = (x-min(x))/(max(x)-min(x))
  return(x_scale)
}
cal_hUSI <- function(profile){
    w = SenOCLR$w
    genes = intersect(names(w),rownames(profile))
    w = w[genes]
    profile = profile[genes,] %>% as.matrix()
    scores = apply(profile, 2, function(s) {cor(w , s, method="spearman" )}) %>% minmax()
    names(scores) = colnames(profile)
    return(scores)
}
### SSE
SSE_hUSI <- function(scores){
    if(is.null(names(scores))){
        print("hUSI scores must be a named vector!!!")
    }
    else {
        th = NA
        minSSE = NA
        for (i in scores){
            low = scores[scores <= i]
            high = scores[scores > i]
            sse = sum((low-mean(low))^2) + sum((high-mean(high))^2)
            if(is.na(th) & is.na(minSSE)){th = i;minSSE = sse}
            else if (sse < minSSE) {th = i;minSSE = sse}
            else {th = th;minSSE = minSSE}
        }
        senclass = ifelse(scores <= th,0,1)
        names(senclass) = names(scores)
        return(senclass)
    }
}
### GMM
suppressMessages(library(mclust))
suppressMessages(library(dplyr))

GMM_hUSI <- function(scores){
    set.seed(123)
    if(is.null(names(scores))){
        print("hUSI scores must be a named vector!!!")
    }
    else {
        model = scores %>% Mclust()
        meanV = model$parameters$mean
        scores = sort(scores)
        senclass = c()
        meanV = sort(meanV)
       for(i in 1:length(meanV)){
            class_labels = ifelse(scores < meanV[i],i,i+1)
            names(class_labels) = names(scores)
            if(i == length(meanV)){
                senclass = c(senclass,class_labels)
            }
            else {
                senclass = c(senclass,class_labels[class_labels == i])
            }
            scores = scores[class_labels != i]
        }
        return(senclass)
    }

}

# Đọc file chứa noise genes load("SenOCLR_l2=1_drop.rdata")
### paste vô mới

hdfseurat_filt_2D <- readRDS(file = "D:\\thanhtuyen\\zombie\\MixModel\\Data\\hdfseurat_filt_2D.rds")
hdfseurat_filt_3D <- readRDS(file = "D:\\thanhtuyen\\zombie\\MixModel\\Data\\hdfseurat_filt_3D.rds")


hdfseurat_filt_3D <- NormalizeData(hdfseurat_filt_3D)

profile_data <- GetAssayData(
  hdfseurat_filt_3D,
  layer = "data"
)

husi_scores <- cal_hUSI(profile_data)

query$hUSI_score <- husi_scores

saveRDS(query, "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_3D.rds")

#hdfseurat_filt_3D$hUSI_score <- husi_scores


#VlnPlot(hdfseurat_filtered, features = "hUSI_score")
#hist(husi_scores, breaks = 50)
sen_class_sse <- SSE_hUSI(husi_scores)

# lưu label
query$Senescence_SSE <- sen_class_sse

saveRDS(query, "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_3D.rds")


sen_class_GMM <- GMM_hUSI(husi_scores)

# lưu label
hdfseurat_filt_2D$Senescence_GMM <- sen_class_GMM
saveRDS(hdfseurat_filt_2D, "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_2D.rds")

# tìm variable genes
hdfseurat_filt_2D <- FindVariableFeatures(hdfseurat_filt_2D)

# scale
hdfseurat_filt_2D <- ScaleData(hdfseurat_filt_2D)

# PCA
hdfseurat_filt_2D <- RunPCA(hdfseurat_filt_2D)

# UMAP
hdfseurat_filt_2D <- RunUMAP(
  hdfseurat_filt_2D,
  dims = 1:30
)
Reductions(hdfseurat_filt_2D)
DimPlot(
  hdfseurat_filt_2D,
  group.by = "Senescence_SSE"
)

DimPlot(
  hdfseurat_filt_2D,
  group.by = "Senescence_GMM"
)




hdfseurat_filt_3D <- FindVariableFeatures(hdfseurat_filt_3D, selection.method ="vst", nfeatures=2000)
VariableFeatures(hdfseurat_filt_3D)

# lưu object Seurat
saveRDS(
  hdfseurat_filt_3D,
  file = "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_3D_HVG2000.rds"
)

hdfseurat_filt_2D <- FindVariableFeatures(hdfseurat_filt_2D, selection.method ="vst", nfeatures=2000)
VariableFeatures(hdfseurat_filt_2D)

# lưu object Seurat
saveRDS(
  hdfseurat_filt_2D,
  file = "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_2D_HVG2000.rds"
)


hdfseurat_filt_3D <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_3D.rds")

hdfseurat_filt_3D <- NormalizeData(hdfseurat_filt_3D)

profile_data <- GetAssayData(hdfseurat_filt_3D, layer = "data")

husi_scores <- cal_hUSI(profile_data)

stopifnot(length(husi_scores) == ncol(hdfseurat_filt_3D))

hdfseurat_filt_3D$hUSI_score <- husi_scores
hdfseurat_filt_3D$Senescence_SSE <- SSE_hUSI(husi_scores)
hdfseurat_filt_3D$Senescence_GMM <- GMM_hUSI(husi_scores)

hdfseurat_filt_3D <- FindVariableFeatures(
  hdfseurat_filt_3D,
  selection.method = "vst",
  nfeatures = 2000
)

saveRDS(
  hdfseurat_filt_3D,
  "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_3D_HVG2000.rds"
)



hdfseurat_filt_3D <- readRDS("D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filt_2D.rds")

hdfseurat_filt_3D <- NormalizeData(hdfseurat_filt_3D)

profile_data <- GetAssayData(hdfseurat_filt_3D, layer = "data")

husi_scores <- cal_hUSI(profile_data)

stopifnot(length(husi_scores) == ncol(hdfseurat_filt_3D))

hdfseurat_filt_3D$hUSI_score <- husi_scores
hdfseurat_filt_3D$Senescence_SSE <- SSE_hUSI(husi_scores)
hdfseurat_filt_3D$Senescence_GMM <- GMM_hUSI(husi_scores)

hdfseurat_filt_3D <- FindVariableFeatures(
  hdfseurat_filt_3D,
  selection.method = "vst",
  nfeatures = 2000
)

saveRDS(
  hdfseurat_filt_3D,
  "D:/thanhtuyen/zombie/MixModel/Data/hdfseurat_filtered_2D_HVG2000.rds"
)
