library(dplyr)
library(Seurat)
library(patchwork)
library(readxl)
library(tidyseurat)
library(ggplot2)
library(tidyverse)
library(RCurl)
library(cowplot)
library(sctransform)
library(here)
library(stringr)
library(reshape2)
library(ggplot2)

data_dir <- "D:/thanhtuyen/zombie/MixModel/Inputfiles/filtered_feature_bc_matrix"

list.files(data_dir)
hdf.data <- Read10X(data.dir=data_dir, gene.column=2, cell.column=1, strip.suffix=TRUE)

hdfseurat <- CreateSeuratObject(counts = hdf.data, project = "MachineLearningSenescence", min.cells=3, min.features=200)
hdfseurat

#Adding percentage of mitochondrial genes
hdfseurat[["percent.mt"]] <- PercentageFeatureSet(hdfseurat, pattern = "^MT-")
metadata<-hdfseurat@meta.data

#Adding a barcode column
metadata$Barcode<-rownames(metadata)

# Gán nhãn Sample dựa vào suffix của barcode
DS2D_Names <- metadata %>% 
  filter(str_detect(Barcode, "-1$")) %>%
  select(Barcode) %>%
  mutate(Sample = "DS2D") 

DS3D_Names <- metadata %>% 
  filter(str_detect(Barcode, "-2$")) %>%
  select(Barcode) %>%
  mutate(Sample = "DS3D") 

EP2D_Names <- metadata %>% 
  filter(str_detect(Barcode, "-3$")) %>%
  select(Barcode) %>%
  mutate(Sample = "EP2D")

EP3D_Names <- metadata %>% 
  filter(str_detect(Barcode, "-4$")) %>%
  select(Barcode) %>%
  mutate(Sample = "EP3D")

# Gộp lại
x <- rbind(DS2D_Names, DS3D_Names, EP2D_Names, EP3D_Names)

# Merge vào metadata — barcode không khớp suffix nào → là Mix
metadata_merge <- metadata %>%
  left_join(x, by="Barcode") %>%
  mutate(Sample = ifelse(is.na(Sample), "Mix", Sample))


# Tạo lại Seurat object với metadata mới
hdfseurat <- CreateSeuratObject(
  counts = hdf.data, 
  project = "MachineLearningSenescence", 
  min.cells = 3, 
  min.features = 200, 
  meta.data = metadata_merge
)

rds_file <- "hdfseurat_mix.rds"

saveRDS(hdfseurat, file = rds_file)


