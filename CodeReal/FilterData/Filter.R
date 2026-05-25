library(data.table)
library(dplyr)
library(gelnet)
library(openxlsx)
library(magrittr)
library(org.Hs.eg.db)
library(GEOquery)
library(limma)
library(affy)
library(DESeq2)
library(dplyr)

source('CodeReal/functions_new.R')
#source('R/functions.R')

#setwd('HUSI/')
################### preprocess collected bulk RNA-seq data #####################
########## read collected bulk samples
raw_TPM = read.csv('Data/GEP_TPM_hUSI.csv') ### uploded to figueshare
dim(raw_TPM)
raw_TPM[1:5,1:5]

gene_id = raw_TPM$gene_id
gene_id = unlist(lapply(strsplit(gene_id,'\\|'),'[',2))
raw_TPM=raw_TPM[,-1]
raw_TPM=raw_TPM[!duplicated(gene_id),]
gene_id=gene_id[!duplicated(gene_id)]
rownames(raw_TPM) = gene_id

raw_meta = read.csv('Data/trainSet_meta843.csv')
rownames(raw_meta) <- raw_meta$Data_id
dim(raw_meta)
raw_meta[1:5,1:5]

########## filter samples
meta = raw_meta[colnames(raw_TPM),]
table(meta$Stage)
meta$evidence_n=rowSums(as.matrix(meta[,c(14:24)]))

meta$label = ifelse(meta$Stage == 'Sene'& meta$evidence_n>=2,'senescent','non-senescent')
table(meta$label)
dat = table(meta$Cell_type_id,meta$label) %>% as.data.frame.array()
dat = dat[apply(dat!= 0 , 1 , all),]

meta = filter(meta,Cell_type_id %in% rownames(dat))
table(meta$label)
meta[1:5,1:5]

exprData = raw_TPM[,rownames(meta)] %>% as.matrix()
dim(exprData)
exprData[1:5,1:5]

###### Remove non protein coding genes
gtf = rtracklayer::import("Data/gencode.v31.annotation.gtf") ### download from gencode
idx = rownames(exprData) %in% as.data.table(gtf)[type %in% "gene" & gene_type %in% "protein_coding"]$gene_name
exprData = exprData[idx,]

###### remove ribosomal and mitchodrial genes
mtGenes = grep("^MT-", rownames(exprData))
riboGenes = grep("^RP[SL]", rownames(exprData))
exprData = exprData[-c(mtGenes, riboGenes),]
sprintf('genes was filtered from %d to %d', nrow(raw_TPM), nrow(exprData))

###### Filter out genes with close to zero expression
idx = apply(exprData, 1, function(v) sum(v<=3) )/ncol(exprData) > 0.99
sprintf('There were %d genes with 99%% of samples having TPM < 3', sum(idx))
sprintf(' Of these, %d genes the mean expression was %0.2g and median %0.2g', 
        sum(idx), mean(exprData[idx,]), median(exprData[idx,]))

exprData = exprData[!idx,]
dim(exprData)
save(exprData,meta,file = 'Data/raw_full.rdata')

###################### calculate cell type marker ##############################
load('Data/raw_full.rdata')
### load raw counts data
counts = read.csv('Data/GEP_Counts_hUSI.csv') ### uploded to figueshare
gene_id = counts$gene_id
gene_id = unlist(lapply(strsplit(gene_id,'\\|'),'[',2))
gene_idx = match(rownames(exprData),gene_id)
counts = counts[,-1]
counts = counts[gene_idx,colnames(exprData)]
rownames(counts) = gene_id[gene_idx]
dim(counts)
counts[1:5,1:5]

### DEGs for non-senescent cells in each cell type
DEGs_celltypes = list()

m = filter(meta,label=='non-senescent')
Expmat=counts[,rownames(m)]
for(c in unique(meta$Cell_type)){
  print(c)
  m$condition = ifelse(m$Cell_type==c,c,'other')
  print(table(m$condition))
  dds <- DESeqDataSetFromMatrix(countData = Expmat, colData = m, design= ~condition)
  dds1 <- DESeq(dds, fitType = 'mean', minReplicatesForReplace = 20, parallel = FALSE)
  res <- results(dds1, contrast = c('condition', c,'other'))
  res = data.frame(res, stringsAsFactors = FALSE, check.names = FALSE)
  res = filter(res,padj<0.05&log2FoldChange>0)
  print(nrow(res))
  DEGs_celltypes[[c]] = res
}

############### filter makers calculated in non-senescent samples ##############
load('Data/raw_full.rdata')

idx_senescent = colnames(exprData) %in% filter(meta, label == 'senescent')$Data_id
table(idx_senescent)

X_tr0 = exprData[,idx_senescent]
sen_meta=meta[idx_senescent,]

genenums=unique(c(seq(1,10,1),seq(10,100,5),120,150,200,300,0))
ari_res=NULL
for (gene_num in genenums) {
  MarkerSets <- lapply(DEGs_celltypes, function(x) {
    x<-filter(x,log2FoldChange>1,padj<0.05);
    x<-x[order(x$log2FoldChange,decreasing = T),]; 
    return(na.omit(rownames(x)[0:gene_num]))})
  
  gene=unique(unlist(MarkerSets))
  newexp_h=X_tr0
  newexp_h=newexp_h[which(!(rownames(newexp_h) %in% gene)),]
  
  sce=CreateSeuratObject(log1p(newexp_h),meta.data = sen_meta[,1:13],min.cells = 3,min.features = 200)#log1pTPM
  sce <- NormalizeData(sce) 
  sce <- FindVariableFeatures(sce, selection.method ="vst", nfeatures =2000)
  sce <- ScaleData(sce,features = rownames(sce))
  sce <- RunPCA(sce, features = VariableFeatures(object = sce))
  sce <- RunUMAP(sce,dims = 1:20)
  sce <- FindNeighbors(sce,dims = 1:20)
  for (res in c(0.6,0.8,1)) {
    sce=FindClusters(sce,resolution = res,algorithm = 2);table(Idents(sce))
  }
  
  for (res in c(0.6,0.8,1)) {
    resd=paste0('RNA_snn_res.',res)
    ari_new1 <- adjustedRandIndex(sce@meta.data$Cell_type, sce@meta.data[,resd])
    dat1=data.frame(gene_num=gene_num,ARI=ari_new1,resolution=res)
    ari_res=rbind(ari_res,dat1)
  }
  
}

###### Top85
gene_num=85
MarkerSets <- lapply(DEGs_celltypes, function(x) {
  x<-filter(x,log2FoldChange>1,padj<0.05);
  x<-x[order(x$log2FoldChange,decreasing = T),]; 
  return(na.omit(rownames(x)[0:gene_num]))})

gene=unique(unlist(MarkerSets))

expadj=X_tr0
expadj=expadj[which(!(rownames(expadj) %in% gene)),]

###### all samples remove cell type marker genes
exprData = exprData[rownames(expadj),]
exprData[,colnames(expadj)] <- expadj
dim(exprData)

save(gene, file="Data/gene_list_85.rdata")

# Load gene list
load("Data/gene_list_85.rdata")

# Load Seurat object của bạn
hdfseurat <- readRDS("R_scripts/hdfseurat_filt.rds")

# Lấy counts matrix
counts <- GetAssayData(hdfseurat, assay="RNA", layer="counts")

# Lọc bỏ 85 gene
counts_filtered <- counts[!(rownames(counts) %in% gene), ]

# Tạo Seurat object mới với counts đã lọc
hdfseurat_filtered <- CreateSeuratObject(
  counts = counts_filtered,
  meta.data = hdfseurat@meta.data
)

# Lưu lại
saveRDS(hdfseurat_filtered, file="R_scripts/hdfseurat_filtered.rds")

#save(exprData,meta,file='Data/raw_drop.rdata')