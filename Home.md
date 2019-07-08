# Single Cell Analysis Pipelines

### Seurat

**Load libraries**
>library(dplyr)
>library(Seurat)
>library(reticulate)
>use_python("/ihome/crc/install/python/anaconda3.7-5.3.1_genomics/bin/python") #Set python version if on HTC

**Load in data and create Seurat object**
>pbmc.data <- Read10X(data.dir = "/zfs1/uchandran/wis29/CellRanger/Vignette/filtered_gene_bc_matrices/hg19")
>pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
>pbmc
>

**Add mitochondrial features parameter and examine statistics**
>pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
>VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
>plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
>plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
>CombinePlots(plots = list(plot1, plot2))
>
![](https://i.imgur.com/qHSJTZg.png)
![](https://i.imgur.com/KbypxGz.png)



**Filter the data**
>pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
>

**Normalize the data**
>pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)
>

**Find variable features and examine the top genes**
>pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
>top10 <- head(VariableFeatures(pbmc), 10)
>plot1 <- VariableFeaturePlot(pbmc)
>plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
>CombinePlots(plots = list(plot1, plot2))
>

**Scale the data**
>all.genes <- rownames(pbmc)
>pbmc <- ScaleData(pbmc, features = all.genes)
>

**Run principle component analysis and axamine the PC's**
>pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
>print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
>VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
>DimPlot(pbmc, reduction = "pca")
>DimHeatmap(pbmc, dims = 1, cells = 500, balanced = TRUE)
>DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE)
>
![](https://i.imgur.com/hqOUSyo.png)
![](https://i.imgur.com/3hF4dEy.png)
![](https://i.imgur.com/Anm5Jh3.png)
![](https://i.imgur.com/zcHrPpI.png)


**Look at significance of PC's with the Jackstraw plot**
>pbmc <- JackStraw(pbmc, num.replicate = 100)
>pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
>JackStrawPlot(pbmc, dims = 1:15)
>
![](https://i.imgur.com/TjffABR.png)


**Calculate neighbors and clusters**
>ElbowPlot(pbmc)
>pbmc <- FindNeighbors(pbmc, dims = 1:15)
>pbmc <- FindClusters(pbmc, resolution = 0.5)
>head(Idents(pbmc), 5)
>
![](https://i.imgur.com/tHS6CHj.png)


**Draw tSNE plot with the UMAP algorithm**
>pbmc <- RunUMAP(pbmc, dims = 1:10)
>DimPlot(pbmc, reduction = "umap")
>
![](https://i.imgur.com/1YHC0Lx.png)


**Find biomarkers**
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 1, min.pct = 0.25)
>head(cluster1.markers, n = 5)
>cluster5.markers <- FindMarkers(pbmc, ident.1 = 5, ident.2 = c(0, 3), min.pct = 0.25)
>head(cluster5.markers, n = 5)
>pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
>pbmc.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_logFC)
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
>

**Run differential expression between clusters**
>VlnPlot(pbmc, features = c("MS4A1", "CD79A"))
>VlnPlot(pbmc, features = c("NKG7", "PF4"), slot = "counts", log = TRUE)
>FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"))
>top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_logFC)
>DoHeatmap(pbmc, features = top10$gene) + NoLegend()
>
![](https://i.imgur.com/bZgeP6B.png)
![](https://i.imgur.com/TujkHJ3.png)
![](https://i.imgur.com/vTO8Nnc.png)
![](https://i.imgur.com/XPosbi2.png)

### Seurat with Scran normalization

**Load libraries**
>library(dplyr)
>library(Seurat)
>library(scran)
>library(reticulate)
>use_python("/ihome/crc/install/python/anaconda3.7-5.3.1_genomics/bin/python") #Set python version if on HTC

**Load in data and create Seurat object**
>pbmc.data <- Read10X(data.dir = "/zfs1/uchandran/wis29/CellRanger/Vignette/filtered_gene_bc_matrices/hg19")
>pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
>pbmc
>

**Add mitochondrial features parameter and examine statistics**
>pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
>VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
>plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
>plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
>CombinePlots(plots = list(plot1, plot2))
>
![](https://i.imgur.com/qHSJTZg.png)
![](https://i.imgur.com/KbypxGz.png)



**Filter the data**
>pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
>

**Normalize the data**
> pbmc <- as.SingleCellExperiment(pbmc)
> pbmc <- computeSumFactors(pbmc)
> pbmc <- as.Seurat(pbmc, counts = "counts", data = "logcounts")
>

**Find variable features and examine the top genes**
>pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
>top10 <- head(VariableFeatures(pbmc), 10)
>plot1 <- VariableFeaturePlot(pbmc)
>plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
>CombinePlots(plots = list(plot1, plot2))
>

**Scale the data**
>all.genes <- rownames(pbmc)
>pbmc <- ScaleData(pbmc, features = all.genes)
>

**Run principle component analysis and axamine the PC's**
>pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
>print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
>VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
>DimPlot(pbmc, reduction = "pca")
>DimHeatmap(pbmc, dims = 1, cells = 500, balanced = TRUE)
>DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE)
>
![](https://i.imgur.com/4BZgzEj.png)
![](https://i.imgur.com/WUsxh6H.png)
![](https://i.imgur.com/YCLb7mf.png)
![](https://i.imgur.com/PaM4EAd.png)



**Look at significance of PC's with the Jackstraw plot**
>pbmc <- JackStraw(pbmc, num.replicate = 100)
>pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
>JackStrawPlot(pbmc, dims = 1:15)
>
![](https://i.imgur.com/i5btJvn.png)



**Calculate neighbors and clusters**
>ElbowPlot(pbmc)
>pbmc <- FindNeighbors(pbmc, dims = 1:15)
>pbmc <- FindClusters(pbmc, resolution = 0.5)
>head(Idents(pbmc), 5)
>
![](https://i.imgur.com/FXPB6t1.png)



**Draw tSNE plot with the UMAP algorithm**
>pbmc <- RunUMAP(pbmc, dims = 1:10)
>DimPlot(pbmc, reduction = "umap")
>
![](https://i.imgur.com/ZNxA840.png)



**Find biomarkers**
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 1, min.pct = 0.25)
>head(cluster1.markers, n = 5)
>cluster5.markers <- FindMarkers(pbmc, ident.1 = 5, ident.2 = c(0, 3), min.pct = 0.25)
>head(cluster5.markers, n = 5)
>pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
>pbmc.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_logFC)
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
>

**Run differential expression between clusters**
>VlnPlot(pbmc, features = c("MS4A1", "CD79A"))
>VlnPlot(pbmc, features = c("NKG7", "PF4"), slot = "counts", log = TRUE)
>FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"))
>top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_logFC)
>DoHeatmap(pbmc, features = top10$gene) + NoLegend()
>
![](https://i.imgur.com/jIOTzfz.png)
![](https://i.imgur.com/MREd1eE.png)
![](https://i.imgur.com/aVp0itc.png)
![](https://i.imgur.com/YzuuLO6.png)

### Seurat with Scater normalization

**Load libraries**
>library(dplyr)
>library(Seurat)
>library(scater)
>library(reticulate)
>use_python("/ihome/crc/install/python/anaconda3.7-5.3.1_genomics/bin/python") #Set python version if on HTC

**Load in data and create Seurat object**
>pbmc.data <- Read10X(data.dir = "/zfs1/uchandran/wis29/CellRanger/Vignette/filtered_gene_bc_matrices/hg19")
>pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmc3k", min.cells = 3, min.features = 200)
>pbmc
>

**Add mitochondrial features parameter and examine statistics**
>pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
>VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
>plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
>plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
>CombinePlots(plots = list(plot1, plot2))
>
![](https://i.imgur.com/qHSJTZg.png)
![](https://i.imgur.com/KbypxGz.png)



**Filter the data**
>pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
>

**Normalize the data**
> pbmc <- as.SingleCellExperiment(pbmc)
> pbmc <- normalize(pbmc)
> pbmc <- as.Seurat(pbmc, counts = "counts", data = "logcounts")
>

**Find variable features and examine the top genes**
>pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
>top10 <- head(VariableFeatures(pbmc), 10)
>plot1 <- VariableFeaturePlot(pbmc)
>plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
>CombinePlots(plots = list(plot1, plot2))
>
![](https://i.imgur.com/EuWXoUn.png)


**Scale the data**
>all.genes <- rownames(pbmc)
>pbmc <- ScaleData(pbmc, features = all.genes)
>

**Run principle component analysis and axamine the PC's**
>pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
>print(pbmc[["pca"]], dims = 1:5, nfeatures = 5)
>VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
>DimPlot(pbmc, reduction = "pca")
>DimHeatmap(pbmc, dims = 1, cells = 500, balanced = TRUE)
>DimHeatmap(pbmc, dims = 1:15, cells = 500, balanced = TRUE)
>
![](https://i.imgur.com/iTWQUGV.png)
![](https://i.imgur.com/CDzezmO.png)
![](https://i.imgur.com/hWvC7IK.png)
![](https://i.imgur.com/gN4QRiY.png)


**Look at significance of PC's with the Jackstraw plot**
>pbmc <- JackStraw(pbmc, num.replicate = 100)
>pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
>JackStrawPlot(pbmc, dims = 1:15)
>
![](https://i.imgur.com/ScaHDiW.png)


**Calculate neighbors and clusters**
>ElbowPlot(pbmc)
>pbmc <- FindNeighbors(pbmc, dims = 1:15)
>pbmc <- FindClusters(pbmc, resolution = 0.5)
>head(Idents(pbmc), 5)
>
![](https://i.imgur.com/aBVCR59.png)



**Draw tSNE plot with the UMAP algorithm**
>pbmc <- RunUMAP(pbmc, dims = 1:10)
>DimPlot(pbmc, reduction = "umap")
>
![](https://i.imgur.com/4zAXoc3.png)



**Find biomarkers**
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 1, min.pct = 0.25)
>head(cluster1.markers, n = 5)
>cluster5.markers <- FindMarkers(pbmc, ident.1 = 5, ident.2 = c(0, 3), min.pct = 0.25)
>head(cluster5.markers, n = 5)
>pbmc.markers <- FindAllMarkers(pbmc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
>pbmc.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_logFC)
>cluster1.markers <- FindMarkers(pbmc, ident.1 = 0, logfc.threshold = 0.25, test.use = "roc", only.pos = TRUE)
>

**Run differential expression between clusters**
>VlnPlot(pbmc, features = c("MS4A1", "CD79A"))
>VlnPlot(pbmc, features = c("NKG7", "PF4"), slot = "counts", log = TRUE)
>FeaturePlot(pbmc, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP", "CD8A"))
>top10 <- pbmc.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_logFC)
>DoHeatmap(pbmc, features = top10$gene) + NoLegend()
>
![](https://i.imgur.com/N3g0YTh.png)
![](https://i.imgur.com/vkvgFZb.png)
![](https://i.imgur.com/dXxYhwK.png)
![](https://i.imgur.com/8GzncYg.png)
