# TRREP_ST_Xenium
# Hands-on session for Xenium Spatial Transcriptomics

1️⃣ Install conda environment, activate it and check what is installed:
```bash
conda env create -f ST_omics-env.yml
conda activate ST_omics-env
conda list
```
2️⃣ Download Xenium demo data and unzip it:
```bash
wget https://cf.10xgenomics.com/samples/xenium/1.0.2/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP/Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs.zip
unzip Xenium_V1_FF_Mouse_Brain_Coronal_Subset_CTX_HP_outs.zip
```
3️⃣ Open R console:
```bash
R
```
4️⃣ Seurat analysis (inspired in: https://satijalab.org/seurat/articles/seurat5_spatial_vignette_2)


```r

library(Seurat)

path <- path where you downloaded and unzip the data
# Load the Xenium data
xenium.obj <- LoadXenium(path, fov = "fov", segmentations = "cell")
# remove cells with 0 counts
xenium.obj <- subset(xenium.obj, subset = nCount_Xenium > 0)

# Plot genes and transcripts distribution
VlnPlot(xenium.obj, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)

# Visualize positions of the pan-inhibitory neuron marker Gad1, inhibitory neuron sub-type markers Pvalb, and Sst, and astrocyte marker Gfap on the tissue
ImageDimPlot(xenium.obj, fov = "fov", molecules = c("Gad1", "Sst", "Pvalb", "Gfap"), nmols = 20000)

# Visualize expression levels of well established markers 
ImageFeaturePlot(xenium.obj, features = c("Cux2", "Rorb", "Bcl11b", "Foxp2"), max.cutoff = c(25,
    35, 12, 10), size = 0.75, cols = c("white", "red"))
    
    
# We can zoom in on a chosen area and visualize cell segmentation boundaries along with individual molecules

options(future.globals.maxSize= 891289600)

cropped.coords <- Crop(xenium.obj[["fov"]], x = c(1200, 2900), y = c(3750, 4550), coords = "plot")
xenium.obj[["zoom"]] <- cropped.coords
# visualize cropped area with cell segmentations & selected molecules
DefaultBoundary(xenium.obj[["zoom"]]) <- "segmentation"
ImageDimPlot(xenium.obj, fov = "zoom", axes = TRUE, border.color = "white", border.size = 0.1, cols = "polychrome",
    coord.fixed = FALSE, molecules = c("Gad1", "Sst", "Npy2r", "Pvalb", "Nrn1"), nmols = 10000)

# SCTransform normalization followed by standard dimensionality reduction and clustering.  
   
xenium.obj <- SCTransform(xenium.obj, assay = "Xenium")
xenium.obj <- RunPCA(xenium.obj, npcs = 30, features = rownames(xenium.obj))
xenium.obj <- RunUMAP(xenium.obj, dims = 1:30)
xenium.obj <- FindNeighbors(xenium.obj, reduction = "pca", dims = 1:30)
xenium.obj <- FindClusters(xenium.obj, resolution = 0.3)

# Visualize clusters in umap
DimPlot(xenium.obj)

# Visualize expression levels on umap
FeaturePlot(xenium.obj, features = c("Cux2", "Bcl11b", "Foxp2", "Gad1", "Sst", "Gfap"))

# Visualize clusters in the tissue
ImageDimPlot(xenium.obj, cols = "polychrome", size = 0.75)

```
