#
rm(list=ls())
library(scMC)
library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)
setwd("/Users/suoqinjin/Documents/scMC_SeuratWrapper")
future::plan("multiprocess", workers = 4)
options(future.rng.onMisuse="ignore")
# import data
load("/Users/suoqinjin/Documents/scMC_SeuratWrapper/tutorial/data_dermis.rda")
data.input <- data_dermis
sample.name <- names(data.input)

######### Part I: Setup the a list of Seurat objects, one per dataset ##############
object.list <- vector("list", length(sample.name))
names(object.list) <- sample.name
for (i in 1:length(object.list)) {
  # Initialize the Seurat object with the raw (non-normalized data) for each dataset
  object.list0 <- CreateSeuratObject(counts = data.input[[i]], min.cells = 3, min.features = 200)
  # calculate mitochondrial QC metrics
  object.list0[["percent.mt"]] <- PercentageFeatureSet(object.list0, pattern = "^mt-")
  object.list0$sample.name <- sample.name[i]
  object.list[[i]] <-  object.list0
  rm(object.list0)
}

# step1. pre-processing each dataset
##  QC and selecting cells for further analysis
for (i in 1:length(object.list)) {
  # Visualize QC metrics as a violin plot
  gg <- VlnPlot(object.list[[i]], features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.0001,cols=c("#a6cee3"))
  print(gg)
  Sys.sleep(2)
  # plot1 <- FeatureScatter(object.list[[i]], feature1 = "nCount_RNA", feature2 = "percent.mt", pt.size = 0.1,cols=c("black"))
  # plot2 <- FeatureScatter(object.list[[i]], feature1 = "nCount_RNA", feature2 = "nFeature_RNA", pt.size = 0.1,cols=c("black"))
  # plot1 + plot2
  object.list[[i]] <- subset(object.list[[i]], subset = nFeature_RNA < 7000 & nCount_RNA < 40000 & percent.mt < 10)
}
lapply(object.list, function(x) dim(x@assays$RNA@data))

## Normalizing, scaling the data and feature selection
for (i in 1:length(object.list)) {
  x <- NormalizeData(object.list[[i]], verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE, nfeatures = 3000)
 #x <- FindVariableFeatures(x, selection.method = "mean.var.plot", verbose = FALSE, mean.cutoff = c(0.01, 5), dispersion.cutoff = c(0.25, Inf))
  # perform scaling on the previously identified variable features
  x <- ScaleData(x, verbose = FALSE)
  object.list[[i]] <- x
}


########### Part II: Perform an integrated analysis using scMC ###########
# step2. identify clusters with different resolution for each condition
# compute SNN
object.list <- identifyNeighbors(object.list)
# identify clusters
object.list <- identifyClusters(object.list)

## step3. detect cluster-specific cells with high confident
features.integration = identifyIntegrationFeatures(object.list)
object.list <- identifyConfidentCells(object.list, features.integration)

## step4. Identify marker genes associated with the putative cell clusters in each dataset
object.list <- identifyMarkers(object.list)

## step 5. Learn technical variation between any two datasets
structured_mat <- learnTechnicalVariation(object.list, features.integration)

## step 7. Learn a shared embedding of cells across all datasets after removing technical variation
combined <- merge(x = object.list[[1]],y = object.list[2:length(x = object.list)])
combined@meta.data <- combined@meta.data %>% select(-starts_with("RNA_snn_res"))
VariableFeatures(combined) <- features.integration
combined <- integrateData(combined, structured_mat, lambda = 1)

########### Part III: Run the standard workflow for visualization and clustering ###########
nPC = 40
combined <- FindNeighbors(combined, reduction = "scMC", dims = 1:nPC)
combined <- FindClusters(combined, algorithm = 4, resolution = 0.05)
levels(Idents(combined))
combined <- BuildClusterTree(combined, reorder = T, reorder.numeric = T, verbose = F)
combined <- RunUMAP(combined, reduction='scMC', dims = 1:nPC)
dimPlot(combined, reduction = "umap", group.by = c("sample.name","ident"))

combined <- ScaleData(combined, feature = rownames(combined), verbose = FALSE)
markers <- FindAllMarkers(combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
Misc(combined, slot = 'markers') <- markers
top10 <- markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
pdf('dermis_heatmap112.pdf')
#DoHeatmap(combined, features = top10$gene) + scale_fill_gradientn(colors = color.heatmap.use) + NoLegend()
#doHeatmap(combined, features = top10$gene)
doHeatmap(combined, features=top10$gene, group.by='ident', additional.group.by = c('sample.name'))
dev.off()


## Annotation
## Labeling the clusters by cell type ##
new.cluster.ids <- c("Immune", "Hh-inactive Fib", "Hh-active Fib",  "Schwann", "Endotheial","Muscle")
names(new.cluster.ids) <- levels(combined)
combined <- RenameIdents(combined, new.cluster.ids)
new.order <- c("Hh-inactive Fib", "Hh-active Fib","Immune","Endotheial", "Muscle", "Schwann")
combined@active.ident <- factor(combined@active.ident, levels = new.order)


## Visualization
dimPlot(combined, reduction = "umap", label = TRUE)
dimPlot(combined, reduction = "umap", split.by = "sample.name", combine = T)

p1 <- dimPlot(combined, reduction = "umap", group.by = "sample.name", colors.ggplot = T)
p2 <- dimPlot(combined, reduction = "umap", label = F)
gg <- patchwork::wrap_plots(p1, p2, ncol = 2)
gg
cowplot::save_plot(filename=paste0("integration_dermis", "_umap.pdf"), plot=gg, base_width = 8, base_height = 3)

features = c('Pdgfra','Lox','Ptch1','Gli1')
gg <- featurePlot(combined, features = features, show.legend = F, show.axes = F)
gg <- patchwork::wrap_plots(plots = gg, ncol = 4)
gg
cowplot::save_plot(filename=paste0("overlayKnownMarkers_integration_dermis", "_umap.pdf"), plot=gg, base_width = 5.5, base_height = 6)

features = c('Lox','Ptch1','Cd68','Pecam1','Myh11','Plp1')
gg <- StackedVlnPlot(combined, features = features)
gg
cowplot::save_plot(paste0("violin_markers", "_integration_dermis", ".pdf"), gg, base_height = 3.5, base_width = 2)

gg <- vlnPlot(combined, features = features, stat.add = T, comparisons = list(c("Hh-inactive Fib", "Hh-active Fib")))
patchwork::wrap_plots(plots = gg, ncol = 2)

dotPlot(combined, features = c('Pdgfra','Lox','Ptch1','Gli1'), split.by = "sample.name", idents = c("Hh-inactive Fib", "Hh-active Fib"))


# save data
combined <- ScaleData(combined)
combined$clusters.final <- Idents(combined)
save(combined, file = "scMC_dermis_SeuratV4.RData")
# combined.loom <- as.loom(combined, filename = "scMC_dermis_SeuratV4.loom", verbose = FALSE)
# combined.loom$close_all()
write.table(GetAssayData(combined),file = "preprocessedData_integration_dermis.txt",sep = '\t')
write.table(combined@meta.data,file = "metaData_integration_dermis.txt",sep = '\t')
write.table(Idents(combined),file = "identity_integration_dermis.txt",sep = '\t')
write.table(Embeddings(combined, "scMC"),file = "integratedSpace_scMC_integration.txt",sep = '\t')
write.table(combined[["umap"]]@cell.embeddings,file = "projectedData_umap_integration_dermis.txt",sep = '\t')
write.table(markers,file = "markers_integration_dermis.txt",sep = '\t')
write.table(top10,file = "markersTop10_integration_dermis.txt",sep = '\t')

# combined.loom <- loomR::connect(filename = "scMC_dermis_SeuratV4.loom", mode = "r")
# combined <- as.Seurat(combined.loom)
load("scMC_dermis_SeuratV4.RData")

############# Downstream analysis ##################
## Compute the proportion
gg1 <- computeProportion(combined, x = "clusters.final", fill = "sample.name", colors.use = "Set2")
gg2 <- computeProportion(combined, x = "sample.name", fill = "clusters.final", colors.use = scPalette(6))
gg1 + gg2

## DEG analysis
markers.sample <- identifyDEG(combined, group.by = "sample.name")

unique(markers$cluster)
res.go <- getEnrichedGO(markers.sample, category = "BP", do.simplify = F)




