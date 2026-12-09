# scAutoTune tool (Sun and Pezaris 2026)

# Load packages
library(Seurat)
library(ggplot2)
library(sctransform)
library(glmGamPoi)
library(dplyr)
library(paletteer)
library(harmony)
library(gridExtra)
library(SeuratWrappers)
library(scAutoTune)

set.seed(123) # for reproducibility (optional)


# Import a Seurat object with defined and correct metadata, and with QC already preprocessed
seurat_object <- readRDS("seurat_object.rds")


# DETERMINE OPTIMAL PC NUMBER - HVG x PC SWEEP
pc <- autotune_find_pcs(
  seurat_object,
  feature_steps = seq(500, 6000, by = 500),    # SCTransform + PCA + variance and elbow plot per each HVG value in feature_steps
  max_pcs = 40,          # max number of PCs to compute, 40 by default
  batch_var = NULL,      # batch splitting by metadata column (optional)
  )

# The result is a list with the following four outputs:

pc$pc_df   # all variance explained curves (one row per PC per HVG)
pc$elbow_df    # one row per HVG, with the elbow PC and variance
pc$suggested_pcs    # median elbow across HVG curves (not plotted)
pc$plot    # ggplot object with overlapping curves and stacked elbow lines

# The output suggests the optimal PC number based on the elbow across different HVG number and the explained variance
# The HVG grid shows if the optimal PC changes when varying the variable feature number


# DETERMINE OPTIMAL RESOLUTION - HVG x RESOLUTION SWEEP
res <- autotune_find_features_resolution(
  seurat_object,
  n_pcs = 10,         # number of PCs for the reduction
  nfeatures_range = seq(500, 6000, by = 500),      # range of HVGs to sweep over resolutions
  resolutions = seq(0.02, 1.2, by = 0.02),         # range of clustering resolutions to sweep
  k_val = 10,         # GAM smoothing parameter to control the flexibility of the fitted surface, 10 by default
  batch_var = NULL,   # metadata column for Harmony integration (optional)
  output_csv = NULL,  # output csv path (optional)
  output_pdf = NULL,  # output pdf path (optional)
)

# The result is a list with the following outputs:

res$results_df          # each HVG-res pair should have an associated silhouette score
res$heatmap             # visualize the results as heatmaps, better behaved datasets have smoother surfaces
res$umap_cluster_plot   # visualize if the optimized parameters produce viable clustering
res$umap_label_plot
res$chosen_params       # paramter extraction


# Run downstream Seurat pipeline with the selected optimal parameters
seurat_object <- SCTransform(seurat_object, 
                      vars.to.regress = c("S.Score", "G2M.Score", "Percent_mt"), 
                      variable.features.n = results$chosen_params$nfeatures,    # chosen HVG number
                      verbose = F)

seurat_object <- RunPCA(seurat_object,
                        npcs = max(30, results$chosen_params$n_pcs))

seurat_object <- FindNeighbors(seurat_object, dims = 1:results$chosen_params$n_pcs)

seurat_object <- FindClusters(seurat_object, resolution = results$chosen_params$resolution)

seurat_object <- RunUMAP(seurat_object, reduction = "pca", dims = 1:results$chosen_params$n_pcs)
