library(dplyr)
library(tidyr)
library(scran)
library(igraph)
library(scater)
library(scuttle)
library(SingleR)
library(ggplot2)
library(patchwork)
library(OSTA.data)
library(BayesSpace)
library(BiocParallel)
library(DropletUtils)
library(SpatialExperiment)
library(SpatialExperimentIO)
library(grid)
# set parallelization
bp <- MulticoreParam(4)
# set seed for random number generation
# in order to make results reproducible
set.seed(112358)

# retrieve dataset from OSF repository
id <- "Xenium_HumanColon_Oliveira"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)
(spe <- readXeniumSXE(td))

.plt_xy <- \(spe, col) {
  df <- data.frame(colData(spe), spatialCoords(spe))
  aes <- if (is.numeric(df[[col]])) {
    theme(
      legend.key.height=grid::unit(1, "lines"), 
      legend.key.width=grid::unit(0.5, "lines"))
  } else {
    list(
      theme(legend.key.size=grid::unit(0, "lines")),
      guides(col=guide_legend(override.aes=list(alpha=1, size=2))))
  }
  ggplot(df, aes(y_centroid, x_centroid, col=.data[[col]])) +
    coord_equal() + theme_void() + aes +
    geom_point(stroke=0, size=1/3)
} 

# QC -------------------------------------------------------------------
# compute cell-level QC metrics
spe <- addPerCellQCMetrics(spe)
# identify low-quality cells by thresholding on
# median absolute deviation (MAD) from the median
ol <- perCellQCFilters(spe)
# tabulate # and % of cells discarded 
# due to few counts/detected features
data.frame(
  check.names=FALSE,
  `#`=apply(ol, 2, sum), 
  `%`=round(100*apply(ol, 2, mean), 2))

spe$ol <- ol$discard
.plt_xy(spe, "sum") +  
  scale_color_viridis_c(
    "# counts", 
    trans="log1p",
    breaks=range(spe$sum), 
    labels=c("low", "high")) +
  .plt_xy(spe, "detected") +
  scale_color_viridis_c(
    "# features", 
    breaks=range(spe$detected), 
    labels=c("low", "high")) +
  .plt_xy(spe[, order(spe$ol)], "ol") + 
  scale_color_manual(
    "low-quality",
    labels=c("no", "yes"),
    values=c("lavender", "purple"))

# discard low-quality cells
ncol(spe <- spe[, !ol$discard])

box <- list(xmin=2e3, xmax=5e3, ymin=1e3, ymax=4e3)

xy <- spatialCoords(spe)
i <- 
  xy[, 1] > box$xmin &
  xy[, 1] < box$xmax &
  xy[, 2] > box$ymin &
  xy[, 2] < box$ymax 
ncol(sub <- spe[, i])

# cell area-based normalization
logcounts(sub) <- sweep(assay(sub), 2, sub$cell_area, `/`)
# principal component analysis
sub <- runPCA(sub) #, BPPARAM=bp)


# Annotation --------------------------------------------------------------
# SingleR
# retrieve dataset from OSF repository
id <- "Chromium_HumanColon_Oliveira"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)
# read into 'SingleCellExperiment'
sce <- read10xCounts(list.files(td, "h5$", full.names=TRUE))
cd <- read.csv(list.files(td, "cell_meta", full.names=TRUE))
colData(sce) <- cbind(colData(sce), cd[, -1])
table(sce$Level1) # tabulate low-res. labels
ncol(sce) # overall number of cells


# exclude cells deemed to be of low-quality
sce <- sce[, sce$QCFilter == "Keep"]
# subset cells from same patient
sce <- sce[, grepl("P2", sce$Patient)]
# realize count matrix
assay(sce) <- as(assay(sce), "dgCMatrix")
# log-library size normalization
sce <- logNormCounts(sce)
# restrict to Xenium targets
sce <- sce[rowData(sce)$ID %in% rowData(sub)$ID, ]
# set gene symbols as feature names
rownames(sce) <- rowData(sce)$Symbol
# perform label transfer at the single cell-level,
# using pseudo-bulk Chromium profiles as reference
res <- SingleR(
  test=sub, ref=sce, 
  labels=sce$Level2, 
  aggr.ref=TRUE, BPPARAM=bp)
sub$Level2 <- factor(res$pruned.labels)

idx <- match(sub$Level2, sce$Level2)
table(sub$Level1 <- factor(sce$Level1[idx]))

lab <- list(
  tum=c("Tumor"),
  epi=c("Intestinal Epithelial"),
  imm=c("B cells", "T cells", "Myeloid"),
  str=c("Endothelial", "Fibroblast", "Smooth Muscle"))
idx <- match(sub$Level1, unlist(lab))
lab <- rep.int(names(lab), sapply(lab, length))
table(sub$Level0 <- factor(lab[idx]))


p <- .plt_xy(sub, "Level0") + 
  scale_color_manual(values=c("gold", "cyan", "magenta", "black")) +
  scale_x_reverse() + scale_y_reverse() +
  theme(legend.position = "none")
p


pdf(file.path("~/Desktop/OSTAPreprintFigure1/subfigures", 
              "x_Xenium.pdf"), 
    width = 3.5, height = 3.5)
p
dev.off()






