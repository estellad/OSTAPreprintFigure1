library(Banksy)
library(BiocParallel)
library(DropletUtils)
library(ggplot2)
library(ggspavis)
library(igraph)
library(OSTA.data)
library(patchwork)
library(pheatmap)
library(scater)
library(scran)
library(scuttle)
library(spacexr)
library(SpatialExperiment)
library(SpotSweeper)
library(Statial)
library(tidyr)
library(VisiumIO)

# retrieve dataset from OSF repo
id <- "VisiumHD_HumanColon_Oliveira"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)
# read 8um bins into 'SpatialExperiment'
vhd8 <- TENxVisiumHD(
  spacerangerOut=td, 
  processing="filtered",
  format="h5", 
  images="lowres", 
  bin_size="008") |>
  import()
# use gene symbols as feature names
gs <- rowData(vhd8)$Symbol
rownames(vhd8) <- make.unique(gs)
colnames(vhd8) <- vhd8$barcode # TODO: VisiumIO bug?
vhd8

# retrieve annotations
gz <- "binned_outputs/square_008um/deconvolution.csv.gz"
df <- read.csv(file.path(td, gz), row.names=2)
head(df <- df[complete.cases(df), -1])

# keep only annotated bins
vhd8 <- vhd8[, rownames(df)]
names(df) <- c("DeconClass", "DeconLabel1", "DeconLabel2")
colData(vhd8)[names(df)] <- df

# read 16um bins into 'SpatialExperiment'
vhd16 <- TENxVisiumHD(
  spacerangerOut=td,
  processing="filtered",
  format="h5",
  images="lowres",
  bin_size="016") |>
  import()
# use symbols as feature names
gs <- rowData(vhd16)$Symbol
rownames(vhd16) <- make.unique(gs)
colnames(vhd16) <- vhd16$barcode # TODO: VisiumIO bug?
vhd16

.rng <- \(spe) {
  xy <- spatialCoords(spe)*scaleFactors(spe)
  xs <- range(xy[, 1]); ys <- nrow(imgRaster(spe))-range(xy[, 2])
  x1 <- xs[1] + 4*(xs[2]-xs[1])/8; x2 <- xs[2] - 3*(xs[2]-xs[1])/8
  y1 <- ys[1] + 3*(ys[2]-ys[1])/8; y2 <- ys[2] - 4*(ys[2]-ys[1])/8
  list(box=c(x1, x2, y1, y2), cov=c(xs, ys))
}
vhd8r <- .rng(vhd8)
# vhd16r <- .rng(vhd16) 
# use 8um bounding boxes to subset spes at both resolutions; 
# it is similar to 16um's box range 
.box <- \(roi, lty, lwd, col) {
  geom_rect(
    xmin=vhd8r[[roi]][1], xmax=vhd8r[[roi]][2], 
    ymin=vhd8r[[roi]][3], ymax=vhd8r[[roi]][4],
    col=col, fill=NA, linetype=lty, linewidth=lwd)
}
cov <- .box(roi="cov", lty=2, lwd=1/2, col="grey")
box <- .box(roi="box", lty=4, lwd=2/3, col="black")
# plotting
.lim <- \(spe) list(
  xlim(spe[["box"]][c(1, 2)]),
  ylim(spe[["box"]][c(4, 3)]))

.sub <- function(spe, rng, roi="box") {
  xs <- rng[[roi]][c(1, 2)]
  ys <- nrow(imgRaster(spe)) - rng[[roi]][c(3,4)]
  xy <- spatialCoords(spe)*scaleFactors(spe)
  spe[, xy[, 1] > xs[1] & xy[, 1] < xs[2] & 
        xy[, 2] > ys[1] & xy[, 2] < ys[2] ]
}
.vhd16 <- .sub(spe=vhd16, rng=vhd8r)
dim(.vhd16)

# calculate per-cell QC metrics
mt <- grepl("^MT-", rownames(.vhd16))
.vhd16 <- addPerCellQCMetrics(.vhd16, subsets=list(mt=mt))

p <- plotCoords(.vhd16, annotate = "subsets_mt_percent", point_shape = 15) + 
  theme_void() + 
  scale_color_gradientn(colors = pals::jet()) +
  theme(legend.position = "none", 
        panel.border = element_blank()) + 
  ggtitle(NULL)

p


pdf(file.path("~/Desktop/OSTAPreprintFigure1/subfigures", 
              "v_VisiumHD_bin.pdf"), 
    width = 1.25, height = 1.25)
p
dev.off()


