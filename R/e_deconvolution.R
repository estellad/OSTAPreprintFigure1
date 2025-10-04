library(OSTA.data)
library(VisiumIO)
library(SpatialExperiment)
library(ggspavis)
library(spacexr)
library(CARDspa)
library(ggplot2)
library(patchwork)
library(DropletUtils)
library(BiocParallel)
library(scran)
library(scater)
library(magick)
library(pheatmap)
library(scatterpie)

# retrieve dataset from OSF repository
id <- "Visium_HumanBreast_Janesick"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir = td)

# read into 'SpatialExperiment'
vis <- TENxVisium(
  spacerangerOut = td, 
  processing = "filtered", 
  format = "h5", 
  images = "lowres") |> 
  import()

# set gene symbols as feature names
rownames(vis) <- make.unique(rowData(vis)$Symbol)
vis

vis$pxl_col_in_lowres <- spatialCoords(vis)[, 1] * scaleFactors(vis)
vis$pxl_row_in_lowres <- spatialCoords(vis)[, 2] * scaleFactors(vis)

# Run decon ------------------------------------------------
# retrieve dataset from OSF repo
id <- "Chromium_HumanBreast_Janesick"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir = td)

# read into 'SingleCellExperiment'
fs <- list.files(td, full.names = TRUE)
h5 <- grep("h5$", fs, value = TRUE)
sce <- read10xCounts(h5, col.names = TRUE)

# use gene symbols as feature names
rownames(sce) <- make.unique(rowData(sce)$Symbol)

# retrieve cell type labels
csv <- grep("csv$", fs, value = TRUE)
cd <- read.csv(csv, row.names = 1)

# ignore mixtures
lab <- cd$Annotation
lab[grepl("Hyb", lab)] <- NA 

# simplify annotations
pat <- c(
  "B Cell" = "B", "T Cell" = "T", "Mac" = "macro", 
  "Mast" = "mast", "DCs" = "dendritic", 
  "Peri" = "perivas", "End" = "endo", "Str" = "stromal", 
  "Inv" = "tumor", "Myo" = "myoepi")
for (. in names(pat)) 
  lab[grep(., lab)] <- pat[.]
lab <- gsub("\\s", "", lab)

# add as cell metadata
table(cd$Annogrp <- lab)

colData(sce)[names(cd)] <- cd[colnames(sce), ]

sce <- sce[, !is.na(sce$Annogrp)]
dim(sce)

# Run RCTD
rctd_data <- createRctd(vis, sce, cell_type_col = "Annogrp")
(res <- runRctd(rctd_data, max_cores = 4, rctd_mode = "full"))

# scale weights such that they sum to 1
ws <- assay(res)
ws <- sweep(ws, 2, colSums(ws), `/`)

ws_rctd <- data.frame(t(as.matrix(ws)))
ws_rctd[1:5, 1:5] |> round(2)

# Load decon fraction
ct_order <- c("B",     "DCIS1",  "DCIS2",  "tumor",         "dendritic",   "endo",
              "macro", "mast",    "myoepi",  "stromal",   "perivas",     "T")
ws_rctd <- ws_rctd[colnames(vis), ct_order] # force order same

location <- data.frame(x = vis$pxl_col_in_lowres,
                       y = vis$pxl_row_in_lowres) 
rownames(location) <- colnames(vis)
colnames(location) <- c("x", "y")

# all.equal(rownames(ws_rctd), colnames(vis)) # remove 4 nas 

data = cbind(ws_rctd, location); data <- data[!is.na(data$B), ]
ct.select = colnames(ws_rctd)

radius <- 2

p <- ggplot(data.frame(x = 0, y = 0), aes(x, y)) + 
  coord_fixed() + 
  geom_scatterpie(aes(x = y, y = x, r = radius), 
                  data = data, cols = ct.select, color = NA) + 
  theme_void() + 
  scale_fill_manual(values = unname(pals::trubetskoy())) +
  scale_y_reverse() + 
  guides(fill=guide_legend(title="Cell Type", ncol = 1))

p


pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "e_cell_typing.pdf"), 
    width = 8, height = 5)
p
dev.off()
