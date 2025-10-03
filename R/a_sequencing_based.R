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
library(pheatmap)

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

# retrieve spot annotations & add as metadata
df <- read.csv(file.path(td, "annotation.csv"))
cs <- match(colnames(vis), df$Barcode)
vis$anno <- factor(df$Annotation[cs])

# set gene symbols as feature names
rownames(vis) <- make.unique(rowData(vis)$Symbol)
vis

p <- plotVisium(vis, point_size = 1, zoom = TRUE) 
p

pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "a_sequencing_based.pdf"), 
    width = 5, height = 8)
p
dev.off()

