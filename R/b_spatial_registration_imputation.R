library(RANN)
library(scater)
library(scuttle)
library(harmony)
library(ggspavis)
library(VisiumIO)
library(patchwork)
library(OSTA.data)
library(BayesSpace)
library(SpatialExperiment)
library(SpatialExperimentIO)
# set seed for random number generation
# in order to make results reproducible
set.seed(194849)

# Visium
id <- "Visium_HumanBreast_Janesick"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)
obj <- TENxVisium(
  spacerangerOut=td, 
  images="lowres", 
  format="h5")
(vis <- import(obj))

# Xenium
id <- "Xenium_HumanBreast1_Janesick"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)
(xen <- readXeniumSXE(td))

# also retrieve cell subpopulation labels
df <- read.csv(file.path(td, "annotation.csv"))
xen$anno <- df$Annotation[match(xen$cell_id, df$Barcode)]

# simplify spatial coordinate names
spatialCoordsNames(vis) <- spatialCoordsNames(xen) <- c("x", "y")
# use gene symbols as feature names
rownames(vis) <- make.unique(rowData(vis)$Symbol)
rownames(xen) <- make.unique(rowData(xen)$Symbol)

# affine matrix for aligning Xenium onto Visium
mtx <- matrix(nrow=2, byrow=TRUE, c(
  8.82797498e-02, -1.91831377e+00, 1.63476055e+04,
  1.84141210e+00,  5.96797885e-02, 4.12499099e+03),
  dimnames=list(c("x", "y"), c("x", "y", "z")))

# stash original coordinates
old <- spatialCoords(xen)
colData(xen)[c(".x", ".y")] <- old
# apply affine transformation
new <- old %*% t(mtx[, -3]) # scale/rotate &
new <- sweep(new, 2, mtx[, 3], `+`) # offset
spatialCoords(xen) <- new

df <- data.frame(spatialCoords(vis))
fd <- data.frame(spatialCoords(xen))
p <- ggplot() + coord_equal() + theme_void() +
  geom_point(aes(y, x), df, col="black", stroke=0, size=1, alpha = 0.5) +
  geom_point(aes(y, x), fd, col="blue", stroke=0, size=0.2) + 
  scale_y_reverse()

p

pdf(file.path("~/Desktop/OSTAPreprintFigure1/subfigures", 
              "b_spatial_registration_imputation.pdf"), 
    width = 8, height = 5)
p
dev.off()

