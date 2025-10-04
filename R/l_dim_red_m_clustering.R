library(scran)
library(scater)
library(igraph)
library(Banksy)
library(ggspavis)
library(pheatmap)
library(basilisk)
library(patchwork)
library(OSTA.data)
library(BayesSpace)
library(reticulate)
library(SpatialExperiment)
library(STexampleData)
# set seed for random number generation
# in order to make results reproducible
set.seed(20000229)

# load processed Xenium datasets
spe <- Janesick_breastCancer_Xenium_rep1()

id <- "Xenium_HumanBreast1_Janesick"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, "annotation.csv", exdir=td)
df <- read.csv(list.files(td, full.names=TRUE))
# add annotations as cell metadata
cs <- match(spe$cell_id, df$Barcode)
spe$Label <- df$Annotation[cs]

table(spe$Label)
table(is.na(spe$Label))

# ignore mixtures
spe$Label[grepl("Hyb", spe$Label)] <- NA 

## To be consistent with Visium decon naming ----------------------
# simplify annotations
pat <- c(
  "B_Cells" = "B", "T_Cells" = "T", "Mac" = "macro", 
  "Mast" = "mast", "DCs" = "dendritic", 
  "Peri" = "perivas", "End" = "endo", "Str" = "stromal", 
  "Inv" = "tumor", "Myo" = "myoepi")
for (. in names(pat)) 
  spe$Label[grep(., spe$Label)] <- pat[.]
spe$Label <- gsub("\\s", "", spe$Label)

table(spe$Label)
# B_Cells    DCIS_1    DCIS_2 dendritic      endo     macro 
# 4987     12923     11683       792      8931     12798 
# mast    myoepi   perivas   stromal         T     tumor 
# 167      9938       847     41422     15393     38149

spe <- spe[, spe$Label != "Unlabeled" & !is.na(spe$Label)]

spe$Label <- factor(spe$Label, levels = c("B",     "DCIS_1",  "DCIS_2",  "tumor",         "dendritic",   "endo",
                                          "macro", "mast",    "myoepi",  "stromal",   "perivas",     "T"))

table(spe$Label)

# dim red on QCed data
spe <- logNormCounts(spe)
spe <- runPCA(spe, ncomponents=20)

spe <- computeBanksy(spe, assay_name="logcounts", k_geom=20)
spe <- runBanksyPCA(spe, npcs=20, lambda=0.4)

reducedDimNames(spe) <- c("PCA_tx", "PCA_sp")

spe <- runUMAP(spe, dimred="PCA_tx", name="UMAP_tx")

# clustering on QCed data 
set.seed(1000)
spe <- Banksy::clusterBanksy(spe, lambda = 0.2, npcs = 20, resolution = 0.8, 
                             dimred = "PCA_sp")
spe$Banksy <- spe$clust_PCA_sp_k50_res0.8

# saveRDS(spe, "~/Desktop/OSTAPreprintFigure1/obj/spe.rds")


# Dim Red
.plot_umap <- \(dr) plotReducedDim(
  object=spe, dimred=dr, colour_by="Banksy", 
  point_shape=16, point_size=0)

p <- .plot_umap("UMAP_tx") +
  guides(col=guide_legend(override.aes=list(alpha=1, size=3))) +
  theme_void() +
  theme(# aspect.ratio=1, 
        legend.key.size=grid::unit(0.5, "lines"),
        plot.title=element_text(hjust=0.5)) + 
  scale_color_manual(name = "Banksy", values=unname(pals::kelly()))
p


pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "l_dim_red.pdf"), 
    width = 8, height = 5)
p
dev.off()


# Clustering
p <- plotCoords(spe, annotate="Banksy", point_size = 0.1, in_tissue = NULL, y_reverse = FALSE) + 
  scale_color_manual(values=unname(pals::kelly())) + 
  theme_void()
p


pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "m_clustering.pdf"), 
    width = 8, height = 5)
p
dev.off()


