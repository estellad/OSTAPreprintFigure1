library(AUCell)
library(Banksy)
library(BiocParallel)
library(scuttle)
library(scran)
library(scater)
library(ggplot2)
library(ggspavis)
library(grid)
library(igraph)
library(msigdbr)
library(OSTA.data)
library(pheatmap)
library(patchwork)
library(STexampleData)
library(SpatialExperiment)

bp <- MulticoreParam(th <- 4)
# From l_dim_red_m_clustering.R -------------------------------------------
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


# Pathway -----------------------------------------------------------------
# retrieve hallmark gene sets from 'MSigDB'
db <- msigdbr(species="Homo sapiens", category="H")

gs <- split(db$ensembl_gene, db$gs_name)
# simplify gene set identifiers
names(gs) <- tolower(gsub("HALLMARK_", "", names(gs)))
# how many sets?
length(gs) 

# how many genes in each?
range(sapply(gs, length))

# realize (sparse) gene expression matrix
mtx <- as(logcounts(spe), "dgCMatrix") 
# use ensembl identifiers as rownames
rownames(mtx) <- rowData(spe)$ID
# filter for genes represented in panel
.gs <- lapply(gs, intersect, rownames(mtx))
# keep only those with at least 5 genes
.gs <- .gs[sapply(.gs, length) >= 5]
# build per-cell gene rankings
rnk <- AUCell_buildRankings(mtx, BPPARAM=bp, plotStats=FALSE, verbose=FALSE)
# calculate AUC for each gene set in each cell
auc <- AUCell_calcAUC(geneSets=.gs, rankings=rnk, nCores=th, verbose=FALSE)
# add results as cell metadata
colData(spe)[rownames(auc)] <- t(assay(auc)) 

## Exploratory
fq <- rowMeans(assay(auc) > 0)
fq <- sort(round(100*fq, 2))
head(fq) # rarely detected

tail(fq) # mostly detected

cm <- cor(t(assay(auc)), method="spearman")

# aggregate AUC values by cluster
mu <- aggregateAcrossCells(auc, ids=spe$Banksy, # Label
                           use.assay.type="AUC", statistics="mean")
# visualize as (set x cluster) heatmap
p <- pheatmap(mat=assay(mu), scale="row", col=pals::coolwarm(),
              treeheight_row = 10, treeheight_col = 10)
p

pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "s_feature_set_signature.pdf"), 
    width = 20, height = 6)
p
dev.off()

