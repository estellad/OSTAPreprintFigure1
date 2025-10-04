library(scran)
library(scater)
library(igraph)
library(Banksy)
library(ggplot2)
library(ggspavis)
library(patchwork)
library(STexampleData)
library(OSTA.data)
library(SpatialExperiment)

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

# Plot 
p <- plotCoords(spe, annotate="Label", point_size = 0.1, in_tissue = NULL, y_reverse = FALSE) + 
  scale_color_manual(values=unname(pals::trubetskoy())) + 
  theme_void()
p

pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "f_cell_typing.pdf"), 
    width = 8, height = 5)
p
dev.off()
