library(SpatialExperiment)
library(STexampleData)
library(ggspavis)
library(patchwork)
library(scater)
library(scran)
library(pheatmap)

# load data
spe <- Visium_humanDLPFC()

# plot manually annotated reference labels
p <- plotCoords(spe, annotate = "ground_truth") +
  theme_void() + 
  scale_color_manual(values=unname(pals::trubetskoy()))
p


pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "t_Visium_DLPFC.pdf"), 
    width = 3, height = 4)
p
dev.off()

