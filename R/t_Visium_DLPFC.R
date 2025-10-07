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
  scale_color_manual(values=unname(pals::trubetskoy())) + 
  theme(legend.position = "none")
p


pdf(file.path("~/Desktop/OSTAPreprintFigure1/subfigures", 
              "t_Visium_DLPFC.pdf"), 
    width = 1.3, height = 1.7)
p
dev.off()

