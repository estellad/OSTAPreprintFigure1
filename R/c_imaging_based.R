library(dplyr)
library(tidyr)
library(scater)
library(ggplot2)
library(patchwork)
library(STexampleData)
library(SpatialExperiment)
library(ggspavis)
library(grid)

xen <- Janesick_breastCancer_Xenium_rep1()
xen$in_tissue = "1"

p <- plotCoords(xen, annotate = "in_tissue", y_reverse = FALSE, point_size = 0.1) + 
  scale_color_manual(values = ("1" = "blue")) +
  theme_void() + 
  theme(legend.position = "none",
        plot.background = element_blank()) 

p

pdf(file.path("~Desktop/OSTAPreprintFigure1/subfigures", 
              "c_imaging_based.pdf"), 
    width = 8, height = 5)
p
dev.off()