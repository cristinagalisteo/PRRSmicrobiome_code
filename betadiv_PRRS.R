###### 261130 
# Beta-div 

setwd("C:/Users/Cristina Galisteo/Desktop/UniLeon/Trabajo/ms_PRRS")
load("250922_uco_data2.Rdata")


# R version 4.5.1 (2025-06-13 ucrt) -- "Great Square Root"
library(vegan) # 2.6.10
# install.packages('devtools') # Assuming you don't have devtools package already
# library(devtools)
# install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis", version = "0.4.1")
library(pairwiseAdonis) # 0.4.1
# install.packages("ggplot2", version = "3.5.1")
library(ggplot2)
# install.packages("ggrepel", version = "0.9.6")
library(ggrepel)
# install.packages("gridExtra", version = "2.3")
library(gridExtra)
# install.packages("ggpubr", version = "0.6.0")
library(ggpubr)
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# BiocManager::install("ComplexHeatmap")
library(ComplexHeatmap)
library(dplyr)  # 1.1.4

group_COLOR <- c(control = "#D81B60", vaccine = "#1E88E5")


## Subset: 
# Remove 219:
md.no219 <- md[md$internal.ID != 219 , ]
sp_tax.no219 <- sp_tax[rownames(md.no219), ]


md.sp_tax_0.no219 <- md.no219[md.no219$Sampling_day_dpi == "Day_0", ]
md.sp_tax_21.no219 <- md.no219[md.no219$Sampling_day_dpi == "Day_21", ]
md.sp_tax_49.no219 <- md.no219[md.no219$Sampling_day_dpi == "Day_49", ]
md.sp_tax_56.no219 <- md.no219[md.no219$Sampling_day_dpi == "Day_56", ]
md.sp_tax_70.no219 <- md.no219[md.no219$Sampling_day_dpi == "Day_70", ]
md.sp_tax_02149.no219 <- md.no219[md.no219$Sampling_day_dpi %in% c("Day_0", "Day_21", "Day_49"), ]
md.sp_tax_495670.no219 <- md.no219[md.no219$Sampling_day_dpi %in% c("Day_49", "Day_56", "Day_70"), ]
md.sp_tax_5670.no219 <- md.no219[md.no219$Sampling_day_dpi %in% c("Day_56", "Day_70"), ]

md.list <- list(md.no219, 
                md.sp_tax_0.no219, md.sp_tax_21.no219, md.sp_tax_49.no219, md.sp_tax_56.no219, md.sp_tax_70.no219,
                md.sp_tax_02149.no219, md.sp_tax_495670.no219, md.sp_tax_5670.no219)


sp_tax_0.no219 <- sp_tax.no219[rownames(md.sp_tax_0.no219), ]
sp_tax_21.no219 <- sp_tax.no219[rownames(md.sp_tax_21.no219), ]
sp_tax_49.no219 <- sp_tax.no219[rownames(md.sp_tax_49.no219), ]
sp_tax_56.no219 <- sp_tax.no219[rownames(md.sp_tax_56.no219), ]
sp_tax_70.no219 <- sp_tax.no219[rownames(md.sp_tax_70.no219), ]
sp_tax_02149.no219 <- sp_tax.no219[rownames(md.sp_tax_02149.no219), ]
sp_tax_495670.no219 <- sp_tax.no219[rownames(md.sp_tax_495670.no219), ]
sp_tax_5670.no219 <- sp_tax.no219[rownames(md.sp_tax_5670.no219), ]

sp_tax.list <- list(sp_tax.no219, 
                    sp_tax_0.no219, sp_tax_21.no219, sp_tax_49.no219, sp_tax_56.no219, sp_tax_70.no219,
                    sp_tax_02149.no219, sp_tax_495670.no219, sp_tax_5670.no219)


my_expGroup_PCoA <- function(sp_tax, md){
  
  spe.bray <- vegdist(sp_tax, method = 'bray')
  speciesPcoa <- cmdscale(spe.bray, k = 2, eig = TRUE)
  speciesPoints <- as.data.frame(speciesPcoa$points)
  eigs <- eigenvals(speciesPcoa)
  eigs <- (eigs**2/sum(eigs**2))
  speciesPoints <- setNames(data.frame(md[rownames(speciesPoints), ], speciesPoints),	# para unir metadata con las coordenadas de los puntos por muestra,
                            c(colnames(md), 'PC1', 'PC2'))	# y mantener colnames con PC1 y PC2 para las coordenadas
  (pcoaPlot <-
      ggplot() + 
      stat_ellipse(data = speciesPoints, aes(x = PC1, y = PC2, fill = Experimental_Group, colour = Experimental_Group),
                   size = 1.1, show.legend = F, geom = 'polygon', alpha = 0.4) +
      
      geom_hline(yintercept = 0, linetype="dashed", color = "grey") +
      geom_vline(xintercept = 0, linetype="dashed", color = "grey") +
      
      geom_point(data = speciesPoints, size = 3, aes(x = PC1, y = PC2, shape=Experimental_Group, fill=Sampling_day_dpi)) +
      
      geom_text_repel(data = speciesPoints, aes(x = PC1, y = PC2, label = internal.ID), size = 3, 
                      min.segment.length = 0) + 
      
      xlab(paste0("Principal Coordinate 1 [", round(eigs[1]*100, digits = 2), "%]")) +
      ylab(paste0("Principal Coordinate 2 [", round(eigs[2]*100, digits = 2), "%]")) +
      scale_fill_manual(values = c(group_COLOR, Sampling_day_COLOR)) +	# color del relleno de los puntos
      scale_colour_manual(values = c(group_COLOR, Sampling_day_COLOR)) +	# color del borde de las elipses
      scale_shape_manual(values = c(21,22,24)) +
      guides(fill = guide_legend(override.aes=list(shape=21))) +
      theme_bw() +	# te deja en blanco el background de la figura, que por defecto es gris
      theme(legend.title = element_blank(),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            axis.line = element_blank(),
            plot.title = element_text(hjust = 0.5),
            plot.subtitle = element_text(hjust = 0.5),
            panel.border = element_rect(colour = 'black', linetype = 1, size = 1))
  )
  
  return(pcoaPlot)
  
}



my_samplingDay_PCoA <- function(sp_tax, md){
  spe.bray <- vegdist(sp_tax, method = 'bray')
  speciesPcoa <- cmdscale(spe.bray, k = 2, eig = TRUE)
  speciesPoints <- as.data.frame(speciesPcoa$points)
  eigs <- eigenvals(speciesPcoa)
  eigs <- (eigs**2/sum(eigs**2))
  speciesPoints <- setNames(data.frame(md[rownames(speciesPoints), ], speciesPoints),	# para unir metadata con las coordenadas de los puntos por muestra,
                            c(colnames(md), 'PC1', 'PC2'))	# y mantener colnames con PC1 y PC2 para las coordenadas
  (pcoaPlot <-
      ggplot() + 
      stat_ellipse(data = speciesPoints, aes(x = PC1, y = PC2, fill = Sampling_day_dpi, colour = Sampling_day_dpi),
                   size = 1.1, show.legend = F, geom = 'polygon', alpha = 0.4) +
      
      geom_hline(yintercept = 0, linetype="dashed", color = "grey") +
      geom_vline(xintercept = 0, linetype="dashed", color = "grey") +
      
      geom_point(data = speciesPoints, size = 3, aes(x = PC1, y = PC2, shape=Experimental_Group, fill=Sampling_day_dpi)) +
      
      geom_text_repel(data = speciesPoints, aes(x = PC1, y = PC2, label = internal.ID), size = 3, 
                      min.segment.length = 0) + 
      
      xlab(paste0("Principal Coordinate 1 [", round(eigs[1]*100, digits = 2), "%]")) +
      ylab(paste0("Principal Coordinate 2 [", round(eigs[2]*100, digits = 2), "%]")) +
      scale_fill_manual(values = c(group_COLOR, Sampling_day_COLOR)) +	# color del relleno de los puntos
      scale_colour_manual(values = c(group_COLOR, Sampling_day_COLOR)) +	# color del borde de las elipses
      scale_shape_manual(values = c(21,22,24)) +
      guides(fill = guide_legend(override.aes=list(shape=21))) +
      theme_bw() +	# te deja en blanco el background de la figura, que por defecto es gris
      theme(legend.title = element_blank(),
            panel.grid.minor = element_blank(),
            panel.grid.major = element_blank(),
            axis.line = element_blank(),
            plot.title = element_text(hjust = 0.5),
            plot.subtitle = element_text(hjust = 0.5),
            panel.border = element_rect(colour = 'black', linetype = 1, size = 1))
  )
  
  return(pcoaPlot)

}



#### PCOA #### 

list_length <- length(sp_tax.list)

myplotList_expGroup_PCOA <- list()
for (n in 1:list_length){
  myplotList_expGroup_PCOA[[n]] <- my_expGroup_PCoA(sp_tax.list[[n]], md.list[[n]])
}

ggsave(filename = "261130_pcoaPlot_ExpGroup_all.tiff", plot = myplotList_expGroup_PCOA[[1]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_0.tiff", plot = myplotList_expGroup_PCOA[[2]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_21.tiff", plot = myplotList_expGroup_PCOA[[3]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_49.tiff", plot = myplotList_expGroup_PCOA[[4]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_56.tiff", plot = myplotList_expGroup_PCOA[[5]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_70.tiff", plot = myplotList_expGroup_PCOA[[6]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_02149.tiff", plot = myplotList_expGroup_PCOA[[7]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_495670.tiff", plot = myplotList_expGroup_PCOA[[8]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_ExpGroup_5670.tiff", plot = myplotList_expGroup_PCOA[[9]], dpi = 400, width = 15, height = 13, units = "cm")


myplotList_samplingDay_PCOA <- list()
for (n in 1:list_length){
  myplotList_samplingDay_PCOA[[n]] <- my_samplingDay_PCoA(sp_tax.list[[n]], md.list[[n]])
}

ggsave(filename = "261130_pcoaPlot_SamplingDay_all.tiff", plot = myplotList_samplingDay_PCOA[[1]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_0.tiff", plot = myplotList_samplingDay_PCOA[[2]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_21.tiff", plot = myplotList_samplingDay_PCOA[[3]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_49.tiff", plot = myplotList_samplingDay_PCOA[[4]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_56.tiff", plot = myplotList_samplingDay_PCOA[[5]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_70.tiff", plot = myplotList_samplingDay_PCOA[[6]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_02149.tiff", plot = myplotList_samplingDay_PCOA[[7]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_495670.tiff", plot = myplotList_samplingDay_PCOA[[8]], dpi = 400, width = 15, height = 13, units = "cm")
ggsave(filename = "261130_pcoaPlot_SamplingDay_5670.tiff", plot = myplotList_samplingDay_PCOA[[9]], dpi = 400, width = 15, height = 13, units = "cm")



## ORDISURF 
# 5670
library(BiodiversityR)
spe.bray <- vegdist(sp_tax.list[[9]], method = 'bray')
speciesPcoa <- cmdscale(spe.bray, k = 2, eig = TRUE)
speciesPoints <- as.data.frame(speciesPcoa$points)
eigs <- eigenvals(speciesPcoa)
eigs <- (eigs**2/sum(eigs**2))
speciesPoints <- setNames(data.frame(md.list[[9]], speciesPoints),	# para unir metadata con las coordenadas de los puntos por muestra,
                          c(colnames(md.list[[9]]), 'PC1', 'PC2'))	# y mantener colnames con PC1 y PC2 para las coordenadas

colnames(md.list[[9]])[20] <- "PRRSV_Ab.SP"

A1.surface <- ordisurf(cmdscale(spe.bray, k = 2, eig = TRUE)$points ~ speciesPoints$Clinical_signs.cumulative)
# A2.surface <- ordisurf(cmdscale(spe.bray, k = 2, eig = TRUE)$points ~ speciesPoints$Viraemia.log10)
A3.surface <- ordisurf(cmdscale(spe.bray, k = 2, eig = TRUE)$points ~ speciesPoints$`PRRSV_Ab.S/P`)

A1.grid <- ordisurfgrid.long(A1.surface)
# A2.grid <- ordisurfgrid.long(A2.surface)
A3.grid <- ordisurfgrid.long(A3.surface)

(pcoaPlot <- 
    ggplot(speciesPoints, aes(x = PC1, y = PC2)) +	# cambia Time por el factor con el que quieres colorear
    stat_ellipse(aes(fill = Sampling_day_dpi), size = 1.1, show.legend = F, geom = 'polygon', alpha = 0.4) +
    
    geom_contour(data=A3.grid,
                 aes(x=x, y=y, z=z,  size = (after_stat(level))), color = "gray", alpha = 0.6) +
    
    geom_contour(data=A1.grid,
                 aes(x=x, y=y, z=z,  colour = (after_stat(level)))) +
    
    scale_colour_viridis_c() + 
    geom_point(size = 3, aes(shape=Experimental_Group,fill=Sampling_day_dpi )) + 
    geom_hline(yintercept = 0, linetype="dashed") +
    geom_vline(xintercept = 0, linetype="dashed") +
    
    xlab(paste0("Principal Coordinate 1 [", round(eigs[1]*100, digits = 2), "%]")) +
    ylab(paste0("Principal Coordinate 2 [", round(eigs[2]*100, digits = 2), "%]")) +
    scale_fill_manual(values = Sampling_day_COLOR[4:5]) +	# color del relleno de los puntos
    scale_shape_manual(values = c(21,22,24)) +
    guides(fill = guide_legend(override.aes=list(shape=21))) +
    theme_bw() +	# te deja en blanco el background de la figura, que por defecto es gris
    theme(legend.title = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          axis.line = element_blank(),
          plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          panel.border = element_rect(colour = 'black', linetype = 1, size = 1)) + 
    ggtitle("Clinical_signs.cumulative & PRRSV_Ab.S/P") )
ggsave(plot = pcoaPlot, filename = "261130_pcoaPlot_5670_ordisurf_clinicalSigns_PRRSV_Ab.SP.tiff", dpi = 400)
# Saving 10.3 x 8.82 in image




#### Betadisper ####

mybetadisper <- function(sp_tax, md, mygroup){
  
  spe.bray <- vegdist(sp_tax, method = 'bray')
  (disp.group <- betadisper(spe.bray, group=md[, mygroup]))
  dispersion <- data.frame(distance_to_centroid=disp.group$distances, Group = disp.group$group)
  dispersion$Sampling_day_dpi <- md[, "Sampling_day_dpi"]
  dispersion$Experimental_Group <- md[, "Experimental_Group"]

  return(dispersion)
  
}

mybetadisperPlotANOVA <- function(mydispersion, color_fill, color_color){
  (distancia_group <- 
     ggplot(mydispersion, aes(x=Group, y=distance_to_centroid)) +
     geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
     geom_jitter(aes(x=Group, y=distance_to_centroid, color=color_color), width = 0.1) + 
     theme_bw() + scale_fill_manual(values = color_fill) + 
     scale_color_manual(values = color_color) + 
     stat_compare_means(method = "anova", label.x = 1)
  )
  return (distancia_group)
}

mybetadisperPlot_nsANOVA <- function(mydispersion, color_fill, color_color){
  (distancia_group <- 
     ggplot(mydispersion, aes(x=Group, y=distance_to_centroid)) +
     geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
     geom_jitter(aes(x=Group, y=distance_to_centroid, color=color_color), width = 0.1) + 
     theme_bw() + scale_fill_manual(values = color_fill) + 
     scale_color_manual(values = color_color)  # + 
     # stat_compare_means(method = "anova", label.x = 1)
  )
  return (distancia_group)
}






mylistDispersion_expGroup <- list()
for (n in 1:list_length){
  mylistDispersion_expGroup[[n]] <- mybetadisper(sp_tax.list[[n]], md.list[[n]], "Experimental_Group")
}

mylistDispersion_Samplingday <- list()
for (n in 1:list_length){
  mylistDispersion_Samplingday[[n]] <- mybetadisper(sp_tax.list[[n]], md.list[[n]], "Sampling_day_dpi")
}

## Variance
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[1]]$distance_to_centroid) ~ mylistDispersion_expGroup[[1]]$Group))
# Bartlett's K-squared = 0.0067147, df = 1, p-value = 0.9347
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[2]]$distance_to_centroid) ~ mylistDispersion_expGroup[[2]]$Group))
# Bartlett's K-squared = 1.3214, df = 1, p-value = 0.2503
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[3]]$distance_to_centroid) ~ mylistDispersion_expGroup[[3]]$Group))
# Bartlett's K-squared = 0.19082, df = 1, p-value = 0.6622
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[4]]$distance_to_centroid) ~ mylistDispersion_expGroup[[4]]$Group))
# Bartlett's K-squared = 0.014085, df = 1, p-value = 0.9055
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[5]]$distance_to_centroid) ~ mylistDispersion_expGroup[[5]]$Group))
# Bartlett's K-squared = 0.80446, df = 1, p-value = 0.3698
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[6]]$distance_to_centroid) ~ mylistDispersion_expGroup[[6]]$Group))
# Bartlett's K-squared = 0.0017181, df = 1, p-value = 0.9669
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[7]]$distance_to_centroid) ~ mylistDispersion_expGroup[[7]]$Group))
# Bartlett's K-squared = 0.026817, df = 1, p-value = 0.8699
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[8]]$distance_to_centroid) ~ mylistDispersion_expGroup[[8]]$Group))
# Bartlett's K-squared = 3.5452, df = 1, p-value = 0.05972
(bt <- bartlett.test(as.numeric(mylistDispersion_expGroup[[9]]$distance_to_centroid) ~ mylistDispersion_expGroup[[9]]$Group))
# Bartlett's K-squared = 3.5484, df = 1, p-value = 0.0596

(bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[1]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[1]]$Group))
# Bartlett's K-squared = 4.2912, df = 4, p-value = 0.368
# (bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[2]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[2]]$Group))
# (bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[3]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[3]]$Group))
# (bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[4]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[4]]$Group))
# (bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[5]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[5]]$Group))
# (bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[6]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[6]]$Group))
(bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[7]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[7]]$Group))
# Bartlett's K-squared = 0.62059, df = 2, p-value = 0.7332
(bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[8]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[8]]$Group))
# Bartlett's K-squared = 3.4408, df = 2, p-value = 0.179
(bt <- bartlett.test(as.numeric(mylistDispersion_Samplingday[[9]]$distance_to_centroid) ~ mylistDispersion_Samplingday[[9]]$Group))
# Bartlett's K-squared = 3.3683, df = 1, p-value = 0.06646


## All values > 0.05 --> Varianzas iguales

mylist_betadisperPlotANOVA_expGroup <- list()
mylist_betadisperPlot_nsANOVA_expGroup <- list()
for (n in 1:list_length){
  mylist_betadisperPlotANOVA_expGroup[[n]] <- mybetadisperPlotANOVA(mylistDispersion_expGroup[[n]],  group_COLOR, Sampling_day_COLOR)
  mylist_betadisperPlot_nsANOVA_expGroup[[n]] <- mybetadisperPlot_nsANOVA(mylistDispersion_expGroup[[n]],  group_COLOR, Sampling_day_COLOR)
}


####### Betadisper plot one by one

## EXPERIMENTAL GROUP
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[1]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[1]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
    # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")


# Day 0 
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[2]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 1)
)
ggsave(filename = "261130_betadisperPlot_0_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_0_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[2]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_0_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_0_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 21
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[3]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_21_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_21_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[3]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_21_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_21_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 49
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[4]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_49_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_49_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[4]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_49_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_49_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 56
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[5]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_56_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_56_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[5]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_56_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_56_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 70
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[6]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_70_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_70_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[6]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_70_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_70_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 0-21-49
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[7]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 1.25)
)
ggsave(filename = "261130_betadisperPlot_02149_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_02149_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[7]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_02149_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_02149_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 49-56-70
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[8]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 1.25)
)
ggsave(filename = "261130_betadisperPlot_495670_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_495670_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[8]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_495670_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_495670_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 56-70
(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[9]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_5670_expGroup_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_5670_expGroup_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_expGroup[[9]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Sampling_day_dpi), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = color_fill) + 
    scale_color_manual(values = color_color) # + 
  # stat_compare_means(method = "anova", label.x = 1.5)
)
ggsave(filename = "261130_betadisperPlot_5670_expGroup_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_5670_expGroup_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



## Sampling day dpi
(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[1]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_Samplingday_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_Samplingday_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

dispersion <- mylistDispersion_Samplingday[[1]]
plant.lm <- lm(distance_to_centroid ~ Group, data = dispersion)
plant.av <- aov(plant.lm)
summary(plant.av)
tukey.test <- TukeyHSD(plant.av)
tukey.test.df <- as.data.frame(tukey.test$Group)
tukey.test.df[tukey.test.df$`p adj` < 0.05, ]
#                     diff        lwr          upr      p adj
# Day_21-Day_0 -0.06534624 -0.1268962 -0.003796255 0.032227177
# Day_49-Day_0 -0.06666327 -0.1282133 -0.005113278 0.027528261
# Day_70-Day_0 -0.09049541 -0.1534287 -0.027562099 0.001456132
tukey.test.df.signif <- tukey.test.df[tukey.test.df$`p adj` < 0.05, ]
colnames(tukey.test.df.signif)[4] <- "padj"
tukey.test.df.signif$start <- c("Day_0")
tukey.test.df.signif$end <- c("Day_21", "Day_49", "Day_70")
tukey.test.df.signif$position <- c(.6, .62, .64)
tukey.test.df.signif$signif <- NA
tukey.test.df.signif$signif[tukey.test.df.signif$padj > 0.05] <- "ns"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.05] <- "*"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.01] <- "**"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.001] <- "***"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.0001] <- "****"

tukey.test.df.signif

(distancia_group <- 
    ggplot(dispersion, aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Sampling_day_dpi))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) + 
    
    ggsignif::geom_signif(
      data = tukey.test.df.signif, aes(xmin = start, xmax = end, # annotations = round(padj, 3), 
                                       annotations = signif, 
                                       y_position = position), 
      manual = TRUE, map_signif_level = TRUE) + 
    
    labs(caption = "Only significant p-values are shown")
)

ggsave(filename = "261130_betadisperPlot_Samplingday_Tukey.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_Samplingday_Tukey.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[7]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_02149_Samplingday_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_02149_Samplingday_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

# Tukey
dispersion <- mylistDispersion_Samplingday[[7]]
plant.lm <- lm(distance_to_centroid ~ Group, data = dispersion)
plant.av <- aov(plant.lm)
summary(plant.av)
tukey.test <- TukeyHSD(plant.av)
tukey.test.df <- as.data.frame(tukey.test$Group)
tukey.test.df[tukey.test.df$`p adj` < 0.05, ]
#                     diff        lwr          upr      p adj
# Day_21-Day_0 -0.06532881 -0.1208665 -0.009791143 0.01823359
# Day_49-Day_0 -0.06659234 -0.1221300 -0.011054669 0.01590005
tukey.test.df.signif <- tukey.test.df[tukey.test.df$`p adj` < 0.05, ]
colnames(tukey.test.df.signif)[4] <- "padj"
tukey.test.df.signif$start <- c("Day_0")
tukey.test.df.signif$end <- c("Day_21", "Day_49")
tukey.test.df.signif$position <- c(.6, .62)
tukey.test.df.signif$signif <- NA
tukey.test.df.signif$signif[tukey.test.df.signif$padj > 0.05] <- "ns"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.05] <- "*"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.01] <- "**"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.001] <- "***"
tukey.test.df.signif$signif[tukey.test.df.signif$padj <= 0.0001] <- "****"

tukey.test.df.signif

(distancia_group <- 
    ggplot(dispersion, aes(x=Group, y=distance_to_centroid)) +
      geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Sampling_day_dpi))  + 
      geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
      theme_bw() + 
      scale_fill_manual(values = Sampling_day_COLOR) + 
      scale_color_manual(values = group_COLOR) + 
    
      ggsignif::geom_signif(
        data = tukey.test.df.signif, aes(xmin = start, xmax = end, # annotations = round(padj, 3), 
                                         annotations = signif, 
                                         y_position = position), 
        manual = TRUE, map_signif_level = TRUE) + 
      
      labs(caption = "Only significant p-values are shown")
)

ggsave(filename = "261130_betadisperPlot_02149_Samplingday_Tukey.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_02149_Samplingday_Tukey.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 49-56-70 # ANOVA p = 0.31
(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[8]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) + 
    stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_495670_Samplingday_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_495670_Samplingday_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[8]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) # + 
    # stat_compare_means(method = "anova", label.x = 2)
)
ggsave(filename = "261130_betadisperPlot_495670_Samplingday_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_495670_Samplingday_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")



# Day 56-70 # ANOVA p = 0.31
(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[9]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) + 
    stat_compare_means(method = "anova", label.x = 1)
)
ggsave(filename = "261130_betadisperPlot_5670_Samplingday_ANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_5670_Samplingday_ANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")

(distancia_group <- 
    ggplot(mylistDispersion_Samplingday[[9]], aes(x=Group, y=distance_to_centroid)) +
    geom_boxplot(aes(x=Group, y=distance_to_centroid, fill=Group))  + 
    geom_jitter(aes(x=Group, y=distance_to_centroid, color=Experimental_Group), width = 0.1) + 
    
    theme_bw() + 
    scale_fill_manual(values = Sampling_day_COLOR) + 
    scale_color_manual(values = group_COLOR) #  + 
    # stat_compare_means(method = "anova", label.x = 1)
)

ggsave(filename = "261130_betadisperPlot_5670_Samplingday_noANOVA.tiff", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
ggsave(filename = "261130_betadisperPlot_5670_Samplingday_noANOVA.pdf", plot = distancia_group, dpi = 400, width = 17, height = 15, units = "cm")
