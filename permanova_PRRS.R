#@CGalisteo
#@20250916

## FIG paper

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

## Cargamos datos listos para trabajar
setwd("C:/Users/Cristina Galisteo/Desktop/UniLeon/Trabajo/ms_PRRS")
load("250214_uco_data.Rdata")

md$Experimental_Group[md$Experimental_Group == "vacuna_viva_comercial"] <- "vaccine"
md$Experimental_Group <- factor(md$Experimental_Group, levels = c("control", "vaccine"))
md$Sampling_day_dpi[md$Sampling_day_dpi == "0"] <- "Day_0"
md$Sampling_day_dpi[md$Sampling_day_dpi == "21"] <- "Day_21"
md$Sampling_day_dpi[md$Sampling_day_dpi == "49"] <- "Day_49"
md$Sampling_day_dpi[md$Sampling_day_dpi == "56"] <- "Day_56"
md$Sampling_day_dpi[md$Sampling_day_dpi == "70"] <- "Day_70"
md$Sampling_day_dpi <- factor(md$Sampling_day_dpi)
md["E63", "Infection"] <- "Yes" # Supongo?
md["E63", "Immunised"] <- "No" # Supongo?



Sampling_day_COLOR <- c("Day_0" = "#32A251",
                        "Day_21" = "#FF7F0F",
                        "Day_49" = "#3CB7CC",
                        "Day_56" = "#FFD94A",
                        "Day_70" = "#FF6A8B")

sp_tax_0 <- sp_tax[md[md$Sampling_day_dpi == "Day_0", "Ref"], ]
# table(md[md$Sampling_day_dpi == 0, "Ref"] == rownames(sp_tax_0))
sp_tax_21 <- sp_tax[md[md$Sampling_day_dpi == "Day_21", "Ref"], ]
# table(md[md$Sampling_day_dpi == 21, "Ref"] == rownames(sp_tax_21))
sp_tax_49 <- sp_tax[md[md$Sampling_day_dpi == "Day_49", "Ref"], ]
# table(md[md$Sampling_day_dpi == 49, "Ref"] == rownames(sp_tax_49))
sp_tax_56 <- sp_tax[md[md$Sampling_day_dpi == "Day_56", "Ref"], ]
# table(md[md$Sampling_day_dpi == 56, "Ref"] == rownames(sp_tax_56))
sp_tax_70 <- sp_tax[md[md$Sampling_day_dpi == "Day_70", "Ref"], ]
# table(md[md$Sampling_day_dpi == 70, "Ref"] == rownames(sp_tax_70))

md.sp_tax_0 <- md[rownames(sp_tax_0), ]
md.sp_tax_21 <- md[rownames(sp_tax_21), ]
md.sp_tax_49 <- md[rownames(sp_tax_49), ]
md.sp_tax_56 <- md[rownames(sp_tax_56), ]
md.sp_tax_70 <- md[rownames(sp_tax_70), ]

sp_tax_control <- sp_tax[md[md$Experimental_Group == "control", "Ref"], ]
sp_tax_vaccine <- sp_tax[md[md$Experimental_Group == "vaccine", "Ref"], ]

md.sp_tax_control <- md[rownames(sp_tax_control), ]
md.sp_tax_vaccine <- md[rownames(sp_tax_vaccine), ]


md$infected[md$Sampling_day_dpi %in% c("Day_0", "Day_21", "Day_49")] <- "No"
md$infected[md$Sampling_day_dpi %in% c("Day_56", "Day_70")] <- "Yes"

sp_tax_noninfected <- sp_tax[md[md$infected == "No", "Ref"], ]
sp_tax_infected <- sp_tax[md[md$infected == "Yes", "Ref"], ]

md.sp_tax_noninfected <- md[rownames(sp_tax_noninfected), ]
md.sp_tax_infected <- md[rownames(sp_tax_infected), ]


################# PERMANOVA #########################################

permanova <- data.frame(NA)

set.seed(123)

spe.bray <- vegdist(sp_tax, method = 'bray')
(ov_pw_adonis1 <- pairwise.adonis(spe.bray, 
                                  factors =md$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- cbind(dataset = "sp_tax", 
                   factor = "Experimental_Group", 
                   ov_pw_adonis1)
(ov_pw_adonis2 <- pairwise.adonis(spe.bray, 
                                  factors =md$Sampling_day_dpi,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax", 
        factor = "Sampling_day_dpi", 
        ov_pw_adonis2) )


(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_0, method = 'bray'), 
                                  factors =md.sp_tax_0$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_0", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_21, method = 'bray'), 
                                  factors =md.sp_tax_21$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_21", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_49, method = 'bray'), 
                                  factors =md.sp_tax_49$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_49", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_56, method = 'bray'), 
                                  factors =md.sp_tax_56$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_56", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_70, method = 'bray'), 
                                  factors =md.sp_tax_70$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_70", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_control, method = 'bray'), 
                                  factors =md.sp_tax_control$Sampling_day_dpi,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_control", 
        factor = "Sampling_day_dpi", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_vaccine, method = 'bray'), 
                                  factors =md.sp_tax_vaccine$Sampling_day_dpi,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_vaccine", 
        factor = "Sampling_day_dpi", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_noninfected, method = 'bray'), 
                                  factors =md.sp_tax_noninfected$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_noninfected", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_infected, method = 'bray'), 
                                  factors =md.sp_tax_infected$Experimental_Group,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_infected", 
        factor = "Experimental_Group", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_noninfected, method = 'bray'), 
                                  factors =md.sp_tax_noninfected$Sampling_day_dpi,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_noninfected", 
        factor = "Sampling_day_dpi", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_infected, method = 'bray'), 
                                  factors =md.sp_tax_infected$Sampling_day_dpi,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_infected", 
        factor = "Sampling_day_dpi", 
        ov_pw_adonis1) )



(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_control, method = 'bray'), 
                                  factors =md.sp_tax_control$infected,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_control", 
        factor = "infected", 
        ov_pw_adonis1) )

(ov_pw_adonis1 <- pairwise.adonis(vegdist(sp_tax_vaccine, method = 'bray'), 
                                  factors =md.sp_tax_vaccine$infected,  # Vector (a column or vector with the levels to be compared pairwise)
                                  p.adjust.m="BH", perm = 999))
permanova <- rbind(
  permanova, 
  cbind(dataset = "sp_tax_vaccine", 
        factor = "infected", 
        ov_pw_adonis1) )


write.table(permanova, "permanova.txt", row.names = F, col.names = T, quote = F, sep = "\t")


