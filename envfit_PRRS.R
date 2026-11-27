#@CGalisteo
## ENVFIT

library(vegan)
library(pairwiseAdonis) 
library(ggpubr)

## Cargamos datos listos para trabajar
load("250214_uco_data.Rdata")


sp_tax_0 <- sp_tax[md[md$Sampling_day_dpi == "Day_0", "Ref"], ]
sp_tax_21 <- sp_tax[md[md$Sampling_day_dpi == "Day_21", "Ref"], ]
sp_tax_49 <- sp_tax[md[md$Sampling_day_dpi == "Day_49", "Ref"], ]
sp_tax_56 <- sp_tax[md[md$Sampling_day_dpi == "Day_56", "Ref"], ]
sp_tax_70 <- sp_tax[md[md$Sampling_day_dpi == "Day_70", "Ref"], ]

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


################## ENVFIT #######################################################################

(envfit_result <- envfit(vegdist(sp_tax, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md, perm=999, na.rm=T))
envfit <- as.data.frame(
  cbind(dataset = "sp_tax", 
                factor = names(envfit_result$factors$pvals), 
                r2 = as.numeric(envfit_result$factors$r), 
                p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_0, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_0, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_0", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_21, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_21, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_21", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_49, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_49, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_49", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_56, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_56, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_56", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_70, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_70, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_70", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_control, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_control, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_control", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_vaccine, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_vaccine, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_vaccine", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_noninfected, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_noninfected, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_noninfected", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )

(envfit_result <- envfit(vegdist(sp_tax_infected, method = 'bray') ~ Experimental_Group+Sampling_day_dpi+PRRSV_Ab.PN+Viraemia.PN, data=md.sp_tax_infected, perm=999, na.rm=T))
envfit <- rbind(envfit, 
                cbind(dataset = "sp_tax_infected", 
                      factor = names(envfit_result$factors$pvals), 
                      r2 = as.numeric(envfit_result$factors$r), 
                      p.vals = as.numeric(envfit_result$factors$pvals)) )


envfit$signif[envfit$p.vals > 0.05] <- "ns"
envfit$signif[envfit$p.vals <= 0.05] <- "*"
envfit$signif[envfit$p.vals <= 0.01] <- "**"
envfit$signif[envfit$p.vals <= 0.001] <- "***"
envfit


# write.table(envfit, "envfit.txt", quote = F, sep = "\t", row.names = F, col.names = T)


