#
# Correlations - PRRS
# 

load("250214_uco_data3.Rdata")

library(corrplot) # For plotting


# Select md data to consider: 
the_md <- md[, c(13, 20)]
the_md_no219 <- the_md[!(rownames(the_md) %in% sample219), ]

gen_tax <- as.data.frame(gen_tax)
gen_tax_no219 <- gen_tax[!(rownames(gen_tax) %in% sample219), ]

gen_mostAbund <- c("Agathobacter", "Alloprevotella", "CAG-103", "CAG-170", "CAG-533", "CAG-83", 
                   "CAG-877", "CAG-95", "Clostridium", "Cryptobacteroides", "F23-B02", 
                   "Fimenecus", "Gemmiger", "Lactobacillus", "Limosilactobacillus", 
                   "Methanobrevibacter_A", "Oliverpabstia", "Onthomorpha", "Phascolarctobacterium_A", 
                   "Prevotella", "Sodaliphilus", "Streptococcus", "Succinivibrio", "Treponema_D", 
                   "UBA1712", "UBA2868", "UBA4372")


# Calculate correlation: 
c2 <- cor(gen_tax_no219[, which(colnames(gen_tax_no219) %in% gen_mostAbund)], the_md_no219, method = "spearman")

# Save plot: 
pdf("corrplot_genMostAbund.pdf")
corrplot(c2, method = "ellipse", tl.col = "black")
dev.off()
