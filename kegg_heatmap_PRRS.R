# CGalisteo

load("251124.subseteddata.Rdata")
md <- read.table("md.tsv", header = T, row.names = 1)

colnames(t_kotpm) <- kotpm$X
group_COLOR <- c(control = "#D81B60", vaccine = "#1E88E5")

############## ABUNDANCE PLOT

library(reshape2)
library(ggplot2)
# library(ggtext)

md <- md.OG[md.OG$internal.ID != 219, ]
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



#### 40 MOST ABUND GENERA #### 

gen_tax <- as.data.frame(t_kotpm)
t_kotpm <- t_kotpm[rownames(md), ]
gen_tax <- t_kotpm

genera40 <- names(head(sort(colSums(gen_tax), decreasing = T), n = 40))
gen_tax_40 <- as.data.frame(gen_tax[, genera40])

gen_tax_40$Sampling_day_dpi <-  as.character(md$Sampling_day_dpi)
gen_tax_40$Experimental_Group  <-  as.character(md$Experimental_Group)
gen_tax_40$internal.ID<- as.character(md$internal.ID)
gen_tax_40$Ref <- as.character(md$Ref)

mlt_gen_tax <- melt(gen_tax_40)

(ko_plot <- ggplot(mlt_gen_tax, aes(x = Ref, y = variable, fill = value)) + 
    geom_tile(color = "white") + coord_fixed() + 
    theme_bw() + 
    theme(axis.text.x = element_text(angle=45, hjust = 1),
          margins = margin(0,0,0,0),
          # axis.text.y = element_blank(),
          title = element_text(face = "bold")) + 
    scale_fill_gradientn(colors = paletteer::paletteer_c("ggthemes::Red-Green-Gold Diverging", 30)  ) +
    
    scale_x_discrete(limits = ( levels(as.factor(mlt_gen_tax$Ref))[c(1, 6:12, 2:5, 13:59)])) + # Reverse axis. We want form A to Z. 
    labs(fill="FPM",
         x= "\nSamples", 
         y= "KO identifiers\n")
)

day_Legend <- ggplot(mlt_gen_tax, aes(x = Ref, y = "Sampling_day_dpi", fill = Sampling_day_dpi)) +
  geom_tile(color = "white") + coord_fixed() + 
  scale_x_discrete(limits = ( levels(as.factor(mlt_gen_tax$Ref))[c(1, 6:12, 2:5, 13:59)])) + 
  # scale_y_discrete(position = "right") +
  scale_fill_manual(values = as.character(Sampling_day_COLOR)) + 
  labs(y = "Sampling_day_dpi") + 
  theme_void() + 
  theme( axis.text.y = element_text(face = "bold", size = 8), 
         title = element_text(face = "bold"))

exp_Legend <- ggplot(mlt_gen_tax, aes(x = Ref, y = "Experimental_Group", fill = Experimental_Group)) +
  geom_tile(color = "white") + coord_fixed() + 
  scale_x_discrete(limits = ( levels(as.factor(mlt_gen_tax$Ref))[c(1, 6:12, 2:5, 13:59)])) + 
  # scale_y_discrete(position = "right") +
  scale_fill_manual(values = group_COLOR) + 
  theme_void () + 
  theme( axis.text.y = element_text(face = "bold", size = 8), 
         title = element_text(face = "bold"))

library(aplot) 

plotTop <- day_Legend %>% insert_top(exp_Legend) %>% insert_bottom(ko_plot, height = 10)
# ggsave("261130_plotTop2.no219.tiff", plot = plotTop, dpi = 400, units = "cm", width = 30)
# ggsave("261130_plotTop2.no219.pdf", plot = plotTop, dpi = 400, units = "cm", width = 30)
