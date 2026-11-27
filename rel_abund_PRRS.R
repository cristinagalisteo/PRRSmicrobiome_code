#@CGalisteo
load("250214_uco_data.Rdata")

############# SUBSET GENERA ###### 
# Skip or load the data

## Metaphlan
tax <- read.table("metaphlan_vOct22_mergedGTDB_2.txt", sep = "\t", header = T)
# Subset solo las sp: 
gen_tax <- tax[grep(pattern = ";g__", tax$clade_name), ]
gen_tax <- gen_tax[-grep(pattern = ";s__", gen_tax$clade_name), ]
head(gen_tax)
colSums(gen_tax[, -1]) 

gen <- gen_tax$clade_name

gen[grep("g__$", gen)] <- paste0(substr(grep("g__$", gen_tax$clade_name, value =T), 
                                          regexpr(";f__", grep("g__$", gen_tax$clade_name, value =T)) + 1, 
                                          regexpr(";g__", grep("g__$", gen_tax$clade_name, value =T)) - 1), 
                                   "_genus")
grep("g__$", gen_tax$clade_name, value =T)


gen[grep("g__", gen)] <- substr(gen[grep("g__", gen)], regexpr(";g__", gen[grep("g__", gen)]) + 4, 10000)

genus_linage <- as.data.frame(cbind(
  genus = gen,
  linage = gen_tax$clade_name))
head(genus_linage)

rownames(gen_tax) <- gen

gen_tax <- gen_tax[, -1]

colnames(gen_tax) <- gsub("profile_", "", colnames(gen_tax))
colnames(gen_tax) <- gsub("_gtdb.v2", "", colnames(gen_tax))
head(gen_tax)

gen_tax <- t(gen_tax)

gen_tax <- gen_tax[rownames(md), ]
head(gen_tax)


############## ABUNDANCE PLOT


load("250214_uco_data3.Rdata")
library(reshape2)
library(ggplot2)
# library(ggtext)

md$Experimental_Group[md$Experimental_Group == "vacuna_viva_comercial"] <- "vaccine"
md$Experimental_Group <- factor(md$Experimental_Group, levels = c("control", "vaccine"))
md$Sampling_day_dpi[md$Sampling_day_dpi == "0"] <- "Day_0"
md$Sampling_day_dpi[md$Sampling_day_dpi == "21"] <- "Day_21"
md$Sampling_day_dpi[md$Sampling_day_dpi == "49"] <- "Day_49"
md$Sampling_day_dpi[md$Sampling_day_dpi == "56"] <- "Day_56"
md$Sampling_day_dpi[md$Sampling_day_dpi == "70"] <- "Day_70"
md$Sampling_day_dpi <- factor(md$Sampling_day_dpi)

gen_tax_0 <- gen_tax[md[md$Sampling_day_dpi == "Day_0", "Ref"], ]
# table(md[md$Sampling_day_dpi == 0, "Ref"] == rownames(gen_tax_0))
gen_tax_21 <- gen_tax[md[md$Sampling_day_dpi == "Day_21", "Ref"], ]
# table(md[md$Sampling_day_dpi == 21, "Ref"] == rownames(gen_tax_21))
gen_tax_49 <- gen_tax[md[md$Sampling_day_dpi == "Day_49", "Ref"], ]
# table(md[md$Sampling_day_dpi == 49, "Ref"] == rownames(gen_tax_49))
gen_tax_56 <- gen_tax[md[md$Sampling_day_dpi == "Day_56", "Ref"], ]
# table(md[md$Sampling_day_dpi == 56, "Ref"] == rownames(gen_tax_56))
gen_tax_70 <- gen_tax[md[md$Sampling_day_dpi == "Day_70", "Ref"], ]
# table(md[md$Sampling_day_dpi == 70, "Ref"] == rownames(gen_tax_70))

md.gen_tax_0 <- md[rownames(gen_tax_0), ]
md.gen_tax_21 <- md[rownames(gen_tax_21), ]
md.gen_tax_49 <- md[rownames(gen_tax_49), ]
md.gen_tax_56 <- md[rownames(gen_tax_56), ]
md.gen_tax_70 <- md[rownames(gen_tax_70), ]

gen_tax_control <- gen_tax[md[md$Experimental_Group == "control", "Ref"], ]
gen_tax_vaccine <- gen_tax[md[md$Experimental_Group == "vaccine", "Ref"], ]

md.gen_tax_control <- md[rownames(gen_tax_control), ]
md.gen_tax_vaccine <- md[rownames(gen_tax_vaccine), ]

#### 40 MOST ABUND GENERA #### 

genera40 <- names(head(sort(colSums(gen_tax), decreasing = T), n = 40))

mlt_gen_tax <- melt(gen_tax[, genera40])
head(mlt_gen_tax)
head(md)
mlt_gen_tax$Var1 <- as.character(md$internal.ID)
mlt_gen_tax$Sampling_day_dpi <- md$Sampling_day_dpi


#### 40 MOST ABUND GENERA EACH DAY #### 

genera15_day0 <- names(head(sort(colSums(gen_tax_0), decreasing = T), n = 15))
genera15_day21 <- names(head(sort(colSums(gen_tax_21), decreasing = T), n = 15))
genera15_day49 <- names(head(sort(colSums(gen_tax_49), decreasing = T), n = 15))
genera15_day56 <- names(head(sort(colSums(gen_tax_56), decreasing = T), n = 15))
genera15_day70 <- names(head(sort(colSums(gen_tax_70), decreasing = T), n = 15))

genera40 <- unique(c(genera15_day0, genera15_day21, genera15_day49, genera15_day56, genera15_day70))

mlt_gen_tax_new40 <- reshape2::melt(cbind(gen_tax[, genera40], 
                                         other=100-rowSums(gen_tax[, genera40])))

mlt_gen_tax_new40$Var1 <- as.character(md$internal.ID)
mlt_gen_tax_new40$Sampling_day_dpi <- md$Sampling_day_dpi

myorder <- c(28, order(levels(mlt_gen_tax_new40$Var2))[-which(order(levels(mlt_gen_tax_new40$Var2)) == 28)])

colgenera <- c("grey70", paletteer::paletteer_d("ggthemes::Tableau_20"), 
                paletteer::paletteer_d("ggthemes::Classic_20"))

group_COLOR <- c(control = "#D81B60", vaccine = "#1E88E5")

id.order <- c("201", "203", "205", "215", "219", "231", "236", 
              "207", "209", "210", "213", "225", "229")
id.order.color <- c(rep("#D81B60", 7), 
                    rep("#1E88E5", 6))
rel_abund40 <- (ggplot(mlt_gen_tax_new40, aes(x = Var1, y = value, fill = factor(Var2))) + 
                  geom_bar(stat = "identity") + 
                  scale_fill_manual(
                    # labels = mylab, 
                    values = c(colgenera), breaks = levels(mlt_gen_tax_new40$Var2)[myorder]) +
                  theme_bw() + 
                  theme(
                    axis.text.x = element_text(angle=45, hjust = 1, size= 8, color = id.order.color),
                    axis.text.y = element_text(size=12), 
                    axis.title = element_text(size = 14, face="bold"), 
                    # legend.text = element_markdown(), 
                    legend.title = element_text(size = 16, face="bold"), 
                    strip.text = element_text(face = "bold"), 
                    strip.background=element_rect(colour="black",
                                                  fill="white")
                  ) + 
                  scale_x_discrete(name = "Samples", limits = id.order) +
                  guides(fill=guide_legend(ncol=2)) + 
                  labs(fill="Taxonomy (genus level)",
                       x= "Samples", 
                       y= "Relative abundance (%)") + 
                  facet_wrap(. ~ Sampling_day_dpi, nrow = 1)
)
# ggsave("rel_abund28_genera_colorID.order.tiff", rel_abund40, width = 34, height = 17, units = "cm", dpi = 400)

