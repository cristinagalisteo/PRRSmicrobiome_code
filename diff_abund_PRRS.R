
# @Author: CGalisteo
# MaAslin Analysis

# load("250922_uco_data2.Rdata")

library(Maaslin2)

group_COLOR <- c(control = "#D81B60", vaccine = "#1E88E5")


fit_data2 = Maaslin2(
  input_data = sp_tax, 
  input_metadata = md, 
  output = "maaslin2_output_sp_tax2_05", 
  fixed_effects = c("Experimental_Group", "Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)


fit_data2 = Maaslin2(
  input_data = sp_tax_0, 
  input_metadata = md.sp_tax_0, 
  output = "maaslin2_output_sp_tax_0_ExpGroup_05", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,  
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_21, 
  input_metadata = md.sp_tax_21, 
  output = "maaslin2_output_sp_tax_21_ExpGroup_05", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_49, 
  input_metadata = md.sp_tax_49, 
  output = "maaslin2_output_sp_tax_49_ExpGroup_05", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_56, 
  input_metadata = md.sp_tax_56, 
  output = "maaslin2_output_sp_tax_56_ExpGroup_05", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_70, 
  input_metadata = md.sp_tax_70, 
  output = "maaslin2_output_sp_tax_70_ExpGroup_05", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)



md.sp_tax_49.no219 <- md.sp_tax_49[md.sp_tax_49$internal.ID != 219, ]
sp_tax_49.no219 <- sp_tax_49[rownames(md.sp_tax_49.no219), ]

md.sp_tax_56.no219 <- md.sp_tax_56[md.sp_tax_56$internal.ID != 219, ]
sp_tax_56.no219 <- sp_tax_56[rownames(md.sp_tax_56.no219), ]

md.sp_tax_70.no219 <- md.sp_tax_70[md.sp_tax_70$internal.ID != 219, ]
sp_tax_70.no219 <- sp_tax_70[rownames(md.sp_tax_70.no219), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_49.no219, 
  input_metadata = md.sp_tax_49.no219, 
  output = "maaslin2_output_sp_tax_49_ExpGroup_05_no219", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_56.no219, 
  input_metadata = md.sp_tax_56.no219, 
  output = "maaslin2_output_sp_tax_56_ExpGroup_05_no219", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01, 
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_70.no219, 
  input_metadata = md.sp_tax_70.no219, 
  output = "maaslin2_output_sp_tax_70_ExpGroup_05_no219", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)




md.no219 <- md
md.no219 <- md.no219[!(rownames(md.no219) %in% c("C35", "D48", "E61")), ]
# md.no219[md.no219$internal.ID == 219, ] # Checking :)
sp_tax.no219 <- sp_tax[rownames(md.no219), ]

md.sp_tax.no219.control <- md.no219[md.no219$Experimental_Group == "control", ]
sp_tax.no219.control <- sp_tax.no219[rownames(md.sp_tax.no219.control), ]
md.sp_tax.no219.vaccine <- md.no219[md.no219$Experimental_Group == "vaccine", ]
sp_tax.no219.vaccine <- sp_tax.no219[rownames(md.sp_tax.no219.vaccine), ]

fit_data2 = Maaslin2(
  input_data = sp_tax.no219.control, 
  input_metadata = md.sp_tax.no219.control, 
  output = "maaslin2_output_sp_tax_no219.control_ExpGroup_05_no219", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax.no219.control, 
  input_metadata = md.sp_tax.no219.control, 
  output = "maaslin2_output_sp_tax_no219.control_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)


fit_data2 = Maaslin2(
  input_data = sp_tax.no219.vaccine, 
  input_metadata = md.sp_tax.no219.vaccine, 
  output = "maaslin2_output_sp_tax_no219.vaccine_ExpGroup_05_no219", 
  fixed_effects = c("Experimental_Group"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax.no219.vaccine, 
  input_metadata = md.sp_tax.no219.vaccine, 
  output = "maaslin2_output_sp_tax_no219.vaccine_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)






sp_tax_021 <- rbind(sp_tax_0, sp_tax_21)
md.sp_tax_021 <- rbind(md.sp_tax_0, md.sp_tax_21)

md.sp_tax_021.control <- md.sp_tax_021[md.sp_tax_021$Experimental_Group == "control", ]
sp_tax_021.control <- sp_tax_021[rownames(md.sp_tax_021.control), ]
md.sp_tax_021.vaccine <- md.sp_tax_021[md.sp_tax_021$Experimental_Group == "vaccine", ]
sp_tax_021.vaccine <- sp_tax_021[rownames(md.sp_tax_021.vaccine), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_021, 
  input_metadata = md.sp_tax_021, 
  output = "maaslin2_output_sp_tax_021_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_021.control, 
  input_metadata = md.sp_tax_021.control, 
  output = "maaslin2_output_sp_tax_021.control_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_021.vaccine, 
  input_metadata = md.sp_tax_021.vaccine, 
  output = "maaslin2_output_sp_tax_021.vaccine_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)


md.sp_tax_49.no219 <- md.sp_tax_49[md.sp_tax_49$internal.ID != 219, ]
sp_tax_49.no219 <- sp_tax_49[rownames(md.sp_tax_49.no219), ]

md.sp_tax_56.no219 <- md.sp_tax_56[md.sp_tax_56$internal.ID != 219, ]
sp_tax_56.no219 <- sp_tax_56[rownames(md.sp_tax_56.no219), ]

md.sp_tax_70.no219 <- md.sp_tax_70[md.sp_tax_70$internal.ID != 219, ]
sp_tax_70.no219 <- sp_tax_70[rownames(md.sp_tax_70.no219), ]


sp_tax_049.no219 <- rbind(sp_tax_0, sp_tax_49.no219)
md.sp_tax_049.no219 <- rbind(md.sp_tax_0, md.sp_tax_49.no219)

md.sp_tax_049.no219.control <- md.sp_tax_049.no219[md.sp_tax_049.no219$Experimental_Group == "control", ]
sp_tax_049.no219.control <- sp_tax_049.no219[rownames(md.sp_tax_049.no219.control), ]
md.sp_tax_049.no219.vaccine <- md.sp_tax_049.no219[md.sp_tax_049.no219$Experimental_Group == "vaccine", ]
sp_tax_049.no219.vaccine <- sp_tax_049.no219[rownames(md.sp_tax_049.no219.vaccine), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_049.no219, 
  input_metadata = md.sp_tax_049.no219, 
  output = "maaslin2_output_sp_tax_049.no219_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.1)

fit_data2 = Maaslin2(
  input_data = sp_tax_049.no219.control, 
  input_metadata = md.sp_tax_049.no219.control, 
  output = "maaslin2_output_sp_tax_049.no219.control_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.1)

fit_data2 = Maaslin2(
  input_data = sp_tax_049.no219.vaccine, 
  input_metadata = md.sp_tax_049.no219.vaccine, 
  output = "maaslin2_output_sp_tax_049.no219.vaccine_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr",   
  # max_significance = 0.05
  max_significance = 0.1)



sp_tax_2149.no219 <- rbind(sp_tax_21, sp_tax_49.no219)
md.sp_tax_2149.no219 <- rbind(md.sp_tax_21, md.sp_tax_49.no219)

md.sp_tax_2149.no219.control <- md.sp_tax_2149.no219[md.sp_tax_2149.no219$Experimental_Group == "control", ]
sp_tax_2149.no219.control <- sp_tax_2149.no219[rownames(md.sp_tax_2149.no219.control), ]
md.sp_tax_2149.no219.vaccine <- md.sp_tax_2149.no219[md.sp_tax_2149.no219$Experimental_Group == "vaccine", ]
sp_tax_2149.no219.vaccine <- sp_tax_2149.no219[rownames(md.sp_tax_2149.no219.vaccine), ]

fit_data2 = Maaslin2(
  input_data = sp_tax_2149.no219, 
  input_metadata = md.sp_tax_2149.no219, 
  output = "maaslin2_output_sp_tax_2149.no219_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.1)

 fit_data2 = Maaslin2(
  input_data = sp_tax_2149.no219.control, 
  input_metadata = md.sp_tax_2149.no219.control, 
  output = "maaslin2_output_sp_tax_2149.no219.control_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr",  
  # max_significance = 0.05
  max_significance = 0.1)

fit_data2 = Maaslin2(
  input_data = sp_tax_2149.no219.vaccine, 
  input_metadata = md.sp_tax_2149.no219.vaccine, 
  output = "maaslin2_output_sp_tax_2149.no219.vaccine_SamplingDay_1_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr",   
  # max_significance = 0.05
  max_significance = 0.1)



# ¿Se ven diferencias 1 semana tras la infeccion?

sp_tax_4956.no219 <- rbind(sp_tax_49.no219, sp_tax_56.no219)
md.sp_tax_4956.no219 <- rbind(md.sp_tax_49.no219, md.sp_tax_56.no219)

md.sp_tax_4956.no219.control <- md.sp_tax_4956.no219[md.sp_tax_4956.no219$Experimental_Group == "control", ]
sp_tax_4956.no219.control <- sp_tax_4956.no219[rownames(md.sp_tax_4956.no219.control), ]
md.sp_tax_4956.no219.vaccine <- md.sp_tax_4956.no219[md.sp_tax_4956.no219$Experimental_Group == "vaccine", ]
sp_tax_4956.no219.vaccine <- sp_tax_4956.no219[rownames(md.sp_tax_4956.no219.vaccine), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_4956.no219, 
  input_metadata = md.sp_tax_4956.no219, 
  output = "maaslin2_output_sp_tax_4956.no219_SamplingDay_01_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.01
  )

fit_data2 = Maaslin2(
  input_data = sp_tax_4956.no219.control, 
  input_metadata = md.sp_tax_4956.no219.control, 
  output = "maaslin2_output_sp_tax_4956.no219.control_SamplingDay_01_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.01
  )

fit_data2 = Maaslin2(
  input_data = sp_tax_4956.no219.vaccine, 
  input_metadata = md.sp_tax_4956.no219.vaccine, 
  output = "maaslin2_output_sp_tax_4956.no219.vaccine_SamplingDay_01_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", 
  # max_significance = 0.05
  max_significance = 0.01
  )


# Y entre antes de la infeccion Day_49 y el final del estudio (Day_70): 
sp_tax_4970.no219 <- rbind(sp_tax_49.no219, sp_tax_70.no219)
md.sp_tax_4970.no219 <- rbind(md.sp_tax_49.no219, md.sp_tax_70.no219)

md.sp_tax_4970.no219.control <- md.sp_tax_4970.no219[md.sp_tax_4970.no219$Experimental_Group == "control", ]
sp_tax_4970.no219.control <- sp_tax_4970.no219[rownames(md.sp_tax_4970.no219.control), ]
md.sp_tax_4970.no219.vaccine <- md.sp_tax_4970.no219[md.sp_tax_4970.no219$Experimental_Group == "vaccine", ]
sp_tax_4970.no219.vaccine <- sp_tax_4970.no219[rownames(md.sp_tax_4970.no219.vaccine), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_4970.no219, 
  input_metadata = md.sp_tax_4970.no219, 
  output = "maaslin2_output_sp_tax_4970.no219_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_4970.no219.control, 
  input_metadata = md.sp_tax_4970.no219.control, 
  output = "maaslin2_output_sp_tax_4970.no219.control_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_4970.no219.vaccine, 
  input_metadata = md.sp_tax_4970.no219.vaccine, 
  output = "maaslin2_output_sp_tax_4970.no219.vaccine_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)



# Y entre antes de la infeccion Day_56 y el final del estudio (Day_70): 
sp_tax_5670.no219 <- rbind(sp_tax_56.no219, sp_tax_70.no219)
md.sp_tax_5670.no219 <- rbind(md.sp_tax_56.no219, md.sp_tax_70.no219)

md.sp_tax_5670.no219.control <- md.sp_tax_5670.no219[md.sp_tax_5670.no219$Experimental_Group == "control", ]
sp_tax_5670.no219.control <- sp_tax_5670.no219[rownames(md.sp_tax_5670.no219.control), ]
md.sp_tax_5670.no219.vaccine <- md.sp_tax_5670.no219[md.sp_tax_5670.no219$Experimental_Group == "vaccine", ]
sp_tax_5670.no219.vaccine <- sp_tax_5670.no219[rownames(md.sp_tax_5670.no219.vaccine), ]


fit_data2 = Maaslin2(
  input_data = sp_tax_5670.no219, 
  input_metadata = md.sp_tax_5670.no219, 
  output = "maaslin2_output_sp_tax_5670.no219_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = Maaslin2(
  input_data = sp_tax_5670.no219.control, 
  input_metadata = md.sp_tax_5670.no219.control, 
  output = "maaslin2_output_sp_tax_5670.no219.control_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

fit_data2 = g__F23.B02_sp(
  input_data = sp_tax_5670.no219.vaccine, 
  input_metadata = md.sp_tax_5670.no219.vaccine, 
  output = "maaslin2_output_sp_tax_5670.no219.vaccine_SamplingDay_05_no219", 
  fixed_effects = c("Sampling_day_dpi"),
  # random_effects = c("subject"),
  min_prevalence = 0.1,
  min_abundance = 0.01,
  normalization = "clr", max_significance = 0.05)

