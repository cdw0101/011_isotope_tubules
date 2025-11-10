library(tidyverse)
library(dplyr)
library(readxl)
library(openxlsx)
library(ggplot2)
library(ggpubr)
library(ggrepel)

# Read the peptide data
df_ty <-read_xlsx("~/R_projects/011_isotope_tubules/Data/17_Dongwoo_Pilot_Phe_Trp/20231130 Tubules test BeHamide_results_report_single values.xlsx")

# Combine ratio columns
df_ty <- df_ty %>%
  mutate(Ratio = rowSums(select(., Ratio1To0, Ratio2To0, Ratio3To0,
                                Ratio4To0, Ratio5To0, Ratio6To0,
                                Ratio7To0, Ratio8To0, Ratio9To0,
                                Ratio10To0, Ratio11To0, Ratio18To0),
                         na.rm = TRUE))



# Filter conditions
df_ty_clean <- df_ty %>%
  filter(Treatment %in% c("13C Trp", "Ctrl","13C Phe")) 

# Subtract Vehicle 
df_ty_clean2 <- df_ty_clean %>%
  group_by(Peptide, Treatment, Condition) %>%
  mutate(ave = mean(Ratio, na.rm = TRUE)) 

### Pairwise t-test
#Tryptophan
Test_results_trp <- df_ty %>%
  group_by(Peptide, Condition) %>% 
  rstatix::t_test(
    Ratio ~ Treatment) %>% rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj")







# Filter significant metabolites (refer to python results) from 13C tryptophan 
df_ty_trp <- df_ty %>%
  filter(Peptide == "Tryptophan") %>% filter(Treatment %in% c("13C Trp", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio11To0)
  
df_ty_L_Kynurenine <- df_ty %>%
  filter(Peptide == "L Kynurenine") %>% filter(Treatment %in% c("13C Trp", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio10To0)

df_ty_Kynurenic_acid <- df_ty %>%
  filter(Peptide == "Kynurenic acid") %>% filter(Treatment %in% c("13C Trp", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio10To0)

df_ty_xanthurenic_acid <- df_ty %>%
  filter(Peptide == "4,8-Dihydroxyquinaldinic acid (xanthurenic acid)") %>% filter(Treatment %in% c("13C Trp", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio10To0)

df_ty_trp_met <- rbind(df_ty_trp,df_ty_L_Kynurenine,df_ty_Kynurenic_acid,df_ty_xanthurenic_acid)


# Filter significant metabolites (refer to python results) from 13C phenylalanine
df_ty_phe <- df_ty %>%
  filter(Peptide == "Phenylalanine") %>% filter(Treatment %in% c("13C Phe", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio9To0)

df_ty_Tyrosine <- df_ty %>%
  filter(Peptide == "Tyrosine") %>% filter(Treatment %in% c("13C Phe", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio9To0)

df_ty_Tyrosine <- df_ty %>%
  filter(Peptide == "trans-Cinnamic acid") %>% filter(Treatment %in% c("13C Phe", "Ctrl")) %>% 
  mutate(ratio_Area = Ratio9To0)































