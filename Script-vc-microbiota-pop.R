#Aedes aegypti: Vector competence and midgut microbiota accross 3 populations
# Burkina Faso
#Depedencies 
library(readxl)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(ggpubr)
library(FSA)
library(RColorBrewer)
library(cowplot)
library(rstatix)
library(ggsignif)
##### I.   Vector competence rates and viral titers#######################
VC_RNorm <- read_excel("C:/Users/User/OneDrive/VC2025/VC-RNorm.xlsx")
mydata_individual <- transform(VC_RNorm, 
                               Infection = as.numeric(Infection), 
                               Transmission = as.numeric(Transmission), 
                               Dissemination = as.numeric(Dissemination), 
                               Titre_Infection = as.numeric(Titre_Infection),
                               Titre_Dissemination = as.numeric(Titre_Dissemination),
                               Titre_Transmission = as.numeric(Titre_Transmission),
                               DPI = as.character(DPI))

mydata_individual$Pop <- factor(mydata_individual$Pop, 
                                levels = c("Bobo", "Bama", "Soum"))
mydata_individual$DPI <- factor(mydata_individual$DPI, 
                                levels = c("J14", "J21"))
mydata_individual$Milieu <- factor(mydata_individual$Milieu, 
                                   levels = c("Urbain", "Rural"))

# Create directories
if(!dir.exists("results")) dir.create("results")
if(!dir.exists("results/stats")) dir.create("results/stats")
if(!dir.exists("results/plots")) dir.create("results/plots")

cat(" Individual data loaded:", nrow(mydata_individual), "mosquitoes\n")
print(table(mydata_individual$Pop, mydata_individual$DPI))

# Rates calculation by group (Pop*DPI)
mydata_rates <- mydata_individual %>%
  group_by(Pop, DPI, Milieu) %>%
  summarise(
    n_total = n(),
    
    # Infection rate (%)
    n_infected = sum(Infection == 1, na.rm = TRUE),
    Infection_Rate = (n_infected / n_total) * 100,
    
    # Dissemination rate (%)
    n_disseminated = sum(Dissemination == 1, na.rm = TRUE),
    Dissemination_Rate = (n_disseminated / n_infected) * 100,
    
    # Transmission rate (%)
    n_transmitted = sum(Transmission == 1, na.rm = TRUE),
    Transmission_Rate = (n_transmitted / n_disseminated) * 100,
    
    # Mean titers for positive specimens only
    Mean_Titre_Infection = mean(Titre_Infection[Infection == 1], na.rm = TRUE),
    Median_Titre_Infection = median(Titre_Infection[Infection == 1], na.rm = TRUE),
    
    Mean_Titre_Dissemination = mean(Titre_Dissemination[Dissemination == 1], na.rm = TRUE),
    Median_Titre_Dissemination = median(Titre_Dissemination[Dissemination == 1], na.rm = TRUE),
    
    Mean_Titre_Transmission = mean(Titre_Transmission[Transmission == 1], na.rm = TRUE),
    Median_Titre_Transmission = median(Titre_Transmission[Transmission == 1], na.rm = TRUE),
    
    # Standard errors for rates
    Infection_SE = sqrt(Infection_Rate * (100 - Infection_Rate) / n_total),
    Dissemination_SE = sqrt(Dissemination_Rate * (100 - Dissemination_Rate) / n_infected),
    Transmission_SE = sqrt(Transmission_Rate * (100 - Transmission_Rate) / n_disseminated),
    .groups = 'drop'
  )
# Create Pop_DPI interaction variable
mydata_rates$Pop_DPI <- interaction(mydata_rates$Pop, mydata_rates$DPI, sep = "_")

cat(" Rates calculated for", nrow(mydata_rates), "groups\n\n")
print(mydata_rates %>% select(Pop, DPI, n_total, Infection_Rate, 
                              Dissemination_Rate, Transmission_Rate))

###### Analysis 1: Comparisons between pop by dpi#####
#pval functions
add_pvalue_stars <- function(p) {
  if(is.na(p)) return("NA")
  if(p < 0.001) return("***")
  if(p < 0.01) return("**")
  if(p < 0.05) return("*")
  return("ns")}
sink("results/stats/1_Between_Populations.txt")
cat("\nANALYSIS 1: COMPARISONS BETWEEN POPULATIONS\n")
cat(rep("=", 79), "\n\n", sep = "")

for(dpi_level in c("J14", "J21")) {
  cat("\n", dpi_level, "\n", rep("-", 79), "\n\n", sep = "")
  data_dpi <- mydata_individual %>% filter(DPI == dpi_level)
  cat("1. INFECTION RATE\n")
  kw_inf <- kruskal.test(Infection ~ Pop, data = data_dpi)
  print(kw_inf)
  if(kw_inf$p.value < 0.05) {
    cat("Dunn test:\n")
    dunn_inf <- dunnTest(Infection ~ Pop, data = data_dpi, method = "holm")
    print(dunn_inf)
  } else {
    cat("\n Not significant\n")
  }
  
  cat("\n2. DISSEMINATION RATE\n")
  data_infected <- data_dpi %>% filter(Infection == 1)
  if(nrow(data_infected) > 0 && length(unique(data_infected$Pop)) > 1) {
    kw_diss <- kruskal.test(Dissemination ~ Pop, data = data_infected)
  }
  print(kw_diss)
  if(kw_diss$p.value < 0.05) {
    cat("\n Significant → Dunn test:\n")
    dunn_diss <- dunnTest(Dissemination ~ Pop, data = data_infected, method = "holm")
    print(dunn_diss)
  } else {
    cat("\n  Not significant\n")
  }
  
  cat("\n3. TRANSMISSION RATE\n")
  data_disseminated <- data_dpi %>% filter(Dissemination == 1)
  if(nrow(data_disseminated) > 0 && length(unique(data_disseminated$Pop)) > 1) {
    kw_trans <- kruskal.test(Transmission ~ Pop, data = data_disseminated)
  }
  print(kw_trans)
  if(kw_trans$p.value < 0.05) {
    cat("\n Significant → Dunn test:\n")
    dunn_trans <- dunnTest(Transmission ~ Pop, data = data_disseminated, method = "holm")
    print(dunn_trans)
  } else {
    cat("\n Not significant\n")
  }
  
  cat("\n4. VIRAL TITER (MIDGUT) - among infected specimens\n")
  data_titre_inf <- mydata_individual %>% 
    filter(DPI == dpi_level, Infection == 1, !is.na(Titre_Infection))
  
  if(nrow(data_titre_inf) > 0 && length(unique(data_titre_inf$Pop)) > 1) {
    kw_titre_inf <- kruskal.test(Titre_Infection ~ Pop, data = data_titre_inf)
    print(kw_titre_inf)
    if(kw_titre_inf$p.value < 0.05) {
      cat("\n Significant → Dunn test:\n")
      dunn_titre_inf <- dunnTest(Titre_Infection ~ Pop, data = data_titre_inf, method = "holm")
      print(dunn_titre_inf)
    } else {
      cat("\n  Not significant\n")
    }
  } else {
    cat("Insufficient data\n")
  }
  
  cat("\n5. VIRAL TITER (HEAD) - among disseminated specimens\n")
  data_titre_diss <- mydata_individual %>% 
    filter(DPI == dpi_level, Dissemination == 1, !is.na(Titre_Dissemination))
  
  if(nrow(data_titre_diss) > 0 && length(unique(data_titre_diss$Pop)) > 1) {
    kw_titre_diss <- kruskal.test(Titre_Dissemination ~ Pop, data = data_titre_diss)
    print(kw_titre_diss)
    if(kw_titre_diss$p.value < 0.05) {
      cat("\n Significant → Dunn test:\n")
      dunn_titre_diss <- dunnTest(Titre_Dissemination ~ Pop, data = data_titre_diss, method = "holm")
      print(dunn_titre_diss)
    } else {
      cat("\n  Not significant\n")
    }
  } else {
    cat("Insufficient data\n")
  }
  
  cat("\n6. VIRAL TITER (SALIVA) - among transmitting specimens\n")
  data_titre_trans <- mydata_individual %>% 
    filter(DPI == dpi_level, Transmission == 1, !is.na(Titre_Transmission))
  
  if(nrow(data_titre_trans) > 0 && length(unique(data_titre_trans$Pop)) > 1) {
    kw_titre_trans <- kruskal.test(Titre_Transmission ~ Pop, data = data_titre_trans)
    print(kw_titre_trans)
    if(kw_titre_trans$p.value < 0.05) {
      cat("\n Significant → Dunn test:\n")
      dunn_titre_trans <- dunnTest(Titre_Transmission ~ Pop, data = data_titre_trans, method = "holm")
      print(dunn_titre_trans)
    } else {
      cat("\n  Not significant\n")
    }
  } else {
    cat("Insufficient data\n")
  }
}
sink() 

#################Analysis 1 plots###################
for(dpi_level in c("J14", "J21")) {
  data_dpi <- mydata_rates %>% filter(DPI == dpi_level)
  
  inf_plot <- data.frame(
    Pop = data_dpi$Pop, 
    Rate = data_dpi$Infection_Rate, 
    SE = data_dpi$Infection_SE, 
    Parameter = "Infection"
  )
  
  diss_plot <- data.frame(
    Pop = data_dpi$Pop, 
    Rate = data_dpi$Dissemination_Rate, 
    SE = data_dpi$Dissemination_SE, 
    Parameter = "Dissemination"
  )
  
  trans_plot <- data.frame(
    Pop = data_dpi$Pop, 
    Rate = data_dpi$Transmission_Rate, 
    SE = data_dpi$Transmission_SE, 
    Parameter = "Transmission"
  )
  
  data_long <- rbind(inf_plot, diss_plot, trans_plot)
  data_long$Parameter <- factor(data_long$Parameter, levels = c("Infection", "Dissemination", "Transmission"))
  data_long$Pop <- factor(data_long$Pop, levels = c("Bobo", "Bama", "Soum"), labels = c("Bobo", "Bama", "Soumousso"))
  
  p_rates <- ggplot(data_long, aes(x = Pop, y = Rate, fill = Pop)) +
    geom_bar(stat = "identity", alpha = 0.8, width = 0.7) +
    geom_errorbar(aes(ymin = Rate, ymax = Rate + 1.96 * SE), width = 0, size = 0.6) +
    facet_wrap(~ Parameter, scales = "free_y", ncol = 3) +
    labs(x = "Population", y = "Rate (%)", title = paste("Vector Competence Rates -", gsub("J", "D", dpi_level))) +
    scale_fill_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soumousso" = "#009E73")) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12), 
          strip.background = element_rect(fill = "grey90"), 
          strip.text = element_text(face = "bold", size = 10), 
          legend.position = "none", 
          panel.grid.minor = element_blank(), 
          axis.title = element_text(face = "bold"))
  
  ggsave(paste0("results/plots/Fig1_Rates_", dpi_level, ".png"), p_rates, width = 9, height = 3.5, dpi = 300)
  
  cat(" Saved Fig1_Rates_", dpi_level, ".png\n", sep = "")
  
  data_titre_inf <- mydata_individual %>% 
    filter(DPI == dpi_level, Infection == 1, !is.na(Titre_Infection))
  
  data_titre_diss <- mydata_individual %>% 
    filter(DPI == dpi_level, Dissemination == 1, !is.na(Titre_Dissemination))
  
  data_titre_trans <- mydata_individual %>% 
    filter(DPI == dpi_level, Transmission == 1, !is.na(Titre_Transmission))
  
  data_titres_long <- bind_rows(
    data_titre_inf %>% select(Pop, Titre_Infection) %>% rename(Titer = Titre_Infection) %>% mutate(Compartment = "Midgut"),
    data_titre_diss %>% select(Pop, Titre_Dissemination) %>% rename(Titer = Titre_Dissemination) %>% mutate(Compartment = "Head"),
    data_titre_trans %>% select(Pop, Titre_Transmission) %>% rename(Titer = Titre_Transmission) %>% mutate(Compartment = "Saliva")
  ) %>% 
    mutate(Compartment = factor(Compartment, levels = c("Midgut", "Head", "Saliva")))
  data_titres_long$Pop <- factor(data_titres_long$Pop, levels = c("Bobo", "Bama", "Soum"), labels = c("Bobo", "Bama", "Soumousso"))
  
  if(nrow(data_titres_long) > 0) {
    p_titres <- ggplot(data_titres_long, aes(x = Pop, y = Titer, color = Pop)) +
      geom_jitter(width = 0.2, alpha = 0.6, size = 2) +
      stat_summary(fun = median, geom = "crossbar", width = 0.5, size = 0.2, color = "black", fill= NA) +
      facet_wrap(~ Compartment, scales = "free_y", ncol = 3) +
      scale_y_log10(labels = scales::scientific) +
      labs(x = "Population", y = "Viral Titer (log10 FFU/organ)", title = paste("Viral Titers -", gsub("J", "D", dpi_level))) +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soumousso" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12), 
            strip.background = element_rect(fill = "grey90"), 
            strip.text = element_text(face = "bold", size = 10), 
            legend.position = "none", 
            panel.grid.minor = element_blank(), 
            axis.title = element_text(face = "bold"),
            axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(paste0("results/plots/Fig2_Titers_", dpi_level, ".png"), p_titres, width = 9, height = 3.5, dpi = 300)
    
    
    cat(" Saved Fig2_Titers_", dpi_level, ".png\n", sep = "")
  }
}

#######Analysis 2: Temporal evolution (d14 vs d21)#########
sink("results/stats/2_Temporal_Comparisons.txt")
cat("ANALYSIS 2: TEMPORAL EVOLUTION (J14 vs J21)\n")
cat(rep("=", 79), "\n\n", sep = "")

for(pop in levels(mydata_rates$Pop)) {
  cat(pop, "\n", rep("-", 79), "\n\n", sep = "")
  data_pop <- mydata_rates %>% filter(Pop == pop)
  
  cat("1. INFECTION RATE J14 vs J21\n")
  w_inf <- wilcox.test(Infection_Rate ~ DPI, data = data_pop)
  print(w_inf)
  cat("Significance:", add_pvalue_stars(w_inf$p.value), "\n")
  
  cat("\n2. DISSEMINATION RATE J14 vs J21\n")
  w_diss <- wilcox.test(Dissemination_Rate ~ DPI, data = data_pop)
  print(w_diss)
  cat("Significance:", add_pvalue_stars(w_diss$p.value), "\n")
  
  cat("\n3. TRANSMISSION RATE J14 vs J21\n")
  w_trans <- wilcox.test(Transmission_Rate ~ DPI, data = data_pop)
  print(w_trans)
  cat("Significance:", add_pvalue_stars(w_trans$p.value), "\n")
  
  cat("\n4. VIRAL TITER MIDGUT J14 vs J21\n")
  data_titre_inf <- mydata_individual %>% 
    filter(Pop == pop, Infection == 1, !is.na(Titre_Infection))
  
  if(length(unique(data_titre_inf$DPI)) == 2 && nrow(data_titre_inf) > 2) {
    w_titre_inf <- wilcox.test(Titre_Infection ~ DPI, data = data_titre_inf)
    print(w_titre_inf)
    cat("Significance:", add_pvalue_stars(w_titre_inf$p.value), "\n")
  } else {
    cat("Insufficient data for comparison\n")
  }
  
  cat("\n5. VIRAL TITER HEAD J14 vs J21\n")
  data_titre_diss <- mydata_individual %>% 
    filter(Pop == pop, Dissemination == 1, !is.na(Titre_Dissemination))
  
  if(length(unique(data_titre_diss$DPI)) == 2 && nrow(data_titre_diss) > 2) {
    w_titre_diss <- wilcox.test(Titre_Dissemination ~ DPI, data = data_titre_diss)
    print(w_titre_diss)
    cat("Significance:", add_pvalue_stars(w_titre_diss$p.value), "\n")
  } else {
    cat("Insufficient data for comparison\n")
  }
  
  cat("\n6. VIRAL TITER SALIVA J14 vs J21\n")
  data_titre_trans <- mydata_individual %>% 
    filter(Pop == pop, Transmission == 1, !is.na(Titre_Transmission))
  
  if(length(unique(data_titre_trans$DPI)) == 2 && nrow(data_titre_trans) > 2) {
    w_titre_trans <- wilcox.test(Titre_Transmission ~ DPI, data = data_titre_trans)
    print(w_titre_trans)
    cat("Significance:", add_pvalue_stars(w_titre_trans$p.value), "\n\n")
  } else {
    cat("Insufficient data for comparison\n\n")
  }
}
sink()

######Analysis 2 plots##########
data_summary_long <- mydata_rates %>%
  pivot_longer(cols = c(Infection_Rate, Dissemination_Rate, Transmission_Rate),
               names_to = "Parameter", values_to = "Rate") %>%
  mutate(Parameter = factor(Parameter,
                            levels = c("Infection_Rate", "Dissemination_Rate", "Transmission_Rate"),
                            labels = c("Infection", "Dissemination", "Transmission")))

p_temporal <- ggplot(data_summary_long, aes(x = DPI, y = Rate, color = Pop, group = Pop)) +
  geom_line(size = 1.2, position = position_dodge(0.1)) +
  geom_point(size = 3.5, position = position_dodge(0.1)) +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 3) +
  labs(x = "Days Post-Infection", y = "Rate (%)", 
       title = "Temporal Evolution of Vector Competence", color = "Population") +
  scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        axis.title = element_text(face = "bold"))

ggsave("results/plots/Fig3_Temporal_Evolution.png", p_temporal, 
       width = 10, height = 4, dpi = 300)

# Temporal evolution of titers 
data_titre_summary <- bind_rows(
  mydata_individual %>% filter(Infection == 1, !is.na(Titre_Infection)) %>%
    group_by(Pop, DPI) %>%
    summarise(Mean = mean(log10(Titre_Infection), na.rm = TRUE),
              SE = sd(log10(Titre_Infection), na.rm = TRUE) / sqrt(n()),
              .groups = 'drop') %>%
    mutate(Compartment = "Midgut"),
  mydata_individual %>% filter(Dissemination == 1, !is.na(Titre_Dissemination)) %>%
    group_by(Pop, DPI) %>%
    summarise(Mean = mean(log10(Titre_Dissemination), na.rm = TRUE),
              SE = sd(log10(Titre_Dissemination), na.rm = TRUE) / sqrt(n()),
              .groups = 'drop') %>%
    mutate(Compartment = "Head"),
  mydata_individual %>% filter(Transmission == 1, !is.na(Titre_Transmission)) %>%
    group_by(Pop, DPI) %>%
    summarise(Mean = mean(log10(Titre_Transmission), na.rm = TRUE),
              SE = sd(log10(Titre_Transmission), na.rm = TRUE) / sqrt(n()),
              .groups = 'drop') %>%
    mutate(Compartment = "Saliva")
) %>%
  mutate(Compartment = factor(Compartment, levels = c("Midgut", "Head", "Saliva")))

if(nrow(data_titre_summary) > 0) {
  p_titre_temporal <- ggplot(data_titre_summary, aes(x = DPI, y = Mean, color = Pop, group = Pop)) +
    geom_line(size = 1.2, position = position_dodge(0.1)) +
    geom_point(size = 3.5, position = position_dodge(0.1)) +
    geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), 
                  width = 0.15, size = 0.8, position = position_dodge(0.1)) +
    facet_wrap(~ Compartment, scales = "free_y", ncol = 3) +
    labs(x = "Days Post-Infection", y = "Mean Viral Titer (log10 FFU/Organ)", 
         title = "Temporal Evolution of Viral Titers", color = "Population") +
    scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
    theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
          strip.background = element_rect(fill = "grey90"),
          strip.text = element_text(face = "bold", size = 10),
          legend.position = "bottom",
          panel.grid.minor = element_blank(),
          axis.title = element_text(face = "bold"))
  
  ggsave("results/plots/Fig4_Temporal_Titers.png", p_titre_temporal, 
         width = 10, height = 4, dpi = 300)
}

#########Analysis 3: Urban vs Rural########
sink("results/stats/3_Urban_vs_Rural.txt")
cat("ANALYSIS 3: URBAN vs RURAL\n")
cat(rep("=", 79), "\n\n", sep = "")
# Aggregate by Milieu and DPI (across all populations)
rates_milieu <- mydata_individual %>%
  group_by(Milieu, DPI) %>%
  summarise(
    n_total = n(),
    Infection_Rate = (sum(Infection, na.rm = TRUE) / n_total) * 100,
    Dissemination_Rate = (sum(Dissemination, na.rm = TRUE) / n_total) * 100,
    Transmission_Rate = (sum(Transmission, na.rm = TRUE) / n_total) * 100,
    Infection_SE = sqrt(Infection_Rate * (100 - Infection_Rate) / n_total),
    Dissemination_SE = sqrt(Dissemination_Rate * (100 - Dissemination_Rate) / n_total),
    Transmission_SE = sqrt(Transmission_Rate * (100 - Transmission_Rate) / n_total),
    .groups = 'drop'
  )

for(dpi_level in c("J14", "J21")) {
  cat(dpi_level, "\n", rep("-", 79), "\n\n", sep = "")
  data_dpi <- mydata_individual %>% filter(DPI == dpi_level)
  rates_milieu_dpi <- rates_milieu %>% filter(DPI == dpi_level)
  
  cat("CALCULATED RATES BY ENVIRONMENT (%):\n")
  print(rates_milieu_dpi %>% select(Milieu, Infection_Rate, Dissemination_Rate, Transmission_Rate))
  cat("\n")
  
  cat("1. INFECTION Urban vs Rural\n")
  w_inf <- wilcox.test(Infection ~ Milieu, data = data_dpi)
  print(w_inf)
  cat("Significance:", add_pvalue_stars(w_inf$p.value), "\n")
  
  cat("\n2. DISSEMINATION Urban vs Rural\n")
  w_diss <- wilcox.test(Dissemination ~ Milieu, data = data_dpi)
  print(w_diss)
  cat("Significance:", add_pvalue_stars(w_diss$p.value), "\n")
  
  cat("\n3. TRANSMISSION Urban vs Rural\n")
  w_trans <- wilcox.test(Transmission ~ Milieu, data = data_dpi)
  print(w_trans)
  cat("Significance:", add_pvalue_stars(w_trans$p.value), "\n\n")
  
  cat("\n4. VIRAL TITER MIDGUT Urban vs Rural (positive samples only)\n")
  data_titre_inf <- data_dpi %>% filter(Infection == 1, !is.na(Titre_Infection))
  if(nrow(data_titre_inf) > 5 && length(unique(data_titre_inf$Milieu)) == 2) {
    w_titre_inf <- wilcox.test(Titre_Infection ~ Milieu, data = data_titre_inf)
    print(w_titre_inf)
    cat("Significance:", add_pvalue_stars(w_titre_inf$p.value), "\n")
  } else {
    cat("Insufficient data (n =", nrow(data_titre_inf), ")\n")
  }
  cat("\n5. VIRAL TITER HEAD Urban vs Rural (positive samples only)\n")
  data_titre_diss <- data_dpi %>% filter(Dissemination == 1, !is.na(Titre_Dissemination))
  if(nrow(data_titre_diss) > 5 && length(unique(data_titre_diss$Milieu)) == 2) {
    w_titre_diss <- wilcox.test(Titre_Dissemination ~ Milieu, data = data_titre_diss)
    print(w_titre_diss)
    cat("Significance:", add_pvalue_stars(w_titre_diss$p.value), "\n")
  } else {
    cat("Insufficient data (n =", nrow(data_titre_diss), ")\n")
  }
  
  cat("\n6. VIRAL TITER SALIVA Urban vs Rural (positive samples only)\n")
  data_titre_trans <- data_dpi %>% filter(Transmission == 1, !is.na(Titre_Transmission))
  if(nrow(data_titre_trans) > 5 && length(unique(data_titre_trans$Milieu)) == 2) {
    w_titre_trans <- wilcox.test(Titre_Transmission ~ Milieu, data = data_titre_trans)
    print(w_titre_trans)
    cat("Significance:", add_pvalue_stars(w_titre_trans$p.value), "\n\n")
  } else {
    cat("Insufficient data (n =", nrow(data_titre_trans), ")\n\n")
  }
}
sink()

#######Analysis 3 plots#####
rates_milieu_long <- rates_milieu %>%
  pivot_longer(cols = c(Infection_Rate, Dissemination_Rate, Transmission_Rate),
               names_to = "Parameter", values_to = "Rate") %>%
  mutate(SE = case_when(
    Parameter == "Infection_Rate" ~ Infection_SE,
    Parameter == "Dissemination_Rate" ~ Dissemination_SE,
    Parameter == "Transmission_Rate" ~ Transmission_SE
  )) %>%
  mutate(Parameter = factor(Parameter,
                            levels = c("Infection_Rate", "Dissemination_Rate", "Transmission_Rate"),
                            labels = c("Infection", "Dissemination", "Transmission")))

p_milieu <- ggplot(rates_milieu_long, aes(x = DPI, y = Rate, fill = Milieu)) +
  geom_bar(stat = "identity", position = position_dodge(0.9), width = 0.7, alpha = 0.9) +
  geom_errorbar(aes(ymin = Rate - SE, ymax = Rate + SE), 
                position = position_dodge(0.9), width = 0.25) +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 3) +
  labs(x = "Days Post-Infection", y = "Rate (%)", 
       title = "Urban vs Rural Vector Competence", fill = "Environment") +
  scale_fill_manual(values = c("Urbain" = "#D55E00", "Rural" = "#009E73"),
                    labels = c("Urbain" = "Urban", "Rural" = "Rural")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        strip.background = element_rect(fill = "grey90"),
        strip.text = element_text(face = "bold", size = 10),
        legend.position = "bottom",
        panel.grid.minor = element_blank(),
        axis.title = element_text(face = "bold"))

ggsave("results/plots/Fig5a_Urban_vs_Rural_rates.png", p_milieu, 
       width = 10, height = 4, dpi = 300)

for(dpi_level in c("J14", "J21")) {
  data_dpi <- mydata_individual %>% filter(DPI == dpi_level)
  
  data_titres_milieu <- bind_rows(
    data_dpi %>% filter(Infection == 1, !is.na(Titre_Infection)) %>% 
      select(Milieu, Titre_Infection) %>% 
      rename(Titer = Titre_Infection) %>% mutate(Compartment = "Midgut"),
    data_dpi %>% filter(Dissemination == 1, !is.na(Titre_Dissemination)) %>% 
      select(Milieu, Titre_Dissemination) %>% 
      rename(Titer = Titre_Dissemination) %>% mutate(Compartment = "Head"),
    data_dpi %>% filter(Transmission == 1, !is.na(Titre_Transmission)) %>% 
      select(Milieu, Titre_Transmission) %>% 
      rename(Titer = Titre_Transmission) %>% mutate(Compartment = "Saliva")
  ) %>%
    mutate(Compartment = factor(Compartment, levels = c("Midgut", "Head", "Saliva")))
  
  if(nrow(data_titres_milieu) > 0) {
    p_titres_milieu <- ggplot(data_titres_milieu, aes(x = Milieu, y = Titer, fill = Milieu)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
      geom_jitter(width = 0.15, alpha = 0.4, size = 1.2) +
      facet_wrap(~ Compartment, scales = "free_y", ncol = 3) +
      scale_y_log10(labels = scales::scientific) +
      labs(x = "Area", y = "Viral Titer (log10 FFU/organ)", 
           title = paste("Viral Titers: Urban vs Rural  -", dpi_level)) +
      scale_fill_manual(values = c("Urbain" = "#D55E00", "Rural" = "#009E73"),
                        labels = c("Urbain" = "Urban", "Rural" = "Rural")) +
      scale_x_discrete(labels = c("Urbain" = "Urban", "Rural" = "Rural")) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
            strip.background = element_rect(fill = "grey90"),
            strip.text = element_text(face = "bold", size = 10),
            legend.position = "none",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"))
    
    ggsave(paste0("results/plots/Fig5b_Titers_Urban_vs_Rural_", dpi_level, ".png"), 
           p_titres_milieu, width = 10, height = 4, dpi = 300)
  }
}
##########Analysis 4: Correlations in VC parameters####

sink("results/stats/4_Correlations.txt")
cat("ANALYSIS 4: CORRELATIONS BETWEEN PARAMETERS\n")
cat(rep("=", 79), "\n\n", sep = "")
for(dpi_level in c("J14", "J21")) {
  cat(dpi_level, "\n", rep("-", 79), "\n\n", sep = "")
  
  # Filter aggregated data
  rates_dpi <- mydata_rates %>% filter(DPI == dpi_level)
  
  cat("A. CORRELATIONS BETWEEN RATES (n = ", nrow(rates_dpi), " groups)\n", sep = "")
  cat(rep("-", 40), "\n\n", sep = "")
  
  cat("1. Infection Rate vs Dissemination Rate\n")
  if(nrow(rates_dpi) >= 3) {
    cor1 <- cor.test(rates_dpi$Infection_Rate, rates_dpi$Dissemination_Rate, 
                     method = "spearman", exact = FALSE)
    print(cor1)
  } else {
    cat("Insufficient data (need at least 3 groups)\n")
  }
  
  cat("\n2. Dissemination Rate vs Transmission Rate\n")
  if(nrow(rates_dpi) >= 3) {
    cor2 <- cor.test(rates_dpi$Dissemination_Rate, rates_dpi$Transmission_Rate, 
                     method = "spearman", exact = FALSE)
    print(cor2)
  } else {
    cat("Insufficient data (need at least 3 groups)\n")
  }
  
  cat("\n3. Infection Rate vs Transmission Rate\n")
  if(nrow(rates_dpi) >= 3) {
    cor3 <- cor.test(rates_dpi$Infection_Rate, rates_dpi$Transmission_Rate, 
                     method = "spearman", exact = FALSE)
    print(cor3)
    cat("Insufficient data (need at least 3 groups)\n")
  }
  
  cat("\n\nB. CORRELATIONS BETWEEN TITERS AND RATES\n")
  cat(rep("-", 40), "\n\n", sep = "")
  rates_titre_inf <- rates_dpi %>% filter(!is.na(Mean_Titre_Infection), !is.infinite(Mean_Titre_Infection))
  
  cat("4. Mean Titer Midgut vs Infection Rate (n = ", nrow(rates_titre_inf), " groups)\n", sep = "")
  if(nrow(rates_titre_inf) >= 3) {
    cor4 <- cor.test(log10(rates_titre_inf$Mean_Titre_Infection), 
                     rates_titre_inf$Infection_Rate,
                     method = "spearman", exact = FALSE)
    print(cor4)
  } else {
    cat("Insufficient data (need at least 3 groups with positive infections)\n")
  }
  
  rates_titre_diss <- rates_dpi %>% filter(!is.na(Mean_Titre_Dissemination), !is.infinite(Mean_Titre_Dissemination))
  
  cat("\n5. Mean Titer Head vs Dissemination Rate (n = ", nrow(rates_titre_diss), " groups)\n", sep = "")
  if(nrow(rates_titre_diss) >= 3) {
    cor5 <- cor.test(log10(rates_titre_diss$Mean_Titre_Dissemination), 
                     rates_titre_diss$Dissemination_Rate,
                     method = "spearman", exact = FALSE)
    print(cor5)
  } else {
    cat("Insufficient data (need at least 3 groups with positive dissemination)\n")
  }
  
  rates_titre_trans <- rates_dpi %>% filter(!is.na(Mean_Titre_Transmission), !is.infinite(Mean_Titre_Transmission))
  
  cat("\n6. Mean Titer Saliva vs Transmission Rate (n = ", nrow(rates_titre_trans), " groups)\n", sep = "")
  if(nrow(rates_titre_trans) >= 3) {
    cor6 <- cor.test(log10(rates_titre_trans$Mean_Titre_Transmission), 
                     rates_titre_trans$Transmission_Rate,
                     method = "spearman", exact = FALSE)
    print(cor6)
  } else {
    cat("Insufficient data (need at least 3 groups with positive transmission)\n")
  }
  
  rates_all_titres <- rates_dpi %>% 
    filter(!is.na(Mean_Titre_Infection), !is.infinite(Mean_Titre_Infection),
           !is.na(Mean_Titre_Dissemination), !is.infinite(Mean_Titre_Dissemination))
  
  cat("7. Mean Titer Midgut vs Mean Titer Head (n = ", nrow(rates_all_titres), " groups)\n", sep = "")
  if(nrow(rates_all_titres) >= 3) {
    cor7 <- cor.test(log10(rates_all_titres$Mean_Titre_Infection), 
                     log10(rates_all_titres$Mean_Titre_Dissemination),
                     method = "spearman", exact = FALSE)
    print(cor7)
  } else {
    cat("Insufficient data (need at least 3 groups with both titers)\n")
  }
}
sink()

######### Analysis 4 plots ##### 
for(dpi_level in c("J14", "J21")) {
  rates_dpi <- mydata_rates %>% filter(DPI == dpi_level)
  
  if(nrow(rates_dpi) >= 3) {
    cor1 <- cor.test(rates_dpi$Infection_Rate, rates_dpi$Dissemination_Rate, 
                     method = "spearman", exact = FALSE)
    cor2 <- cor.test(rates_dpi$Dissemination_Rate, rates_dpi$Transmission_Rate, 
                     method = "spearman", exact = FALSE)
    cor3 <- cor.test(rates_dpi$Infection_Rate, rates_dpi$Transmission_Rate, 
                     method = "spearman", exact = FALSE)
    
    p1 <- ggplot(rates_dpi, aes(x = Infection_Rate, y = Dissemination_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor1$estimate, 3), ", p = ", 
                              ifelse(cor1$p.value < 0.001, "<0.001", round(cor1$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Infection Rate (%)", y = "Dissemination Rate (%)", 
           color = "Population") +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"))
    
    p2 <- ggplot(rates_dpi, aes(x = Dissemination_Rate, y = Transmission_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor2$estimate, 3), ", p = ", 
                              ifelse(cor2$p.value < 0.001, "<0.001", round(cor2$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Dissemination Rate (%)", y = "Transmission Rate (%)", 
           color = "Population") +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"))
    
    p3 <- ggplot(rates_dpi, aes(x = Infection_Rate, y = Transmission_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor3$estimate, 3), ", p = ", 
                              ifelse(cor3$p.value < 0.001, "<0.001", round(cor3$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Infection Rate (%)", y = "Transmission Rate (%)", 
           color = "Population") +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"))
    
    p_correlations <- plot_grid(p1, p2, p3, ncol = 3, align = "h")
    ggsave(paste0("results/plots/Fig7_Correlations_Rates_", dpi_level, ".png"), 
           p_correlations, width = 14, height = 5, dpi = 300)
  }
}

# Correlations: Titers vs Rates (aggregated data)
for(dpi_level in c("J14", "J21")) {
  rates_dpi <- mydata_rates %>% filter(DPI == dpi_level)
  
  # Infection
  rates_titre_inf <- rates_dpi %>% filter(!is.na(Mean_Titre_Infection), !is.infinite(Mean_Titre_Infection))
  if(nrow(rates_titre_inf) >= 3) {
    cor_inf <- cor.test(log10(rates_titre_inf$Mean_Titre_Infection), 
                        rates_titre_inf$Infection_Rate,
                        method = "spearman", exact = FALSE)
    
    p4 <- ggplot(rates_titre_inf, aes(x = Mean_Titre_Infection, y = Infection_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      scale_x_log10(labels = scales::scientific) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor_inf$estimate, 3), ", p = ", 
                              ifelse(cor_inf$p.value < 0.001, "<0.001", round(cor_inf$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Mean Viral Titer Midgut (FFU/organ, log10)", 
           y = "Infection Rate (%)", 
           color = "Population",
           title = paste("Mean Titer vs Rate - Infection -", dpi_level)) +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"),
            plot.title = element_text(face = "bold", hjust = 0.5))
  } else {
    p4 <- NULL
  }
  
  # Dissemination
  rates_titre_diss <- rates_dpi %>% filter(!is.na(Mean_Titre_Dissemination), !is.infinite(Mean_Titre_Dissemination))
  if(nrow(rates_titre_diss) >= 3) {
    cor_diss <- cor.test(log10(rates_titre_diss$Mean_Titre_Dissemination), 
                         rates_titre_diss$Dissemination_Rate,
                         method = "spearman", exact = FALSE)
    
    p5 <- ggplot(rates_titre_diss, aes(x = Mean_Titre_Dissemination, y = Dissemination_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      scale_x_log10(labels = scales::scientific) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor_diss$estimate, 3), ", p = ", 
                              ifelse(cor_diss$p.value < 0.001, "<0.001", round(cor_diss$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Mean Viral Titer Head (FFU/organ, log10)", 
           y = "Dissemination Rate (%)", 
           color = "Population",
           title = paste("Mean Titer vs Rate - Dissemination -", dpi_level)) +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"),
            plot.title = element_text(face = "bold", hjust = 0.5))
  } else {
    p5 <- NULL
  }
  
  # Transmission
  rates_titre_trans <- rates_dpi %>% filter(!is.na(Mean_Titre_Transmission), !is.infinite(Mean_Titre_Transmission))
  if(nrow(rates_titre_trans) >= 3) {
    cor_trans <- cor.test(log10(rates_titre_trans$Mean_Titre_Transmission), 
                          rates_titre_trans$Transmission_Rate,
                          method = "spearman", exact = FALSE)
    
    p6 <- ggplot(rates_titre_trans, aes(x = Mean_Titre_Transmission, y = Transmission_Rate, color = Pop)) +
      geom_point(size = 4, alpha = 0.8) +
      geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", size = 0.8) +
      scale_x_log10(labels = scales::scientific) +
      annotate("text", x = Inf, y = -Inf, 
               label = paste0("ρ = ", round(cor_trans$estimate, 3), ", p = ", 
                              ifelse(cor_trans$p.value < 0.001, "<0.001", round(cor_trans$p.value, 3))),
               hjust = 1.1, vjust = -0.5, size = 3.5, fontface = "bold") +
      labs(x = "Mean Viral Titer Saliva (FFU/organ, log10)", 
           y = "Transmission Rate (%)", 
           color = "Population",
           title = paste("Mean Titer vs Rate - Transmission -", dpi_level)) +
      scale_color_manual(values = c("Bobo" = "#E69F00", "Bama" = "#56B4E9", "Soum" = "#009E73")) +
      theme_bw(base_size = 11) +
      theme(legend.position = "bottom",
            panel.grid.minor = element_blank(),
            axis.title = element_text(face = "bold"),
            plot.title = element_text(face = "bold", hjust = 0.5))
  } else {
    p6 <- NULL
  }
  
  # Save combined plot if any plots exist
  plots_list <- list(p4, p5, p6)
  plots_list <- plots_list[!sapply(plots_list, is.null)]
  
  if(length(plots_list) > 0) {
    p_cortitrevsrate <- plot_grid(plotlist = plots_list, ncol = 3, align = "h")
    ggsave(paste0("results/plots/Fig8_Correlations_Titer_vs_Rate_", dpi_level, ".png"), 
           p_cortitrevsrate, width = 14, height = 5, dpi = 300)
  }
}

##### II. Bioinformatic pipeline ################
###Dependencies
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("dada2")
BiocManager::install("phyloseq")
install.packages("devtools", dep=T)
library("devtools")
install.packages("UpSetR", dep = TRUE)
install.packages("VennDiagram", dep = TRUE)
library(dada2)
library(ShortRead)
library(phyloseq)
library(tidyverse)
library(vegan)
library(DESeq2)
library(RColorBrewer)
library(stats)
library(ggpubr)
library(rstatix)
library(FSA)
library(MASS)
library(car)
library(dplyr)
library(broom)
library(ggplot2)
library(stringr)
library(UpSetR)
library(reshape2)
library(pheatmap)
library(gtsummary)
library(patchwork)
library(tidyr)
library(gt)
library(tibble)
library(kableExtra)
library(ggVennDiagram)
library(ggplotify)
setwd("C:/Fasteris/touse/raw_fastq_midnorm/")
path <- "C:/Fasteris/touse/raw_fastq_midnorm/raw-fastq" 
path_filtered <- "C:/Fasteris/touse/raw_fastq_midnorm/filtered"  
path_results <- "C:/Fasteris/touse/raw_fastq_midnorm/results/" 
path_figures <- "C:/Fasteris/touse/raw_fastq_midnorm/figures/"
dir.create(path_filtered, recursive = TRUE, showWarnings = FALSE)
dir.create(path_results, recursive = TRUE, showWarnings = FALSE)
dir.create(path_figures, recursive = TRUE, showWarnings = FALSE)
dir.create("DADA2_outputs", recursive = TRUE, showWarnings = FALSE) 

#Filtering and quality plot
fnFs <- sort(list.files(path, pattern="_R1.fastq", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_R2.fastq", full.names = TRUE))
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 2)
head(sample.names)
plotQualityProfile(fnFs[1:2])
plotQualityProfile(fnRs[1:2])

# Filter files saves
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq"))
names(filtFs) <- sample.names
names(filtRs) <- sample.names
any(duplicated(c(fnFs, fnRs)))
any(duplicated(c(filtFs, filtRs)))

#Trimming 
#Primer verification
FWD     <- "CCTACGGGNGGCWGCAG"     
REV     <- "GACTACHVGGGTATCTAATCC" 
FWD.len <- nchar(FWD)              
REV.len <- nchar(REV)              
primerHits <- function(primer, fn) {
  sum(vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE) > 0)
}
cat("Primer detection on first sample:\n")
cat("  FWD in R1:", primerHits(FWD, fnFs[1]), "\n")
cat("  REV in R1:", primerHits(REV, fnFs[1]), "\n")
cat("  FWD in R2:", primerHits(FWD, fnRs[1]), "\n")
cat("  REV in R2:", primerHits(REV, fnRs[1]), "\n")
#Triming and primers removal
out <- filterAndTrim(
  fnFs, filtFs,
  fnRs, filtRs,
  trimLeft  = c(17, 21),        
  truncLen  = c(238, 238),      
  maxN      = 0,
  maxEE     = c(5, 6),          
  truncQ    = 2,
  rm.phix   = TRUE,
  compress  = TRUE,
  multithread = FALSE)
cat("Retention:", round(sum(out[,2])/sum(out[,1])*100,1), "%\n")

errF_p <- learnErrors(filtFs, multithread = FALSE)
errR_p <- learnErrors(filtRs, multithread = FALSE)


#### Denoising
dadaFs <- dada(filtFs, err = errF_p, multithread = FALSE)
dadaRs <- dada(filtRs, err = errR_p, multithread = FALSE)

##### Merging and ASV table 
mergers <- mergePairs(
  dadaFs, filtFs,
  dadaRs, filtRs,
  minOverlap    = 8,
  maxMismatch   = 3,
  justConcatenate = FALSE,
  verbose = TRUE)
seqtab       <- makeSequenceTable(mergers)
dim(seqtab)
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus",
                                    multithread=FALSE, verbose=TRUE)
# Chimera removal and retention rates
cat("Chimera rate:", 
    round((1-sum(seqtab.nochim)/sum(seqtab))*100,1), "%\n")
cat("ASVs nouveau pipeline:", ncol(seqtab.nochim), "\n")

# Total reads
cat("Reads totaux:", sum(seqtab.nochim), "\n")
cat("Moyenne/échantillon:", round(mean(rowSums(seqtab.nochim)), 0), "\n") 

# Reads tracking through pipeline
getN <- function(x) sum(getUniques(x))
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), 
               sapply(mergers, getN), rowSums(seqtab.nochim))
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", 
                     "merged", "nonchim")
rownames(track) <- sample.names
head(track)
write.csv(track, file = file.path("DADA2_outputs", "track_reads.csv"),
          row.names = TRUE, quote = FALSE)

# Taxonomy assignation
taxa <- assignTaxonomy(
  seqtab.nochim,
  "C:/Fasteris/touse/raw_fastq_midnorm/silva_nr99_v138.2_toSpecies_trainset.fa.gz",
  multithread = FALSE,
  minBoot = 80)

# Metadata import
metadata <- read.csv("C:/Fasteris/touse/raw_fastq_midnorm/Metadata.csv", 
                     row.names = 1, header = TRUE, sep = ";",
                     stringsAsFactors = FALSE)
all(rownames(seqtab.nochim) %in% rownames(metadata))

# Phyloseq object
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows = FALSE),
               sample_data(metadata),
               tax_table(taxa))
sample_names(ps)
# ASVs rename and save
dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))

# Hierachical taxa assignation
agglomerate_hierarchical <- function(ps) {
  tax_table_df <- as.data.frame(tax_table(ps))
  tax_levels <- c("Species", "Genus", "Family", "Order", "Class", "Phylum")
  tax_table_df$Taxon_final <- NA
  for (i in 1:nrow(tax_table_df)) {
    for (level in tax_levels) {
      if (!is.na(tax_table_df[i, level]) && tax_table_df[i, level] != "") {
        tax_table_df$Taxon_final[i] <- paste0(level, ":", tax_table_df[i, level])
        break
      }
    }
  }
  
  tax_table(ps) <- as.matrix(tax_table_df)
  return(ps)
}
ps_hier <- agglomerate_hierarchical(ps)

# Agglom by final taxa and removing of non bacterial ASV 
ps_agglom <- tax_glom(ps_hier, taxrank = "Taxon_final", NArm = FALSE)
ps_bact <- subset_taxa(ps_agglom, Kingdom == "Bacteria")
ps_bact <- subset_taxa(ps_agglom, !is.na(Phylum) & !Phylum %in% c("", "uncharacterized"))
cat("Échantillons:", nsamples(ps_bact), "\n")
cat("ASVs:", ntaxa(ps_bact), "\n")
saveRDS(ps_bact, "results/ps_bact.rds")

# Otus table export
otu_df <- as.data.frame(otu_table(ps_bact))
if(!taxa_are_rows(ps)){
  otu_df <- t(otu_df)  
}
write.csv(otu_df, 
          file = file.path("DADA2_outputs", "otu_table.csv"),
          row.names = TRUE, quote = FALSE)

# Taxonomy export
tax_df <- as.data.frame(tax_table(ps_bact))
write.csv(tax_df, file = file.path("DADA2_outputs", "taxonomy.csv"),
          row.names = TRUE)
# Relative abundance with metadata
ps_bact_rel <- transform_sample_counts(ps_bact, function(x) x / sum(x))
otu_rel <- as.data.frame(otu_table(ps_bact_rel))
if (!taxa_are_rows(ps_bact_rel)) {
  otu_rel <- t(otu_rel)
}
otu_rel <- as.data.frame(t(otu_rel))  # samples en lignes
tax <- as.data.frame(tax_table(ps_bact_rel))
tax$label <- ifelse(
  !is.na(tax$Species) & tax$Species != "",
  paste(tax$Genus, tax$Species),
  tax$Genus
)
colnames(otu_rel) <- make.unique(as.character(tax$label))
meta <- as.data.frame(sample_data(ps_bact_rel))
abund_final <- cbind(meta, otu_rel)
write.csv(abund_final, 
          file = file.path("DADA2_outputs", "abundance_relative_genus.csv"), 
          row.names = TRUE)

# Rarefaction curve
otu_mat <- as.data.frame(otu_table(ps_bact))
dim(otu_mat)  
meta <- data.frame(
  sample = rownames(sample_data(ps_bact)),
  Pop  = as.character(sample_data(ps_bact)$Site),
  stringsAsFactors = FALSE)
max_depth <- min(rowSums(otu_mat))
depths <- seq(500, max_depth, by = 500)

rare_list <- lapply(rownames(otu_mat), function(s) {
  counts <- as.integer(otu_mat[s, ])
  rich <- sapply(depths, function(d) {
    if (sum(counts) < d) return(NA)
    N <- sum(counts)
    n <- d
    r <- sum(1 - exp(lchoose(N - counts, n) - lchoose(N, n)))
    r
  })
  data.frame(sample = s, depth = depths, richness = rich)
})

rare_df <- bind_rows(rare_list)
rare_df <- left_join(rare_df, meta, by = "sample")
head(rare_df)
rare_curve<- ggplot(rare_df, aes(x = depth, y = richness, 
                                 group = sample, 
                                 color = Pop )) +
  geom_line(linewidth = 0.7, alpha = 0.8) +
  geom_vline(xintercept = min(rowSums(otu_mat)), 
             linetype = "dashed", color = "black", linewidth = 0.5) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
        legend.position = "right",
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 11)
  ) +
  labs(title= "Rarefaction curve",
       x = "Sequencing depth (reads)",
       y = "Observed ASVs",
       color = "Collection site"
  )
print(rare_curve)
ggsave("rarefaction_curve.tiff",rare_curve, width = 7, height = 5, dpi = 300)
min_depth <- min(rowSums(otu_mat))
min_depth

####### III. Microbiota analysis ####################

######Overall composition(taxa, phylum & genera)###############
#Number of taxa
ntaxa(ps_bact)
#Phyla dominance
phylum_abundance <- ps_bact %>%
  tax_glom(taxrank = "Phylum") %>%
  transform_sample_counts(function(x) x / sum(x) * 100) %>%
  psmelt()
phylum_summary <- phylum_abundance %>%
  group_by(Phylum) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance)) %>%
  arrange(desc(mean_abundance))
print(phylum_summary)
write.csv(phylum_summary, "phylum_summary.csv")
#Genus dominance
ps_rel <- transform_sample_counts(ps_bact, function(x) x / sum(x))
ps_genus <- ps_rel %>%
  tax_glom(taxrank = "Genus") %>%
  transform_sample_counts(function(x) x * 100)
genus_summary <- ps_bact %>%
  tax_glom(taxrank = "Genus") %>%
  transform_sample_counts(function(x) x / sum(x) * 100) %>%
  psmelt() %>%
  group_by(Genus) %>%
  summarise(mean_abundance = mean(Abundance), sd_abundance = sd(Abundance)) %>%
  arrange(desc(mean_abundance))
print(head(genus_summary, 10))
write.csv(genus_summary, "genus_summary.csv")
# Core microbiome (OTUs present in 70% of samples)
core_otus <- core_members(ps_bact, detection = 0, prevalence = 70/100)
length(core_otus)
#  relative abundance of core
ps_core <- prune_taxa(core_otus, ps_bact)
sum(taxa_sums(ps_core)) / sum(taxa_sums(ps_bact)) * 100
# Taxonomy of core
core_taxa <- tax_table(ps_core)[, "Genus"]
table(core_taxa)
############ Dependencies for alpha diversity indices (shannon simpson, observed & chao1)#####
alpha_div <- estimate_richness(ps_bact, measures = c("Observed", "Shannon", "Simpson", "InvSimpson", "Chao1"))
alpha_div$Evenness_Shannon <- alpha_div$Shannon / log(alpha_div$Observed)
rownames(alpha_div) <- gsub("\\.", "-", rownames(alpha_div))
alpha_div$SampleID <- rownames(alpha_div)
metadata$SampleID  <- rownames(metadata)
alpha_div <- merge(alpha_div, metadata, by = "SampleID")
# variable renames
alpha_div <- alpha_div %>%
  rename(
    treatment = Traitement,
    `time post-infection` = DPI,
    collection-area = Milieu,
    collection-site = Site
  ) %>%
  mutate(
    treatment = recode(treatment, "Non_infecte" = "Non-infected", "Infecte" = "Infected"),
    collection-area = recode(collection-area, "Urbain" = "Urban")
  )
####Statistical functions
auto_test_summary <- function(data, measures, compare_var, alpha = 0.05) {
  # Check assumptions function
  check_assumptions <- function(var_name) {
    var_data <- data[[var_name]]
    group_data <- data[[compare_var]]
    valid_idx <- !is.na(var_data) & !is.na(group_data)
    var_clean <- var_data[valid_idx]
    group_clean <- group_data[valid_idx]
    
    # Shapiro-Wilk test per group
    shapiro_results <- lapply(unique(group_clean), function(g) {
      group_vals <- var_clean[group_clean == g]
      n <- length(group_vals)
      if (n < 3) return(list(group = as.character(g), n = n, statistic = NA, p.value = NA, normal = NA))
      shap <- tryCatch(shapiro.test(group_vals), error = function(e) list(statistic = NA, p.value = NA))
      list(group = as.character(g), n = n, statistic = as.numeric(shap$statistic),
           p.value = shap$p.value, normal = !is.na(shap$p.value) && shap$p.value >= alpha)
    })
    names(shapiro_results) <- unique(group_clean)
    all_normal <- all(sapply(shapiro_results, function(x) isTRUE(x$normal)))
    
    # Levene test for homogeneity
    levene_result <- NULL
    all_homogeneous <- FALSE
    if (all_normal && requireNamespace("car", quietly = TRUE)) {
      lev <- tryCatch(car::leveneTest(var_clean ~ as.factor(group_clean)), error = function(e) NULL)
      if (!is.null(lev)) {
        levene_result <- list(statistic = as.numeric(lev$`F value`[1]), df1 = lev$Df[1],
                              df2 = lev$Df[2], p.value = lev$`Pr(>F)`[1],
                              homogeneous = lev$`Pr(>F)`[1] >= alpha)
        all_homogeneous <- levene_result$homogeneous
      }
    }
    #  Appropriate test selection
    if (n_groups == 2) {
      test_info <- if (all_normal && all_homogeneous) {
        list(test = "t.test", label = "T-test", stat = "mean", parametric = TRUE)
      } else {
        list(test = "wilcox.test", label = "Mann-Whitney Test", stat = "median", parametric = FALSE)
      }
    } else {
      test_info <- if (all_normal && all_homogeneous) {
        list(test = "aov", label = "ANOVA", stat = "mean", parametric = TRUE)
      } else {
        list(test = "kruskal.test", label = "Kruskal-Wallis Test", stat = "median", parametric = FALSE)
      }
    }
    
    list(test = test_info$test, label = test_info$label, stat = test_info$stat,
         parametric = test_info$parametric, normality = list(tests = shapiro_results, all_normal = all_normal),
         homogeneity = levene_result, decision = list(normality_ok = all_normal, homogeneity_ok = all_homogeneous))
  }
  
  assumptions <- lapply(measures, check_assumptions)
  names(assumptions) <- measures
  
  # Create summary table
  stat_list <- lapply(assumptions, function(info) {
    if (info$stat == "mean") "{mean} ({sd})" else "{median} ({p25}, {p75})"
  })
  names(stat_list) <- measures
  
  tbl <- data %>%
    select(all_of(c(measures, compare_var))) %>%
    tbl_summary(by = all_of(compare_var), statistic = stat_list, missing = "no",
                digits = all_continuous() ~ 2)
  
  test_list <- lapply(assumptions, function(x) x$test)
  names(test_list) <- measures
  tbl <- suppressWarnings(tbl %>% add_p(test = test_list, pvalue_fun = function(x) style_pvalue(x, digits = 3)))
  
  # Plots
  plot_data <- data %>%
    select(all_of(c(measures, compare_var))) %>%
    pivot_longer(cols = all_of(measures), names_to = "Variable", values_to = "Value") %>%
    filter(!is.na(Value), !is.na(.data[[compare_var]]))
  
  plots <- lapply(measures, function(var) {
    var_data <- plot_data %>% filter(Variable == var)
    info <- assumptions[[var]]
    method <- if (n_groups == 2) {
      if (info$parametric) "t.test" else "wilcox.test"
    } else {
      if (info$parametric) "anova" else "kruskal.test"
    }
    
    p <- ggplot(var_data, aes(x = .data[[compare_var]], y = Value, fill = .data[[compare_var]])) +
      geom_boxplot(alpha = 0.7, outlier.shape = NA) +
      geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
      labs(title = var, x = NULL, y = "Value") +
      theme_bw() +
      theme(legend.position = "none", plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
            axis.title.x = element_blank(), panel.grid.major.x = element_blank())
    
    if (info$parametric) {
      p <- p + stat_summary(fun = mean, geom = "point", shape = 23, size = 4, 
                            fill = "red", color = "darkred", stroke = 1)
    }
    
    if (n_groups == 2) {
      comparisons_list <- list(c(as.character(groups[1]), as.character(groups[2])))
      p <- p + stat_compare_means(method = method, comparisons = comparisons_list,
                                  label = "p.signif", hide.ns = FALSE, size = 3.5)
    } else {
      p <- p + stat_compare_means(method = method, label = "p.signif",
                                  label.x.npc = "center", label.y.npc = 0.95, hide.ns = FALSE, size = 3.5)
    }
    p
  })
  
  combined_plot <- wrap_plots(plots, ncol = min(2, length(measures))) +
    plot_annotation(title = paste0("Alpha diversity indices by ", compare_var),
                    theme = theme(plot.title = element_text(face = "bold", size = 15, hjust = 0.5)))
  
  result <- list(table = tbl, plot = combined_plot, assumptions = assumptions)
  class(result) <- c("auto_test_result", class(result))
  return(result)
}

# Extract normality test results
extract_normality_table <- function(result, alpha = 0.05) {
  if (!inherits(result, "auto_test_result")) stop("Object must be of class 'auto_test_result'")
  
  all_groups <- unique(unlist(lapply(result$assumptions, function(x) names(x$normality$tests))))
  
  rows_list <- lapply(names(result$assumptions), function(var_name) {
    info <- result$assumptions[[var_name]]
    row <- data.frame(ind = var_name, stringsAsFactors = FALSE)
    
    for (grp in all_groups) {
      if (grp %in% names(info$normality$tests)) {
        p_val <- info$normality$tests[[grp]]$p.value
        row[[grp]] <- ifelse(is.na(p_val), NA, round(p_val, 4))
      } else {
        row[[grp]] <- NA
      }
    }
    
    conclusion <- if (info$parametric) {
      paste0("Test paramétrique\n(", info$label, ")")
    } else {
      paste0("Test non paramétrique\n(", info$label, ")")
    }
    row$conclusion <- conclusion
    return(row)
  })
  
  result_df <- do.call(rbind, rows_list)
  col_order <- c("ind", all_groups, "conclusion")
  result_df[, col_order]
}

#post-hoc tests
perform_posthoc <- function(result, data, compare_var, alpha = 0.05, p_adjust_method = "holm") {
  if (!inherits(result, "auto_test_result")) stop("Object must be of class 'auto_test_result'")
  
  p_values <- result$table$table_body$p.value
  variable_names <- result$table$table_body$variable
  sig_vars <- variable_names[!is.na(p_values) & p_values < alpha]
  
  if (length(sig_vars) == 0) {
    message("No significant variables (p ≥ ", alpha, ")")
    return(NULL)
  }
  
  posthoc_results <- list()
  
  for (var in sig_vars) {
    info <- result$assumptions[[var]]
    var_data <- data[[var]]
    group_data <- data[[compare_var]]
    valid_idx <- !is.na(var_data) & !is.na(group_data)
    var_clean <- var_data[valid_idx]
    group_clean <- as.factor(group_data[valid_idx])
    
    if (info$parametric) {
      temp_df <- data.frame(value = var_clean, group = group_clean)
      aov_model <- aov(value ~ group, data = temp_df)
      tukey_result <- TukeyHSD(aov_model, conf.level = 1 - alpha)
      tukey_df <- as.data.frame(tukey_result$group)
      tukey_df$comparison <- rownames(tukey_df)
      rownames(tukey_df) <- NULL
      tukey_df <- tukey_df[, c("comparison", "diff", "lwr", "upr", "p adj")]
      colnames(tukey_df) <- c("Comparaison", "Différence", "IC_inf", "IC_sup", "P_ajusté")
      tukey_df$Significatif <- ifelse(tukey_df$P_ajusté < 0.001, "***",
                                      ifelse(tukey_df$P_ajusté < 0.01, "**",
                                             ifelse(tukey_df$P_ajusté < 0.05, "*", "ns")))
      posthoc_results[[var]] <- list(test = "Tukey HSD", method = "Tukey",
                                     results = tukey_df, parametric = TRUE)
    } else {
      if (requireNamespace("rstatix", quietly = TRUE)) {
        temp_df <- data.frame(value = var_clean, group = group_clean)
        dunn_result <- rstatix::dunn_test(data = temp_df, formula = value ~ group,
                                          p.adjust.method = p_adjust_method)
        dunn_df <- as.data.frame(dunn_result)
        dunn_df$Comparaison <- paste(dunn_df$group1, "-", dunn_df$group2)
        dunn_df$Significatif <- ifelse(dunn_df$p.adj < 0.001, "***",
                                       ifelse(dunn_df$p.adj < 0.01, "**",
                                              ifelse(dunn_df$p.adj < 0.05, "*", "ns")))
        dunn_df <- dunn_df[, c("Comparaison", "statistic", "p", "p.adj", "Significatif")]
        colnames(dunn_df) <- c("Comparaison", "Statistique_Z", "P_brut", "P_ajusté", "Significatif")
        posthoc_results[[var]] <- list(test = "Dunn", method = p_adjust_method,
                                       results = dunn_df, parametric = FALSE)
      }
    }
  }
  
  result_obj <- list(posthoc_results = posthoc_results, alpha = alpha,
                     adjustment_method = p_adjust_method, n_significant = length(sig_vars),
                     significant_vars = sig_vars)
  class(result_obj) <- c("posthoc_result", class(result_obj))
  return(result_obj)
}

# Helper function to run complete analysis
run_analysis <- function(data, measures, compare_var, output_prefix, alpha = 0.05) {
  result <- auto_test_summary(data = data, measures = measures, 
                              compare_var = compare_var, alpha = alpha)
  normality_table <- extract_normality_table(result)
  write.csv(normality_table, paste0("results/normality_", output_prefix, ".csv"), row.names = FALSE)
  ggsave(filename = paste0("results/alpha_plot_", output_prefix, ".png"),
         plot = result$plot, height = 8, width = 10, dpi = 300)
  write.csv(result$table %>% gtsummary::as_tibble(),
            paste0("results/alpha_comparison_", output_prefix, ".csv"), row.names = FALSE)
  posthoc <- perform_posthoc(result = result, data = data, compare_var = compare_var,
                             alpha = alpha, p_adjust_method = "holm")
  if (!is.null(posthoc)) {
    posthoc_df <- do.call(rbind, lapply(names(posthoc$posthoc_results), function(var) {
      df <- posthoc$posthoc_results[[var]]$results
      df$Variable <- var
      df
    }))
    write.csv(posthoc_df, paste0("results/posthoc_", output_prefix, ".csv"), row.names = FALSE)
  }
  return(list(result = result, normality = normality_table, posthoc = posthoc))
}
measures <- c("Observed", "Chao1", "Shannon", "Simpson")

#######Dependencies for beta diversity: Bray-Curtis distance####
bc_dist_q1 <- phyloseq::distance(ps_genus, method = "bray")
write.csv(bc_dist_q1, "Resultats/Q1_braycurtis_dist.csv", row.names = FALSE)
saveRDS(bc_dist_q1, "Resultats/Q1_braycurtis_dist.rds")
ord_nmds <- ordinate(ps_genus, method = "NMDS", distance = "bray")
results_summary <- list()

######### Infection effect#######
# Mean relative abundance by infection status (infected vs non-infected)
genus_abundance <- ps_genus %>%
  transform_sample_counts(function(x) x / sum(x) * 100) %>%
  psmelt()
genus_by_treatment <- genus_abundance %>%
  group_by(Traitement, Genus) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance),
            .groups = "drop") %>%
  arrange(Traitement, desc(mean_abundance))
print("genera with abundance > 0.5%:")
print(genus_by_treatment %>% filter(mean_abundance > 0.5))
# Top 5 genera by infection status 
print("Top 5 genera by  treatment:")
top_by_treatment <- genus_by_treatment %>%
  group_by(Traitement) %>%
  slice_max(mean_abundance, n = 5)
print(top_by_treatment)
write.csv(top_by_treatment, "topgen_treatment.csv")
# Treatment abundance plot
plot_treat <- genus_abundance %>%
  group_by(Genus, Traitement) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(!is.na(Genus)) %>%
  arrange(desc(mean_abundance))

top_genera <- plot_treat %>%
  group_by(Genus) %>%
  summarise(total_abundance = sum(mean_abundance), .groups = 'drop') %>%
  arrange(desc(total_abundance)) %>%
  dplyr::slice(1:15) %>%
  pull(Genus)
plot_treat_filtered <- plot_treat %>%
  filter(Genus %in% top_genera)
plot_treat_filtered <- plot_treat_filtered %>%
  mutate(Traitement = recode(Traitement,
                             "Non_infecte" = "Non-infected",
                             "Infecte" = "Infected")) %>%
  mutate(Traitement = factor(Traitement, levels = c("Non-infected", "Infected")))

colors_palette <- c("#8B0000", "#DC143C", "#FF6347", "#FF7F50", "#FF8C00",
                    "#FFD700", "#FFFF00", "#90EE90", "#32CD32", "#00FF00",
                    "#20B2AA", "#00CED1", "#00BFFF", "#4169E1", "#0000CD",
                    "#6A0DAD", "#8B008B", "#FF1493", "#FFB6C1", "#A9A9A9")
ptreat <- ggplot(plot_treat_filtered, 
                 aes(x = Traitement, y = mean_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  labs(
    title = "Relative abundance of genus by treatment",
    x = "Treatment",
    y = "Relative abundance mean (%)",
    fill = "Genus"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 11, face = "bold")
  ) +
  scale_fill_manual(values = colors_palette)

print(ptreat)
ggsave("abondance_relative_inf_barplot.png", ptreat, width = 14, height = 8)

# Alpha div by infection status
treatment_analysis <- run_analysis(alpha_div, measures, "treatment", "treatment")
kableExtra::kbl(treatment_analysis$normality)
treatment_analysis$result$plot
treatment_analysis$result$table

# Beta div by infection status 
#a. permanova
perm_trait <- adonis2(bc_dist_q1 ~ Traitement, data = metadata, permutations = 999)
print(perm_trait)
p_trait_perm <- perm_trait$`Pr(>F)`[1]
cat("p-value PERMANOVA:", round(p_trait_perm, 4), "\n")
results_summary[["Traitement"]]$PERMANOVA_p <- p_trait_perm
#b. anosim
anos_trait <- anosim(bc_dist_q1, metadata$Traitement, permutations = 999)
print(anos_trait)
p_trait_anos <- anos_trait$signif
cat("p-value ANOSIM:", round(p_trait_anos, 4), "\n")
cat("Statistique R:", round(anos_trait$statistic, 4), "\n")
results_summary[["Traitement"]]$ANOSIM_p <- p_trait_anos
results_summary[["Traitement"]]$ANOSIM_R <- anos_trait$statistic
#c. betadisper
beta_trait <- betadisper(bc_dist_q1, metadata$Traitement)
print(beta_trait)
perm_beta_trait <- permutest(beta_trait, permutations = 999)
p_trait_beta <- perm_beta_trait$tab[1, "Pr(>F)"]
cat("p-value betadisper:", round(p_trait_beta, 4), "\n\n")
results_summary[["Traitement"]]$betadisper_p <- p_trait_beta
# Differential Otus by infecton status
ps_deseq_treatment <- ps_genus
sample_data(ps_deseq_treatment)$Traitement <- factor(sample_data(ps_deseq_treatment)$Traitement)
dds_treatment <- phyloseq_to_deseq2(ps_deseq_treatment, ~ Traitement)
geoMeans <- apply(counts(dds_treatment), 1, function(x) {
  exp(mean(log(x[x > 0])))
})
dds_treatment <- estimateSizeFactors(dds_treatment, geoMeans = geoMeans)
dds_treatment <- DESeq(dds_treatment, test = "Wald", fitType = "mean")
res_treatment <- results(dds_treatment, contrast = c("Traitement", "Infecte", "Non_infecte"))
summary(res_treatment)

# Significant taxa enriched in infected (padj < 0.05, log2FC > 0)
res_sig <- subset(res_treatment, padj < 0.05 & log2FoldChange > 0)
res_sig <- res_sig[order(res_sig$log2FoldChange, decreasing = TRUE), ]
res_sig

# Significant taxons depleted in infected (log2FC < 0)
res_depleted <- subset(res_treatment, padj < 0.05 & log2FoldChange < 0)
res_depleted <- res_depleted[order(res_depleted$log2FoldChange), ]
res_depleted

# Specific OTUs by infection status
ps_infecte <- subset_samples(ps_bact, Traitement == "Infecte")
ps_non_infecte <- subset_samples(ps_bact, Traitement == "Non_infecte")
otus_infecte <- taxa_names(prune_taxa(taxa_sums(ps_infecte) > 0, ps_infecte))
otus_non_infecte <- taxa_names(prune_taxa(taxa_sums(ps_non_infecte) > 0, ps_non_infecte))
otus_specific_infecte <- setdiff(otus_infecte, otus_non_infecte)
otus_specific_non_infecte <- setdiff(otus_non_infecte, otus_infecte)
otus_shared <- intersect(otus_infecte, otus_non_infecte)
length(otus_specific_infecte)
length(otus_specific_non_infecte)
length(otus_shared)
# Venn diagramm by infection status
venn_treat_list <- list(
  "Infected"     = otus_infecte,
  "Non infected" = otus_non_infecte
)
venn_treat <- ggVennDiagram(venn_treat_list,
                            label = "count",
                            label_alpha = 0,
                            set_color = "black") +
  scale_fill_gradient2(low = "#E41A1C", mid = "#FFFFBF", high = "#377EB8",
                       midpoint = 150) +
  coord_flip() +
  labs(title = NULL) +
  theme(legend.position = "none")
print(venn_treat)

##########Temporal evolution (D14 vs D21)####
# relative abundance by dpi
genus_by_dpi <- genus_abundance %>%
  group_by(DPI, Genus) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance)) %>%
  arrange(DPI, desc(mean_abundance))
# Top genera
top_by_dpi <- genus_by_dpi %>%
  group_by(DPI) %>%
  slice_max(mean_abundance, n = 5)
print(top_by_dpi)
write.csv(top_by_dpi, "topgen_dpi.csv")
# dpi effect on major genera abundance
genres <- c("Elizabethkingia", "Asaia", "Enterobacter", "Pseudomonas", "Chryseobacterium")
results <- data.frame()
for (g in genres) {
  test <- wilcox.test(Abundance ~ DPI, 
                      data = genus_abundance %>% filter(Genus == g))
  results <- rbind(results, 
                   data.frame(Genus = g, 
                              p_value = test$p.value,
                              statistic = test$statistic))
}
print(results)
####Plot abundance by dpi
plot_dpi <- genus_abundance %>%
  group_by(Genus, DPI) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(!is.na(Genus)) %>%
  arrange(desc(mean_abundance))

top_genera <- plot_dpi %>%
  group_by(Genus) %>%
  summarise(total_abundance = sum(mean_abundance), .groups = 'drop') %>%
  arrange(desc(total_abundance)) %>%
  slice(1:15) %>%
  pull(Genus)

plot_dpi_filtered <- plot_dpi %>%
  filter(Genus %in% top_genera)

colors_palette <- c("#8B0000", "#DC143C", "#FF6347", "#FF7F50", "#FF8C00",
                    "#FFD700", "#FFFF00", "#90EE90", "#32CD32", "#00FF00",
                    "#20B2AA", "#00CED1", "#00BFFF", "#4169E1", "#0000CD",
                    "#6A0DAD", "#8B008B", "#FF1493", "#FFB6C1", "#A9A9A9")
pdpi <- ggplot(plot_dpi_filtered, 
               aes(x = DPI, y = mean_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  labs(
    title = "Relative abundance of genus by time post-infection",
    x = "Days post-infection",
    y = "Relative abundance mean (%)",
    fill = "Genus"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 11, face = "bold")
  ) +
  scale_fill_manual(values = colors_palette)

print(pdpi)
ggsave("abondance_relative_dpi_barplot.png", pdpi, width = 14, height = 8)
# alpha div by dpi
dpi_analysis <- run_analysis(alpha_div, measures, "time post-infection", "post_infection")
kableExtra::kbl(dpi_analysis$normality)
dpi_analysis$result$plot
dpi_analysis$result$table
#beta div by dpi
#a. PERMANOVA
perm_dpi <- adonis2(bc_dist_q1 ~ DPI, data = metadata, permutations = 999)
print(perm_dpi)
p_dpi_perm <- perm_dpi$`Pr(>F)`[1]
cat("p-value PERMANOVA:", round(p_dpi_perm, 4), "\n")
results_summary[["DPI"]]$PERMANOVA_p <- p_dpi_perm
#b. ANOSIM
anos_dpi <- anosim(bc_dist_q1, metadata$DPI, permutations = 999)
print(anos_dpi)
p_dpi_anos <- anos_dpi$signif
cat("p-value ANOSIM:", round(p_dpi_anos, 4), "\n")
cat("Statistique R:", round(anos_dpi$statistic, 4), "\n")
results_summary[["DPI"]]$ANOSIM_p <- p_dpi_anos
results_summary[["DPI"]]$ANOSIM_R <- anos_dpi$statistic
# c. betadisper
beta_dpi <- betadisper(bc_dist_q1, metadata$DPI)
print(beta_dpi)
perm_beta_dpi <- permutest(beta_dpi, permutations = 999)
p_dpi_beta <- perm_beta_dpi$tab[1, "Pr(>F)"]
cat("p-value betadisper:", round(p_dpi_beta, 4), "\n\n")
results_summary[["DPI"]]$betadisper_p <- p_dpi_beta

######## Collection area effect######
#As infection changes the composition and destabilizes the microbiota
#in infected individuals (see infection effect)
#we verify if this occurs uniformly across collection area

#Relative abundance relative by infection status stratify by collection area
genus_by_treatment_milieu <- genus_abundance %>%
  group_by(Traitement, Milieu, Genus) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance),
            .groups = "drop") %>%
  arrange(Traitement, Milieu, desc(mean_abundance))
print(genus_by_treatment_milieu %>% filter(mean_abundance > 0.5))

# Top 5 genera
top_by_treatment_milieu <- genus_by_treatment_milieu %>%
  group_by(Traitement, Milieu) %>%
  slice_max(mean_abundance, n = 5)
print(top_by_treatment_milieu)
write.csv(top_by_treatment_milieu, "topgen_treat-milieu.csv")
plot_df <- abundance_df %>%
  group_by(Genus, Traitement, Milieu) %>%  
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(!is.na(Genus)) %>%
  arrange(desc(mean_abundance))
top_genera <- plot_df %>%
  group_by(Genus) %>%
  summarise(total_abundance = sum(mean_abundance), .groups = 'drop') %>%
  arrange(desc(total_abundance)) %>%
  slice(1:15) %>%
  pull(Genus)
plot_df_filtered <- plot_df %>%
  filter(Genus %in% top_genera) %>%
  mutate(Milieu = factor(Milieu, 
                         levels = c("Urbain", "Rural"),
                         labels = c("Urban", "Rural"))) %>%
  mutate(Traitement = factor(Traitement, 
                             levels = c("Non_infecte", "Infecte"),
                             labels = c("Non-infected", "Infected")))
#facetted plot
colors_palette <- c("#8B0000", "#DC143C", "#FF6347", "#FF7F50", "#FF8C00",
                    "#FFD700", "#FFFF00", "#90EE90", "#32CD32", "#00FF00",
                    "#20B2AA", "#00CED1", "#00BFFF", "#4169E1", "#0000CD",
                    "#6A0DAD", "#8B008B", "#FF1493", "#FFB6C1", "#A9A9A9")
p <- ggplot(plot_df_filtered, 
            aes(x = Traitement, y = mean_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  facet_wrap(~Milieu, scales = "free_x", ncol = 2) +
  labs(
    title = "Relative abundance of genus by treatment and environment",
    x = "Treatment",
    y = "Relative abundance mean (%)",
    fill = "Genus"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 11, face = "bold")
  ) +
  scale_fill_manual(values = colors_palette)

print(p)
ggsave("abondance_relative_inf-milieu_plot.png", p, width = 14, height = 8)
#As infection differs accross collection area,
#so statistical tests to verify whether differences are significant

## Stats 
abundance_top20 <- abundance_df %>%
  filter(Genus %in% top_genera)
# Infected vs Non-infected of same area
test1all_results <- data.frame()
for (genus in top_genera) {
  for (milieu in unique(abundance_top20$Milieu)) {
    
    data_genus_milieu <- abundance_top20 %>%
      filter(Genus == genus, Milieu == milieu)
    infecte <- data_genus_milieu %>% filter(Traitement == "Infecte") %>% pull(Abundance)
    non_infecte <- data_genus_milieu %>% filter(Traitement == "Non_infecte") %>% pull(Abundance)
    
    if (length(infecte) > 0 & length(non_infecte) > 0) {
      test <- wilcox.test(infecte, non_infecte)
      
      test1all_results <- rbind(test1all_results, data.frame(
        Genus = genus,
        Milieu = milieu,
        N_Infecte = length(infecte),
        N_Non_infecte = length(non_infecte),
        Mean_Infecte = round(mean(infecte, na.rm = TRUE), 3),
        Mean_Non_infecte = round(mean(non_infecte, na.rm = TRUE), 3),
        p.value = round(test$p.value, 4),
        Significant = ifelse(test$p.value < 0.05, "***", "ns"),
        stringsAsFactors = FALSE
      ))
    }
  }
}

print(test1all_results)
write.csv(test1all_results, "test1_infecte_vs_non_infecte_by_genus.csv", row.names = FALSE)

# Infected between areas
test2inf_results <- data.frame()
for (genus in top_genera) {
  data_genus <- abundance_top20 %>%
    filter(Genus == genus, Traitement == "Infecte")
  
  rural <- data_genus %>% filter(Milieu == "Rural") %>% pull(Abundance)
  urbain <- data_genus %>% filter(Milieu == "Urbain") %>% pull(Abundance)
  if (length(rural) > 0 & length(urbain) > 0) {
    test <- wilcox.test(rural, urbain)
    
    test2inf_results <- rbind(test2inf_results, data.frame(
      Genus = genus,
      N_Rural = length(rural),
      N_Urbain = length(urbain),
      Mean_Rural = round(mean(rural, na.rm = TRUE), 3),
      Mean_Urbain = round(mean(urbain, na.rm = TRUE), 3),
      p.value = round(test$p.value, 4),
      Significant = ifelse(test$p.value < 0.05, "***", "ns"),
      stringsAsFactors = FALSE
    ))
  }
}
print(test2inf_results)
write.csv(test2inf_results, "test2_infectes_rural_vs_urbain_by_genus.csv", row.names = FALSE)

#  Non-infected between areas
test3noninf_results <- data.frame()
for (genus in top_genera) {
  
  data_genus <- abundance_top20 %>%
    filter(Genus == genus, Traitement == "Non_infecte")
  
  rural <- data_genus %>% filter(Milieu == "Rural") %>% pull(Abundance)
  urbain <- data_genus %>% filter(Milieu == "Urbain") %>% pull(Abundance)
  
  if (length(rural) > 0 & length(urbain) > 0) {
    test <- wilcox.test(rural, urbain)
    
    test3noninf_results <- rbind(test3noninf_results, data.frame(
      Genus = genus,
      N_Rural = length(rural),
      N_Urbain = length(urbain),
      Mean_Rural = round(mean(rural, na.rm = TRUE), 3),
      Mean_Urbain = round(mean(urbain, na.rm = TRUE), 3),
      p.value = round(test$p.value, 4),
      Significant = ifelse(test$p.value < 0.05, "***", "ns"),
      stringsAsFactors = FALSE
    ))
  }
}
print(test3noninf_results)
write.csv(test3noninf_results, "test3_non_infectes_rural_vs_urbain_by_genus.csv", row.names = FALSE)
#Alpha div by collection area 
area_analysis <- run_analysis(alpha_div, measures, "collection-area", "collection_area")
kableExtra::kbl(area_analysis$normality)
area_analysis$result$plot
area_analysis$result$table
#a. PERMANOVA
perm_milieu <- adonis2(bc_dist_q1 ~ Milieu, data = metadata, permutations = 999)
print(perm_milieu)
p_milieu_perm <- perm_milieu$`Pr(>F)`[1]
cat("p-value PERMANOVA:", round(p_milieu_perm, 4), "\n")
results_summary[["Milieu"]]$PERMANOVA_p <- p_milieu_perm
#b. ANOSIM
anos_milieu <- anosim(bc_dist_q1, metadata$Milieu, permutations = 999)
print(anos_milieu)
p_milieu_anos <- anos_milieu$signif
cat("p-value ANOSIM:", round(p_milieu_anos, 4), "\n")
cat("Statistique R:", round(anos_milieu$statistic, 4), "\n")
results_summary[["Milieu"]]$ANOSIM_p <- p_milieu_anos
results_summary[["Milieu"]]$ANOSIM_R <- anos_milieu$statistic
# c. betadisper
beta_milieu <- betadisper(bc_dist_q1, metadata$Milieu)
print(beta_milieu)
perm_beta_milieu <- permutest(beta_milieu, permutations = 999)
p_milieu_beta <- perm_beta_milieu$tab[1, "Pr(>F)"]
cat("p-value betadisper:", round(p_milieu_beta, 4), "\n\n")
results_summary[["Milieu"]]$betadisper_p <- p_milieu_beta
# OTUs by milieu
ps_rural <- subset_samples(ps_bact, Milieu == "Rural")
ps_urbain <- subset_samples(ps_bact, Milieu == "Urbain")

otus_rural <- taxa_names(prune_taxa(taxa_sums(ps_rural) > 0, ps_rural))
otus_urbain <- taxa_names(prune_taxa(taxa_sums(ps_urbain) > 0, ps_urbain))
otus_specific_rural <- setdiff(otus_rural, otus_urbain)
otus_specific_urbain <- setdiff(otus_urbain, otus_rural)
otus_shared_area <- intersect(otus_rural, otus_urbain)
length(otus_specific_rural)
length(otus_specific_urbain)
length(otus_shared_area)
# Venn by area
ggVennDiagram(venn_milieu,
              label = "count",
              label_alpha = 0,
              set_color = "black") +
  scale_fill_gradient2(low = "#D73027", mid = "#FFFFBF", high = "#4575B4",
                       midpoint = 150) +
  coord_flip() +
  labs(title = "Shared and unique OTUs by environment") +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )
##############################Collection site ###################
# Relative abundance by site
genus_by_site <- genus_abundance %>%
  group_by(Site, Genus) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance)) %>%
  arrange(Site, desc(mean_abundance))
# Top 5 genera 
top_by_site <- genus_by_site %>%
  group_by(Site) %>%
  slice_max(mean_abundance, n = 5)
print(top_by_site)
write.csv(top_by_site, "topgen_site.csv")
# stats
genres <- c("Elizabethkingia", "Asaia", "Enterobacter", "Pseudomonas")
results_abund_site <- data.frame()
for (g in genres) {
  test <- kruskal.test(Abundance ~ Site, 
                       data = genus_abundance %>% filter(Genus == g))
  results_abund_site <- rbind(results_abund_site, 
                              data.frame(Genus = g, 
                                         p_value = test$p.value,
                                         statistic = test$statistic))
}
print(results_abund_site)
write.csv(results_abund_site, "stat_abundance_top_site.csv")
## all signif so post-hoc
posthoc_results <- data.frame()
for (g in genres) {
  subset_data <- genus_abundance %>% filter(Genus == g)
  dunn_res <- dunn.test(subset_data$Abundance, 
                        subset_data$Site, 
                        method = "bonferroni",
                        altp = TRUE)
  site_df <- data.frame(
    Genus = g,
    Comparison = dunn_res$comparisons,
    Z = dunn_res$Z,
    P_adjusted = dunn_res$altP.adjusted
  )
  
  posthoc_results <- rbind(posthoc_results, site_df)
}

print(posthoc_results)

####Plot abundance 
plot_site <- genus_abundance %>%
  group_by(Genus, Site) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(!is.na(Genus)) %>%
  arrange(desc(mean_abundance))

top_genera <- plot_site %>%
  group_by(Genus) %>%
  summarise(total_abundance = sum(mean_abundance), .groups = 'drop') %>%
  arrange(desc(total_abundance)) %>%
  slice(1:15) %>%
  pull(Genus)
plot_site_filtered <- plot_site %>%
  filter(Genus %in% top_genera)

colors_palette <- c("#8B0000", "#DC143C", "#FF6347", "#FF7F50", "#FF8C00",
                    "#FFD700", "#FFFF00", "#90EE90", "#32CD32", "#00FF00",
                    "#20B2AA", "#00CED1", "#00BFFF", "#4169E1", "#0000CD",
                    "#6A0DAD", "#8B008B", "#FF1493", "#FFB6C1", "#A9A9A9")
psite <- ggplot(plot_site_filtered, 
                aes(x = Site, y = mean_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  labs(
    title = "Relative abundance of genus by collection sites",
    x = "Collection sites",
    y = "Relative abundance mean (%)",
    fill = "Genus"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 11, face = "bold")
  ) +
  scale_fill_manual(values = colors_palette)

print(psite)
ggsave("abondance_relative_site_barplot.png", psite, width = 14, height = 8)
#Alpha div by site
site_analysis <- run_analysis(alpha_div, measures, "collection-site", "collection_site")
kableExtra::kbl(site_analysis$normality)
site_analysis$result$plot
site_analysis$result$table
#Beta div by site
#a. PERMANOVA
perm_site <- adonis2(bc_dist_q1 ~ Site, data = metadata, permutations = 999)
print(perm_site)
p_site_perm <- perm_site$`Pr(>F)`[1]
cat("p-value PERMANOVA:", round(p_site_perm, 4), "\n")
results_summary[["Site"]]$PERMANOVA_p <- p_site_perm
#c. ANOSIM
anos_site <- anosim(bc_dist_q1, metadata$Site, permutations = 999)
print(anos_site)
p_site_anos <- anos_site$signif
cat("p-value ANOSIM:", round(p_site_anos, 4), "\n")
cat("Statistique R:", round(anos_site$statistic, 4), "\n")
results_summary[["Site"]]$ANOSIM_p <- p_site_anos
results_summary[["Site"]]$ANOSIM_R <- anos_site$statistic
# d. betadisper
beta_site <- betadisper(bc_dist_q1, metadata$Site)
print(beta_site)
perm_beta_site <- permutest(beta_site, permutations = 999)
p_site_beta <- perm_beta_site$tab[1, "Pr(>F)"]
cat("p-value betadisper:", round(p_site_beta, 4), "\n\n")
results_summary[["Site"]]$betadisper_p <- p_site_beta

####Permanova of site is significant so which site differs(pairwise)
sites <- unique(metadata$Site)
pairs <- combn(sites, 2, simplify = FALSE)
pairwise_res <- do.call(rbind, lapply(pairs, function(p) {
  sel <- metadata$Site %in% p
  meta_tmp <- metadata[sel, ]
  dist_tmp <- as.matrix(bc_dist_q1)[sel, sel]
  dist_tmp <- as.dist(dist_tmp)
  ad <- adonis2(dist_tmp ~ Site, data = meta_tmp, permutations = 999)
  data.frame(
    Comparison = paste(p, collapse = " vs "),
    F = ad$F[1],
    R2 = ad$R2[1],
    pvalue = ad$`Pr(>F)`[1]
  )
}))
pairwise_res
write.csv(pairwise_res, "pairwise_permanova-site.csv", row.names = FALSE)
# pairwise show distincts pairs so PcoA to better visualise 

#PcoA visualisation
pcoa_result <- cmdscale(bc_dist_q1, k = 2, eig = TRUE)
pcoa_coords <- as.data.frame(pcoa_result$points)
colnames(pcoa_coords) <- c("PCoA1", "PCoA2")
eig_total <- sum(pcoa_result$eig[pcoa_result$eig > 0])
var_exp1 <- round(pcoa_result$eig[1] / eig_total * 100, 1)
var_exp2 <- round(pcoa_result$eig[2] / eig_total * 100, 1)
pcoa_coords$Site <- metadata$Site
pcoa_coords$Site <- factor(pcoa_coords$Site, levels = c("Bobo", "Bama", "Soumousso"))
centroids <- pcoa_coords %>%
  group_by(Site) %>%
  summarise(
    centroid_x = mean(PCoA1),
    centroid_y = mean(PCoA2),
    .groups = "drop"
  )
pcoa_site <- ggplot(pcoa_coords, aes(x = PCoA1, y = PCoA2, color = Site, fill = Site)) +
  stat_ellipse(geom = "polygon", alpha = 0.2, level = 0.95, 
               linewidth = 1, show.legend = FALSE) +
  geom_point(size = 3.5, alpha = 0.8) +
  geom_point(data = centroids, 
             aes(x = centroid_x, y = centroid_y, color = Site),
             size = 5, shape = 17, show.legend = FALSE) +
  labs(
    title = " PCoA ordination of microbial communities by site",
    x = paste0("PCoA1 (", var_exp1, "%)"),
    y = paste0("PCoA2 (", var_exp2, "%)"),
    color = "Site",
    fill = "Site"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.margin = margin(15, 15, 15, 15))
print(pcoa_site)
ggsave("figures_betadiversity/06_PCoA_Sites.png", pcoa_site, width = 8, height = 6)

# OTUs by site
sites <- unique(sample_data(ps_bact)$Site)
otus_by_site <- list()
for(s in sites) {
  ps_site <- subset_samples(ps_bact, Site == s)
  otus_by_site[[s]] <- taxa_names(prune_taxa(taxa_sums(ps_site) > 0, ps_site))
}

site_bobo  <- sites[grep("Bobo",  sites, ignore.case = TRUE)]
site_soum  <- sites[grep("Soum",  sites, ignore.case = TRUE)]
site_bama  <- sites[grep("Bama",  sites, ignore.case = TRUE)]

# uniques OTUs by site
otus_unique_bobo <- setdiff(otus_by_site[[site_bobo]],
                            c(otus_by_site[[site_soum]], otus_by_site[[site_bama]]))

otus_unique_soum <- setdiff(otus_by_site[[site_soum]],
                            c(otus_by_site[[site_bobo]], otus_by_site[[site_bama]]))

otus_unique_bama <- setdiff(otus_by_site[[site_bama]],
                            c(otus_by_site[[site_bobo]], otus_by_site[[site_soum]]))
otus_shared_all3 <- Reduce(intersect, otus_by_site)
length(otus_unique_bobo)
length(otus_unique_soum)
length(otus_unique_bama)
length(otus_shared_all3)

# Venn by site
venn_site <- list(
  Bobo      = otus_by_site[[site_bobo]],
  Soumousso = otus_by_site[[site_soum]],
  Bama      = otus_by_site[[site_bama]])
ggVennDiagram(venn_site, label = "count",
              label_alpha = 0, set_color = "black") +
  scale_fill_distiller(palette = "Spectral") + coord_flip() +
  labs(title = "Shared and unique OTUs by site") +
  theme(legend.position = "none", 
        plot.title = element_text(hjust = 0.5, face = "bold"))

###############Microbiota & vector competence profiles##################
# Non-infected filter to remove NA in Profil_CV
ps_genus_infecte <- subset_samples(ps_genus, !is.na(Profil_CV))
ps_bact_infecte <- subset_samples(ps_bact, !is.na(Profil_CV))
genus_abundance_infecte <- genus_abundance %>%
  filter(!is.na(Profil_CV))
# distribution
table(sample_data(ps_genus_infecte)$Profil_CV)
prop.table(table(sample_data(ps_genus_infecte)$Profil_CV)) * 100
# Relative abundance relative par profil (overall)
genus_by_profil <- genus_abundance_infecte %>%
  group_by(Profil_CV, Genus) %>%
  summarise(mean_abundance = mean(Abundance),
            sd_abundance = sd(Abundance),
            .groups = "drop") %>%
  arrange(Profil_CV, desc(mean_abundance))
# Top 5 genera by profiles
genus_by_profil %>%
  group_by(Profil_CV) %>%
  slice_max(mean_abundance, n = 5)
top5_by_profil_ranked <- genus_by_profil %>%
  group_by(Profil_CV) %>%
  slice_max(mean_abundance, n = 5) %>%
  mutate(rang = row_number()) %>%
  ungroup()
write.csv(top5_by_profil_ranked, 
          file = "top5_genres_by_profil_CV_ranked.csv", 
          row.names = FALSE)

# Stats on major genera between profiles
genres <- c("Elizabethkingia", "Asaia", "Enterobacter", "Pseudomonas")
results_profil <- data.frame()
for (g in genres) {
  test <- kruskal.test(Abundance ~ Profil_CV, 
                       data = genus_abundance_infecte %>% filter(Genus == g))
  results_profil <- rbind(results_profil, 
                          data.frame(Genus = g, 
                                     p_value = test$p.value,
                                     statistic = test$statistic))}
print(results_profil)
write.csv(results_profil, "stat-genus_profil.csv")
# Relative abundance plot by profiles facetted by area 
ps_rel <- transform_sample_counts(ps_genus, function(x) x/sum(x) * 100)
abundance_df <- psmelt(ps_rel)
abundance_df <- abundance_df %>%
  filter(!is.na(Profil_CV))
head(abundance_df)
unique(abundance_df$Profil_CV)
abundance_by_profil <- abundance_df %>%
  group_by(Genus, Profil_CV) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            sd_abundance = sd(Abundance, na.rm = TRUE),
            n = n(),
            .groups = 'drop') %>%
  arrange(desc(mean_abundance))

print(abundance_by_profil)

plot_df2 <- abundance_df %>%
  group_by(Genus, Profil_CV, Milieu) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE),
            .groups = 'drop') %>%
  filter(!is.na(Genus)) %>%
  arrange(desc(mean_abundance))
top_by_vc_milieu <- plot_df2 %>%
  group_by(Profil_CV, Milieu) %>%
  slice_max(mean_abundance, n = 5)
print(top_by_vc_milieu)
write.csv(top_by_vc_milieu, "topgen_vc-milieu.csv")
top_genera <- plot_df2 %>%
  group_by(Genus) %>%
  summarise(total_abundance = sum(mean_abundance), .groups = 'drop') %>%
  arrange(desc(total_abundance)) %>%
  slice(1:20) %>%
  pull(Genus)

plot_df_filtered <- plot_df2 %>%
  filter(Genus %in% top_genera) %>%
  mutate(Milieu = factor(Milieu, 
                         levels = c("Urbain","Rural" ),
                         labels = c("Urban", "Rural" )))

colors_palette <- c("#8B0000", "#DC143C", "#FF6347", "#FF7F50", "#FF8C00",
                    "#FFD700", "#FFFF00", "#90EE90", "#32CD32", "#00FF00",
                    "#20B2AA", "#00CED1", "#00BFFF", "#4169E1", "#0000CD",
                    "#6A0DAD", "#8B008B", "#FF1493", "#FFB6C1", "#A9A9A9")

p <- ggplot(plot_df_filtered, 
            aes(x = Profil_CV, y = mean_abundance, fill = Genus)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  facet_wrap(~Milieu, scales = "free_x", ncol = 2) +
  labs(
    title = "Relative abundance of genus by VC profil and environment",
    x = "VC profil",
    y = "Relative abundance mean (%)",
    fill = "Genus"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11, face = "bold"),
    panel.grid.major.x = element_blank(),
    strip.text = element_text(size = 11, face = "bold")
  ) +
  scale_fill_manual(values = colors_palette)

print(p)
ggsave("abondance_relative_profil_cv_barplot.png", p, width = 14, height = 8)

# Alpha div by profiles
alpha_diversity_infected <- alpha_div %>% filter(!is.na(Profil_CV))
profil_analysis <- run_analysis(alpha_diversity_infected, measures, "Profil_CV", "profil_cv")
kableExtra::kbl(profil_analysis$normality)
profil_analysis$result$plot
profil_analysis$result$table
# Beta-diversité by profiles
ps_genus_infecte_rel <- transform_sample_counts(ps_genus_infecte, function(x) x / sum(x))
bray_profil <- phyloseq::distance(ps_genus_infecte_rel, method = "bray")
metadata_infecte <- data.frame(sample_data(ps_genus_infecte_rel))
# a.PERMANOVA
adonis2(bray_profil ~ Profil_CV, data = metadata_infecte, permutations = 999)
# b.ANOSIM
anosim(bray_profil, metadata_infecte$Profil_CV, permutations = 999)
# c.Betadisper
bd_profil <- betadisper(bray_profil, metadata_infecte$Profil_CV)
permutest(bd_profil, permutations = 999)

# Stats on major genera for interaction profiles*area
genres <- c("Elizabethkingia", "Asaia", "Enterobacter", "Pseudomonas")
interaction_results <- data.frame()

for (g in genres) {
  genus_data <- genus_abundance_infecte %>% 
    filter(Genus == g)
  model_interaction <- lm(Abundance ~ Profil_CV * Milieu, data = genus_data)
  anova_result <- anova(model_interaction)
  p_profil <- anova_result$`Pr(>F)`[1]
  p_milieu <- anova_result$`Pr(>F)`[2]
  p_interaction <- anova_result$`Pr(>F)`[3]
  
  interaction_results <- rbind(interaction_results, 
                               data.frame(
                                 Genus = g,
                                 p_Profil = p_profil,
                                 p_Milieu = p_milieu,
                                 p_Interaction = p_interaction
                               ))
  
  print(paste("\n", g, ":"))
  print(anova_result)
}
print(interaction_results)
write.csv(interaction_results, 
          "interaction_profil_milieu.csv", 
          row.names = FALSE)
# Kruskal test on profiles by area
#a.rural
genus_rural <- genus_abundance_infecte %>% filter(Milieu == "Rural")
for (g in genres) {
  test <- kruskal.test(Abundance ~ Profil_CV, 
                       data = genus_rural %>% filter(Genus == g))
  print(paste(g, "en rural: χ² =", round(test$statistic, 2), 
              ", p =", round(test$p.value, 4)))
}
# Urban
genus_urbain <- genus_abundance_infecte %>% filter(Milieu == "Urbain")
for (g in genres) {
  test <- kruskal.test(Abundance ~ Profil_CV, 
                       data = genus_urbain %>% filter(Genus == g))
  print(paste(g, "en urbain: χ² =", round(test$statistic, 2), 
              ", p =", round(test$p.value, 4)))
}

# 5. Tests by profiles
profils <- c("I+D-", "ID-", "ID+")
for (profil in profils) {
  print(paste("\nPROFIL", profil, ":"))
  genus_profil <- genus_abundance_infecte %>% filter(Profil_CV == profil)
  for (g in genres) {
    genus_data <- genus_profil %>% filter(Genus == g)
    
    if(length(unique(genus_data$Milieu)) == 2 && nrow(genus_data) > 2) {
      test <- wilcox.test(Abundance ~ Milieu, data = genus_data)
      print(paste(g, ": p =", round(test$p.value, 4)))
    }
  }
}
# OTUs by profiles
profil <- unique(sample_data(ps_bact_infecte)$Profil_CV)

otus_by_profil <- list()
for(r in profil) {
  ps_profil <- subset_samples(ps_bact_infecte, Profil_CV == r)
  otus_by_profil[[r]] <- taxa_names(prune_taxa(taxa_sums(ps_profil) > 0, ps_profil))
}
profil_ID_plus        <- profil[grep("^ID\\+$",   profil)]
profil_ID_moins       <- profil[grep("^ID-$",     profil)]
profil_IplusDmoins    <- profil[grep("^I\\+D-$",  profil)]

# uniques OTUs  by profiles 
otus_unique_ID_plus <- setdiff(otus_by_profil[[profil_ID_plus]],
                               c(otus_by_profil[[profil_ID_moins]],
                                 otus_by_profil[[profil_IplusDmoins]]))

otus_unique_ID_moins <- setdiff(otus_by_profil[[profil_ID_moins]],
                                c(otus_by_profil[[profil_ID_plus]],
                                  otus_by_profil[[profil_IplusDmoins]]))

otus_unique_IplusDmoins <- setdiff(otus_by_profil[[profil_IplusDmoins]],
                                   c(otus_by_profil[[profil_ID_plus]],
                                     otus_by_profil[[profil_ID_moins]]))
otus_shared_all3 <- Reduce(intersect, otus_by_profil)

length(otus_unique_ID_plus)
length(otus_unique_ID_moins)
length(otus_unique_IplusDmoins)
length(otus_shared_all3)
length(otus_by_profil[[profil_ID_plus]])
length(otus_by_profil[[profil_IplusDmoins]])
length(otus_by_profil[[profil_ID_moins]])
length(intersect(otus_ID_plus, otus_I_plus_D_moins))
length(intersect(otus_ID_plus, otus_ID_moins))
length(intersect(otus_I_plus_D_moins, otus_ID_moins))

# Venn diagramm for profil
ps_ID_plus <- subset_samples(ps_bact, Profil_CV == "ID+")
ps_I_plus_D_moins <- subset_samples(ps_bact, Profil_CV == "I+D-")
ps_ID_moins <- subset_samples(ps_bact, Profil_CV == "ID-")

otus_ID_plus <- taxa_names(prune_taxa(taxa_sums(ps_ID_plus) > 0, ps_ID_plus))
otus_I_plus_D_moins <- taxa_names(prune_taxa(taxa_sums(ps_I_plus_D_moins) > 0, ps_I_plus_D_moins))
otus_ID_moins <- taxa_names(prune_taxa(taxa_sums(ps_ID_moins) > 0, ps_ID_moins))
pvenn2 <-venn.diagram(
  x = list(`ID+` = otus_ID_plus, 
           `I+D-` = otus_I_plus_D_moins, 
           `ID-` = otus_ID_moins),
  filename = NULL ,
  fill = c("#E41A1C", "#377EB8", "#4DAF4A"),
  alpha = 0.5
)
pvenn_gg2 <- as.ggplot(~{ grid.newpage(); grid.draw(pvenn2) }) + 
  theme_void() +
  ggtitle("Shared and unique OTUs across vector competence profiles") +
  theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5)) 
print(pvenn_gg2)
ggsave("venn_vc.jpeg", pvenn_gg2, width = 8, height = 6, dpi = 300)