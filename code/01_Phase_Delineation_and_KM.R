################################################################################
# Script 01: Phase-wise Epidemic Stratification, Demographic Coverage, and
#            Threshold-Based Kaplan-Meier Survival Analysis
# Manuscript Outputs: Table 1, Figure 1, Figure S1
################################################################################

library(dplyr)
library(survival)
library(survminer)
library(ggplot2)
library(openxlsx)

dir.create("outputs/01_epidemiology", recursive = TRUE, showWarnings = FALSE)

# 1. Load Master Dataset and Delineate Phases (10th Percentile = 65.5 cases)
raw_df <- read.csv("data/Book5_Final.csv", stringsAsFactors = FALSE)
raw_df$Date_dt <- as.Date(paste0(raw_df$Date, "-01"))

india_monthly <- raw_df %>%
  group_by(Date_dt, Date, Year, Month) %>%
  summarise(
    Outbreaks = sum(OB, na.rm = TRUE),
    Attacks   = sum(Attack, na.rm = TRUE),
    Deaths    = sum(Death, na.rm = TRUE),
    .groups   = "drop"
  ) %>%
  arrange(Date_dt)

threshold_10pct <- quantile(india_monthly$Attacks, probs = 0.10, na.rm = TRUE)

assign_phase <- function(dt) {
  dplyr::case_when(
    dt >= as.Date("2019-12-01") & dt <= as.Date("2021-02-01") ~ "Phase I",
    dt >= as.Date("2021-07-01") & dt <= as.Date("2021-11-01") ~ "Phase II",
    dt >= as.Date("2022-01-01") & dt <= as.Date("2025-03-01") ~ "Phase III",
    TRUE ~ "Inter-phase Lull"
  )
}

raw_df$Phase <- assign_phase(raw_df$Date_dt)
india_monthly$Phase <- assign_phase(india_monthly$Date_dt)

write.csv(raw_df %>% filter(Phase == "Phase I"),   "outputs/01_epidemiology/Phase_1.csv", row.names = FALSE)
write.csv(raw_df %>% filter(Phase == "Phase II"),  "outputs/01_epidemiology/Phase_2.csv", row.names = FALSE)
write.csv(raw_df %>% filter(Phase == "Phase III"), "outputs/01_epidemiology/Phase_3.csv", row.names = FALSE)

# 2. Phase-wise Demographic Coverage Summary (Table 1)
national_bovine_pop <- 284168680 # 20th Livestock Census (DAHD, Government of India)

phase_burden <- raw_df %>%
  filter(Phase %in% c("Phase I", "Phase II", "Phase III")) %>%
  group_by(Phase) %>%
  summarise(
    Outbreaks          = sum(OB, na.rm = TRUE),
    Cases              = sum(Attack, na.rm = TRUE),
    Deaths             = sum(Death, na.rm = TRUE),
    Districts_Affected = n_distinct(paste(State, District)),
    States_Affected    = n_distinct(State),
    .groups            = "drop"
  )

phase_pop <- raw_df %>%
  filter(Phase %in% c("Phase I", "Phase II", "Phase III")) %>%
  distinct(Phase, State, District, Pop) %>%
  group_by(Phase) %>%
  summarise(
    Bovine_Population_at_Risk = sum(Pop, na.rm = TRUE),
    Pct_National_Population   = round(100 * Bovine_Population_at_Risk / national_bovine_pop, 2),
    .groups                   = "drop"
  )

early_locs <- raw_df %>%
  filter(Phase %in% c("Phase I", "Phase II")) %>%
  distinct(State, District)

p3_new_locs <- raw_df %>%
  filter(Phase == "Phase III") %>%
  distinct(State, District, Pop) %>%
  anti_join(early_locs, by = c("State", "District"))

p3_new_row <- data.frame(
  Phase = "Phase III (newly reached districts only)",
  Outbreaks = NA,
  Cases = NA,
  Deaths = NA,
  Districts_Affected = nrow(p3_new_locs),
  States_Affected = NA,
  Bovine_Population_at_Risk = sum(p3_new_locs$Pop, na.rm = TRUE),
  Pct_National_Population = round(100 * sum(p3_new_locs$Pop, na.rm = TRUE) / national_bovine_pop, 2)
)

table1 <- left_join(phase_burden, phase_pop, by = "Phase") %>%
  bind_rows(p3_new_row)

write.csv(table1, "outputs/01_epidemiology/Table1_Demographic_Coverage.csv", row.names = FALSE)

# 3. Threshold-Based Kaplan-Meier Survival Analysis (Major Epidemic Months)
KM_phase <- function(file, phase_name) {
  data <- read.csv(file, stringsAsFactors = FALSE)
  data$Date <- as.Date(paste0(data$Date, "-01"))
  
  india <- data %>%
    group_by(Date) %>%
    summarise(
      Outbreaks = sum(OB, na.rm = TRUE),
      Attacks   = sum(Attack, na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    arrange(Date)
  
  india$Month <- seq_len(nrow(india))
  threshold <- quantile(india$Attacks, probs = 0.90, na.rm = TRUE)
  exceed <- india$Attacks > threshold
  
  # Incident onset rule: only first month of consecutive supra-threshold months is an event
  india$Major_Outbreak <- ifelse(exceed & !dplyr::lag(exceed, default = FALSE), 1, 0)
  
  ph_tag <- gsub(" ", "_", phase_name)
  write.xlsx(india, file.path("outputs/01_epidemiology", paste0(ph_tag, "_KM_Data.xlsx")), overwrite = TRUE)
  
  surv.obj <- Surv(india$Month, india$Major_Outbreak)
  km <- survfit(surv.obj ~ 1)
  print(summary(km))
  
  p1 <- ggsurvplot(
    km,
    data = india,
    risk.table = TRUE,
    conf.int = TRUE,
    censor = TRUE,
    ggtheme = theme_bw(),
    xlab = "Time (Months)",
    ylab = "Probability of Remaining Below Major Outbreak Threshold",
    title = paste("Kaplan-Meier Curve -", phase_name)
  )
  
  png(file.path("outputs/01_epidemiology", paste0(ph_tag, "_KM_Curve.png")),
      width = 7, height = 5.5, units = "in", res = 600)
  print(p1)
  dev.off()
  
  p2 <- ggplot(india, aes(Month, Attacks)) +
    geom_line(colour = "steelblue", linewidth = 1) +
    geom_point(aes(colour = factor(Major_Outbreak)), size = 3) +
    geom_hline(yintercept = threshold, colour = "red", linetype = 2, linewidth = 1) +
    theme_bw() +
    labs(
      title = paste("Major Epidemic Months -", phase_name),
      x = "Month",
      y = "Number of Attacks",
      colour = "Major Outbreak"
    )
  
  ggsave(file.path("outputs/01_epidemiology", paste0(ph_tag, "_Major_Months.png")),
         p2, width = 7, height = 4.5, dpi = 600)
  
  return(india)
}

phase1 <- KM_phase("outputs/01_epidemiology/Phase_1.csv", "Phase I")
phase2 <- KM_phase("outputs/01_epidemiology/Phase_2.csv", "Phase II")
phase3 <- KM_phase("outputs/01_epidemiology/Phase_3.csv", "Phase III")
