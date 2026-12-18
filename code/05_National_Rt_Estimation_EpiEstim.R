################################################################################
# Script 05: National Time-Varying Reproduction Number (Rt) and Overall R0
#            Estimation using EpiEstim and R0 (Precedes Script 06 GARMA Forecast)
# Output Feeds: data/ARMA_Rt_up.csv (Cases column = monthly observed Rt)
# Manuscript Outputs: Section 3.9, Figure 5 (Observed Rt series)
################################################################################

library(EpiEstim)
library(R0)
library(ggplot2)
library(plotly)
library(dplyr)
library(scales)
library(tidyverse)
library(chron)
library(openxlsx)
library(incidence)

dir.create("outputs/05_rt_estimation", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. Load Monthly National Incidence Series
#    Uses "data/LSD month wise cases.xlsx" if provided; otherwise derives the
#    monthly transformed case series directly from "data/Book5_Final.csv".
# ------------------------------------------------------------------------------
xlsx_input <- "data/LSD month wise cases.xlsx"

if (file.exists(xlsx_input)) {
  da <- read.xlsx(xlsx_input)
  b  <- as.Date(paste0(da$Date, "-01"), format = "%m - %Y - %d")
  if (all(is.na(b))) b <- as.Date(paste0(da$Date, "-01"))
  I  <- da$Trans
} else {
  raw_df <- read.csv("data/Book5_Final.csv", stringsAsFactors = FALSE)
  raw_df$Date_dt <- as.Date(paste0(raw_df$Date, "-01"))
  monthly <- raw_df %>%
    group_by(Date_dt) %>%
    summarise(Attack = sum(Attack, na.rm = TRUE), .groups = "drop")
  full_seq <- data.frame(
    Date_dt = seq(as.Date("2019-12-01"), as.Date("2025-12-01"), by = "month")
  )
  da <- full_seq %>%
    left_join(monthly, by = "Date_dt") %>%
    mutate(
      Attack = replace_na(Attack, 0),
      Trans  = sqrt(Attack),
      Date   = format(Date_dt, "%m - %Y")
    )
  b <- da$Date_dt
  I <- da$Trans
}

# ------------------------------------------------------------------------------
# 2. Incidence Plot & Gamma Generation Time / Serial Interval Estimation
# ------------------------------------------------------------------------------
q_inc <- as.incidence(I, b, interval = 30)
plot(q_inc)

mean(I, na.rm = TRUE)
sd(I, na.rm = TRUE)

# Parametric gamma serial interval distribution
G <- generation.time("gamma", c(126.274, 199.2301))

t_start <- seq(2, length(I) - 1)
t_end   <- t_start + 1

res_si <- estimate_R(
  data.frame(I = I),
  method = "parametric_si",
  config = make_config(list(
    mean_si = G$mean,
    std_si  = G$sd,
    t_start = t_start,
    t_end   = t_end
  ))
)

plot(res_si, legend = FALSE)
p_SI <- plot(res_si, "SI")
str(res_si)
summary(res_si)

si_data <- data.frame(
  Time        = seq_along(res_si$si_distr),
  Probability = res_si$si_distr
)

p_si_gg <- ggplot(si_data, aes(x = Time, y = Probability)) +
  geom_line(linetype = 55) +
  labs(x = "Time", y = "Probability", title = "Explored SI Distribution of LSD")

ggsave(
  "outputs/05_rt_estimation/LSD_SI_Distribution.png",
  p_si_gg, width = 7, height = 4.5, dpi = 300
)

write.csv(
  si_data,
  "outputs/05_rt_estimation/LSD_Transform_Gamma_SI_Dis_upt.csv",
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 3. Overall Reproduction Number (R0 Package) & Monthly Rt Estimation (EpiEstim)
# ------------------------------------------------------------------------------
kar <- na.omit(I)

# Livestock population reference (20th Livestock Census: 303,347,193 cattle + buffalo)
pob <- 303347193

est <- estimate.R(
  kar,
  G,
  begin    = 1,
  end      = min(73, length(kar)),
  methods  = c("EG", "ML", "TD", "AR", "SB"),
  pop.size = pob,
  nsim     = 1000
)
print(est$estimates$AR$R)
print(est$estimates$EG$conf.int)

t_start <- seq(2, length(kar) - 1)
t_end   <- t_start + 1

res <- estimate_R(
  data.frame(I = kar),
  method = "parametric_si",
  config = make_config(list(
    si_distr = res_si$si_distr,
    mean_si  = G$mean,
    std_si   = G$sd,
    t_start  = t_start,
    t_end    = t_end
  ))
)

print(res$R)
write.csv(
  res_si$R,
  "outputs/05_rt_estimation/LSD_trans_Gamma_R_up.csv",
  row.names = FALSE
)

# ------------------------------------------------------------------------------
# 4. National Monthly Rt Trajectory Plot
#    Note: Mean(R) from LSD_trans_Gamma_R_up.csv is merged with monthly
#    environmental covariates to form data/ARMA_Rt_up.csv for Script 06.
# ------------------------------------------------------------------------------
dat1 <- data.frame(
  res$R[, c(3, 4, 6, 7, 8, 9, 10)],
  ID = seq_len(nrow(res$R))
)

q_rt <- ggplot(dat1, aes(ID, Mean.R.)) +
  geom_ribbon(
    aes(ymin = Quantile.0.05.R., ymax = Quantile.0.95.R.),
    fill  = "palevioletred",
    alpha = 0.7
  ) +
  geom_line(colour = "black", size = 0.9) +
  theme_bw(20) +
  geom_vline(xintercept = 30, linetype = "dashed") +
  geom_hline(yintercept = 1, linetype = "dashed") +
  labs(
    y     = "Rt",
    x     = "Number of months",
    title = "Rt of LSD for all over India"
  ) +
  theme(
    plot.title       = element_text(hjust = 0.5),
    text             = element_text(size = 14, color = "darkgreen", face = "bold"),
    panel.background = element_rect(fill = "gray87"),
    panel.grid.major = element_line(color = "white")
  )

ggsave(
  "outputs/05_rt_estimation/LSD_National_Rt_Plot.png",
  q_rt, width = 9, height = 5.5, dpi = 300
)
