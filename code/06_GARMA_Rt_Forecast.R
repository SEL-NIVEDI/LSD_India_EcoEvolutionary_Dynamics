# ============================================================
# LUMPY SKIN DISEASE (LSD) ONLY
# Negative Binomial GARMA model with annual/semi-annual harmonics, AR(1), MA(1), and climatic covariates
# 90% forecast confidence band
# Compatible with older ggplot2 versions (uses size, not linewidth)
# ============================================================

suppressPackageStartupMessages({
  library(MASS)
  library(ggplot2)
  library(zoo)
  library(lubridate)
  library(dplyr)
  library(data.table)
})

# ------------------------------------------------------------
# 1. USER SETTINGS
# ------------------------------------------------------------
INPUT_FILE   <- "data/ARMA_Rt_up.csv"
OUTPUT_DIR   <- "outputs/06_garma_forecast"
FORECAST_END <- as.Date("2030-12-01")
TARGET_NAME  <- "Lumpy Skin Disease"

# Same seed = same heartbeat trajectory each run
SET_SEED <- 1234
set.seed(SET_SEED)

# Controls irregularity of future MA innovations.
# 1.00 = same SD as historical residuals.
# If too jagged: 0.70-0.90
# If too smooth: 1.10-1.30
SHOCK_SCALE <- 1.20

# 90% two-sided normal critical value
Z90 <- qnorm(0.95)  # 1.644854

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# 2. REQUIRED ENVIRONMENTAL VARIABLES
# ------------------------------------------------------------
ENV_VARS <- c(
  "NDVI", "AirT", "EVI", "RF", "PET",
  "SoilM", "SurP", "Wind", "PotEvp"
)

# ------------------------------------------------------------
# 3. READ DATA
# ------------------------------------------------------------
data <- fread(INPUT_FILE, data.table = FALSE)

required_cols <- c("Time", "Cases", ENV_VARS)
missing_cols <- setdiff(required_cols, names(data))

if (length(missing_cols) > 0) {
  stop(
    "Missing required columns in ", INPUT_FILE, ": ",
    paste(missing_cols, collapse = ", ")
  )
}

# ------------------------------------------------------------
# 4. PREPARE TIME + NUMERIC VARIABLES
# ------------------------------------------------------------
# Expected Time format: YYYY-MM
data$Time <- as.yearmon(data$Time, format = "%Y-%m")
data$Date <- as.Date(data$Time)
data$Month <- as.numeric(format(data$Date, "%m"))

data$Cases <- as.numeric(data$Cases)
for (v in ENV_VARS) data[[v]] <- as.numeric(data[[v]])

# AR(1)-type lag
data$Lag_Cases <- dplyr::lag(data$Cases, 1)

# ------------------------------------------------------------
# 5. FIRST NEGATIVE BINOMIAL MODEL
#    Annual + semi-annual harmonic terms
# ------------------------------------------------------------
model0 <- glm.nb(
  Cases ~
    sin(2 * pi * Month / 12) +
    cos(2 * pi * Month / 12) +
    sin(4 * pi * Month / 12) +
    cos(4 * pi * Month / 12) +
    Lag_Cases +
    NDVI + AirT + EVI + RF + PET +
    SoilM + SurP + Wind + PotEvp,
  data = data,
  na.action = na.exclude
)

# ------------------------------------------------------------
# 6. MA(1)-TYPE TERM FROM MODEL RESIDUALS
# ------------------------------------------------------------
data$residuals <- residuals(model0, type = "deviance")
data$MA1 <- dplyr::lag(data$residuals, 1)

# ------------------------------------------------------------
# 7. FINAL NEGATIVE BINOMIAL MODEL
# ------------------------------------------------------------
model <- glm.nb(
  Cases ~
    sin(2 * pi * Month / 12) +
    cos(2 * pi * Month / 12) +
    sin(4 * pi * Month / 12) +
    cos(4 * pi * Month / 12) +
    Lag_Cases +
    NDVI + AirT + EVI + RF + PET +
    SoilM + SurP + Wind + PotEvp +
    MA1,
  data = data,
  na.action = na.exclude
)

cat("\n================ LSD FINAL MODEL ================\n")
print(summary(model))
cat("\nAIC:", AIC(model), "\n")
cat("BIC:", BIC(model), "\n")
cat("Theta:", model$theta, "\n")

# Historical fitted values
data$Predicted <- predict(model, type = "response")

# ------------------------------------------------------------
# 8. FORECAST ENVIRONMENTAL VARIABLES
#    Annual + semi-annual harmonics
# ------------------------------------------------------------
fit_env_model <- function(var_name) {
  f <- as.formula(
    paste0(
      var_name,
      " ~ sin(2*pi*Month/12) + cos(2*pi*Month/12) + ",
      "sin(4*pi*Month/12) + cos(4*pi*Month/12)"
    )
  )
  lm(f, data = data, na.action = na.exclude)
}

env_models <- lapply(ENV_VARS, fit_env_model)
names(env_models) <- ENV_VARS

# ------------------------------------------------------------
# 9. CREATE FUTURE MONTHS
# ------------------------------------------------------------
last_date <- max(data$Date, na.rm = TRUE)
future_dates <- seq(
  last_date %m+% months(1),
  FORECAST_END,
  by = "month"
)

if (length(future_dates) == 0) {
  stop("FORECAST_END must be later than the last observed month.")
}

future_data <- data.frame(
  Date = future_dates,
  Month = as.numeric(format(future_dates, "%m"))
)

for (v in ENV_VARS) {
  future_data[[v]] <- as.numeric(
    predict(env_models[[v]], newdata = future_data)
  )
}

future_data$Lag_Cases <- NA_real_
future_data$MA1 <- NA_real_
future_data$Predicted <- NA_real_
future_data$se_link <- NA_real_
future_data$lower_CI <- NA_real_
future_data$upper_CI <- NA_real_
future_data$residual_shock <- NA_real_

# ------------------------------------------------------------
# 10. ITERATIVE STOCHASTIC GARMA FORECAST (THROUGH DECEMBER 2030)
#
# Previous forecast feeds Lag_Cases.
# Previous random innovation feeds MA1.
# A new residual innovation is generated every month.
# Incorporates stochastic MA(1) residual innovations scaled by SHOCK_SCALE.
# ------------------------------------------------------------
historical_resid <- data$residuals[is.finite(data$residuals)]

if (length(historical_resid) < 5) {
  stop("Too few usable historical residuals for the future MA innovation.")
}

resid_sd <- sd(historical_resid, na.rm = TRUE)
last_observed_rt <- tail(data$Cases[is.finite(data$Cases)], 1)
last_resid <- tail(historical_resid, 1)

for (i in seq_len(nrow(future_data))) {
  
  # AR(1): previous observed/forecast Rt
  if (i == 1) {
    future_data$Lag_Cases[i] <- last_observed_rt
  } else {
    future_data$Lag_Cases[i] <- future_data$Predicted[i - 1]
  }
  
  # MA(1): previous residual innovation
  if (i == 1) {
    future_data$MA1[i] <- last_resid
  } else {
    future_data$MA1[i] <- future_data$residual_shock[i - 1]
  }
  
  # Conditional forecast from final NB model
  pr <- predict(
    model,
    newdata = future_data[i, , drop = FALSE],
    type = "link",
    se.fit = TRUE
  )
  
  eta <- as.numeric(pr$fit)
  se  <- as.numeric(pr$se.fit)
  
  future_data$Predicted[i] <- exp(eta)
  future_data$se_link[i]   <- se
  
  # 90% confidence interval on log-link scale, transformed back
  future_data$lower_CI[i] <- exp(eta - Z90 * se)
  future_data$upper_CI[i] <- exp(eta + Z90 * se)
  
  # New innovation for NEXT month's MA1 term
  future_data$residual_shock[i] <- rnorm(
    1,
    mean = 0,
    sd = resid_sd * SHOCK_SCALE
  )
}

future_data$lower_CI <- pmax(0, future_data$lower_CI)

# ------------------------------------------------------------
# 11. SAVE NUMERIC RESULTS
# ------------------------------------------------------------
fwrite(
  data.frame(
    Date = data$Date,
    Observed_Rt = data$Cases,
    Predicted_Rt = data$Predicted,
    Residual = data$residuals
  ),
  file.path(OUTPUT_DIR, "LSD_observed_and_fitted.csv")
)

fwrite(
  future_data,
  file.path(OUTPUT_DIR, "LSD_heartbeat_forecast_to_2030.csv")
)

fwrite(
  data.frame(
    Model = "NB + annual/semiannual harmonics + environmental covariates + AR1 + MA1",
    AIC = AIC(model),
    BIC = BIC(model),
    Theta = model$theta,
    Forecast_CI = "90%",
    Shock_scale = SHOCK_SCALE,
    Seed = SET_SEED
  ),
  file.path(OUTPUT_DIR, "LSD_model_summary.csv")
)

# ------------------------------------------------------------
# 12. HELPER: COUNT Rt>1 WAVES
# ------------------------------------------------------------
count_waves <- function(x) {
  above <- x > 1
  above[is.na(above)] <- FALSE
  if (length(above) == 0) return(0L)
  sum(rle(above)$values == TRUE)
}

# ------------------------------------------------------------
# 13. PLOT DATA
# ------------------------------------------------------------
obs_df <- data.frame(
  Date = data$Date,
  Mean_Rt = data$Cases,
  Fitted = data$Predicted,
  Phase = "Observed"
)

fc_df <- data.frame(
  Date = future_data$Date,
  Mean_Rt = future_data$Predicted,
  Lower = future_data$lower_CI,
  Upper = future_data$upper_CI,
  Phase = "Forecast"
)

combined <- bind_rows(
  obs_df %>% dplyr::select(Date, Mean_Rt, Phase),
  fc_df  %>% dplyr::select(Date, Mean_Rt, Phase)
) %>% arrange(Date)

# ------------------------------------------------------------
# 14. EPIDEMIC / DECLINING BACKGROUND ZONES
# ------------------------------------------------------------
combined$Above1 <- combined$Mean_Rt > 1
combined$Above1[is.na(combined$Above1)] <- FALSE

shade_df <- combined %>%
  mutate(
    grp = cumsum(c(TRUE, diff(Above1) != 0))
  ) %>%
  group_by(grp, Above1) %>%
  summarise(
    xmin = min(Date),
    xmax = max(Date),
    .groups = "drop"
  )

# ------------------------------------------------------------
# 15. PEAKS + WAVE COUNTS
# ------------------------------------------------------------
peak_obs <- obs_df[which.max(obs_df$Mean_Rt), , drop = FALSE]
peak_fc  <- fc_df[which.max(fc_df$Mean_Rt), , drop = FALSE]

waves_obs <- count_waves(obs_df$Mean_Rt)
waves_fc  <- count_waves(fc_df$Mean_Rt)

obs_boundary <- max(obs_df$Date)

y_candidates <- c(
  obs_df$Mean_Rt,
  obs_df$Fitted,
  fc_df$Mean_Rt,
  fc_df$Upper
)
y_candidates <- y_candidates[is.finite(y_candidates)]
y_max <- max(y_candidates, na.rm = TRUE) * 1.15

# ------------------------------------------------------------
# 16. TIME-VARYING Rt TRAJECTORY & FORECAST PLOT (FIGURE 5)
#    size= used for compatibility with older ggplot2
# ------------------------------------------------------------
last_actual <- obs_df %>%
  dplyr::filter(!is.na(Mean_Rt)) %>%
  dplyr::slice_tail(n = 1) %>%
  dplyr::select(Date, Mean_Rt)

# Add last observed point as starting point of forecast line
fc_line_df <- bind_rows(
  last_actual,
  fc_df %>% dplyr::select(Date, Mean_Rt)
)

p <- ggplot() +
  
  # Epidemic / declining background zones
  geom_rect(
    data = shade_df,
    aes(
      xmin = xmin,
      xmax = xmax,
      ymin = -Inf,
      ymax = Inf,
      fill = ifelse(
        Above1,
        "Rt > 1 (epidemic)",
        "Rt < 1 (declining)"
      )
    ),
    alpha = 0.10
  ) +
  
  scale_fill_manual(
    values = c(
      "Rt > 1 (epidemic)" = "red",
      "Rt < 1 (declining)" = "green"
    ),
    name = "Phase zone"
  ) +
  
  # 90% forecast confidence ribbon
  geom_ribbon(
    data = fc_df,
    aes(
      x = Date,
      ymin = Lower,
      ymax = Upper
    ),
    fill = "#FFCC99",
    alpha = 0.55
  ) +
  
  # Observed Rt
  geom_line(
    data = obs_df,
    aes(
      x = Date,
      y = Mean_Rt,
      color = "Observed Rt"
    ),
    size = 0.95
  ) +
  
  # Historical model fit
  geom_line(
    data = obs_df,
    aes(
      x = Date,
      y = Fitted,
      color = "Model fit"
    ),
    size = 0.75,
    linetype = "dashed"
  ) +
  
  # Iterative GARMA forecast
  geom_line(
    data = fc_line_df,
    aes(
      x = Date,
      y = Mean_Rt,
      color = "Forecast"
    ),
    size = 1.00
  ) +
  
  # Rt = 1 epidemic threshold
  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    color = "black",
    size = 0.8
  ) +
  
  # Rt = 0 baseline
  geom_hline(
    yintercept = 0,
    color = "black",
    size = 0.8
  ) +
  
  # Observed / forecast boundary
  geom_vline(
    xintercept = as.numeric(obs_boundary),
    linetype = "dotted",
    color = "darkblue",
    size = 0.9
  ) +
  
  annotate(
    "text",
    x = obs_boundary,
    y = y_max * 0.95,
    label = format(obs_boundary, "%b %Y"),
    hjust = -0.10,
    size = 4,
    fontface = "bold",
    color = "darkblue"
  ) +
  
  # Observed peak
  geom_point(
    data = peak_obs,
    aes(x = Date, y = Mean_Rt),
    color = "blue",
    size = 4,
    shape = 18
  ) +
  
  annotate(
    "text",
    x = peak_obs$Date,
    y = peak_obs$Mean_Rt,
    label = sprintf(
      "Obs peak: %.2f (%s)",
      peak_obs$Mean_Rt,
      format(peak_obs$Date, "%b %Y")
    ),
    vjust = -1,
    size = 3.5,
    fontface = "bold",
    color = "blue"
  ) +
  
  # Forecast peak
  geom_point(
    data = peak_fc,
    aes(x = Date, y = Mean_Rt),
    color = "red",
    size = 4,
    shape = 18
  ) +
  
  annotate(
    "text",
    x = peak_fc$Date,
    y = peak_fc$Mean_Rt,
    label = sprintf(
      "Forecast peak: %.2f (%s)",
      peak_fc$Mean_Rt,
      format(peak_fc$Date, "%b %Y")
    ),
    vjust = -1,
    size = 3.5,
    fontface = "bold",
    color = "red"
  ) +
  
  scale_color_manual(
    values = c(
      "Observed Rt" = "steelblue",
      "Model fit"   = "purple",
      "Forecast"    = "#E34A33"
    ),
    name = "Series"
  ) +
  
  scale_x_date(
    date_breaks = "2 years",
    date_labels = "%Y",
    expand = expansion(mult = c(0.01, 0.03))
  ) +
  
  coord_cartesian(
    ylim = c(0, y_max),
    clip = "off"
  ) +
  
  labs(
    title = paste0(
      "Rt Dynamics & Forecast — ",
      TARGET_NAME
    ),
    
    subtitle = sprintf(
      paste0(
        "Environmental NB forecast | AIC = %.2f | ",
        "Observed waves (Rt>1): %d | Forecast waves (Rt>1): %d"
      ),
      AIC(model),
      waves_obs,
      waves_fc
    ),
    
    caption = paste0(
      "Forecast model: annual + semi-annual harmonics + AR1 + MA1 + ",
      "NDVI + AirT + EVI + RF + PET + SoilM + SurP + Wind + PotEvp. ",
      "Shaded forecast band = 90% confidence interval."
    ),
    
    x = "Time",
    y = "Rt (Effective Reproduction Number)"
  ) +
  
  theme_minimal(base_size = 14) +
  
  theme(
    plot.title = element_text(
      face = "bold",
      size = 17,
      hjust = 0.5,
      color = "black"
    ),
    
    plot.subtitle = element_text(
      size = 11.5,
      hjust = 0.5,
      color = "gray20"
    ),
    
    plot.caption = element_text(
      size = 9,
      color = "gray40",
      hjust = 0
    ),
    
    axis.title = element_text(
      face = "bold",
      color = "black",
      size = 14
    ),
    
    axis.text = element_text(
      face = "bold",
      color = "black",
      size = 11
    ),
    
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "bold"),
    
    panel.grid.minor = element_blank(),
    
    panel.grid.major = element_line(
      size = 0.35,
      color = "grey85"
    ),
    
    plot.margin = margin(15, 30, 15, 15)
  )

print(p)

# ------------------------------------------------------------
# 17. SAVE HIGH-RESOLUTION FIGURES
# ------------------------------------------------------------
ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "LSD_heartbeat_dashboard.png"
  ),
  plot = p,
  width = 16,
  height = 9,
  dpi = 600,
  bg = "white"
)

ggsave(
  filename = file.path(
    OUTPUT_DIR,
    "LSD_heartbeat_dashboard.tiff"
  ),
  plot = p,
  width = 16,
  height = 9,
  dpi = 1200,
  compression = "lzw",
  bg = "white"
)

cat("\n================================================\n")
cat("LSD heartbeat forecast completed successfully.\n")
cat("Output folder:", normalizePath(OUTPUT_DIR), "\n")
cat("90% confidence interval used.\n")
cat("SHOCK_SCALE =", SHOCK_SCALE, "\n")
cat("SET_SEED =", SET_SEED, "\n")
cat("================================================\n")
