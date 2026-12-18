################################################################################
# Script 04: Phase-wise Machine Learning Climatic Suitability Modelling
#            (11 Algorithms + RF/CT/SVM Ensemble) and District R0 Estimation
# Manuscript Outputs: Figure 4, Tables S7-S10
################################################################################

library(dplyr)
library(tidyr)
library(data.table)
library(sf)
library(terra)
library(geosphere)
library(mgcv)
library(gbm)
library(randomForest)
library(mda)
library(earth)
library(nnet)
library(rpart)
library(caret)
library(kernlab)
library(e1071)
library(ada)
library(pROC)
library(psych)
library(Metrics)
library(ModelMetrics)
library(R0)

set.seed(123)
dir.create("outputs/04_ml_suitability_r0", recursive = TRUE, showWarnings = FALSE)

raw_df <- read.csv("data/Book5_Final.csv", stringsAsFactors = FALSE)
raw_df$Date_dt <- as.Date(paste0(raw_df$Date, "-01"))
raw_df$Phase <- dplyr::case_when(
  raw_df$Date_dt >= as.Date("2019-12-01") & raw_df$Date_dt <= as.Date("2021-02-01") ~ "Phase I",
  raw_df$Date_dt >= as.Date("2021-07-01") & raw_df$Date_dt <= as.Date("2021-11-01") ~ "Phase II",
  raw_df$Date_dt >= as.Date("2022-01-01") & raw_df$Date_dt <= as.Date("2025-03-01") ~ "Phase III",
  TRUE ~ "Inter-phase Lull"
)

india_shp <- sf::st_read("data/2011_Dist/2011_Dist.shp", quiet = TRUE)

phase_sig_predictors <- list(
  "Phase I"   = c("EVI", "Air_Temperature", "Potential_evaporation_rate",
                  "Rain_precipitation_rate", "Soil_moisture", "Specific_humidity",
                  "Surface_Pressure", "Wind_speed"),
  "Phase II"  = c("LST", "Potential_evaporation_rate", "Wind_speed"),
  "Phase III" = c("EVI", "NDVI", "PET", "Air_Temperature", "Potential_evaporation_rate",
                  "Rain_precipitation_rate", "Soil_moisture", "Surface_Pressure", "Wind_speed")
)

compute_eval_metrics <- function(obs, prob_pred) {
  prob_pred <- pmin(pmax(as.numeric(prob_pred), 1e-6), 1 - 1e-6)
  roc_obj <- pROC::roc(obs, prob_pred, quiet = TRUE)
  auc_val <- as.numeric(roc_obj$auc)
  
  best_coords <- pROC::coords(roc_obj, "best", ret = "threshold", best.method = "youden")
  th <- best_coords$threshold[1]
  bin_pred <- ifelse(prob_pred >= th, 1, 0)
  
  tp <- sum(obs == 1 & bin_pred == 1)
  tn <- sum(obs == 0 & bin_pred == 0)
  fp <- sum(obs == 0 & bin_pred == 1)
  fn <- sum(obs == 1 & bin_pred == 0)
  tot <- tp + tn + fp + fn
  
  acc  <- (tp + tn) / tot
  err  <- (fp + fn) / tot
  sens <- ifelse((tp + fn) > 0, tp / (tp + fn), 0)
  spec <- ifelse((tn + fp) > 0, tn / (tn + fp), 0)
  tss  <- sens + spec - 1
  prec <- ifelse((tp + fp) > 0, tp / (tp + fp), 0)
  f1   <- ifelse((prec + sens) > 0, 2 * prec * sens / (prec + sens), 0)
  pe   <- ((tp + fp) * (tp + fn) + (tn + fp) * (tn + fn)) / (tot^2)
  kap  <- ifelse((1 - pe) > 0, (acc - pe) / (1 - pe), 0)
  ll   <- ModelMetrics::logLoss(obs, prob_pred)
  
  data.frame(
    Accuracy   = round(acc, 2),
    AUC        = round(auc_val, 2),
    ERROR_RATE = round(err, 2),
    F1_SCORE   = round(f1, 2),
    KAPPA      = round(kap, 2),
    LOGLOSS    = round(ll, 2),
    ROC        = round(auc_val, 2),
    TSS        = round(tss, 2)
  )
}

phases <- c("Phase I", "Phase II", "Phase III")
r0_all_phases <- list()

for (ph in phases) {
  ph_tag <- gsub(" ", "_", ph)
  sub_df <- raw_df %>% filter(Phase == ph)
  
  # 1. District-level Basic Reproduction Number (R0: AR, EG, ML) (Table S10)
  loc_id <- unique(sub_df[, c("State", "District")])
  for (i in seq_len(nrow(loc_id))) {
    df.0 <- sub_df %>% filter(State == loc_id$State[i], District == loc_id$District[i])
    df.1 <- df.0 %>%
      group_by(Year, Month) %>%
      summarise(Cases = sum(Attack, na.rm = TRUE), .groups = "drop") %>%
      arrange(Year, Month)
    
    if (nrow(df.1) >= 2 && sum(df.1$Cases, na.rm = TRUE) > 0) {
      inc <- df.1$Cases
      inc_std <- if (sd(inc) > 0) abs(inc - mean(inc)) / sd(inc) else inc
      mGT <- R0::generation.time("gamma", c(max(mean(inc_std), 0.1), max(sd(inc_std), 0.1)))
      
      r0_candidates <- c()
      eg_R0 <- try(R0::estimate.R(inc_std, mGT, begin = 1, end = length(inc_std),
                                  range = c(0.01, max(inc_std) + 1), methods = "EG"), silent = TRUE)
      if (!inherits(eg_R0, "try-error")) r0_candidates <- c(r0_candidates, eg_R0$estimates$EG$R)
      
      ML_R0 <- try(R0::estimate.R(inc_std, mGT, begin = 1, end = length(inc_std),
                                  range = c(0.01, max(inc_std) + 1), methods = "ML"), silent = TRUE)
      if (!inherits(ML_R0, "try-error")) r0_candidates <- c(r0_candidates, ML_R0$estimates$ML$R)
      
      AR_R0 <- try(R0::estimate.R(inc_std, mGT, begin = 1, end = length(inc_std),
                                  range = c(0.01, max(inc_std) + 1), methods = "AR"), silent = TRUE)
      if (!inherits(AR_R0, "try-error")) r0_candidates <- c(r0_candidates, AR_R0$R)
      
      r0_candidates <- r0_candidates[is.finite(r0_candidates) & r0_candidates > 0]
      if (length(r0_candidates) > 0) {
        r0_all_phases[[length(r0_all_phases) + 1]] <- data.frame(
          Phase     = ph,
          State     = loc_id$State[i],
          District  = loc_id$District[i],
          Longitude = df.0$long[1],
          Latitude  = df.0$lat[1],
          R0        = round(max(r0_candidates), 2)
        )
      }
    }
  }
  
  # 2. 11-Model ML Climatic Suitability & Ensemble (RF + CT + SVM) (Tables S7-S9, Fig 4)
  # Checks outputs/03_spatial_lda/ first (generated from data/da/), then data/
  pars_file <- file.path("outputs/03_spatial_lda", paste0("India_", ph_tag, "_pars.csv"))
  if (!file.exists(pars_file)) {
    pars_file <- file.path("data", paste0("India_", ph_tag, "_pars.csv"))
  }
  
  if (file.exists(pars_file)) {
    env_df <- fread(pars_file, header = TRUE, check.names = FALSE, data.table = FALSE)
    names(env_df) <- gsub(" ", "_", names(env_df))
    if ("Rain_precipitation_rate" %in% names(env_df)) {
      env_df$Rain_precipitation_rate <- env_df$Rain_precipitation_rate * 86400
    }
    
    join_col <- if ("DISTRICT" %in% names(env_df)) "DISTRICT" else "District"
    shp_env <- india_shp %>% left_join(env_df, by = setNames(join_col, "DISTRICT"))
    r_template <- terra::rast(terra::ext(terra::vect(shp_env)), resolution = 0.01745,
                              crs = terra::crs(terra::vect(shp_env)))
    
    sig_vars <- intersect(phase_sig_predictors[[ph]], names(shp_env))
    rast_list <- lapply(sig_vars, function(v) {
      terra::rasterize(terra::vect(shp_env), r_template, field = v)
    })
    myExpl <- terra::rast(rast_list)
    names(myExpl) <- sig_vars
    
    pres_xy <- sub_df %>% dplyr::select(long, lat) %>% distinct() %>% na.omit()
    
    min_dist_km <- 50
    max_dist_km <- 70
    target_abs  <- nrow(pres_xy) * 2
    sel_abs <- data.frame(long = numeric(0), lat = numeric(0))
    
    while (nrow(sel_abs) < target_abs) {
      rx <- runif(1, min(pres_xy$long) - max_dist_km / 111.32, max(pres_xy$long) + max_dist_km / 111.32)
      ry <- runif(1, min(pres_xy$lat)  - max_dist_km / 111.32, max(pres_xy$lat)  + max_dist_km / 111.32)
      d_km <- min(geosphere::distVincentySphere(c(rx, ry), pres_xy)) / 1000
      if (d_km >= min_dist_km && d_km <= max_dist_km) {
        sel_abs <- rbind(sel_abs, data.frame(long = rx, lat = ry))
      }
    }
    
    abs_bal <- sel_abs[sample(nrow(sel_abs), size = nrow(pres_xy), replace = FALSE), ]
    pres_vals <- terra::extract(myExpl, pres_xy)[, sig_vars, drop = FALSE]
    abs_vals  <- terra::extract(myExpl, abs_bal)[, sig_vars, drop = FALSE]
    
    pre_abs <- bind_rows(
      cbind(pres_xy, pb = 1, pres_vals),
      cbind(abs_bal, pb = 0, abs_vals)
    ) %>% na.omit()
    
    fml_num <- as.formula(paste("pb ~", paste(sig_vars, collapse = " + ")))
    fml_fac <- as.formula(paste("factor(pb) ~", paste(sig_vars, collapse = " + ")))
    
    m_glm  <- glm(fml_num, family = binomial, data = pre_abs)
    m_gam  <- mgcv::gam(as.formula(paste("pb ~", paste0("s(", sig_vars, ", k=4)", collapse = "+"))),
                        family = binomial, data = pre_abs)
    m_rf   <- randomForest::randomForest(fml_fac, data = pre_abs, ntree = 500, importance = TRUE)
    m_gbm  <- gbm::gbm(fml_num, data = pre_abs, distribution = "bernoulli",
                       n.trees = 300, interaction.depth = 3, shrinkage = 0.01, verbose = FALSE)
    m_nnet <- nnet::nnet(fml_num, data = pre_abs, size = 30, linout = FALSE, maxit = 700, trace = FALSE)
    m_mars <- earth::earth(fml_num, glm = list(family = binomial), data = pre_abs)
    m_fda  <- mda::fda(fml_fac, data = pre_abs)
    m_ct   <- rpart::rpart(fml_fac, data = pre_abs)
    m_svm  <- kernlab::ksvm(fml_fac, data = pre_abs, prob.model = TRUE)
    m_nb   <- e1071::naiveBayes(fml_fac, data = pre_abs)
    m_ada  <- ada::ada(fml_fac, data = pre_abs)
    
    preds_list <- list(
      GLM  = predict(m_glm,  newdata = pre_abs, type = "response"),
      GAM  = predict(m_gam,  newdata = pre_abs, type = "response"),
      RF   = predict(m_rf,   newdata = pre_abs, type = "prob")[, "1"],
      GBM  = predict(m_gbm,  newdata = pre_abs, n.trees = 300, type = "response"),
      NNET = as.numeric(predict(m_nnet, newdata = pre_abs, type = "raw")),
      MARS = as.numeric(predict(m_mars, newdata = pre_abs, type = "response")),
      FDA  = predict(m_fda,  newdata = pre_abs, type = "posterior")[, "1"],
      CT   = predict(m_ct,   newdata = pre_abs, type = "prob")[, "1"],
      SVM  = kernlab::predict(m_svm, newdata = pre_abs, type = "prob")[, "1"],
      NB   = predict(m_nb,   newdata = pre_abs, type = "raw")[, "1"],
      ADA  = predict(m_ada,  newdata = pre_abs, type = "probs")[, 2]
    )
    
    metrics_tbl <- bind_rows(lapply(names(preds_list), function(mn) {
      cbind(Phase = ph, Model = mn, compute_eval_metrics(pre_abs$pb, preds_list[[mn]]))
    }))
    write.csv(metrics_tbl, file.path("outputs/04_ml_suitability_r0", paste0("TableS_Metrics_", ph_tag, ".csv")),
              row.names = FALSE)
    
    r_rf  <- terra::predict(myExpl, m_rf,  type = "prob", index = 2, na.rm = TRUE)
    r_ct  <- terra::predict(myExpl, m_ct,  type = "prob", index = 2, na.rm = TRUE)
    r_svm <- terra::predict(myExpl, m_svm, type = "prob", index = 2, na.rm = TRUE)
    r_ens <- mean(c(r_rf, r_ct, r_svm), na.rm = TRUE)
    
    terra::writeRaster(r_ens, file.path("outputs/04_ml_suitability_r0", paste0("Ensemble_Suitability_", ph_tag, ".tif")),
                       overwrite = TRUE)
  }
}

if (length(r0_all_phases) > 0) {
  write.csv(bind_rows(r0_all_phases), "outputs/04_ml_suitability_r0/TableS10_Phasewise_R0.csv", row.names = FALSE)
}
