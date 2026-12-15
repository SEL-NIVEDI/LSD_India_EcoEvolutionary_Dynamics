################################################################################
# Script 03: Phase-wise Climatic Parameter Aggregation (data/da/),
#            Spatial Autocorrelation (Global & Local Moran's I), SaTScan
#            Cluster Linkage, and Linear Discriminant Analysis (LDA)
# Manuscript Outputs: Figure 2, Table S4, Table S6, Figure S3
################################################################################

library(dplyr)
library(tidyr)
library(data.table)
library(foreign)
library(sf)
library(spdep)
library(geosphere)
library(MASS)
library(openxlsx)

dir.create("outputs/03_spatial_lda", recursive = TRUE, showWarnings = FALSE)

raw_df <- read.csv("data/Book5_Final.csv", stringsAsFactors = FALSE)
raw_df$Date_dt <- as.Date(paste0(raw_df$Date, "-01"))
raw_df$Phase <- dplyr::case_when(
  raw_df$Date_dt >= as.Date("2019-12-01") & raw_df$Date_dt <= as.Date("2021-02-01") ~ "Phase I",
  raw_df$Date_dt >= as.Date("2021-07-01") & raw_df$Date_dt <= as.Date("2021-11-01") ~ "Phase II",
  raw_df$Date_dt >= as.Date("2022-01-01") & raw_df$Date_dt <= as.Date("2025-03-01") ~ "Phase III",
  TRUE ~ "Inter-phase Lull"
)

india_shp <- sf::st_read("data/2011_Dist/2011_Dist.shp", quiet = TRUE)

pars <- sort(c(
  "Air Temperature", "EVI", "LAI", "LST", "NDVI", "PET",
  "Potential evaporation rate", "Rain precipitation rate",
  "Soil moisture", "Specific humidity", "Surface Pressure", "Wind speed"
))

# Phase-specific year patterns for aggregating monthly gridded layers in data/da/
phase_year_patterns <- list(
  "Phase I"   = "^(2019|2020|2021)",
  "Phase II"  = "^2021",
  "Phase III" = "^(2022|2023|2024|2025)"
)

phases <- c("Phase I", "Phase II", "Phase III")
moran_results <- list()
lda_results   <- list()

for (ph in phases) {
  ph_tag <- gsub(" ", "_", ph)
  sub_df <- raw_df %>% filter(Phase == ph)
  
  # ----------------------------------------------------------------------------
  # A. Phase-wise Gridded Environmental Aggregation from data/da/ (1.Month_avg.R)
  # ----------------------------------------------------------------------------
  da_files <- sort(list.files(path = "data/da", pattern = "\\.csv$", full.names = TRUE, recursive = FALSE))
  if (length(da_files) == length(pars)) {
    base_coords <- fread(da_files[1], header = TRUE, check.names = FALSE, data.table = FALSE)[, 1:7]
    avg_df <- base_coords
    yr_pat <- phase_year_patterns[[ph]]
    
    # Optional DatesMonth.csv lookup if present
    dates_file <- "data/DatesMonth.csv"
    dates_df <- if (file.exists(dates_file)) read.csv(dates_file, header = TRUE, check.names = FALSE) else NULL
    
    for (j in seq_along(da_files)) {
      p_mat <- fread(da_files[j], header = TRUE, check.names = FALSE, data.table = FALSE)
      col_names <- colnames(p_mat)
      mnp <- base_coords
      
      for (m_idx in 1:12) {
        m_str <- sprintf("%02d", m_idx)
        if (!is.null(dates_df) && ncol(dates_df) >= m_idx) {
          vp <- paste(na.omit(dates_df[, m_idx]), collapse = "|")
          col_ind <- grep(vp, col_names)
          col_ind <- col_ind[grep(yr_pat, col_names[col_ind])]
        } else {
          col_ind <- grep(paste0(yr_pat, "[-_]", m_str, "$"), col_names)
        }
        
        if (length(col_ind) == 1) {
          temp_vec <- p_mat[, col_ind]
        } else if (length(col_ind) > 1) {
          temp_vec <- rowMeans(p_mat[, col_ind, drop = FALSE], na.rm = TRUE)
        } else {
          temp_vec <- rep(NA_real_, nrow(p_mat))
        }
        mnp <- cbind(mnp, temp_vec)
      }
      colnames(mnp) <- c(col_names[1:7], as.character(1:12))
      avg_df[[pars[j]]] <- rowMeans(mnp[, 8:19, drop = FALSE], na.rm = TRUE)
    }
    
    fwrite(
      avg_df,
      file = file.path("outputs/03_spatial_lda", paste0("India_", ph_tag, "_pars.csv")),
      col.names = TRUE, sep = ",", row.names = FALSE
    )
  }
  
  # ----------------------------------------------------------------------------
  # B. Global & Local Moran's I (Inverse Distance Weighting) (Table S4)
  # ----------------------------------------------------------------------------
  dist_inc <- sub_df %>%
    group_by(State, District) %>%
    summarise(
      Outbreaks = sum(OB, na.rm = TRUE),
      Cases     = sum(Attack, na.rm = TRUE),
      Deaths    = sum(Death, na.rm = TRUE),
      .groups   = "drop"
    )
  
  shp_ph <- india_shp %>%
    left_join(dist_inc, by = c("ST_NM" = "State", "DISTRICT" = "District")) %>%
    mutate(Cases = replace_na(Cases, 0))
  
  coords <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(shp_ph)))
  nb_all <- spdep::dnearneigh(coords, d1 = 0, d2 = Inf)
  dists  <- spdep::nbdists(nb_all, coords)
  idw_w  <- lapply(dists, function(x) 1 / pmax(x, 1e-4))
  lw_idw <- spdep::nb2listw(nb_all, glist = idw_w, style = "W", zero.policy = TRUE)
  
  gm <- spdep::moran.test(shp_ph$Cases, lw_idw, zero.policy = TRUE)
  lm <- spdep::localmoran(shp_ph$Cases, lw_idw, zero.policy = TRUE)
  
  z_val <- as.numeric(scale(shp_ph$Cases))
  lag_z <- spdep::lag.listw(lw_idw, z_val, zero.policy = TRUE)
  p_loc <- lm[, 5]
  
  shp_ph$LISA_Cluster <- dplyr::case_when(
    p_loc <= 0.05 & z_val > 0 & lag_z > 0 ~ "HH",
    p_loc <= 0.05 & z_val > 0 & lag_z < 0 ~ "HL",
    p_loc <= 0.05 & z_val < 0 & lag_z > 0 ~ "LH",
    p_loc <= 0.05 & z_val < 0 & lag_z < 0 ~ "LL",
    TRUE ~ "Not Significant"
  )
  
  moran_results[[ph]] <- data.frame(
    Phase    = ph,
    Morans_I = round(as.numeric(gm$estimate["Moran I statistic"]), 3),
    z_score  = round(as.numeric(gm$statistic), 2),
    p_value  = signif(gm$p.value, 3),
    HH       = sum(shp_ph$LISA_Cluster == "HH"),
    HL       = sum(shp_ph$LISA_Cluster == "HL"),
    LH       = sum(shp_ph$LISA_Cluster == "LH"),
    LL       = sum(shp_ph$LISA_Cluster == "LL")
  )
  
  write.csv(
    sf::st_drop_geometry(shp_ph)[, c("ST_NM", "DISTRICT", "Cases", "LISA_Cluster")],
    file.path("outputs/03_spatial_lda", paste0(ph_tag, "_LISA_Clusters.csv")),
    row.names = FALSE
  )
  
  # ----------------------------------------------------------------------------
  # C. SaTScan Cluster Linkage & Linear Discriminant Analysis (Table S6)
  # ----------------------------------------------------------------------------
  col_dbf <- file.path("data/satscan", paste0(ph_tag, ".col.dbf"))
  gis_dbf <- file.path("data/satscan", paste0(ph_tag, ".gis.dbf"))
  
  if (file.exists(col_dbf) && file.exists(gis_dbf) && length(da_files) == length(pars)) {
    df_col <- foreign::read.dbf(col_dbf)
    df_sig <- df_col[df_col$P_VALUE <= 0.05, "CLUSTER"]
    
    df_gis <- foreign::read.dbf(gis_dbf)
    df_gis_sig <- df_gis[df_gis$CLUSTER %in% df_sig, ]
    df_gis_sig$LOC_ID <- as.numeric(df_gis_sig$LOC_ID)
    
    d <- sub_df
    d$classify <- 1
    colnames(d)[1] <- "LOC_ID"
    d1 <- dplyr::left_join(d, df_gis_sig, by = "LOC_ID")
    d1[is.na(d1$CLUSTER), "classify"] <- 0
    
    start_col <- ifelse(ph == "Phase I", "2019-12", ifelse(ph == "Phase II", "2021-07", "2022-01"))
    for (k in seq_along(da_files)) {
      p_dat <- fread(da_files[k], header = TRUE, check.names = FALSE, data.table = FALSE)
      p_dat <- p_dat[, c(1:7, grep(start_col, names(p_dat)):ncol(p_dat))]
      fdf <- numeric(nrow(d1))
      for (i in seq_len(nrow(d1))) {
        ym <- glob2rx(paste0(d1[i, "Year"], "*", d1[i, "Month"]))
        tmp <- p_dat[, c(1:7, grep(ym, names(p_dat))), drop = FALSE]
        tmp_dist <- tmp[tmp$DISTRICT == d1[i, "District"], , drop = FALSE]
        if (nrow(tmp_dist) > 0 && ncol(tmp_dist) >= 8) {
          v <- sapply(seq_len(nrow(tmp_dist)), function(j) {
            geosphere::distm(c(d1[i, "long"], d1[i, "lat"]),
                             c(tmp_dist[j, "long"], tmp_dist[j, "lat"]),
                             fun = geosphere::distHaversine)
          })
          v[v == 0] <- Inf
          fdf[i] <- tmp_dist[which.min(v), ncol(tmp_dist)]
        } else {
          fdf[i] <- NA
        }
      }
      d1[[make.names(pars[k])]] <- fdf
    }
    
    d1$Rain.precipitation.rate <- d1$Rain.precipitation.rate * 86400
    pred_cols <- make.names(pars)
    lda_df <- d1[, c("classify", pred_cols)]
    lda_df[is.na(lda_df)] <- 0
    
    lda_fml <- as.formula(paste("classify ~", paste(pred_cols, collapse = " + ")))
    lda_fit <- MASS::lda(lda_fml, data = lda_df)
    mean_df <- data.frame(t(data.frame(lda_fit$means)))
    aov_tbl <- data.frame(anova(aov(lda_fml, data = lda_df)))
    
    write.csv(mean_df, file.path("outputs/03_spatial_lda", paste0(ph_tag, "_LDA_groupmeans.csv")), row.names = TRUE)
    write.csv(aov_tbl, file.path("outputs/03_spatial_lda", paste0(ph_tag, "_LDA_anova.csv")), row.names = TRUE)
    
    aov_tbl$Phase <- ph
    aov_tbl$Parameter <- rownames(aov_tbl)
    lda_results[[ph]] <- aov_tbl
  }
}

write.csv(bind_rows(moran_results), "outputs/03_spatial_lda/TableS4_Morans_I_Summary.csv", row.names = FALSE)
if (length(lda_results) > 0) {
  write.csv(bind_rows(lda_results), "outputs/03_spatial_lda/TableS6_LDA_Determinants.csv", row.names = FALSE)
}
