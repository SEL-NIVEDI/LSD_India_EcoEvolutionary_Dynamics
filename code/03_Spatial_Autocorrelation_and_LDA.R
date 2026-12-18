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

phase_windows <- list(
  "Phase I"   = c(as.Date("2019-12-01"), as.Date("2021-02-01")),
  "Phase II"  = c(as.Date("2021-07-01"), as.Date("2021-11-01")),
  "Phase III" = c(as.Date("2022-01-01"), as.Date("2025-03-01"))
)

phases <- c("Phase I", "Phase II", "Phase III")
moran_results <- list()
lda_results   <- list()

for (ph in phases) {
  ph_tag <- gsub(" ", "_", ph)
  sub_df <- raw_df %>% filter(Phase == ph)
  
  # ----------------------------------------------------------------------------
  # A. Phase-wise Gridded Environmental Aggregation from data/da/
  # ----------------------------------------------------------------------------
  da_files <- sort(list.files(path = "data/da", pattern = "\\.csv$", full.names = TRUE, recursive = FALSE))
  if (length(da_files) == length(pars)) {
    base_coords <- fread(da_files[1], header = TRUE, check.names = FALSE, data.table = FALSE)[, 1:7]
    avg_df <- base_coords
    win <- phase_windows[[ph]]
    
    for (j in seq_along(da_files)) {
      p_mat <- fread(da_files[j], header = TRUE, check.names = FALSE, data.table = FALSE)
      col_names <- colnames(p_mat)
      ym_idx <- grep("^[0-9]{4}-[0-9]{2}$", col_names)
      ym_dates <- as.Date(paste0(col_names[ym_idx], "-01"))
      keep_idx <- ym_idx[ym_dates >= win[1] & ym_dates <= win[2]]
      
      if (length(keep_idx) == 1) {
        avg_df[[pars[j]]] <- p_mat[, keep_idx]
      } else if (length(keep_idx) > 1) {
        avg_df[[pars[j]]] <- rowMeans(p_mat[, keep_idx, drop = FALSE], na.rm = TRUE)
      } else {
        avg_df[[pars[j]]] <- NA_real_
      }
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
  sat_dir <- file.path("data/satscan", ph)
  col_candidates <- list.files(sat_dir, pattern = "\\.col\\.dbf$", full.names = TRUE)
  gis_candidates <- list.files(sat_dir, pattern = "\\.gis\\.dbf$", full.names = TRUE)
  
  if (length(col_candidates) >= 1 && length(gis_candidates) >= 1 && length(da_files) == length(pars)) {
    col_dbf <- col_candidates[1]
    gis_dbf <- gis_candidates[1]
    
    df_col <- foreign::read.dbf(col_dbf)
    df_sig <- df_col[df_col$P_VALUE <= 0.05, "CLUSTER"]
    
    df_gis <- foreign::read.dbf(gis_dbf)
    df_gis_sig <- df_gis[df_gis$CLUSTER %in% df_sig, ]
    df_gis_sig$LOC_ID <- as.numeric(as.character(df_gis_sig$LOC_ID))
    
    d <- sub_df
    d$classify <- 1
    colnames(d)[1] <- "LOC_ID"
    d1 <- dplyr::left_join(d, df_gis_sig, by = "LOC_ID")
    d1[is.na(d1$CLUSTER), "classify"] <- 0
    
    for (k in seq_along(da_files)) {
      p_dat <- fread(da_files[k], header = TRUE, check.names = FALSE, data.table = FALSE)
      fdf <- numeric(nrow(d1))
      for (i in seq_len(nrow(d1))) {
        ym <- sprintf("%04d-%02d", as.integer(d1[i, "Year"]), as.integer(d1[i, "Month"]))
        if (ym %in% names(p_dat)) {
          tmp_dist <- p_dat[p_dat$DISTRICT == d1[i, "District"], c("long", "lat", ym), drop = FALSE]
          if (nrow(tmp_dist) > 0) {
            v <- sapply(seq_len(nrow(tmp_dist)), function(j) {
              geosphere::distm(c(d1[i, "long"], d1[i, "lat"]),
                               c(tmp_dist[j, "long"], tmp_dist[j, "lat"]),
                               fun = geosphere::distHaversine)
            })
            fdf[i] <- tmp_dist[which.min(v), ym]
          } else {
            fdf[i] <- NA_real_
          }
        } else {
          fdf[i] <- NA_real_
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
