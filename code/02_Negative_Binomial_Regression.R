################################################################################
# Script 02: Univariate Negative Binomial Regression for Landscape Connectivity
#            (Local Roadways, National Highways, and Topographic Elevation)
# Manuscript Output: Table S3
################################################################################

library(openxlsx)
library(MASS)
library(dplyr)

dir.create("outputs/02_negative_binomial", recursive = TRUE, showWarnings = FALSE)

df <- read.csv("data/Book5_Final.csv", stringsAsFactors = FALSE)

df$distance_category_Ele <- cut(
  df$Elevation,
  breaks = c(-10000, 500, 1000, 1500, Inf),
  labels = c("<500m", "500-1000m", "1000-1500m", ">1500m")
)
df$distance_category_Ele <- relevel(df$distance_category_Ele, ref = "<500m")

df$distance_category_NH <- cut(
  df$NH,
  breaks = c(-Inf, 2000, 5000, 10000, Inf),
  labels = c("<2000m", "2000-5000m", "5000-10000m", ">10000m")
)
df$distance_category_NH <- relevel(df$distance_category_NH, ref = "<2000m")

df$distance_category_RD <- cut(
  df$Road,
  breaks = c(-Inf, 2000, 5000, 10000, Inf),
  labels = c("<2000m", "2000-5000m", "5000-10000m", ">10000m")
)
df$distance_category_RD <- relevel(df$distance_category_RD, ref = "<2000m")

write.xlsx(df, "outputs/02_negative_binomial/Book4_NBR_range_up.xlsx", overwrite = TRUE)

nbr_model_Ele <- glm.nb(Attack ~ distance_category_Ele, data = df)
nbr_model_NH  <- glm.nb(Attack ~ distance_category_NH,  data = df)
nbr_model_RD  <- glm.nb(Attack ~ distance_category_RD,  data = df)

extract_nb_summary <- function(mod, label) {
  sm <- summary(mod)
  ci <- confint(mod)
  sm$coefficients <- cbind(sm$coefficients, ci)
  print(sm)
  out <- as.data.frame(sm$coefficients)
  out$Parameter <- rownames(out)
  out$Model <- label
  out
}

res_ele <- extract_nb_summary(nbr_model_Ele, "Elevation")
res_nh  <- extract_nb_summary(nbr_model_NH,  "National_Highways")
res_rd  <- extract_nb_summary(nbr_model_RD,  "Local_Roads")

write.csv(
  bind_rows(res_rd, res_nh, res_ele),
  "outputs/02_negative_binomial/TableS3_NBR_Coefficients.csv",
  row.names = FALSE
)
