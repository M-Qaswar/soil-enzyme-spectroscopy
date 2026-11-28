# ===============================================================
# Integrated VIS-NIR + MIR Fusion Pipeline for ACP Prediction
# Final Corrected Version (without Fusion-ENET)
#
# Models:
# 1. VIS-NIR PLSR
# 2. MIR PLSR
# 3. Direct Fusion PLSR
# 4. Fusion PCA PLSR
# 5. Ridge Meta Learner
# ===============================================================

# ===============================================================
# 0. Clean Environment
# ===============================================================
rm(list = ls())
graphics.off()

# ===============================================================
# 1. Load Libraries
# ===============================================================
library(zoo)
library(clusterSim)
library(prospectr)
library(pls)
library(caret)
library(glmnet)
library(ggplot2)
library(dplyr)

# ===============================================================
# 2. Set Working Directory
# ===============================================================

# ===============================================================
# 3. Load Datasets
# ===============================================================
Data2    <- read.csv("Data/vis-NIR_enzyme.csv", sep = ",", header = TRUE)
MIR.data <- read.csv("Data/MIR_Enzyme.csv", header = TRUE)

target <- "ACP"

# ===============================================================
# ===============================================================
#                    VIS-NIR DATA
# ===============================================================
# ===============================================================

Lab.data <- Data2

Lab.data.spectra  <- Lab.data[,6:ncol(Lab.data)]
Lab.data.analyses <- Lab.data[,1:5]

# ---------------------------------------------------------------
# Convert Reflectance to Absorbance
# ---------------------------------------------------------------
Lab.data.spectra[Lab.data.spectra <= 0] <- 1e-6
Lab.data.spectra <- -log10(Lab.data.spectra)

# ---------------------------------------------------------------
# Extract wavelengths
# ---------------------------------------------------------------
Lab.wavelengths <- suppressWarnings(
  as.numeric(gsub("^X|nm", "", colnames(Lab.data.spectra)))
)

# ---------------------------------------------------------------
# Plot raw spectra
# ---------------------------------------------------------------
matplot(
  Lab.wavelengths,
  t(Lab.data.spectra),
  type = "l",
  cex.lab = 1.5,
  cex.axis = 1.5,
  ylab = "Absorbance",
  xlab = "Wavelength (nm)"
)

legend("topleft", c("Raw VIS-NIR spectra"))

# ===============================================================
# Jump Correction
# ===============================================================
Lab.data.spectra.NA <- Lab.data.spectra

Lab.data.spectra.NA[,720:740] <- NA

Lab.data.spectra.diff <-
  Lab.data.spectra[,740] -
  Lab.data.spectra[,741]

Lab.data.spectra.diffed.firstpart <-
  Lab.data.spectra.NA[,1:719] -
  Lab.data.spectra.diff

Lab.data.spectra.diffed <- cbind(
  Lab.data.spectra.diffed.firstpart,
  Lab.data.spectra.NA[,720:ncol(Lab.data.spectra.NA)]
)

# ===============================================================
# Fill Missing Values
# ===============================================================
Lab.data.spectra.diffed.filled <- mat.or.vec(
  nrow(Lab.data.spectra.diffed),
  ncol(Lab.data.spectra.diffed)
)

for(i in 1:nrow(Lab.data.spectra.diffed.filled))
{
  Lab.data.spectra.diffed.filled[i,] <-
    na.approx(
      as.numeric(Lab.data.spectra.diffed[i,]),
      rule = 2
    )
}

# ===============================================================
# Plot Corrected Spectra
# ===============================================================
colnames(Lab.data.spectra.diffed.filled) <-
  colnames(Lab.data.spectra.NA)

matplot(
  Lab.wavelengths,
  t(Lab.data.spectra.diffed.filled),
  type = "l",
  cex.lab = 1.5,
  cex.axis = 1.5,
  ylab = "Absorbance",
  xlab = "Wavelength (nm)"
)

legend("topleft", c("Corrected VIS-NIR spectra"))

# ===============================================================
# Create Corrected Dataset
# ===============================================================
Lab.data <- cbind(
  Lab.data.analyses,
  Lab.data.spectra.diffed.filled
)

# ===============================================================
# Trim Noisy Edge Wavelengths
# ===============================================================
Lab.data.spectra <- data.frame(
  Lab.data[,95:1375]
)


# Print first and last rows after trimming
colnames(Lab.data.spectra)[1:5]

tail(colnames(Lab.data.spectra), 5)

# ---------------------------------------------------------------
# Updated wavelengths after trimming
# ---------------------------------------------------------------
Lab.wavelengths <- suppressWarnings(
  as.numeric(
    gsub("^X|nm", "", colnames(Lab.data.spectra))
  )
)

# ===============================================================
# Plot Trimmed Spectra
# ===============================================================
matplot(
  Lab.wavelengths,
  t(Lab.data.spectra),
  type = "l",
  cex.lab = 1.5,
  cex.axis = 1.5,
  ylab = "Absorbance",
  xlab = "Wavelength (nm)"
)

legend("topleft", c("Trimmed VIS-NIR spectra"))

# ===============================================================
# VIS-NIR PREPROCESSING
# ===============================================================

# ---------------------------------------------------------------
# Moving Average
# ---------------------------------------------------------------
vis_moav <- movav(
  Lab.data.spectra,
  w = 5
)

# ---------------------------------------------------------------
# Row Normalization
# ---------------------------------------------------------------
vis_norm <- data.Normalization(
  vis_moav,
  type = "n2",
  normalization = "row"
)

# ---------------------------------------------------------------
# First Derivative
# ---------------------------------------------------------------
vis_der1 <- savitzkyGolay(
  vis_norm,
  w = 9,
  p = 2,
  m = 0
)

# # ---------------------------------------------------------------
# # Gap Derivative
# # ---------------------------------------------------------------
# vis_gapder <- gapDer(
#   X = vis_der1,
#   m = 1,
#   w = 3,
#   s = 3
# )
# 
# # ---------------------------------------------------------------
# # Final Smoothing
# # ---------------------------------------------------------------
# vis_proc <- savitzkyGolay(
#   vis_gapder,
#   w = 5,
#   p = 2,
#   m = 0
# )

# ===============================================================
# Final VIS Dataset
# ===============================================================
dataset_VIS <- data.frame(
  K = Lab.data.analyses$ACP,
  vis_der1
)

# ===============================================================
# ===============================================================
#                         MIR DATA
# ===============================================================
# ===============================================================

# ---------------------------------------------------------------
# MIR Spectral Range
# ---------------------------------------------------------------
MIR.spectra <- MIR.data[,25:850]

# ---------------------------------------------------------------
# Extract MIR Wavelengths
# ---------------------------------------------------------------
mir_wavelengths <- suppressWarnings(
  as.numeric(gsub("^X|cm-1", "", colnames(MIR.spectra)))
)

# ---------------------------------------------------------------
# Plot Raw MIR Spectra
# ---------------------------------------------------------------
matplot(
  mir_wavelengths,
  t(MIR.spectra),
  type = "l",
  cex.lab = 1.5,
  cex.axis = 1.5,
  ylab = "Absorbance",
  xlab = expression(cm^-1)
)

legend("topright", c("Raw MIR spectra"))

# ===============================================================
# MIR PREPROCESSING
# ===============================================================

# ---------------------------------------------------------------
# Moving Average
# ---------------------------------------------------------------
mir_moav <- movav(
  MIR.spectra,
  w = 5
)

# ---------------------------------------------------------------
# Row Normalization
# ---------------------------------------------------------------
mir_norm <- data.Normalization(
  mir_moav,
  type = "n5",
  normalization = "row"
)

# ---------------------------------------------------------------
# First Derivative
# ---------------------------------------------------------------
mir_der1 <- savitzkyGolay(
  mir_norm,
  w = 7,
  p = 2,
  m = 1
)

# ---------------------------------------------------------------
# Gap Derivative
# ---------------------------------------------------------------
mir_gapder <- gapDer(
  X = mir_der1,
  m = 1,
  w = 9,
  s = 3
)

# ---------------------------------------------------------------
# Final Smoothing
# ---------------------------------------------------------------
mir_proc <- savitzkyGolay(
  mir_gapder,
  w = 5,
  p = 2,
  m = 0
)

# ===============================================================
# Final MIR Dataset
# ===============================================================
dataset_MIR <- data.frame(
  K = MIR.data$ACP,
  mir_gapder
)

# ===============================================================
# ===============================================================
#                 TRAIN / TEST SPLIT
# ===============================================================
# ===============================================================

set.seed(125)

ken_mahal <- kenStone(
  X = dataset_VIS[,-1],
  k = round(nrow(dataset_VIS) * 0.73),
  metric = "mahal",
  pc = 10
)

training_VIS <- dataset_VIS[ken_mahal$model,]
testing_VIS  <- dataset_VIS[ken_mahal$test,]

training_MIR <- dataset_MIR[ken_mahal$model,]
testing_MIR  <- dataset_MIR[ken_mahal$test,]

# ===============================================================
# ===============================================================
#                    DIRECT FUSION
# ===============================================================
# ===============================================================

colnames(training_VIS)[-1] <- paste0(
  "VIS_",
  1:ncol(training_VIS[,-1])
)

colnames(testing_VIS)[-1] <- paste0(
  "VIS_",
  1:ncol(testing_VIS[,-1])
)

colnames(training_MIR)[-1] <- paste0(
  "MIR_",
  1:ncol(training_MIR[,-1])
)

colnames(testing_MIR)[-1] <- paste0(
  "MIR_",
  1:ncol(testing_MIR[,-1])
)

train_fusion <- data.frame(
  K = training_VIS$K,
  cbind(
    training_VIS[,-1],
    training_MIR[,-1]
  )
)

test_fusion <- data.frame(
  K = testing_VIS$K,
  cbind(
    testing_VIS[,-1],
    testing_MIR[,-1]
  )
)

# ===============================================================
# ===============================================================
#                   PCA BASED FUSION
# ===============================================================
# ===============================================================

pca_VIS <- prcomp(
  training_VIS[,-1],
  center = TRUE,
  scale. = TRUE
)

pca_MIR <- prcomp(
  training_MIR[,-1],
  center = TRUE,
  scale. = TRUE
)

# ---------------------------------------------------------------
# Select PCs explaining 95% variance
# ---------------------------------------------------------------
num_PC_VIS <- min(
  which(
    cumsum(
      pca_VIS$sdev^2 /
        sum(pca_VIS$sdev^2)
    ) >= 0.95
  )
)

num_PC_MIR <- min(
  which(
    cumsum(
      pca_MIR$sdev^2 /
        sum(pca_MIR$sdev^2)
    ) >= 0.95
  )
)

cat("Optimal VIS PCs :", num_PC_VIS, "\n")
cat("Optimal MIR PCs :", num_PC_MIR, "\n")

# ---------------------------------------------------------------
# PCA Fusion Training Data
# ---------------------------------------------------------------
train_fusion_PCA <- data.frame(
  K = training_VIS$K,
  cbind(
    as.data.frame(
      pca_VIS$x[,1:num_PC_VIS]
    ),
    as.data.frame(
      pca_MIR$x[,1:num_PC_MIR]
    )
  )
)

# ---------------------------------------------------------------
# PCA Fusion Testing Data
# ---------------------------------------------------------------
test_fusion_PCA <- data.frame(
  K = testing_VIS$K,
  cbind(
    as.data.frame(
      predict(
        pca_VIS,
        testing_VIS[,-1]
      )[,1:num_PC_VIS]
    ),
    as.data.frame(
      predict(
        pca_MIR,
        testing_MIR[,-1]
      )[,1:num_PC_MIR]
    )
  )
)

# ===============================================================
# ===============================================================
#                    PLSR MODEL FUNCTION
# ===============================================================
# ===============================================================

train_plsr <- function(training_data)
{
  set.seed(126)
  
  Tctrl_plsr <- trainControl(
    method = "LOOCV",
    savePredictions = "final"
  )
  
  pls_Fit <- train(
    K ~ .,
    data = training_data,
    method = "pls",
    metric = "RMSE",
    preProcess = c("center", "scale"),
    trControl = Tctrl_plsr,
    tuneLength = 20
  )
  
  return(pls_Fit)
}

# ===============================================================
# ===============================================================
#                      BUILD MODELS
# ===============================================================
# ===============================================================

pls_VIS        <- train_plsr(training_VIS)
pls_MIR        <- train_plsr(training_MIR)
pls_Fusion     <- train_plsr(train_fusion)
pls_Fusion_PCA <- train_plsr(train_fusion_PCA)

# ===============================================================
# ===============================================================
#                      PREDICTIONS
# ===============================================================
# ===============================================================

# ---------------------------------------------------------------
# VIS
# ---------------------------------------------------------------
# =================================================================
# Meta-learner training features (Section 2.7 of the manuscript)
# -----------------------------------------------------------------
# The RRSEL meta-learner is trained on the genuine out-of-fold LOOCV
# predictions that caret computes and stores in fit$pred during
# training. get_oof_pred() (below) extracts each calibration sample's
# stored out-of-fold prediction at the model's selected number of
# latent variables (bestTune$ncomp), so every calibration sample is
# predicted by a base model that was not trained on that sample
# (Wolpert, 1992; stacked generalisation). The validation predictions
# (Pred_*_Val) are made with the final base models fitted on the full
# calibration set.
# =================================================================

get_oof_pred <- function(fit) {
  p <- fit$pred
  p <- p[p$ncomp == fit$bestTune$ncomp, ]
  p <- p[order(p$rowIndex), ]
  p$pred
}

Pred_VIS_Cal <- get_oof_pred(pls_VIS)

Pred_VIS_Val <- predict.train(
  pls_VIS,
  newdata = testing_VIS[,-1],
  type = "raw"
)

# ---------------------------------------------------------------
# MIR
# ---------------------------------------------------------------
Pred_MIR_Cal <- get_oof_pred(pls_MIR)

Pred_MIR_Val <- predict.train(
  pls_MIR,
  newdata = testing_MIR[,-1],
  type = "raw"
)

# ---------------------------------------------------------------
# Fusion
# ---------------------------------------------------------------
Pred_Fusion_Cal <- get_oof_pred(pls_Fusion)

Pred_Fusion_Val <- predict.train(
  pls_Fusion,
  newdata = test_fusion[,-1],
  type = "raw"
)

# ---------------------------------------------------------------
# Fusion PCA
# ---------------------------------------------------------------
Pred_Fusion_PCA_Cal <- get_oof_pred(pls_Fusion_PCA)

Pred_Fusion_PCA_Val <- predict.train(
  pls_Fusion_PCA,
  newdata = test_fusion_PCA[,-1],
  type = "raw"
)

# ===============================================================
# ===============================================================
#                   RIDGE META LEARNER
# ===============================================================
# ===============================================================

X_meta_cal <- cbind(
  Pred_VIS_Cal,
  Pred_MIR_Cal,
  Pred_Fusion_Cal
)

X_meta_val <- cbind(
  Pred_VIS_Val,
  Pred_MIR_Val,
  Pred_Fusion_Val
)

ridge_meta <- cv.glmnet(
  X_meta_cal,
  train_fusion$K,
  alpha = 0
)

Pred_Ridge_Cal <- as.numeric(
  predict(
    ridge_meta,
    X_meta_cal,
    s = "lambda.min"
  )
)

Pred_Ridge_Val <- as.numeric(
  predict(
    ridge_meta,
    X_meta_val,
    s = "lambda.min"
  )
)

# ===============================================================
# ===============================================================
#                  PERFORMANCE FUNCTION
# ===============================================================
# ===============================================================

calc_perf <- function(obs, pred)
{
  R2 <- 1 - (
    sum((pred - obs)^2) /
      sum((obs - mean(obs))^2)
  )
  
  RMSE <- sqrt(
    mean((pred - obs)^2)
  )
  
  MAE <- mean(
    abs(pred - obs)
  )
  
  RPD <- sd(obs) / RMSE
  
  RPIQ <- IQR(obs) / RMSE
  
  return(
    c(
      R2 = R2,
      RMSE = RMSE,
      MAE = MAE,
      RPD = RPD,
      RPIQ = RPIQ
    )
  )
}

# ===============================================================
# ===============================================================
#                   PERFORMANCE SUMMARY
# ===============================================================
# ===============================================================

Performance <- list(
  
  "VIS Calibration" =
    calc_perf(
      training_VIS$K,
      Pred_VIS_Cal
    ),
  
  "VIS Validation" =
    calc_perf(
      testing_VIS$K,
      Pred_VIS_Val
    ),
  
  "MIR Calibration" =
    calc_perf(
      training_MIR$K,
      Pred_MIR_Cal
    ),
  
  "MIR Validation" =
    calc_perf(
      testing_MIR$K,
      Pred_MIR_Val
    ),
  
  "Fusion Calibration" =
    calc_perf(
      train_fusion$K,
      Pred_Fusion_Cal
    ),
  
  "Fusion Validation" =
    calc_perf(
      test_fusion$K,
      Pred_Fusion_Val
    ),
  
  "Fusion PCA Calibration" =
    calc_perf(
      train_fusion_PCA$K,
      Pred_Fusion_PCA_Cal
    ),
  
  "Fusion PCA Validation" =
    calc_perf(
      test_fusion_PCA$K,
      Pred_Fusion_PCA_Val
    ),
  
  "Ridge Calibration" =
    calc_perf(
      train_fusion$K,
      Pred_Ridge_Cal
    ),
  
  "Ridge Validation" =
    calc_perf(
      test_fusion$K,
      Pred_Ridge_Val
    )
)

perf_df <- do.call(
  rbind,
  lapply(
    names(Performance),
    function(x)
    {
      data.frame(
        Model = x,
        t(as.data.frame(Performance[[x]]))
      )
    }
  )
)

rownames(perf_df) <- NULL

print(perf_df)

# ===============================================================
# ===============================================================
#             OBSERVED vs PREDICTED PLOTS
# ===============================================================
# ===============================================================

plot_model <- function(obs, pred, title_name)
{
  df <- data.frame(
    Predicted = pred,
    Observed = obs
  )
  
  ggplot(df, aes(Predicted, Observed)) +
    
    geom_point(
      size = 4,
      shape = 19,
      color = "#0000FF",
      alpha = 0.50
    ) +
    
    geom_abline(
      slope = 1,
      intercept = 0,
      color = "#FF0000",
      size = 0.5
    ) +
    
    theme_bw() +
    
    labs(
      title = title_name,
      x = "Predicted ACP",
      y = "Measured ACP"
    ) +
    
    theme(
      axis.title.x = element_text(size = 22, face = 2),
      axis.title.y = element_text(size = 22, face = 2),
      axis.text.x  = element_text(size = 18, face = 2),
      axis.text.y  = element_text(size = 18, face = 2),
      plot.title   = element_text(size = 20, face = 2, hjust = 0.5)
    )
}

# ===============================================================
# Validation Plots
# ===============================================================

plot_model(
  testing_VIS$K,
  Pred_VIS_Val,
  "VIS Validation"
)

plot_model(
  testing_MIR$K,
  Pred_MIR_Val,
  "MIR Validation"
)

plot_model(
  test_fusion$K,
  Pred_Fusion_Val,
  "Fusion Validation"
)

plot_model(
  test_fusion_PCA$K,
  Pred_Fusion_PCA_Val,
  "Fusion PCA Validation"
)

plot_model(
  test_fusion$K,
  Pred_Ridge_Val,
  "Ridge Meta Validation"
)

# ===============================================================
# END OF PIPELINE
# ===============================================================

###

# ===============================================================
# END OF PIPELINE
# ===============================================================
##export of model csvs for plotting in python
export_pred_csv <- function(obs, pred, model_name, phase, out_dir = "Results/ACP_predictions_csv_CORRECTED") {
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  df <- data.frame(
    Observed = obs,
    Predicted = pred,
    Model = model_name,
    Phase = phase
  )
  
  file_name <- paste0(model_name, "_", phase, ".csv")
  write.csv(df, file.path(out_dir, file_name), row.names = FALSE)
}

# VIS
export_pred_csv(training_VIS$K, Pred_VIS_Cal, "VIS", "Calibration")
export_pred_csv(testing_VIS$K, Pred_VIS_Val, "VIS", "Validation")

# MIR
export_pred_csv(training_MIR$K, Pred_MIR_Cal, "MIR", "Calibration")
export_pred_csv(testing_MIR$K, Pred_MIR_Val, "MIR", "Validation")

# FUSION
export_pred_csv(train_fusion$K, Pred_Fusion_Cal, "FUSION", "Calibration")
export_pred_csv(test_fusion$K, Pred_Fusion_Val, "FUSION", "Validation")

# FUSION PCA
export_pred_csv(train_fusion_PCA$K, Pred_Fusion_PCA_Cal, "FUSION_PCA", "Calibration")
export_pred_csv(test_fusion_PCA$K, Pred_Fusion_PCA_Val, "FUSION_PCA", "Validation")

# RIDGE
export_pred_csv(train_fusion$K, Pred_Ridge_Cal, "RIDGE", "Calibration")
export_pred_csv(test_fusion$K, Pred_Ridge_Val, "RIDGE", "Validation")
co <- as.matrix(coef(ridge_meta, s = "lambda.min"))
write.csv(data.frame(term = rownames(co), coef = as.numeric(co)), "Results/ACP_ridge_coef.csv", row.names = FALSE)
cat("lambda.min =", ridge_meta$lambda.min, "\n")
# ===============================================================
# ===============================================================
# VIP ANALYSIS — FULLY CORRECTED & ROBUST VERSION
# VIS-NIR | MIR | Direct Fusion
# ===============================================================

# 1. VIP FUNCTION (caret-safe & numerically stable)
# ===============================================================
calc_vip <- function(pls_model) {
  mod <- pls_model$finalModel
  
  W <- mod$loading.weights      # Weights
  T <- mod$scores               # Scores
  # Q <- mod$Yloadings          # Not always needed for standard VIP
  
  p <- nrow(W)
  ncomp <- ncol(W)
  
  SS <- colSums(T^2)
  totalSS <- sum(SS)
  
  vip <- rep(0, p)
  
  for (j in 1:p) {
    vip[j] <- sqrt(p * sum(SS * (W[j, ]^2)) / totalSS)
  }
  
  names(vip) <- colnames(pls_model$trainingData)[-1]
  return(vip)
}

# 2. Normalization
# ===============================================================
normalize_vip <- function(x) {
  x / max(x, na.rm = TRUE)
}

# ===============================================================
# 3. VIS-NIR VIP (Wavelength in nm)
# ===============================================================
vip_VIS <- calc_vip(pls_VIS)
vis_vars <- colnames(pls_VIS$trainingData)[-1]

# Reconstruct wavelengths from original spectra (safe alignment)
vis_wl_full <- suppressWarnings(
  as.numeric(gsub("^X|nm", "", colnames(Lab.data.spectra)))
)

# Ensure exact match with processed columns
vis_used <- vis_wl_full[1:length(vis_vars)]   # More robust

vis_VIS_df <- data.frame(
  Variable = vis_vars,
  Wavelength = vis_used,
  VIP = as.numeric(vip_VIS)
)

vis_VIS_df$VIP_norm <- normalize_vip(vis_VIS_df$VIP)
top10_VIS <- vis_VIS_df[order(-vis_VIS_df$VIP), ][1:10, ]

# ===============================================================
# 4. MIR VIP (Wavenumber cm⁻¹)
# ===============================================================
vip_MIR <- calc_vip(pls_MIR)
mir_vars <- colnames(pls_MIR$trainingData)[-1]

mir_idx <- as.numeric(gsub("MIR_", "", mir_vars))
orig_cols <- 18 + mir_idx - 1
orig_names <- colnames(MIR.data)[orig_cols]
mir_wavenumber <- as.numeric(gsub("X", "", orig_names))

mir_MIR_df <- data.frame(
  Variable = mir_vars,
  Wavenumber = mir_wavenumber,
  VIP = as.numeric(vip_MIR)
)

mir_MIR_df$VIP_norm <- normalize_vip(mir_MIR_df$VIP)
top10_MIR <- mir_MIR_df[order(-mir_MIR_df$VIP), ][1:10, ]

# ===============================================================
# 5. DIRECT FUSION VIP (VIS + MIR separated)
# ===============================================================
vip_Fusion <- calc_vip(pls_Fusion)
fusion_vars <- colnames(pls_Fusion$trainingData)[-1]

fusion_df <- data.frame(
  Variable = fusion_vars,
  VIP = as.numeric(vip_Fusion)
)

fusion_df$VIP_norm <- normalize_vip(fusion_df$VIP)

# Classify source
fusion_df$Source <- ifelse(grepl("^VIS_", fusion_df$Variable), "VIS", "MIR")

# Wavelength / Wavenumber mapping
fusion_df$Wavelength <- NA

# VIS part
vis_f_idx <- as.numeric(gsub("VIS_", "", fusion_df$Variable[fusion_df$Source == "VIS"]))
fusion_df$Wavelength[fusion_df$Source == "VIS"] <- vis_used[vis_f_idx]

# MIR part
mir_f_idx <- as.numeric(gsub("MIR_", "", fusion_df$Variable[fusion_df$Source == "MIR"]))
orig_cols_f <- 18 + mir_f_idx - 1
fusion_df$Wavelength[fusion_df$Source == "MIR"] <- 
  as.numeric(gsub("X", "", colnames(MIR.data)[orig_cols_f]))

# Balanced Top 10 (5 VIS + 5 MIR)
top5_VIS_f <- fusion_df[fusion_df$Source == "VIS", ]
top5_VIS_f <- top5_VIS_f[order(-top5_VIS_f$VIP), ][1:5, ]

top5_MIR_f <- fusion_df[fusion_df$Source == "MIR", ]
top5_MIR_f <- top5_MIR_f[order(-top5_MIR_f$VIP), ][1:5, ]

top10_Fusion <- rbind(top5_VIS_f, top5_MIR_f)

# ===============================================================
# 6. PRINT RESULTS
# ===============================================================
cat("\nTOP 10 VIS-NIR VIP:\n")
print(top10_VIS)

cat("\nTOP 10 MIR VIP:\n")
print(top10_MIR)

cat("\nTOP 10 DIRECT FUSION VIP (5 VIS + 5 MIR):\n")
print(top10_Fusion)

# ===============================================================
# 7. FINAL VIP PLOTS
# ===============================================================
library(ggplot2)

# VIS-NIR Plot
plot_VIS <- ggplot(top10_VIS, aes(
  x = reorder(Wavelength, VIP_norm),
  y = VIP_norm
)) +
  geom_bar(stat = "identity", fill = "darkgreen") +
  coord_flip() +
  theme_bw() +
  labs(
    title = "VIS-NIR VIP (Top 10 Normalized)",
    x = "Wavelength (nm)",
    y = "Normalized VIP (0–1)"
  ) +
  theme(axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12))

# MIR Plot
plot_MIR <- ggplot(top10_MIR, aes(
  x = reorder(Wavenumber, VIP_norm),
  y = VIP_norm
)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  theme_bw() +
  labs(
    title = "MIR VIP (Top 10 Normalized)",
    x = "Wavenumber (cm⁻¹)",
    y = "Normalized VIP (0–1)"
  ) +
  theme(axis.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 12))

# Direct Fusion Plot
plot_Fusion <- ggplot(top10_Fusion, aes(
  x = reorder(Wavelength, VIP_norm),
  y = VIP_norm,
  fill = Source
)) +
  geom_bar(stat = "identity") +
  coord_flip() +
  theme_bw() +
  labs(
    title = "Direct Fusion VIP (Top 5 VIS + Top 5 MIR)",
    x = "Wavelength (VIS) / Wavenumber (MIR)",
    y = "Normalized VIP (0–1)"
  ) +
  scale_fill_manual(values = c("VIS" = "darkgreen", "MIR" = "steelblue")) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    legend.title = element_blank()
  )

# Display plots
print(plot_VIS)
print(plot_MIR)
print(plot_Fusion)

# ===============================================================
# RIDGE META-LEARNER COEFFICIENT ANALYSIS
# ===============================================================

# ===============================================================
# 1. EXTRACT COEFFICIENTS
# ===============================================================

ridge_coef <- as.matrix(
  coef(
    ridge_meta,
    s = "lambda.min"
  )
)

ridge_coef_df <- data.frame(
  Predictor = rownames(ridge_coef),
  Coefficient = as.numeric(ridge_coef)
)

# remove intercept
ridge_coef_df <- ridge_coef_df[
  ridge_coef_df$Predictor != "(Intercept)",
]

# ===============================================================
# 2. NORMALIZE COEFFICIENTS
# ===============================================================

ridge_coef_df$Abs_Coefficient <- abs(
  ridge_coef_df$Coefficient
)

ridge_coef_df$Norm_Coefficient <-
  ridge_coef_df$Abs_Coefficient /
  max(ridge_coef_df$Abs_Coefficient)

# ===============================================================
# 3. RENAME PREDICTORS
# ===============================================================

ridge_coef_df$Predictor <- c(
  "VIS-NIR PLSR",
  "MIR PLSR",
  "Direct Fusion PLSR"
)

# ===============================================================
# 4. PRINT COEFFICIENT TABLE
# ===============================================================

print("RIDGE META-LEARNER COEFFICIENTS")

print(ridge_coef_df)

# ===============================================================
# 5. COEFFICIENT PLOT
# ===============================================================

plot_Ridge_Coeff <- ggplot(
  ridge_coef_df,
  aes(
    x = reorder(Predictor, Norm_Coefficient),
    y = Norm_Coefficient,
    fill = Predictor
  )
) +
  
  geom_bar(
    stat = "identity",
    width = 0.7
  ) +
  
  coord_flip() +
  
  theme_bw() +
  
  labs(
    title = "Ridge Meta-Learner Coefficient Importance",
    x = "Base Learner",
    y = "Normalized Coefficient Importance (0–1)"
  ) +
  
  scale_fill_manual(
    values = c(
      "VIS-NIR PLSR" = "darkgreen",
      "MIR PLSR" = "steelblue",
      "Direct Fusion PLSR" = "darkred"
    )
  ) +
  
  theme(
    axis.title = element_text(size = 14, face = 2),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 16, face = 2, hjust = 0.5),
    legend.position = "none"
  )

# ===============================================================
# 6. PRINT PLOT
# ===============================================================

plot_Ridge_Coeff




# ===============================================================
# JACKKNIFE STABILITY ANALYSIS
# ALL MODELS + META LEARNER
# Ready-to-run section
# ===============================================================

library(ggplot2)
library(dplyr)

# ===============================================================
# 1. JACKKNIFE FUNCTION
# ===============================================================
jackknife_model <- function(
    train_data,
    test_data,
    model_type = c("pls", "ridge"),
    n_iter = 100
)
{
  
  model_type <- match.arg(model_type)
  
  results <- data.frame()
  
  n <- nrow(train_data)
  
  for(i in 1:n_iter)
  {
    
    cat("Iteration:", i, "\n")
    
    # -----------------------------------------------------------
    # Leave-one-out style random removal
    # -----------------------------------------------------------
    remove_id <- sample(1:n, 1)
    
    train_jk <- train_data[-remove_id, ]
    
    # -----------------------------------------------------------
    # PLSR MODELS
    # -----------------------------------------------------------
    if(model_type == "pls")
    {
      
      ctrl <- trainControl(
        method = "LOOCV"
      )
      
      model <- train(
        K ~ .,
        data = train_jk,
        method = "pls",
        metric = "RMSE",
        preProcess = c("center", "scale"),
        trControl = ctrl,
        tuneLength = 20
      )
      
      pred <- predict(
        model,
        newdata = test_data
      )
    }
    
    # -----------------------------------------------------------
    # RIDGE META LEARNER
    # -----------------------------------------------------------
    if(model_type == "ridge")
    {
      
      x_train <- as.matrix(train_jk[, -1])
      y_train <- train_jk[, 1]
      
      x_test <- as.matrix(test_data[, -1])
      
      model <- cv.glmnet(
        x_train,
        y_train,
        alpha = 0
      )
      
      pred <- as.numeric(
        predict(
          model,
          x_test,
          s = "lambda.min"
        )
      )
    }
    
    # -----------------------------------------------------------
    # PERFORMANCE
    # -----------------------------------------------------------
    obs <- test_data$K
    
    R2 <- 1 - (
      sum((pred - obs)^2) /
        sum((obs - mean(obs))^2)
    )
    
    RMSE <- sqrt(
      mean((pred - obs)^2)
    )
    
    MAE <- mean(
      abs(pred - obs)
    )
    
    RPD <- sd(obs) / RMSE
    
    RPIQ <- IQR(obs) / RMSE
    
    results <- rbind(
      results,
      data.frame(
        Iteration = i,
        R2 = R2,
        RMSE = RMSE,
        MAE = MAE,
        RPD = RPD,
        RPIQ = RPIQ
      )
    )
  }
  
  return(results)
}

# ===============================================================
# ===============================================================
# 2. JACKKNIFE FOR VIS-NIR
# ===============================================================
# ===============================================================
# ===============================================================
# JACKKNIFE STABILITY ANALYSIS
# FINAL STABLE VERSION
# VIS | MIR | DIRECT FUSION | RIDGE META
# ===============================================================

library(pls)
library(glmnet)
library(ggplot2)
library(dplyr)

# ===============================================================
# 1. PERFORMANCE FUNCTION
# ===============================================================
calc_perf_jk <- function(obs, pred)
{
  R2 <- 1 - (
    sum((pred - obs)^2) /
      sum((obs - mean(obs))^2)
  )
  
  RMSE <- sqrt(mean((pred - obs)^2))
  
  MAE <- mean(abs(pred - obs))
  
  RPD <- sd(obs) / RMSE
  
  RPIQ <- IQR(obs) / RMSE
  
  return(
    data.frame(
      R2 = R2,
      RMSE = RMSE,
      MAE = MAE,
      RPD = RPD,
      RPIQ = RPIQ
    )
  )
}

# ===============================================================
# 2. FAST PLSR JACKKNIFE
# ===============================================================
jackknife_plsr <- function(
    train_data,
    test_data,
    ncomp_fixed,
    n_iter = 100
)
{
  
  results <- data.frame()
  
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  for(i in 1:n_iter)
  {
    
    cat("PLSR Iteration:", i, "\n")
    
    # -----------------------------------------------------------
    # remove one sample
    # -----------------------------------------------------------
    remove_id <- sample(1:n, 1)
    
    train_jk <- train_data[-remove_id, ]
    
    # -----------------------------------------------------------
    # fit pls directly (FASTER + STABLE)
    # -----------------------------------------------------------
    model <- plsr(
      K ~ .,
      data = train_jk,
      ncomp = ncomp_fixed,
      scale = TRUE,
      validation = "none"
    )
    
    # -----------------------------------------------------------
    # predict
    # -----------------------------------------------------------
    pred <- as.numeric(
      predict(
        model,
        newdata = test_data,
        ncomp = ncomp_fixed
      )
    )
    
    # -----------------------------------------------------------
    # performance
    # -----------------------------------------------------------
    perf <- calc_perf_jk(y_test, pred)
    
    perf$Iteration <- i
    
    results <- rbind(results, perf)
  }
  
  return(results)
}

# ===============================================================
# 3. RIDGE JACKKNIFE
# ===============================================================
jackknife_ridge <- function(
    train_data,
    test_data,
    n_iter = 100
)
{
  
  results <- data.frame()
  
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  for(i in 1:n_iter)
  {
    
    cat("RIDGE Iteration:", i, "\n")
    
    remove_id <- sample(1:n, 1)
    
    train_jk <- train_data[-remove_id, ]
    
    X_train <- as.matrix(train_jk[, -1])
    y_train <- train_jk$K
    
    # -----------------------------------------------------------
    # ridge
    # -----------------------------------------------------------
    model <- cv.glmnet(
      X_train,
      y_train,
      alpha = 0
    )
    
    pred <- as.numeric(
      predict(
        model,
        X_test,
        s = "lambda.min"
      )
    )
    
    perf <- calc_perf_jk(y_test, pred)
    
    perf$Iteration <- i
    
    results <- rbind(results, perf)
  }
  
  return(results)
}

# ===============================================================
# ===============================================================
# 4. RUN JACKKNIFE — VIS
# ===============================================================
# ===============================================================

JK_VIS <- jackknife_plsr(
  train_data = training_VIS,
  test_data = testing_VIS,
  ncomp_fixed = pls_VIS$bestTune$ncomp,
  n_iter = 100
)

JK_VIS$Model <- "VIS-NIR"

# ===============================================================
# ===============================================================
# 5. RUN JACKKNIFE — MIR
# ===============================================================
# ===============================================================

JK_MIR <- jackknife_plsr(
  train_data = training_MIR,
  test_data = testing_MIR,
  ncomp_fixed = pls_MIR$bestTune$ncomp,
  n_iter = 100
)

JK_MIR$Model <- "MIR"

# ===============================================================
# ===============================================================
# 6. RUN JACKKNIFE — DIRECT FUSION
# ===============================================================
# ===============================================================

JK_Fusion <- jackknife_plsr(
  train_data = train_fusion,
  test_data = test_fusion,
  ncomp_fixed = pls_Fusion$bestTune$ncomp,
  n_iter = 100
)

JK_Fusion$Model <- "Direct Fusion"

# ===============================================================
# ===============================================================
# 7. META LEARNER DATA
# ===============================================================
# ===============================================================

meta_train <- data.frame(
  K = train_fusion$K,
  VIS = Pred_VIS_Cal,
  MIR = Pred_MIR_Cal,
  Fusion = Pred_Fusion_Cal
)

meta_test <- data.frame(
  K = test_fusion$K,
  VIS = Pred_VIS_Val,
  MIR = Pred_MIR_Val,
  Fusion = Pred_Fusion_Val
)

# ===============================================================
# ===============================================================
# 8. RUN JACKKNIFE — RIDGE META
# ===============================================================
# ===============================================================
# ===============================================================
# RIDGE JACKKNIFE FUNCTION (MUST RUN FIRST)
# ===============================================================
# ===============================================================
# JACKKNIFE + RIDGE META LEARNER (FIXED FULL BLOCK)
# ===============================================================

library(glmnet)
library(dplyr)
library(ggplot2)

# ===============================================================
# 1. JACKKNIFE FUNCTION (RIDGE META)
# ===============================================================

jackknife_ridge <- function(train_data, test_data, n_iter = 100)
{
  results <- data.frame()
  
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  for(i in 1:n_iter)
  {
    cat("RIDGE Iteration:", i, "\n")
    
    remove_id <- sample(1:n, 1)
    train_jk <- train_data[-remove_id, ]
    
    X_train <- as.matrix(train_jk[, -1])
    y_train <- train_jk$K
    
    model <- cv.glmnet(
      X_train,
      y_train,
      alpha = 0
    )
    
    pred <- as.numeric(
      predict(model, X_test, s = "lambda.min")
    )
    
    # -----------------------------
    # metrics
    # -----------------------------
    R2 <- 1 - sum((pred - y_test)^2) / sum((y_test - mean(y_test))^2)
    RMSE <- sqrt(mean((pred - y_test)^2))
    MAE <- mean(abs(pred - y_test))
    RPD <- sd(y_test) / RMSE
    RPIQ <- IQR(y_test) / RMSE
    
    results <- rbind(
      results,
      data.frame(
        Iteration = i,
        R2 = R2,
        RMSE = RMSE,
        MAE = MAE,
        RPD = RPD,
        RPIQ = RPIQ
      )
    )
  }
  
  return(results)
}

# ===============================================================
# 2. RUN RIDGE JACKKNIFE
# ===============================================================
# ===============================================================
# JACKKNIFE RIDGE META LEARNER — CLEAN EXECUTION BLOCK
# ===============================================================

library(glmnet)
library(dplyr)
library(ggplot2)

# ---------------------------------------------------------------
# 1. SAFETY CHECK (prevents "object not found" errors)
# ---------------------------------------------------------------
stopifnot(exists("meta_train"))
stopifnot(exists("meta_test"))

# ---------------------------------------------------------------
# 2. JACKKNIFE FUNCTION (RIDGE META)
# ---------------------------------------------------------------
jackknife_ridge <- function(train_data, test_data, n_iter = 100)
{
  results <- data.frame()
  
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  for(i in 1:n_iter)
  {
    cat("RIDGE Iteration:", i, "\n")
    
    # -----------------------------------------------------------
    # resample training set (leave-one-out style)
    # -----------------------------------------------------------
    remove_id <- sample(1:n, 1)
    train_jk <- train_data[-remove_id, ]
    
    X_train <- as.matrix(train_jk[, -1])
    y_train <- train_jk$K
    
    # -----------------------------------------------------------
    # ridge regression (cv.glmnet)
    # -----------------------------------------------------------
    model <- cv.glmnet(
      x = X_train,
      y = y_train,
      alpha = 0
    )
    
    pred <- as.numeric(
      predict(model, newx = X_test, s = "lambda.min")
    )
    
    # -----------------------------------------------------------
    # metrics
    # -----------------------------------------------------------
    R2 <- 1 - sum((pred - y_test)^2) / sum((y_test - mean(y_test))^2)
    RMSE <- sqrt(mean((pred - y_test)^2))
    MAE <- mean(abs(pred - y_test))
    RPD <- sd(y_test) / RMSE
    RPIQ <- IQR(y_test) / RMSE
    
    results <- rbind(
      results,
      data.frame(
        Iteration = i,
        R2 = R2,
        RMSE = RMSE,
        MAE = MAE,
        RPD = RPD,
        RPIQ = RPIQ
      )
    )
  }
  
  return(results)
}

# ---------------------------------------------------------------
# 3. RUN JACKKNIFE
# ---------------------------------------------------------------
# ===============================================================
# JACKKNIFE STABILITY ANALYSIS (COMPLETE Q1 VERSION)
# VIS | MIR | DIRECT FUSION | PCA FUSION | RIDGE META
# ===============================================================

library(pls)
library(glmnet)
library(dplyr)
library(ggplot2)

# ===============================================================
# 1. PERFORMANCE FUNCTION
# ===============================================================
calc_perf <- function(obs, pred)
{
  R2 <- 1 - sum((pred - obs)^2) / sum((obs - mean(obs))^2)
  RMSE <- sqrt(mean((pred - obs)^2))
  MAE <- mean(abs(pred - obs))
  RPD <- sd(obs) / RMSE
  RPIQ <- IQR(obs) / RMSE
  
  data.frame(
    R2 = R2,
    RMSE = RMSE,
    MAE = MAE,
    RPD = RPD,
    RPIQ = RPIQ
  )
}

# ===============================================================
# 2. PLS JACKKNIFE FUNCTION (FAST + STABLE)
# ===============================================================
jackknife_pls <- function(train_data, test_data, ncomp_fixed, n_iter = 100)
{
  results <- data.frame()
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  for(i in 1:n_iter)
  {
    cat("PLS Iteration:", i, "\n")
    
    remove_id <- sample(1:n, 1)
    train_jk <- train_data[-remove_id, ]
    
    model <- plsr(
      K ~ .,
      data = train_jk,
      ncomp = ncomp_fixed,
      scale = TRUE,
      validation = "none"
    )
    
    pred <- as.numeric(
      predict(model, newdata = test_data, ncomp = ncomp_fixed)
    )
    
    perf <- calc_perf(y_test, pred)
    perf$Iteration <- i
    
    results <- rbind(results, perf)
  }
  
  return(results)
}

# ===============================================================
# 3. RIDGE JACKKNIFE (META MODEL)
# ===============================================================
jackknife_ridge <- function(train_data, test_data, n_iter = 100)
{
  library(glmnet)
  
  results <- data.frame()
  
  n <- nrow(train_data)
  
  X_test <- as.matrix(test_data[, -1])
  y_test <- test_data$K
  
  i <- 1
  iter <- 1
  
  while(i <= n_iter)
  {
    cat("Ridge Iteration:", iter, "\n")
    
    remove_id <- sample(1:n, 1)
    train_jk <- train_data[-remove_id, ]
    
    # -----------------------------
    # CHECK: avoid constant y
    # -----------------------------
    if(length(unique(train_jk$K)) < 2)
    {
      cat("Skipped (constant y)\n")
      iter <- iter + 1
      next
    }
    
    X_train <- as.matrix(train_jk[, -1])
    y_train <- train_jk$K
    
    model <- cv.glmnet(
      X_train,
      y_train,
      alpha = 0
    )
    
    pred <- as.numeric(
      predict(model, X_test, s = "lambda.min")
    )
    
    R2 <- 1 - sum((pred - y_test)^2) / sum((y_test - mean(y_test))^2)
    RMSE <- sqrt(mean((pred - y_test)^2))
    MAE <- mean(abs(pred - y_test))
    RPD <- sd(y_test) / RMSE
    RPIQ <- IQR(y_test) / RMSE
    
    results <- rbind(
      results,
      data.frame(
        Iteration = i,
        R2 = R2,
        RMSE = RMSE,
        MAE = MAE,
        RPD = RPD,
        RPIQ = RPIQ
      )
    )
    
    i <- i + 1
    iter <- iter + 1
  }
  
  return(results)
}

# ===============================================================
# 4. RUN JACKKNIFE MODELS
# ===============================================================

set.seed(123)

JK_VIS <- jackknife_pls(
  training_VIS, testing_VIS,
  pls_VIS$bestTune$ncomp, 100
)
JK_VIS$Model <- "VIS-NIR"

JK_MIR <- jackknife_pls(
  training_MIR, testing_MIR,
  pls_MIR$bestTune$ncomp, 100
)
JK_MIR$Model <- "MIR"

JK_Fusion <- jackknife_pls(
  train_fusion, test_fusion,
  pls_Fusion$bestTune$ncomp, 100
)
JK_Fusion$Model <- "Direct Fusion"

JK_Fusion_PCA <- jackknife_pls(
  train_fusion_PCA, test_fusion_PCA,
  pls_Fusion_PCA$bestTune$ncomp, 100
)
JK_Fusion_PCA$Model <- "PCA Fusion"

# ===============================================================
# 5. META LEARNER DATA + RIDGE JACKKNIFE
# ===============================================================

meta_train <- data.frame(
  K = train_fusion$K,
  VIS = Pred_VIS_Cal,
  MIR = Pred_MIR_Cal,
  Fusion = Pred_Fusion_Cal
)

meta_test <- data.frame(
  K = test_fusion$K,
  VIS = Pred_VIS_Val,
  MIR = Pred_MIR_Val,
  Fusion = Pred_Fusion_Val
)

JK_Ridge <- jackknife_ridge(meta_train, meta_test, 100)
JK_Ridge$Model <- "Ridge Meta"

# ===============================================================
# 6. COMBINE ALL RESULTS
# ===============================================================

JK_ALL <- rbind(
  JK_VIS,
  JK_MIR,
  JK_Fusion,
  JK_Fusion_PCA,
  JK_Ridge
)

# ===============================================================
# 7. SUMMARY TABLE + STABILITY INDEX
# ===============================================================

JK_summary <- JK_ALL %>%
  group_by(Model) %>%
  summarise(
    Mean_R2 = mean(R2),
    SD_R2 = sd(R2),
    Mean_RMSE = mean(RMSE),
    SD_RMSE = sd(RMSE),
    Mean_MAE = mean(MAE),
    SD_MAE = sd(MAE),
    Mean_RPD = mean(RPD),
    SD_RPD = sd(RPD)
  )

JK_summary$Stability_Index <- JK_summary$Mean_R2 / JK_summary$SD_R2

print(JK_summary)

# ===============================================================
# 8. STABILITY INDEX PLOT (MAIN FIGURE)
# ===============================================================

ggplot(JK_summary, aes(
  x = reorder(Model, Stability_Index),
  y = Stability_Index,
  fill = Model
)) +
  geom_bar(stat = "identity", alpha = 0.85) +
  coord_flip() +
  theme_bw() +
  labs(
    title = "Model Stability Index (Jackknife Robustness)",
    x = "Model",
    y = "Stability Index (Mean R² / SD)"
  ) +
  theme(
    axis.title = element_text(size = 14, face = "bold"),
    axis.text = element_text(size = 12),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    legend.position = "none"
  )

