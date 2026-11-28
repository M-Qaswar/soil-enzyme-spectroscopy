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

# ================= FULLY REPEATED SELECTION (preprocessing pipeline + LV) INSIDE EACH LOOCV FOLD =================
# Re-selects, inside every outer LOOCV fold and using only that fold's training samples,
#   (i)  the preprocessing pipeline of the VIS-NIR and of the MIR base model (from a candidate set), and
#   (ii) the number of latent variables of each base model (inner LOOCV, minimum RMSE).
# Row-wise preprocessing uses no information from other samples, so all candidate matrices are computed once.
suppressMessages(library(pls)); suppressMessages(library(parallel))
ENZ <- Sys.getenv("ENZ"); NFOLD <- as.integer(Sys.getenv("NFOLD", "0")); NCORES <- as.integer(Sys.getenv("NCORES", "2"))
ncmax <- 20
cand <- list()
add <- function(dom, ma, nm, st, w1=NA, gw=NA) cand[[length(cand)+1]] <<- list(dom=dom, ma=ma, nm=nm, st=st, w1=w1, gw=gw,
        name=paste(dom, paste0("ma",ma), ifelse(is.na(nm),"nonorm",nm), st, paste0("w",w1), paste0("g",gw), sep="_"))
for(ma in c(3,5,7)) add("VIS", ma, NA, "ma")
for(ma in c(3,5,7)) add("VIS", ma, "n2", "sg", 9)
for(ma in c(3,5,7)) add("VIS", ma, "n2", "proc", 3, 7)
for(ma in c(5,7,9)) for(nm in c("n2","n5")) { add("MIR", ma, nm, "gap", 7, 9); add("MIR", ma, nm, "proc", 3, 7) }
build <- function(X, k){
  x <- movav(X, w=k$ma)
  if(!is.na(k$nm)) x <- data.Normalization(x, type=k$nm, normalization="row")
  if(k$st=="ma") return(as.matrix(x))
  if(k$st=="sg") return(as.matrix(savitzkyGolay(x, w=k$w1, p=2, m=0)))
  d1 <- savitzkyGolay(x, w=k$w1, p=2, m=1); g <- gapDer(X=d1, m=1, w=k$gw, s=3)
  if(k$st=="gap") return(as.matrix(g))
  as.matrix(savitzkyGolay(g, w=5, p=2, m=0))
}
pub <- switch(ENZ,
  ACP = c(VIS="VIS_ma5_n2_sg_w9_gNA", MIR="MIR_ma5_n5_gap_w7_g9"),
  BG  = c(VIS="VIS_ma3_n2_proc_w3_g7", MIR="MIR_ma7_n2_proc_w3_g7"),
  ARS = c(VIS="VIS_ma5_nonorm_ma_wNA_gNA", MIR="MIR_ma9_n2_proc_w3_g7"))
idx <- ken_mahal$model
XV <- list(); XM <- list()
for(k in cand){ if(k$dom=="VIS") XV[[k$name]] <- build(Lab.data.spectra, k)[idx,,drop=FALSE] else XM[[k$name]] <- build(MIR.spectra, k)[idx,,drop=FALSE] }
stopifnot(pub["VIS"] %in% names(XV), pub["MIR"] %in% names(XM))
dv <- max(abs(unname(XV[[pub["VIS"]]]) - unname(as.matrix(training_VIS[,-1]))))
dm <- max(abs(unname(XM[[pub["MIR"]]]) - unname(as.matrix(training_MIR[,-1]))))
cat(ENZ, "CHECK candidate builder reproduces published pipelines: max|diff| VIS =", dv, " MIR =", dm, "\n")
stopifnot(dv < 1e-9, dm < 1e-9)
y <- training_VIS$K; n <- length(y)
fitp <- function(X, y, nc) plsr(y ~ X, ncomp=nc, data=list(y=y, X=X), scale=TRUE, method="widekernelpls", validation="none")
innersse <- function(X, y){   # inner LOOCV: SSE for ncomp 1..ncmax, centring/scaling recomputed in each inner training set
  m <- nrow(X); sse <- numeric(ncmax)
  for(j in 1:m){ f <- fitp(X[-j,,drop=FALSE], y[-j], ncmax); p <- predict(f, newdata=list(X=X[j,,drop=FALSE]), ncomp=1:ncmax); sse <- sse + (as.numeric(p)-y[j])^2 }
  sse }
outer <- function(i){
  ytr <- y[-i]; best <- list(VIS=c(Inf,NA,NA), MIR=c(Inf,NA,NA))
  for(nmk in names(XV)){ s <- innersse(XV[[nmk]][-i,,drop=FALSE], ytr); if(min(s)<best$VIS[1]) best$VIS <- c(min(s), nmk, which.min(s)) }
  for(nmk in names(XM)){ s <- innersse(XM[[nmk]][-i,,drop=FALSE], ytr); if(min(s)<best$MIR[1]) best$MIR <- c(min(s), nmk, which.min(s)) }
  kv <- best$VIS[2]; km <- best$MIR[2]; ncv <- as.integer(best$VIS[3]); ncm <- as.integer(best$MIR[3])
  pv <- as.numeric(predict(fitp(XV[[kv]][-i,,drop=FALSE], ytr, ncv), newdata=list(X=XV[[kv]][i,,drop=FALSE]), ncomp=ncv))
  pm <- as.numeric(predict(fitp(XM[[km]][-i,,drop=FALSE], ytr, ncm), newdata=list(X=XM[[km]][i,,drop=FALSE]), ncomp=ncm))
  XF <- cbind(XV[[kv]], XM[[km]]); s <- innersse(XF[-i,,drop=FALSE], ytr); ncf <- which.min(s)
  pf <- as.numeric(predict(fitp(XF[-i,,drop=FALSE], ytr, ncf), newdata=list(X=XF[i,,drop=FALSE]), ncomp=ncf))
  cat(ENZ, "outer fold", i, "of", n, "->", kv, ncv, "|", km, ncm, "| fus nc", ncf, "\n")
  list(pv=pv, pm=pm, pf=pf, kv=kv, km=km, ncv=ncv, ncm=ncm, ncf=ncf)
}
folds <- if(NFOLD>0) 1:NFOLD else 1:n
t0 <- Sys.time(); R <- mclapply(folds, outer, mc.cores=NCORES); cat("outer loop time (min):", as.numeric(difftime(Sys.time(), t0, units="mins")), "\n")
saveRDS(R, paste0("Results/fully_nested_folds_", ENZ, ".rds"))
if(NFOLD==0){
  Xn <- cbind(sapply(R,`[[`,"pv"), sapply(R,`[[`,"pm"), sapply(R,`[[`,"pf"))
  get_oof <- function(fit){ p <- fit$pred; p <- p[p$ncomp==fit$bestTune$ncomp,]; p <- p[order(p$rowIndex),]; p$pred }
  Xs <- cbind(get_oof(pls_VIS), get_oof(pls_MIR), get_oof(pls_Fusion))
  yv <- test_fusion$K
  Xv <- cbind(Pred_VIS_Val, Pred_MIR_Val, Pred_Fusion_Val)
  colnames(Xs) <- colnames(Xn) <- colnames(Xv) <- c("VIS","MIR","FUS")
  perf <- function(o,p) c(R2=1-sum((p-o)^2)/sum((o-mean(o))^2), RMSE=sqrt(mean((p-o)^2)), RPD=sd(o)/sqrt(mean((p-o)^2)))
  set.seed(126); rs <- cv.glmnet(Xs, y, alpha=0); set.seed(126); rn <- cv.glmnet(Xn, y, alpha=0)
  ps <- as.numeric(predict(rs, Xv, s="lambda.min")); pn <- as.numeric(predict(rn, Xv, s="lambda.min"))
  w <- function(r){ cf <- as.numeric(coef(r, s="lambda.min"))[-1]; round(100*abs(cf)/sum(abs(cf)),1) }
  kv <- sapply(R,`[[`,"kv"); km <- sapply(R,`[[`,"km")
  res <- list(
   base_oof_standard = rbind(VIS=perf(y,Xs[,1]), MIR=perf(y,Xs[,2]), FUS=perf(y,Xs[,3])),
   base_oof_fully_nested = rbind(VIS=perf(y,Xn[,1]), MIR=perf(y,Xn[,2]), FUS=perf(y,Xn[,3])),
   frac_folds_published_pipeline = c(VIS=mean(kv==pub["VIS"]), MIR=mean(km==pub["MIR"])),
   table_vis_pipeline = sort(table(kv), decreasing=TRUE), table_mir_pipeline = sort(table(km), decreasing=TRUE),
   inner_nc_mean = c(mean(sapply(R,`[[`,"ncv")), mean(sapply(R,`[[`,"ncm")), mean(sapply(R,`[[`,"ncf"))),
   standard_nc = c(pls_VIS$bestTune$ncomp, pls_MIR$bestTune$ncomp, pls_Fusion$bestTune$ncomp),
   meta_cal_standard = perf(y, as.numeric(predict(rs, Xs, s="lambda.min"))),
   meta_cal_fully_nested = perf(y, as.numeric(predict(rn, Xn, s="lambda.min"))),
   val_standard = perf(yv, ps), val_fully_nested = perf(yv, pn),
   lambda = c(rs$lambda.min, rn$lambda.min), weights_standard = w(rs), weights_fully_nested = w(rn),
   wilcox_p = tryCatch(wilcox.test(abs(ps-yv), abs(pn-yv), paired=TRUE, exact=FALSE)$p.value, error=function(e) NA),
   n_val=length(yv), n_cal=n)
  print(res)
  saveRDS(list(res=res, ps=ps, pn=pn, yv=yv, Xs=Xs, Xn=Xn, y=y), paste0("Results/fully_nested_", ENZ, ".rds"))
  write.csv(data.frame(obs=yv, pred_standard=ps, pred_fully_nested=pn), paste0("Results/fully_nested_val_", ENZ, ".csv"), row.names=FALSE)
  write.csv(data.frame(obs=y, Xs=Xs, Xn=Xn), paste0("Results/fully_nested_cal_", ENZ, ".csv"), row.names=FALSE)
}
cat("DONE", ENZ, "\n")
