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

# ================= NESTED LV-SELECTION SENSITIVITY =================
suppressMessages(library(pls))
ENZ <- Sys.getenv("ENZ")
ncmax <- 20
mk <- function(df){ d <- data.frame(y=df$K); d$X <- as.matrix(df[,-1,drop=FALSE]); d }
fit_pls <- function(d,nc) plsr(y ~ X, ncomp=nc, data=d, scale=TRUE, method="kernelpls", validation="none")
nested_oof <- function(df, ncfix=NULL){
  n <- nrow(df); out <- numeric(n); chosen <- integer(n)
  for(i in 1:n){
    tr <- df[-i,]; m <- nrow(tr)
    if(is.null(ncfix)){
      sse <- numeric(ncmax)
      for(j in 1:m){
        f <- fit_pls(mk(tr[-j,]), ncmax)
        p <- predict(f, newdata=mk(tr[j,,drop=FALSE]), ncomp=1:ncmax)
        sse <- sse + (as.numeric(p) - tr$K[j])^2
      }
      nc <- which.min(sse)
    } else nc <- ncfix
    chosen[i] <- nc
    f <- fit_pls(mk(tr), max(nc,1))
    out[i] <- as.numeric(predict(f, newdata=mk(df[i,,drop=FALSE]), ncomp=nc))
    if(i %% 10 == 0) cat(ENZ, "outer", i, "of", n, "\n")
  }
  list(pred=out, nc=chosen)
}
get_oof <- function(fit){ p <- fit$pred; p <- p[p$ncomp==fit$bestTune$ncomp,]; p <- p[order(p$rowIndex),]; p$pred }
# --- implementation check: fixed-ncomp LOOCV vs caret's stored out-of-fold values (VIS)
chk <- nested_oof(training_VIS, ncfix=pls_VIS$bestTune$ncomp)
cat(ENZ, "CHECK max|mine - caret OOF| (VIS):", max(abs(chk$pred - get_oof(pls_VIS))), "\n")
nVIS <- nested_oof(training_VIS); nMIR <- nested_oof(training_MIR); nFUS <- nested_oof(train_fusion)
perf <- function(o,p) c(R2=1-sum((p-o)^2)/sum((o-mean(o))^2), RMSE=sqrt(mean((p-o)^2)), RPD=sd(o)/sqrt(mean((p-o)^2)))
y <- train_fusion$K; yv <- test_fusion$K
Xs <- cbind(get_oof(pls_VIS), get_oof(pls_MIR), get_oof(pls_Fusion))
Xn <- cbind(nVIS$pred, nMIR$pred, nFUS$pred)
Xv <- cbind(Pred_VIS_Val, Pred_MIR_Val, Pred_Fusion_Val)
colnames(Xs) <- colnames(Xn) <- colnames(Xv) <- c("VIS","MIR","FUS")
set.seed(126); rs <- cv.glmnet(Xs, y, alpha=0)
set.seed(126); rn <- cv.glmnet(Xn, y, alpha=0)
ps <- as.numeric(predict(rs, Xv, s="lambda.min")); pn <- as.numeric(predict(rn, Xv, s="lambda.min"))
w <- function(r){ cf <- as.numeric(coef(r, s="lambda.min"))[-1]; round(100*abs(cf)/sum(abs(cf)),1) }
res <- list(
 base_oof_standard = rbind(VIS=perf(y,Xs[,1]), MIR=perf(y,Xs[,2]), FUS=perf(y,Xs[,3])),
 base_oof_nested   = rbind(VIS=perf(y,Xn[,1]), MIR=perf(y,Xn[,2]), FUS=perf(y,Xn[,3])),
 mean_nc_standard = c(pls_VIS$bestTune$ncomp, pls_MIR$bestTune$ncomp, pls_Fusion$bestTune$ncomp),
 inner_nc_mean = c(mean(nVIS$nc), mean(nMIR$nc), mean(nFUS$nc)),
 inner_nc_range = rbind(range(nVIS$nc), range(nMIR$nc), range(nFUS$nc)),
 frac_diff = c(mean(nVIS$nc!=pls_VIS$bestTune$ncomp), mean(nMIR$nc!=pls_MIR$bestTune$ncomp), mean(nFUS$nc!=pls_Fusion$bestTune$ncomp)),
 meta_cal_standard = perf(y, as.numeric(predict(rs, Xs, s="lambda.min"))),
 meta_cal_nested   = perf(y, as.numeric(predict(rn, Xn, s="lambda.min"))),
 val_standard = perf(yv, ps), val_nested = perf(yv, pn),
 lambda = c(rs$lambda.min, rn$lambda.min), weights_standard = w(rs), weights_nested = w(rn),
 wilcox_p = tryCatch(wilcox.test(abs(ps-yv), abs(pn-yv), paired=TRUE, exact=FALSE)$p.value, error=function(e) NA),
 max_abs_val_pred_diff = max(abs(ps-pn)), n_val=length(yv), n_cal=length(y))
print(res)
saveRDS(list(res=res, ps=ps, pn=pn, yv=yv, Xs=Xs, Xn=Xn, y=y), paste0("Results/nested_", ENZ, ".rds"))
write.csv(data.frame(obs=yv, pred_standard=ps, pred_nested=pn), paste0("Results/nested_val_", ENZ, ".csv"), row.names=FALSE)
write.csv(data.frame(obs=y, Xs, Xn=Xn), paste0("Results/nested_cal_", ENZ, ".csv"), row.names=FALSE)
cat("DONE", ENZ, "\n")
