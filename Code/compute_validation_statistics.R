# Recomputes Table 3/4 metrics, bootstrap CIs, Table 5 (Friedman/Holm/Kendall W) and Bland-Altman
# limits from the per-sample predictions exported by the *_analysis.R scripts.
# usage: Rscript Code/compute_validation_statistics.R [suffix]
# (default suffix CORRECTED = the prediction folders written by the Code/*_analysis.R scripts; run from the package root)
args <- commandArgs(TRUE); suffix <- ifelse(length(args)>0, args[1], "CORRECTED")
SEED <- 126L; B <- 2000L
models <- c(VIS="VIS-NIR", MIR="MIR", FUSION="Fusion", FUSION_PCA="Fusion-PCA", RIDGE="RRSEL")
metrics <- function(o,p){e<-p-o; r<-sqrt(mean(e^2)); c(R2=1-sum((p-o)^2)/sum((o-mean(o))^2),RMSE=r,MAE=mean(abs(e)),RPD=sd(o)/r,RPIQ=IQR(o)/r)}
for (enz in c("BG","ACP","ARS")) {
  d <- file.path("Results", paste0(enz,"_predictions_csv_",suffix)); if(!dir.exists(d)) next
  V <- lapply(names(models), function(m) read.csv(file.path(d,paste0(m,"_Validation.csv"))))
  names(V) <- models; obs <- V[[1]]$Observed; n <- length(obs)
  cat("\n=====",enz," (n_val =",n,") [",suffix,"] =====\n")
  set.seed(SEED)   # one continuous random stream across the five models (VIS, MIR, Fusion, Fusion-PCA, RRSEL), as used for Table 4
  res <- do.call(rbind, lapply(models, function(m){
    p <- V[[m]]$Predicted; out <- matrix(NA,B,5)
    for(b in 1:B){ii<-sample.int(n,n,TRUE); out[b,]<-metrics(obs[ii],p[ii])}
    pt <- metrics(obs,p); lo <- apply(out,2,quantile,.025,na.rm=TRUE); hi <- apply(out,2,quantile,.975,na.rm=TRUE)
    data.frame(Model=m, R2=sprintf("%.2f (%.2f-%.2f)",pt[1],lo[1],hi[1]), RMSE=sprintf("%.2f (%.2f-%.2f)",pt[2],lo[2],hi[2]),
               MAE=sprintf("%.2f (%.2f-%.2f)",pt[3],lo[3],hi[3]), RPD=sprintf("%.2f (%.2f-%.2f)",pt[4],lo[4],hi[4]),
               RPIQ=sprintf("%.2f (%.2f-%.2f)",pt[5],lo[5],hi[5]))}))
  print(res, row.names=FALSE)
  E <- sapply(models, function(m) abs(V[[m]]$Predicted-obs)); colnames(E) <- models
  fr <- friedman.test(E); k <- ncol(E); W <- as.numeric(fr$statistic/(n*(k-1)))
  pv <- c(); nm <- c()
  for(i in 1:(k-1)) for(j in (i+1):k){pv<-c(pv,wilcox.test(E[,i],E[,j],paired=TRUE,exact=FALSE)$p.value); nm<-c(nm,paste(colnames(E)[i],"vs",colnames(E)[j]))}
  adj <- p.adjust(pv,"holm"); 
  cat(sprintf("Friedman chi2=%.3f df=%d p=%.4f  Kendall W=%.3f\n", fr$statistic, fr$parameter, fr$p.value, W))
  sig <- which(adj<0.05); cat("Holm-significant pairs:", if(length(sig)) paste(sprintf("%s (p=%.3f)",nm[sig],adj[sig]),collapse="; ") else "None","\n")
  ba <- sapply(models,function(m){dd<-V[[m]]$Predicted-obs; c(bias=mean(dd), LoA_width=2*1.96*sd(dd))})
  cat("Bland-Altman (bias, LoA width = 3.92*SD of differences):\n"); print(round(t(ba),3))
  cat("Narrowest LoA:", names(which.min(ba["LoA_width",])), "\n")
}
